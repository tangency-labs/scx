// Written for solidcorex. Apache-2.0.
//! A curved end face that comes to a corner of three blended edges (#3241).
//!
//! A blend that starts at the foot of a boss ends on the boss's wall, and what is behind the wall stays.
//! Where the edge goes on past a joint before the wall is out of the blend, the next piece ends on it too
//! ([`crate::crease`]). With a third blended edge at that joint the blends are made one after another,
//! none of them knows of the wall at the other end of the one before, and the next piece took what
//! lies behind it as well, without a word.
//!
//! So the finished body is asked ([`checked`]). A point that lies in the next piece's section at the joint
//! and behind the wall stays; the blend is refused when a tested point is missing. The points are at the
//! corners and along the sides of that section, and from there along the edge as far as the third blend
//! is wide: at most nine starting points for a section, each followed for up to 64 steps. This proves no
//! body right, and it can miss or misread:
//!
//! - one continuation past the corner is looked at, both only in a tie ([`Look::goes_on`]): what is missing
//!   along the other one is not seen;
//! - a missing region between the points, or a point whose place is not told, is not seen;
//! - a point is not known to be gone by the next piece: another cut of the same request that takes it
//!   refuses a right body too.
//!
//! Read between straight edges of plane faces, for a wall that is a cylinder, a cone or a ball and
//! bulges out of the part, and for a blend of one size: a round that ends on the wall carried on
//! ([`SurfaceExtension::Follow`]), or a chamfer. The pick is to start at a vertex with no other asked edge,
//! and one piece alone is followed ([`Look::goes_on`]), which has to lead forward. A hollow wall is not read.

use std::collections::BTreeMap;

use scx_bodyq::{BodyqError, PointClass};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Fin, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::crease_end::EndSolid;
use crate::fill_past_rim::{self, analytic_of};
use crate::insert::{Blended, spend};
use crate::on_edge::{faces_of, outward_at, walk};
use crate::runout::leaving;
use crate::{BlendAsk, BlendOptions, InsertError, Size, SurfaceExtension};

/// How deep behind the wall a point is to be, in approximation tolerances of half the resolution each: two
/// resolutions, so that rounding moves it over no boundary.
const DEEP: f64 = 4.0;

/// The halvings of a line of the section towards the corner it starts at.
const HALVINGS: i32 = 14;

/// The steps along the edge, and how many of them are a section's width.
const STEPS: u32 = 64;
const A_WIDTH: f64 = 16.0;

/// How far past the blends the third edge is looked at, in their height along it.
const CLEAR: f64 = 1.1;

/// Two directions lean alike where their cosines are this near: more than rounding moves them.
const ALIKE: f64 = 1e-9;

/// `made`, refused where one of its blends took what lies behind a curved end face at a corner of three
/// blended edges (module docs).
// perf: a blend with no such corner pays one unit for each asked edge
pub(crate) fn checked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    mut made: Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let found = taken(
        (body, asks, opts, cx.settings.proofs),
        &made.done.body,
        &mut budget,
        cx.stop,
    );
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    if let Some((vertex, face)) = found? {
        return Err(InsertError::BehindEndFace { vertex, face });
    }
    made.done.report.work += work;
    Ok(made)
}

/// The corner and the wall behind which something is gone from `out`.
fn taken(
    (body, asks, opts, proofs): (&Brep, &[BlendAsk], &BlendOptions, Proofs),
    out: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(VertexId, FaceId)>, InsertError> {
    let picks = Picks::of(body, asks, budget, stop)?;
    if !picks.corner {
        return Ok(None);
    }
    let look = Look {
        body,
        asks,
        picks,
        follows: Follows::of(opts, budget, stop)?,
        tol: body.resolution().approx().mm(),
        proofs,
    };
    look.taken(out, budget, stop)
}

/// The asked edges, each once.
struct Picks {
    /// The first ask of each.
    ask_of: BTreeMap<EdgeId, usize>,
    /// Those that start or end at each vertex.
    at: BTreeMap<VertexId, Vec<EdgeId>>,
    /// Whether three or more come to one vertex.
    corner: bool,
}

impl Picks {
    /// The edges of `asks`, each paid for and the stop read at it.
    fn of(
        body: &Brep,
        asks: &[BlendAsk],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut out = Self {
            ask_of: BTreeMap::new(),
            at: BTreeMap::new(),
            corner: false,
        };
        for (i, ask) in asks.iter().enumerate() {
            for &e in &ask.edges {
                spend(budget, stop)?;
                let Some(edge) = body.edge(e) else {
                    continue;
                };
                if out.ask_of.contains_key(&e) {
                    continue;
                }
                out.ask_of.insert(e, i);
                let (a, b) = (edge.start().id(), edge.end().id());
                for v in [Some(a), (b != a).then_some(b)].into_iter().flatten() {
                    let here = out.at.entry(v).or_default();
                    here.push(e);
                    out.corner |= here.len() > 2;
                }
            }
        }
        Ok(out)
    }

    fn at(&self, v: VertexId) -> &[EdgeId] {
        self.at.get(&v).map_or(&[], Vec::as_slice)
    }

    /// The asked edges at `v` but `e`: none, one, or two at a corner of three. `None` where there are more.
    fn beside(&self, e: EdgeId, v: VertexId) -> Option<[Option<EdgeId>; 2]> {
        let here = self.at(v);
        if here.len() > 3 {
            return None;
        }
        let mut others = here.iter().copied().filter(|&x| x != e);
        let two = [others.next(), others.next()];
        others.next().is_none().then_some(two)
    }
}

/// An edge and the end of it an entry holds at; `None`: both.
type ListedEnd = (EdgeId, Option<VertexId>);

/// Where a round ends on the wall carried on: [`crate::corner::extension_at`], by edge and end.
struct Follows {
    all: SurfaceExtension,
    /// The first entry for an edge at a vertex, or at both ends (`None`), with its place in the list;
    /// `None` where nothing is listed.
    listed: Option<BTreeMap<ListedEnd, (usize, SurfaceExtension)>>,
}

impl Follows {
    /// The choices of `opts`, each paid for and the stop read at it.
    fn of(opts: &BlendOptions, budget: &mut Budget, stop: &Stop) -> Result<Self, InsertError> {
        let mut listed = BTreeMap::new();
        for (i, x) in opts.edge_extensions.iter().enumerate() {
            spend(budget, stop)?;
            listed.entry((x.edge, x.vertex)).or_insert((i, x.extension));
        }
        Ok(Self {
            all: opts.surface_extension,
            listed: (!opts.edge_extensions.is_empty()).then_some(listed),
        })
    }

    /// The choice for the end of `e` at `v`: the first listed that holds there.
    fn at(&self, e: EdgeId, v: VertexId) -> Option<SurfaceExtension> {
        let Some(listed) = &self.listed else {
            return Some(self.all);
        };
        [Some(v), None]
            .into_iter()
            .filter_map(|end| listed.get(&(e, end)))
            .min_by_key(|&&(i, _)| i)
            .map(|&(_, x)| x)
    }
}

/// The request, and the body it is of.
struct Look<'a> {
    body: &'a Brep,
    asks: &'a [BlendAsk],
    picks: Picks,
    follows: Follows,
    tol: f64,
    proofs: Proofs,
}

/// A wall that ends a blend: its face, and the solid it bounds.
struct Wall {
    face: FaceId,
    solid: EndSolid,
}

/// A blended edge at a joint, seen from it.
struct Arm {
    /// The unit direction away from the joint, and the edge's length.
    along: Vec3,
    long: f64,
    /// The unit directions into the face it shares with the other piece and into its own.
    into: [Vec3; 2],
    /// How far the blend reaches along each.
    feet: [f64; 2],
}

/// The section two pieces of a blend share at a joint.
struct Joint {
    /// The joint, the foot on the face both have, and the one on the edge between their other faces.
    corners: [Point3; 3],
    /// The direction and length of the next piece's edge.
    next: (Vec3, f64),
    /// From a point of the section to one past both blends, along the third edge.
    past: Vec3,
}

impl Look<'_> {
    /// The corner and the wall behind which something is gone from `out`.
    // perf: each open run of asked edges is walked from its two ends, to its first corner
    fn taken(
        &self,
        out: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(VertexId, FaceId)>, InsertError> {
        for &e in self.picks.ask_of.keys() {
            spend(budget, stop)?;
            let Some(edge) = self.body.edge(e) else {
                continue;
            };
            for (from, to) in [
                (edge.start().id(), edge.end().id()),
                (edge.end().id(), edge.start().id()),
            ] {
                if self.picks.at(from).len() > 1 || !self.leads_on(e, to, budget, stop)? {
                    continue;
                }
                for wall in self.walls(e, from, budget, stop)? {
                    if let Some(v) = self.followed(out, (e, to), &wall, budget, stop)? {
                        return Ok(Some((v, wall.face)));
                    }
                }
            }
        }
        Ok(None)
    }

    fn ask_of(&self, e: EdgeId) -> Option<&BlendAsk> {
        self.asks.get(*self.picks.ask_of.get(&e)?)
    }

    /// Whether the asked edges from `v` on come to a corner of three: read before any wall is.
    fn leads_on(
        &self,
        mut e: EdgeId,
        mut v: VertexId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        for _ in 0..self.picks.ask_of.len() {
            spend(budget, stop)?;
            let next = match self.picks.beside(e, v) {
                Some([Some(_), Some(_)]) => return Ok(true),
                Some([Some(next), None]) => next,
                _ => return Ok(false),
            };
            let Some(w) = self.far_end(next, v) else {
                return Ok(false);
            };
            (e, v) = (next, w);
        }
        Ok(false)
    }

    fn far_end(&self, e: EdgeId, v: VertexId) -> Option<VertexId> {
        let x = self.body.edge(e)?;
        let (a, b) = (x.start().id(), x.end().id());
        match (a == v, b == v) {
            (true, false) => Some(b),
            (false, true) => Some(a),
            _ => None,
        }
    }

    /// The faces of `e`, each of its fins paid for before it is read.
    fn faces(
        &self,
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FaceId>, InsertError> {
        let fins = self.body.edge(e).map_or(0, |x| x.fins().len());
        walk(fins.max(1) as u64, budget, stop)?;
        Ok(faces_of(self.body, e))
    }

    /// The curved faces that end the blend of `e` at `v` and bulge out of the part there.
    fn walls(
        &self,
        e: EdgeId,
        v: VertexId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Wall>, InsertError> {
        let mut out = Vec::new();
        let follows = self
            .ask_of(e)
            .is_some_and(|a| matches!(a.section, Section::Chord))
            || self.follows.at(e, v) == Some(SurfaceExtension::Follow);
        let (Some(at), Some(d)) = (self.body.vertex(v), leaving(self.body, e, v)) else {
            return Ok(out);
        };
        if !follows {
            return Ok(out);
        }
        let mut own = self.faces(e, budget, stop)?;
        own.sort_unstable();
        let mut met: Vec<FaceId> = Vec::new();
        for x in at.edges() {
            let faces = self.faces(x.id(), budget, stop)?;
            met.extend(faces.into_iter().filter(|f| own.binary_search(f).is_err()));
        }
        met.sort_unstable();
        met.dedup();
        for face in met {
            let Some(s) = analytic_of(self.body, face, budget, stop).map_err(halted)? else {
                continue;
            };
            let Some(solid) = EndSolid::of(&s) else {
                continue;
            };
            let Some(n) = outward_at(self.body, face, at.point(), budget, stop)? else {
                continue;
            };
            // out of the solid the edge runs away from the wall, and the wall is that solid's own
            let step = self.tol.sqrt();
            let bulges = solid.off(at.point() + n * step).is_some_and(|o| o > 0.0);
            if bulges && d.dot(n) > 0.0 {
                out.push(Wall { face, solid });
            }
        }
        Ok(out)
    }

    /// The corner of three blended edges `wall` comes to from the joint `v` of `e` on, if something
    /// behind it is gone from `out` there.
    fn followed(
        &self,
        out: &Brep,
        (mut e, mut v): (EdgeId, VertexId),
        wall: &Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<VertexId>, InsertError> {
        for _ in 0..self.picks.ask_of.len() {
            spend(budget, stop)?;
            let Some(beside) = self.picks.beside(e, v) else {
                return Ok(None);
            };
            let ahead = self.goes_on(e, v, beside, &wall.solid);
            if let [Some(_), Some(_)] = beside {
                for next in ahead.into_iter().flatten() {
                    if self.cut_behind(out, (e, next, v), wall, budget, stop)? {
                        return Ok(Some(v));
                    }
                }
                return Ok(None);
            }
            let [Some(next), None] = ahead else {
                return Ok(None);
            };
            let comes_in = self
                .joint(e, next, v)
                .is_some_and(|j| !j.behind(&wall.solid, DEEP * self.tol).is_empty());
            let Some(w) = self.far_end(next, v).filter(|_| comes_in) else {
                return Ok(None);
            };
            (e, v) = (next, w);
        }
        Ok(None)
    }

    /// The piece the blend of `e` goes on with at `v`, of the other asked edges there, `beside`: one that
    /// leads forward. Of two, each in a face of its own beside `e`, it is the one whose face the wall
    /// stands up from: the wall runs along the third edge, and ends nothing of it. That is read by which of
    /// the two is nearer the wall's axis. Where neither is, or the wall is a ball, it is the one that goes
    /// on straighter, and both where they do so alike: the order of the edges decides nothing.
    fn goes_on(
        &self,
        e: EdgeId,
        v: VertexId,
        beside: [Option<EdgeId>; 2],
        wall: &EndSolid,
    ) -> [Option<EdgeId>; 2] {
        let Some(back) = leaving(self.body, e, v) else {
            return [None; 2];
        };
        let ahead = beside.map(|x| {
            let x = x?;
            let way = leaving(self.body, x, v)?;
            (way.dot(back) < 0.0).then_some((x, way))
        });
        let [Some((a, to_a)), Some((b, to_b))] = ahead else {
            let one = ahead.into_iter().flatten().next();
            return [one.map(|(x, _)| x), None];
        };
        let along = match *wall {
            EndSolid::Cylinder { axis, .. } | EndSolid::Cone { axis, .. } => {
                to_b.dot(axis).abs() - to_a.dot(axis).abs()
            }
            _ => 0.0,
        };
        let straighter = to_b.dot(back) - to_a.dot(back);
        let for_a = if along.abs() > ALIKE {
            along
        } else {
            straighter
        };
        if for_a > ALIKE {
            [Some(a), None]
        } else if for_a < -ALIKE {
            [Some(b), None]
        } else {
            [Some(a), Some(b)]
        }
    }

    /// Whether a tested point of the section `e` and `next` share at `v`, behind `wall`, is gone from `out`.
    fn cut_behind(
        &self,
        out: &Brep,
        (e, next, v): (EdgeId, EdgeId, VertexId),
        wall: &Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(joint) = self.joint(e, next, v) else {
            return Ok(false);
        };
        for p in joint.behind(&wall.solid, DEEP * self.tol) {
            if self.gone(out, p, &joint, wall, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The two passes of faces through `e`; `None` where it has not two.
    fn sides(&self, e: EdgeId) -> Option<[Fin; 2]> {
        let mut fins = self.body.edge(e)?.fins();
        let two = [fins.next()?, fins.next()?];
        fins.next().is_none().then_some(two)
    }

    /// The section `e` and `next` share at `v`. `None` where it is not read: an edge that is not
    /// straight, a face that is not plane, a size that is not one, or more than one more edge.
    fn joint(&self, e: EdgeId, next: EdgeId, v: VertexId) -> Option<Joint> {
        let [ours, theirs] = [self.sides(e)?, self.sides(next)?].map(|x| x.map(|f| f.face));
        let mut both = ours.into_iter().filter(|f| theirs.contains(f));
        let shared = both.next()?;
        if both.next().is_some() {
            return None;
        }
        let vertex = self.body.vertex(v)?;
        let at = vertex.point();
        let (a, b) = (self.arm(e, v, shared)?, self.arm(next, v, shared)?);
        let mut third = vertex
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != e && x != next);
        let up = match (third.next(), third.next()) {
            (None, _) => b.into[1],
            (Some(x), None) => leaving(self.body, x, v)?,
            _ => return None,
        };
        // how far up the third edge each blend reaches
        let reach = |arm: &Arm| {
            let rise = up.dot(arm.into[1]);
            (rise > 0.0).then(|| arm.feet[1] / rise)
        };
        let (ra, rb) = (reach(&a)?, reach(&b)?);
        // the point of the shared face as far from both edges as their blends reach
        let turn = b.along.dot(a.into[0]);
        let lean = if turn.abs() > 1e-9 {
            (a.feet[0] - b.feet[0] * b.into[0].dot(a.into[0])) / turn
        } else {
            0.0
        };
        Some(Joint {
            corners: [
                at,
                at + b.along * lean + b.into[0] * b.feet[0],
                at + up * rb,
            ],
            next: (b.along, b.long),
            past: up * (CLEAR * ra.max(rb)),
        })
    }

    fn arm(&self, e: EdgeId, v: VertexId, shared: FaceId) -> Option<Arm> {
        let edge = self.body.edge(e)?;
        if !matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return None;
        }
        let [f, g] = self.sides(e)?;
        let fins = if f.face == shared { [f, g] } else { [g, f] };
        // the face lies to the left of the way its loop takes the edge
        let run = leaving(self.body, e, edge.start().id())?;
        let into = |fin: Fin| {
            let Surface::Plane(p) = self.body.face(fin.face)?.surface() else {
                return None;
            };
            let run = match fin.sense {
                Sense::Forward => run,
                Sense::Reversed => -run,
            };
            Some(p.frame().z().as_vec().cross(run))
        };
        let into = [into(fins[0])?, into(fins[1])?];
        let faces = fins.map(|f| f.face);
        let wedge = fmath::atan2(into[0].cross(into[1]).length(), into[0].dot(into[1]));
        let size = &self.ask_of(e)?.size;
        let feet = match size {
            Size::Radius(r) => [r.mm() / fmath::tan(0.5 * wedge); 2],
            _ => size.setbacks(e, faces, wedge).ok()??,
        };
        Some(Arm {
            along: leaving(self.body, e, v)?,
            long: edge.start().point().distance(edge.end().point()),
            into,
            feet,
        })
    }

    /// Whether `p`, a point of the section at `joint` behind `wall`, or the next one from it along the
    /// edge that the third blend leaves, was in the part and is not in `out`.
    fn gone(
        &self,
        out: &Brep,
        p: Point3,
        joint: &Joint,
        wall: &Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let (along, long) = joint.next;
        let step = joint.width() / A_WIDTH;
        for i in 0..STEPS {
            let s = step * f64::from(i);
            spend(budget, stop)?;
            let q = p + along * s;
            if s >= long || !deep(&wall.solid, q, DEEP * self.tol) {
                return Ok(false);
            }
            if self.kept(out, q + joint.past, budget, stop)? == Some(true) {
                return Ok(self.kept(out, q, budget, stop)? == Some(false)
                    && self.kept(self.body, q, budget, stop)? == Some(true));
            }
        }
        Ok(false)
    }

    /// Whether `p` is in the solid of `b` or on its boundary; `None` where that is not told.
    fn kept(
        &self,
        b: &Brep,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, InsertError> {
        match scx_bodyq::classify_witness_under(b, p, self.proofs, budget, stop) {
            Ok(PointClass::In(r)) => Ok(b.region(r).map(scx_brep::Region::is_solid)),
            Ok(PointClass::On(_)) => Ok(Some(true)),
            Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                Err(InsertError::Exhausted(Exhausted { limit }))
            }
            Ok(_) | Err(_) => Ok(None),
        }
    }
}

impl Joint {
    /// The longest side of the section from the joint.
    fn width(&self) -> f64 {
        let [at, a, b] = self.corners;
        at.distance(a).max(at.distance(b))
    }

    /// The points of the section `by` or more behind the wall of `solid`: on each line from a corner to
    /// another one or to the middle, the one farthest both from that corner and from the wall.
    fn behind(&self, solid: &EndSolid, by: f64) -> Vec<Point3> {
        let [a, b, c] = self.corners;
        let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        let mut out = Vec::new();
        for from in self.corners {
            for to in [a, b, c, middle] {
                let way = to - from;
                let best = (0..HALVINGS)
                    .map(|k| fmath::powi(0.5, k))
                    .filter_map(|s| {
                        let p = from + way * s;
                        let in_by = -solid.off(p)?;
                        let room = in_by.min(way.length() * s);
                        (in_by >= by && room >= by).then_some((p, room))
                    })
                    .max_by(|a, b| a.1.total_cmp(&b.1));
                out.extend(best.map(|(p, _)| p));
            }
        }
        out
    }
}

fn deep(solid: &EndSolid, p: Point3, by: f64) -> bool {
    solid.off(p).is_some_and(|o| o <= -by)
}

fn halted(e: fill_past_rim::Halt) -> InsertError {
    match e {
        fill_past_rim::Halt::Exhausted(x) => InsertError::Exhausted(x),
        fill_past_rim::Halt::Stopped => InsertError::Stopped,
    }
}

#[cfg(test)]
mod tests;
