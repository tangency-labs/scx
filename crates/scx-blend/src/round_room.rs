// Written for solidcorex. Apache-2.0.
//! A round too wide for the material between its wall and the side beyond a rounded corner (#4170).
//!
//! The rim of an upright hole, cut open by the block's end, beside a top edge that is rounded: near the
//! end the round's foot passes from the flat top onto the corner's round. A ball that touches the corner's
//! round and the hole's wall lies wholly inside the side the corner runs down into. Where it touches that
//! side it is stuck: the hole's wall and the side are both upright, and the only way on is down between
//! them. So the round exists to the end face only if the ball is not stuck before it. Past that size the
//! round is refused by name ([`refused`]): there is no sharp far edge that it could be kept to. The
//! straight edge of a thin wall whose other edge is rounded is the same case, its wall a plane, and is
//! judged here too; [`crate::RollWhy::Outgrown`] is left for a chain with no such end.
//!
//! **The sizes refused** begin where the ball touches the wall and, at the corner round's lower corner on the
//! end face, the side ([`Wall::ball`], in closed form for a wall that is a cylinder or a plane). A larger ball
//! that touches the corner's round is stuck inside the end face. That size itself uses the corner's round up
//! at the end face, down to nothing, so it is refused, with what is within half a resolution under it, and the
//! size named is one resolution less.
//!
//! Where the side leans to the wall towards the end face, the stuck ball's foot on the wall is behind the one
//! on the side, and the round reaches the end face only if that foot does ([`Wall::room`]). The ball is then
//! the one that touches the wall on the end face itself. Such a round is refused as the plan refuses one
//! whose roll-on over the seam doesn't come to the end ([`TraceError::RollOn`]), and the size told is the one
//! its faces hold: whether the plan reads that roll-on first depends on what its proofs show of the seam, which
//! a turned part's rounding changes, and one just under this limit is not always built. Where the end face is not flat the side's foot alone
//! is read: the limit told is then no less than the true one, and the size named is built first as any other.
//!
//! They end at the corner's own radius. A ball smaller than it rolls in the earlier round, and one that is
//! stuck there has no answer. At that radius and above nothing rolls in it (row `PF12262`): the two rounds
//! trim each other, as asked together. So a stuck ball is refused, not trimmed: that would be a second method
//! behind the same size. Where the ball is that radius or larger before it is stuck, its foot never leaves
//! the flat and nothing is refused. The corner's radius is compared as [`crate::crease::over_round`] does.
//!
//! **Judged** are rounds of one radius at an open end of a chain, from a flat face to a wall square to it,
//! where the edges of one end face lead from the flat over a convex round (whole or split) to a flat side
//! square to the flat, joined smoothly, and where the room gets no wider up to the end face. Where it is
//! narrowest before that, as at a hole whose axis is within the part, the ball is stuck partway along, which
//! the trace reads. Splines proved to be such faces are read as them ([`read_as`]). Any other end is left to
//! the blend.

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::flat::{pay, read_as};
use crate::insert::{FitSite, InsertError};
use crate::plan::{Character, Plan, character};
use crate::{Bend, BlendAsk, PlanError, Size, TraceError};

/// The largest sine or cosine between directions read as parallel or square to each other.
const ONE_WAY: f64 = 1e-9;

/// The wall a round stands on, square to the flat its other foot is on.
#[derive(Debug, Clone, Copy)]
enum Wall {
    /// A cylinder about the upright through `centre`.
    Round {
        centre: Point3,
        radius: f64,
        /// Whether the material is outside it.
        hole: bool,
    },
    /// The plane through `on`, `inward` its unit normal into the material.
    Flat { on: Point3, inward: Vec3 },
}

impl Wall {
    /// The radius of the ball inside the material that touches this wall and, at `q`, the side whose unit
    /// normal into the material is `m`. `None` where there is none between the two.
    fn ball(self, q: Point3, m: Vec3, up: Vec3) -> Option<f64> {
        match self {
            // |d + r m| = R + r outside the wall, R - r inside it, with d from the axis to q
            Self::Round {
                centre,
                radius,
                hole,
            } => {
                let d = level(q - centre, up);
                let out = if hole { 1.0 } else { -1.0 };
                let over = 2.0 * (radius - out * d.dot(m));
                let r = out * (d.dot(d) - radius * radius) / over;
                // the wall is across the ball from the side
                let across = -out * (d + m * r).dot(m);
                (over > 0.0 && r > 0.0 && r.is_finite() && across > 0.0).then_some(r)
            }
            Self::Flat { on, inward } => {
                let over = 1.0 - m.dot(inward);
                let r = (q - on).dot(inward) / over;
                (over > ONE_WAY && r > 0.0 && r.is_finite()).then_some(r)
            }
        }
    }

    /// The unit normal into the material of this wall where it is nearest to `p`.
    fn inward(self, p: Point3, up: Vec3) -> Option<Vec3> {
        match self {
            Self::Round { centre, hole, .. } => {
                let d = Vec3::from(level(p - centre, up).normalized()?);
                Some(if hole { d } else { -d })
            }
            Self::Flat { inward, .. } => Some(inward),
        }
    }

    /// Where this wall is first met from `q`, in the material, along the level `way`.
    fn met(self, q: Point3, way: Vec3, up: Vec3) -> Option<Point3> {
        let t = match self {
            Self::Round {
                centre,
                radius,
                hole,
            } => {
                let d = level(q - centre, up);
                let (a, b) = (way.dot(way), d.dot(way));
                let root = (b * b - a * (d.dot(d) - radius * radius)).sqrt();
                (if hole { -b - root } else { -b + root }) / a
            }
            Self::Flat { on, inward } => (on - q).dot(inward) / way.dot(inward),
        };
        (t > 0.0 && t.is_finite()).then(|| q + way * t)
    }

    /// The largest ball that is not stuck before the end face, `q` and `m` as for [`Wall::ball`], `on` as
    /// for [`Wall::narrows`] and `out` the end face's normal out of the part, where that is flat.
    ///
    /// A stuck ball's round ends on the arc between its two feet, level with `q`, which bulges the way the
    /// room narrows: it is past the end face where both feet are. Where the side is square to the end face
    /// its own foot comes there last. Where the side leans to the wall the wall's foot does, and the ball is
    /// the one that touches the wall on the end face. Past the narrowest place beside a hole there is none to
    /// be stuck: the ball that place holds is the largest.
    ///
    /// With it, whether the wall's foot is the one that holds it up.
    fn room(
        self,
        q: Point3,
        m: Vec3,
        [up, on]: [Vec3; 2],
        out: Option<Vec3>,
    ) -> Option<(f64, bool)> {
        let by_side = self.ball(q, m, up)?;
        let Some(out) = out else {
            return Some((by_side, false));
        };
        let w = self.inward(q + m * by_side, up)?;
        if (m - w).dot(out) >= -ONE_WAY {
            return Some((by_side, false));
        }
        let way = out.cross(up);
        let way = if way.dot(m) < 0.0 { -way } else { way };
        let p = self.met(q, way, up)?;
        let w = self.inward(p, up)?;
        let over = 1.0 - w.dot(m);
        let by_wall = (p - q).dot(m) / over;
        if over <= ONE_WAY || by_wall <= 0.0 || !by_wall.is_finite() {
            return None;
        }
        let ball = match self {
            Self::Round {
                centre,
                radius,
                hole: true,
            } if !self.narrows(p + (w - m) * by_wall, on) => 0.5 * ((centre - q).dot(m) - radius),
            _ => by_wall,
        };
        Some((ball.min(by_side), true))
    }

    /// Whether the room between this wall and a side along `on`, the unit direction out of the part past the
    /// end face, gets no wider up to `q` on that face.
    fn narrows(self, q: Point3, on: Vec3) -> bool {
        match self {
            Self::Round { centre, hole, .. } => {
                let past = (q - centre).dot(on);
                if hole { past <= 0.0 } else { past >= 0.0 }
            }
            Self::Flat { inward, .. } => inward.dot(on) <= ONE_WAY,
        }
    }
}

/// `v` less its part along `up`.
fn level(v: Vec3, up: Vec3) -> Vec3 {
    v - up * v.dot(up)
}

/// The first round of `plan` with no room beside a rounded corner at an end of its chain (module docs), as
/// too large: the side it is stuck at, where the corner's round runs into it on the end face, the largest
/// size that is not, and the corner's radius, from which it is trimmed. One held up at its wall is refused
/// for its roll-on instead, and sized on its faces.
///
/// # Errors
///
/// That refusal; a spent budget and a stop.
// perf: at each open end of a round, the edges at two vertices of each of its faces; past them only where
// the face runs on into a round there: what each edge read turns by, four faces read, a spline among them
// recognised
pub(crate) fn refused(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let (near, step) = (
        body.resolution().approx().mm(),
        body.resolution().zone().mm(),
    );
    for chain in plan.chains() {
        pay(1, budget, stop)?;
        let Some(ask) = asks.get(chain.ask()) else {
            continue;
        };
        let Size::Radius(size) = ask.size else {
            continue;
        };
        if ask.section != Section::Circle || chain.bend() != Bend::Convex {
            continue;
        }
        let links = chain.chain().links();
        let (Some(first), Some(last)) = (links.first(), links.last()) else {
            continue;
        };
        let ends = [(first, false), (last, true)]
            .map(|(l, exit)| Some((l.end_piece(exit), l.end_vertex(body, exit).ok()?)));
        let [Some(a), Some(b)] = ends else { continue };
        // a closed chain has no end
        if a.1 == b.1 {
            continue;
        }
        for (edge, vertex) in [a, b] {
            let mut at = Corner {
                body,
                size: size.mm(),
                budget: &mut *budget,
                stop,
            };
            let Some(Stuck { ball, site, behind }) = at.stuck(edge, vertex)? else {
                continue;
            };
            if size.mm() > ball - near {
                if let Some((boundary, face)) = behind {
                    let cause = TraceError::RollOn {
                        edge,
                        boundary,
                        face,
                    };
                    return Err(InsertError::Plan(PlanError::trace(chain.ask(), cause)));
                }
                let fits = (ball - step).max(0.0);
                return Err(InsertError::too_large_at(edge, fits, Some(site)));
            }
        }
    }
    Ok(())
}

/// Where a face runs on smoothly into another at an end face ([`Corner::along_end`]).
struct Turn {
    /// The smooth edge.
    edge: EdgeId,
    /// The face across it.
    beyond: FaceId,
    /// Its end away from the end face, and the one on it.
    back: VertexId,
    at: VertexId,
    end: FaceId,
}

/// A ball that is stuck before the end face.
struct Stuck {
    /// The smallest that is.
    ball: f64,
    site: FitSite,
    /// Where its foot on the wall holds it up ([`Wall::room`]): the seam its other foot rolls over, and the
    /// corner's round past it.
    behind: Option<(EdgeId, FaceId)>,
}

/// The reading of one end.
struct Corner<'a> {
    body: &'a Brep,
    size: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Corner<'_> {
    /// How `e` turns; `None` where that can't be read.
    fn character(&mut self, e: EdgeId) -> Result<Option<Character>, InsertError> {
        match character(self.body, e, self.size, self.budget, self.stop) {
            Ok(c) => Ok(Some(c)),
            Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => Err(InsertError::Plan(e)),
            Err(_) => Ok(None),
        }
    }

    /// The edges at `v` beside `f` but `not`, each with the face across it and its other end.
    fn others(
        &mut self,
        v: VertexId,
        f: FaceId,
        not: EdgeId,
    ) -> Result<Vec<(EdgeId, FaceId, VertexId)>, InsertError> {
        let mut found = Vec::new();
        let Some(vertex) = self.body.vertex(v) else {
            return Ok(found);
        };
        for edge in vertex.edges() {
            pay(1, self.budget, self.stop)?;
            if edge.id() == not {
                continue;
            }
            let across = match self.body.edge_face_pair(edge.id()) {
                Some([a, b]) if a == f && b != f => b,
                Some([a, b]) if b == f && a != f => a,
                _ => continue,
            };
            let [s, e] = [edge.start().id(), edge.end().id()];
            found.push((edge.id(), across, if s == v { e } else { s }));
        }
        Ok(found)
    }

    /// The plane `f` is drawn as; `None` for any other surface, a flat spline too.
    fn drawn_flat(&self, f: FaceId) -> Option<(Point3, Vec3)> {
        match self.body.face(f)?.surface() {
            Surface::Plane(p) => Some((p.frame().origin(), Vec3::from(p.frame().z()))),
            _ => None,
        }
    }

    /// Whether `a` and `b` are one end face: the same, or two drawn on one plane.
    fn one_end(&self, a: FaceId, b: FaceId) -> bool {
        let zone = self.body.resolution().zone().mm();
        a == b
            || match (self.drawn_flat(a), self.drawn_flat(b)) {
                (Some((p, m)), Some((q, n))) => {
                    m.cross(n).length() <= ONE_WAY && (q - p).dot(m).abs() <= zone
                }
                _ => false,
            }
    }

    /// From `v` along the edges of `f` with one end face, `end` where given, but `not`, to the first vertex
    /// with one smooth edge of `f`: that edge, the face across it, its other end, the vertex and the end face.
    /// The edges, sharp and convex, may be the pieces of one. `None` where they come to none, to another face
    /// or to the `wall`.
    fn along_end(
        &mut self,
        v: VertexId,
        f: FaceId,
        (wall, not): (FaceId, EdgeId),
        mut end: Option<FaceId>,
    ) -> Result<Option<Turn>, InsertError> {
        let (mut at, mut walked) = (v, Vec::new());
        let mut beside = self.others(v, f, not)?;
        // no walk is longer than the body has edges
        for _ in 0..self.body.edges().len() {
            let &[(edge, across, next)] = beside.as_slice() else {
                return Ok(None);
            };
            let face = *end.get_or_insert(across);
            if across == wall || next == v || next == at || !self.one_end(face, across) {
                return Ok(None);
            }
            walked.push(edge);
            beside = self.others(next, f, edge)?;
            at = next;
            let mut turn = None;
            for &(smooth, beyond, back) in &beside {
                // two planes do not run on into each other round a corner
                if self.drawn_flat(f).is_some() && self.drawn_flat(beyond).is_some() {
                    continue;
                }
                if self.character(smooth)? != Some(Character::Smooth) {
                    continue;
                }
                if turn.is_some() || back == at {
                    return Ok(None);
                }
                turn = Some(Turn {
                    edge: smooth,
                    beyond,
                    back,
                    at,
                    end: face,
                });
            }
            if turn.is_some() {
                for e in walked {
                    if self.character(e)? != Some(Character::Sharp(Bend::Convex)) {
                        return Ok(None);
                    }
                }
                return Ok(turn);
            }
        }
        Ok(None)
    }

    /// Whether two faces lie on one cylinder.
    fn one_cylinder(&mut self, a: FaceId, b: FaceId) -> Result<bool, InsertError> {
        let zone = self.body.resolution().zone().mm();
        Ok(match (self.cylinder(a)?, self.cylinder(b)?) {
            (Some((p, m, r, x)), Some((q, n, s, y))) => {
                x == y
                    && m.cross(n).length() <= ONE_WAY
                    && (q - p).cross(m).length() <= zone
                    && (r - s).abs() <= zone
            }
            _ => false,
        })
    }

    /// `f`'s surface, a spline proved a plane or a cylinder as that, with whether the material is on the side
    /// its normal leads away from.
    fn surface(&mut self, f: FaceId) -> Result<Option<(Surface, bool)>, InsertError> {
        let tol = self.body.resolution().zone().mm();
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        let front = face.shell(FaceSide::Front).region().is_solid();
        let read = read_as(self.body, f, tol, self.budget, self.stop)?;
        Ok(read.map(|s| (s, !front)))
    }

    /// The unit normal into the material of a flat face, and a point of its plane.
    fn flat(&mut self, f: FaceId) -> Result<Option<(Point3, Vec3)>, InsertError> {
        Ok(match self.surface(f)? {
            Some((Surface::Plane(p), behind)) => {
                let n = Vec3::from(p.frame().z());
                Some((p.frame().origin(), if behind { -n } else { n }))
            }
            _ => None,
        })
    }

    /// A cylinder's point, unit axis, radius, and whether the material is outside it.
    fn cylinder(&mut self, f: FaceId) -> Result<Option<(Point3, Vec3, f64, bool)>, InsertError> {
        Ok(match self.surface(f)? {
            Some((Surface::Cylinder(c), behind)) => {
                let axis = Vec3::from(c.frame().z());
                let away = c.sense().sign() > 0.0;
                Some((c.frame().origin(), axis, c.radius().mm(), away != behind))
            }
            _ => None,
        })
    }

    /// The size from which a round along `edge` is stuck before its end `vertex`, and where, for one smaller
    /// than the corner's round there; `None` where the end is not of the kind judged.
    fn stuck(&mut self, edge: EdgeId, vertex: VertexId) -> Result<Option<Stuck>, InsertError> {
        pay(1, self.budget, self.stop)?;
        let Some([a, b]) = self.body.edge_face_pair(edge) else {
            return Ok(None);
        };
        // either face may be the flat that runs on into the corner's round
        for (top, wall) in [(a, b), (b, a)] {
            if let Some(found) = self.past_flat(edge, vertex, (top, wall))? {
                return Ok(Some(found));
            }
        }
        Ok(None)
    }

    /// [`Corner::stuck`] with `top` for the flat.
    fn past_flat(
        &mut self,
        edge: EdgeId,
        vertex: VertexId,
        (top, wall): (FaceId, FaceId),
    ) -> Result<Option<Stuck>, InsertError> {
        // along the end face to the corner round's upper corner, over the edge there, and along the end face
        // again to its lower one, over each piece of a round that is split along itself
        let Some(mut turn) = self.along_end(vertex, top, (wall, edge), None)? else {
            return Ok(None);
        };
        let (whole, seam) = (turn.beyond, turn.edge);
        let Some((_, axis, corner, hollow)) = self.cylinder(whole)? else {
            return Ok(None);
        };
        // no ball as large rolls in it, and the two rounds trim each other (row PF12262)
        let near = self.body.resolution().approx().mm();
        if corner <= self.size + near {
            return Ok(None);
        }
        let (side, back, lower) = loop {
            let round = turn.beyond;
            let from = (wall, turn.edge);
            let Some(next) = self.along_end(turn.at, round, from, Some(turn.end))? else {
                return Ok(None);
            };
            if next.beyond == whole || next.beyond == top {
                return Ok(None);
            }
            if !self.one_cylinder(whole, next.beyond)? {
                break (next.beyond, next.back, next.at);
            }
            turn = next;
        };
        let Some((_, under)) = self.flat(top)? else {
            return Ok(None);
        };
        let Some((_, inward)) = self.flat(side)? else {
            return Ok(None);
        };
        let square = |a: Vec3, b: Vec3| a.dot(b).abs() <= ONE_WAY;
        if hollow
            || !square(inward, under)
            || !square(axis, under)
            || !square(axis, inward)
            || side == wall
        {
            return Ok(None);
        }
        let wall = if let Some((on, axis, radius, hole)) = self.cylinder(wall)? {
            if axis.cross(under).length() > ONE_WAY {
                return Ok(None);
            }
            Wall::Round {
                centre: on,
                radius,
                hole,
            }
        } else if let Some((on, inward)) = self.flat(wall)? {
            if !square(inward, under) {
                return Ok(None);
            }
            Wall::Flat { on, inward }
        } else {
            return Ok(None);
        };
        let at = |v: VertexId| self.body.vertex(v).map(scx_brep::Vertex::point);
        let (Some(lower), Some(back)) = (at(lower), at(back)) else {
            return Ok(None);
        };
        let Some(on) = (lower - back).normalized() else {
            return Ok(None);
        };
        if !wall.narrows(lower, on.into()) {
            return Ok(None);
        }
        let out = self.flat(turn.end)?.map(|(_, into)| -into);
        let Some((ball, by_wall)) = wall.room(lower, inward, [under, on.into()], out) else {
            return Ok(None);
        };
        // larger than the corner before it is stuck: its foot never leaves the flat
        if ball >= corner - near {
            return Ok(None);
        }
        let site = FitSite {
            face: side,
            at: Some(lower),
            from: Some(corner),
        };
        Ok(Some(Stuck {
            ball,
            site,
            behind: by_wall.then_some((seam, whole)),
        }))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made::{self, Span};

    use super::*;

    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    fn hole(x: f64, y: f64, radius: f64) -> Wall {
        Wall::Round {
            centre: Point3::new(x, y, 4.0),
            radius,
            hole: true,
        }
    }

    /// The ball at the side `x = 0` and the end `y = 0`, against the distances themselves: it is as far from
    /// the side as from the wall.
    #[test]
    fn the_ball_named_touches_the_side_and_the_wall() {
        let (q, m) = (Point3::new(0.0, 0.0, 27.0), Vec3::new(1.0, 0.0, 0.0));
        let r = hole(7.0, -1.75, 2.5).ball(q, m, UP).unwrap();
        assert!((r - 45.8125 / 19.0).abs() < 1e-14, "{r}");
        for (x, y, radius) in [(7.0, 1.0, 2.5), (9.0, -3.0, 4.0), (20.0, 0.0, 1.0)] {
            let r = hole(x, y, radius).ball(q, m, UP).unwrap();
            assert!(
                (fmath::hypot(x - r, y) - radius - r).abs() < 1e-12,
                "{x} {y}: {r}"
            );
        }
        // within a post about (0, 9)
        let post = Wall::Round {
            centre: Point3::new(0.0, 9.0, 0.0),
            radius: 10.0,
            hole: false,
        };
        let r = post.ball(q, m, UP).unwrap();
        assert!((10.0 - fmath::hypot(r, 9.0) - r).abs() < 1e-12, "{r}");
        // a wall 4.5 off, parallel, and one that leans towards the end
        let flat = |x: f64, y: f64| Wall::Flat {
            on: Point3::new(4.5, 0.0, 0.0),
            inward: Vec3::new(x, y, 0.0),
        };
        assert_eq!(flat(-1.0, 0.0).ball(q, m, UP), Some(2.25));
        let r = flat(-0.8, 0.6).ball(q, m, UP).unwrap();
        assert!((0.8 * (4.5 - r) - r).abs() < 1e-14, "{r}");
        // the room narrows up to the end y = 0 beside a hole that is centred past it, a post centred before
        // it, and a wall that leans in there or is parallel
        let on = Vec3::new(0.0, -1.0, 0.0);
        assert!(hole(7.0, -1.75, 2.5).narrows(q, on) && !hole(7.0, 1.0, 2.5).narrows(q, on));
        assert!(post.narrows(q, on));
        assert!(flat(-1.0, 0.0).narrows(q, on) && flat(-0.8, 0.6).narrows(q, on));
        assert!(!flat(-0.8, -0.6).narrows(q, on));
        // no ball between the side and a hole behind it, or a wall that faces the same way
        assert_eq!(hole(-7.0, 0.0, 2.5).ball(q, m, UP), None);
        assert_eq!(flat(1.0, 0.0).ball(q, m, UP), None);
    }

    /// Beside a side that leans to the wall the largest ball is the one whose last foot comes to the end face:
    /// it touches both, and the nearer of its feet is on the end. The side goes up through the origin, and
    /// the end face is `x = 0`, square to the top or leaning.
    #[test]
    fn a_ball_beside_a_leaning_side_is_stuck_where_its_last_foot_comes_to_the_end() {
        let q = Point3::new(0.0, 0.0, 4.0);
        let flat = |degrees: f64| {
            let (sin, cos) = fmath::sin_cos(degrees.to_radians());
            Wall::Flat {
                on: Point3::new(0.0, 2.5, 0.0),
                inward: Vec3::new(-sin, -cos, 0.0),
            }
        };
        let post = Wall::Round {
            centre: Point3::new(-3.0, -7.0, 0.0),
            radius: 10.0,
            hole: false,
        };
        let walls = [
            flat(0.0),
            flat(20.0),
            flat(-15.0),
            hole(1.5, 7.0, 4.0),
            post,
        ];
        for lean in [0.0, 5.0, 20.0, 30.0, 40.0] {
            let (sin, cos) = fmath::sin_cos(f64::to_radians(lean));
            // the side rises towards the end, its normal into the material leading back from it
            let (m, on) = (Vec3::new(-sin, cos, 0.0), Vec3::new(cos, sin, 0.0));
            for (k, wall) in walls.into_iter().enumerate() {
                if !wall.narrows(q, on) {
                    continue;
                }
                for end in [Vec3::X, Vec3::new(0.8, 0.0, 0.6)] {
                    let r = wall.room(q, m, [UP, on], Some(end)).unwrap().0;
                    // the centre, `r` from the side, `along` it from the corner, and the wall's foot
                    let w = |c: Point3| wall.inward(c, UP).unwrap();
                    let off = |c: Point3| match wall {
                        Wall::Round { centre, radius, .. } => {
                            (level(c - centre, UP).length() - radius).abs()
                        }
                        Wall::Flat { on, inward } => (c - on).dot(inward),
                    };
                    let (mut back, mut past) = (-20.0, 20.0);
                    for _ in 0..200 {
                        let t = 0.5 * (back + past);
                        // the nearer foot, past the end or not
                        let c = q + on * t + m * r;
                        let feet = [c - m * r, c - w(c) * r];
                        if feet.iter().all(|f| f.x >= 0.0) {
                            past = t;
                        } else {
                            back = t;
                        }
                    }
                    let c = q + on * past + m * r;
                    assert!((off(c) - r).abs() < 1e-9, "{lean} {k}: {r} {}", off(c));
                    // for the side's foot alone it is at least as large
                    assert!(r <= wall.ball(q, m, UP).unwrap() + 1e-12, "{lean} {k}");
                }
            }
        }
        // the block of `tests/round_turns_back.rs`, 0.8 and 0.3 short of the place its front ends at:
        // (1.5 + 0.8 sin 30) / (1 + cos 30)
        let (sin, cos) = fmath::sin_cos(30_f64.to_radians());
        let top = Wall::Flat {
            on: Point3::ORIGIN,
            inward: -Vec3::Y,
        };
        for short in [0.8, 0.3] {
            let q = Point3::new(-short, -(1.5 + short * sin) / cos, 0.0);
            let (m, on) = (Vec3::new(-sin, cos, 0.0), Vec3::new(cos, sin, 0.0));
            let r = top.room(q, m, [UP, on], Some(Vec3::X)).unwrap().0;
            assert!((r - (1.5 + short * sin) / (1.0 + cos)).abs() < 1e-14, "{r}");
        }
    }

    /// Where the room widens again before the wall's foot comes to the end, the narrowest place holds the
    /// largest ball.
    #[test]
    fn a_ball_is_stuck_at_the_narrowest_place_beside_a_hole() {
        let (sin, cos) = fmath::sin_cos(30_f64.to_radians());
        let (m, on) = (Vec3::new(-sin, cos, 0.0), Vec3::new(cos, sin, 0.0));
        // the hole's axis 6 over the side, 0.2 past the corner along it
        let q = Point3::new(0.0, 0.0, 4.0);
        let c = q + m * 6.0 + on * 0.2;
        let wall = hole(c.x, c.y, 4.0);
        assert!(wall.narrows(q, on));
        let (r, by_wall) = wall.room(q, m, [UP, on], Some(Vec3::X)).unwrap();
        assert!(by_wall && (r - 1.0).abs() < 1e-12, "{r}");
    }

    /// A wall `w` thick along `y`, its upper edge at `x = 0` rounded 3.
    fn wall(w: f64) -> Brep {
        // (z, x)
        let p = Point2::new;
        let turn = Segment::arc(
            p(27.0, 3.0),
            p(27.0, 0.0),
            p(30.0, 3.0),
            scx_num::frame::Sense::Forward,
        );
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(27.0, 0.0)),
            turn,
            Segment::line(p(30.0, 3.0), p(30.0, w)),
            Segment::line(p(30.0, w), p(0.0, w)),
            Segment::line(p(0.0, w), p(0.0, 0.0)),
        ];
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), y, z).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(50.0));
        made::extrude(&region, &at, span, &doc).unwrap().body
    }

    /// Reading an end takes the work it tells: on that it answers, one unit short it is out of budget, and a
    /// stop comes out as a stop.
    #[test]
    fn an_end_is_read_on_the_work_it_tells() {
        let body = wall(4.5);
        let on = |p: Point3| (p.x - 4.5).abs() < 1e-9 && (p.z - 30.0).abs() < 1e-9;
        let edge = body
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap();
        let (edge, vertex) = (edge.id(), edge.start().id());
        let read = |budget: &mut Budget, stop: &Stop| {
            let mut at = Corner {
                body: &body,
                size: 2.0,
                budget,
                stop,
            };
            at.stuck(edge, vertex)
        };
        let mut all = Budget::unlimited();
        let Stuck { ball, site, .. } = read(&mut all, &Stop::new()).unwrap().unwrap();
        assert!((ball - 2.25).abs() < 1e-12, "{ball}");
        assert_eq!(site.from, Some(3.0));
        assert!(
            site.at
                .is_some_and(|p| p.x.abs() < 1e-9 && (p.z - 27.0).abs() < 1e-9)
        );
        assert!(read(&mut Budget::new(all.used()), &Stop::new()).is_ok());
        for grant in 0..all.used() {
            let short = read(&mut Budget::new(grant), &Stop::new());
            let kind = short.map(|_| ()).map_err(|e| e.kind());
            assert_eq!(kind, Err(scx_num::error::ErrorKind::Exhausted), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = read(&mut Budget::unlimited(), &stop);
        assert!(stopped.is_err_and(|e| e.kind() == scx_num::error::ErrorKind::Cancelled));
        // the same as a whole blend, where the refusal comes out
        let doc = Document::default();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(2.7)),
            section: Section::Circle,
        };
        let refused = crate::blend(&body, &[ask], &mut PlainCx::new().cx(&doc));
        assert!(matches!(refused, Err(InsertError::TooLarge { .. })));
    }
}
