// Written for solidcorex. Apache-2.0.
//! A socket's corner on the lowest point of a ball (row `PF8722`).
//!
//! A socket runs up through the rounded foot of a prism, its corners on the lines where the
//! foot's rounds turn level: at each corner five faces meet, in order a wall of the socket, a
//! round, the ball of the foot's corner, the next round and the socket's next wall. Hollowed,
//! the socket grows by the wall and the ball shrinks about its centre, so the ball's lowest
//! point hangs in the socket's opening: the ball ends on the two walls instead.
//!
//! So the vertex becomes three: `C`, where the two walls' line meets the ball, and on each side
//! `A`, where that side's wall crosses the edge of the ball and the round. The ball and each
//! wall gain an edge between them from `A` to `C`, their own section. That is two splits of one
//! vertex ([`super::split`]), `C` the place both keep. Where the ball's surface has its pole at
//! the vertex, the pole's edge goes.
//!
//! Read from the walls' new planes: the ball's own point, the foot of the old vertex on its new
//! surface, stands past the tolerance on the air side of both, and each `A` on the other wall's
//! air side, within the tolerance. The second says that the opening is where both walls leave
//! air, as in a socket, and that the ball meets each wall before the other. Any other vertex
//! keeps the refusal it had. The pin records no edge at a pole and joins each face's loop where
//! its edges part (`step_gaps::close_loop_gaps`): the same edges, found a face at a time.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::split::Split;
use super::{NewCurve, Work, absent};
use crate::error::LocalError;

/// The faces and edges round such a vertex.
pub(super) struct SocketCorner {
    /// The face that leaves the vertex.
    ball: FaceId,
    /// The edge between the two walls.
    corner: EdgeId,
    sides: [Side; 2],
}

/// One side of the ball: the round it runs into, and the wall past the round.
struct Side {
    wall: FaceId,
    /// Between the ball and the round.
    arc: EdgeId,
    /// Between the round and the wall.
    foot: EdgeId,
    round: FaceId,
}

/// A plane face's new plane: a point of it and its unit normal into the air.
#[derive(Clone, Copy)]
pub(super) struct Wall {
    at: Point3,
    out: Vec3,
}

impl Wall {
    /// How far `p` stands off the wall into the air.
    pub(super) fn off(self, p: Point3) -> f64 {
        (p - self.at).dot(self.out)
    }
}

impl Work<'_, '_> {
    /// The new plane of face `f` and its air side; `None` where it takes no plane, or has the
    /// same material on both sides.
    pub(super) fn wall(&mut self, f: FaceId) -> Result<Option<Wall>, LocalError> {
        let Surface::Plane(pl) = self.surface_of(f)?.clone() else {
            return Ok(None);
        };
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let solid = |side| face.shell(side).region().is_solid();
        let (front, back) = (solid(FaceSide::Front), solid(FaceSide::Back));
        if front == back {
            return Ok(None);
        }
        let n = pl.normal(Point2::new(0.0, 0.0)).as_vec();
        Ok(Some(Wall {
            at: pl.frame().origin(),
            out: if front { -n } else { n },
        }))
    }

    /// The faces round `v` where they stand as at a socket's corner on a ball (module docs), the
    /// ball the face of collapsed edge `pole` where one ends here; `None` at any other vertex,
    /// and where two faces could be the ball.
    pub(super) fn socket_corner(
        &mut self,
        v: VertexId,
        pole: Option<EdgeId>,
    ) -> Result<Option<SocketCorner>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut round: Vec<(EdgeId, [FaceId; 2])> = Vec::new();
        for e in vx.edges() {
            if Some(e.id()) == pole {
                continue;
            }
            let [a, b] = e.geometry().ends;
            if a == b || matches!(e.geometry().shape, EdgeShape::Collapsed) {
                return Ok(None);
            }
            round.push((e.id(), self.fins(e.id())?));
        }
        if round.len() != 5 {
            return Ok(None);
        }
        let balls: BTreeSet<FaceId> = match pole {
            Some(e) => self.around(e)?.into_iter().collect(),
            None => round.iter().flat_map(|r| r.1).collect(),
        };
        let mut found = None;
        for ball in balls {
            let Some(corner) = ring(ball, &round) else {
                continue;
            };
            let [one, two] = &corner.sides;
            let (Some(first), Some(second)) = (self.wall(one.wall)?, self.wall(two.wall)?) else {
                continue;
            };
            let s = self.surface_of(ball)?.clone();
            let (uv, _) = self.foot(&s, vx.point())?;
            let p = s.point(uv);
            if first.off(p) > self.tol
                && second.off(p) > self.tol
                && found.replace(corner).is_some()
            {
                return Ok(None);
            }
        }
        Ok(found)
    }

    /// The two splits of `v` that end the ball on the walls (module docs), in the order they are
    /// built; `None` where the corners are not found on their three faces.
    pub(super) fn split_socket(
        &mut self,
        v: VertexId,
        SocketCorner {
            ball,
            corner,
            sides,
        }: &SocketCorner,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Vec<Split>>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let edges: Vec<EdgeId> = vx
            .edges()
            .filter(|e| !matches!(e.geometry().shape, EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        let [one, two] = sides;
        let Some(c) = self.triple(
            &[(*corner, *ball)],
            [one.wall, two.wall, *ball],
            old,
            curves,
            corners,
        )?
        else {
            return Ok(None);
        };
        let mut splits = Vec::with_capacity(2);
        for (s, other) in [(one, two), (two, one)] {
            let Some(a) = self.triple(
                &[(s.arc, s.wall), (s.foot, *ball)],
                [s.wall, s.round, *ball],
                old,
                curves,
                corners,
            )?
            else {
                return Ok(None);
            };
            let clear = self
                .wall(other.wall)?
                .is_some_and(|w| w.off(a) >= -self.tol);
            if !clear || a.distance(c) <= self.tol {
                return Ok(None);
            }
            let far = vec![s.arc, s.foot];
            let Some(mut split) = self.planned_on(v, [c, a], [*ball, s.wall], far, &edges)? else {
                return Ok(None);
            };
            let Some(section) = self.ridge_curve(s.arc, [*ball, s.wall], [c, a])? else {
                return Ok(None);
            };
            split.runs_on(section);
            splits.push(split);
        }
        // Both new edges go into the ball's loop after the arc that comes in to the pole: the
        // one off that arc's far end is built last, so it stands first.
        splits.sort_by_key(|s| s.far.contains(&s.ridge[0].1.0));
        Ok(Some(splits))
    }
}

/// The five faces of the edges `round` a vertex, each edge with its two, in order from `ball`.
/// `None` where they do not close into one ring of five.
fn ring(ball: FaceId, round: &[(EdgeId, [FaceId; 2])]) -> Option<SocketCorner> {
    // The one edge of `f` here besides `not`, and the face across it.
    let across = |f: FaceId, not: EdgeId| {
        let mut on = beside(f, round).filter(|&(e, _)| e != not);
        on.next().filter(|_| on.next().is_none())
    };
    let side = |(arc, next): (EdgeId, FaceId)| {
        let (foot, wall) = across(next, arc)?;
        Some(Side {
            wall,
            arc,
            foot,
            round: next,
        })
    };
    let mut arcs = beside(ball, round);
    let (one, two) = (side(arcs.next()?)?, side(arcs.next()?)?);
    let (corner, last) = across(one.wall, one.foot)?;
    let faces = BTreeSet::from([ball, one.round, two.round, one.wall, two.wall]);
    (arcs.next().is_none() && last == two.wall && faces.len() == 5).then_some(SocketCorner {
        ball,
        corner,
        sides: [one, two],
    })
}

/// The edges of `round` on face `f` once, each with its other face.
fn beside(
    f: FaceId,
    round: &[(EdgeId, [FaceId; 2])],
) -> impl Iterator<Item = (EdgeId, FaceId)> + '_ {
    round
        .iter()
        .filter_map(move |&(e, [a, b])| match (a == f, b == f) {
            (true, false) => Some((e, b)),
            (false, true) => Some((e, a)),
            _ => None,
        })
}
