// Written for solidcorex. Apache-2.0.
//! The side of a round's edge on which a tangent wall, moved in, meets the round (row `PF7800`,
//! solidcore #37586).
//!
//! A plane tangent to a cylinder or a cone along a ruling, moved in parallel to itself, meets it
//! again on both sides of that ruling: in two rulings of a cylinder, in the two arms of a
//! parabola on a cone (a rolling ball round whose radius grows evenly along its edge). The round
//! stands on one side only, so its wall runs on to that one, whichever crossing is nearer the
//! old corner. On a cylinder cut square the two are as near as each other. On a cone they are
//! not: the section across it is an ellipse, and the wall's end moves along the ruling too.
//!
//! It is the same where the wall leans, and where the round moves, alone or with its wall (row
//! `PF9428`): the two crossings lie either side of the round's axis as it stands now, not of
//! the old ruling, which a round moved along its wall leaves behind.
//!
//! A plane that crosses the round there meets it in a second ruling already, and runs on from its
//! own: such a cut keeps the ordinary order. The two are told apart by how deep the plane stands in
//! the round between those rulings ([`touches`]), never by how long they are.
//!
//! The wall need not be a plane, nor known as one: a wall that stands still beside a moved round
//! may be held as a net (row `PF9483`). Its side is then read crossing by crossing, from the wall's
//! own normal there ([`Side::past`]). Two crossings or more are all asked; where some lie on the round's
//! side or at the touch, only those are chosen among. Where none does, crossings that stand apart
//! refuse the vertex, and crossings that are one place are all kept ([`keep`]). One crossing alone
//! is taken without asking. Of sections joined through a crossing node the one that runs along the
//! old edge is chosen among all of them (`Work::along`).
//!
//! The old edge may stand beside the line the plane touches the round along (row `PF8594`: a
//! conic corner a hair off a circle, held as the cylinder that touches both its sides 2.4e-5 past
//! its ends). By the tolerance the plane is tangent all the same, and of its two crossings once
//! moved in the one off the round can be the nearer.

use scx_brep::{EdgeId, EdgeShape, Face, FaceId, UseGeom, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::flip::plane;
use super::{ReplaceUnsupported, SAME_DIRECTION, SIDES, Work};
use crate::error::LocalError;

/// The way into a round's face from its ruling with a tangent wall that moves in.
#[derive(Debug, Clone)]
pub(super) struct Into {
    /// The ruling.
    pub(super) edge: EdgeId,
    /// The wall that moves.
    pub(super) wall: FaceId,
    /// The side of the round's new axis its face lies on.
    pub(super) side: Side,
}

/// The side of a round's axis that its face lies on, along a wall tangent to it.
#[derive(Debug, Clone)]
pub(super) struct Side {
    /// The vertex whose crossings are told apart.
    vertex: VertexId,
    /// A point of the round's new axis.
    at: Point3,
    /// Which way that side lies.
    way: Way,
}

#[derive(Debug, Clone)]
enum Way {
    /// Along a plane: one way for all of it, square to the axis.
    Flat(Vec3),
    /// Along any other wall: `axis` crossed with the wall's normal, read at each point.
    Bent { axis: Vec3, wall: Surface },
    /// Of a round that stands as a net and has no axis on record: `axis` runs along the ruling,
    /// signed so that the round's own normal turns about it from the wall's the way its face lies,
    /// `bend` its radius at the ruling.
    Net {
        axis: Vec3,
        round: Surface,
        wall: Front,
        bend: f64,
    },
}

/// A wall's normal on the side of the round's at the ruling.
#[derive(Debug, Clone)]
enum Front {
    /// A plane's.
    Flat(Vec3),
    /// Any other wall's, its own normal times the sign.
    Of(Surface, f64),
}

/// The normal of `wall` nearest `p`; `None` where the wall has none there, or `p` lies further than
/// twice the zone `tol` off the tangent plane there.
///
/// # Errors
///
/// Those of [`Surface::invert`]: a set `stop`, a spent `budget`, a defect.
fn normal_at(
    wall: &Surface,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, LocalError> {
    let inv = wall.invert(p, None, None, budget, stop)?;
    let foot = inv.foot();
    // Past a net's end the foot stops at its border. The wall runs on from there in its tangent
    // plane: its normal holds as far as the point lies in that plane.
    let normal = wall.normal(foot.at, SIDES).map(|n| *n);
    Ok(normal.filter(|&n| (p - foot.point).dot(n).abs() <= 2.0 * tol))
}

impl Side {
    /// How far `p`, a point of the wall and the round, lies on this side; `None` where the wall
    /// tells no normal there ([`normal_at`]) or, where the round is read too, `p` lies further than
    /// twice the zone `tol` off it or it has no normal.
    ///
    /// # Errors
    ///
    /// Those of [`Surface::invert`]: a set `stop`, a spent `budget`, a defect.
    fn past(
        &self,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, LocalError> {
        let way = match &self.way {
            Way::Flat(way) => *way,
            Way::Bent { axis, wall } => {
                let normal = normal_at(wall, p, tol, budget, stop)?;
                let Some(way) = normal.and_then(|n| axis.cross(n).normalized()) else {
                    return Ok(None);
                };
                *way
            }
            // The round's normal turns from the wall's one way toward its face and the other way
            // off it, whatever curve its section is. On a circle this is the distance above.
            Way::Net {
                axis,
                round,
                wall,
                bend,
            } => {
                let inv = round.invert(p, None, None, budget, stop)?;
                let foot = inv.foot();
                if foot.distance > 2.0 * tol {
                    return Ok(None);
                }
                let front = match wall {
                    Front::Flat(n) => Some(*n),
                    Front::Of(s, sign) => normal_at(s, p, tol, budget, stop)?.map(|n| n * *sign),
                };
                let own = round.normal(foot.at, SIDES);
                return Ok(front
                    .zip(own)
                    .map(|(front, own)| bend * front.cross(*own).dot(*axis)));
            }
        };
        Ok(Some((p - self.at).dot(way)))
    }
}

/// Which of the crossings `ps` to choose among: those on every one of `sides`, if there are any,
/// and beside a wall that is not a plane those where it touches the round too.
/// Else all of them where every wall is a plane or they are one place (each within twice `tol` of the
/// first). One crossing alone is kept without its side being read.
///
/// # Errors
///
/// [`ReplaceUnsupported::Undecided`] where the side is not told beside a wall that is not a plane;
/// those of [`Side::past`], so that a side left unread is never taken for one the crossing is off.
pub(super) fn keep(
    ps: &[Point3],
    sides: &[&Side],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<bool>, LocalError> {
    let all = vec![true; ps.len()];
    let Some(&Side { vertex, .. }) = sides.first().copied().filter(|_| ps.len() > 1) else {
        return Ok(all);
    };
    let mut on = Vec::with_capacity(ps.len());
    for &p in ps {
        let mut every = true;
        for s in sides {
            let least = match s.way {
                Way::Flat(_)
                | Way::Net {
                    wall: Front::Flat(_),
                    ..
                } => tol,
                // The round and a wall that bends moved together still touch, on neither side:
                // that crossing stands beside one further on, and the nearer is taken.
                Way::Bent { .. } | Way::Net { .. } => -tol,
            };
            if s.past(p, tol, budget, stop)?.is_none_or(|d| d <= least) {
                every = false;
                break;
            }
        }
        on.push(every);
    }
    if on.contains(&true) {
        return Ok(on);
    }
    let flat = sides.iter().all(|s| matches!(s.way, Way::Flat(_)));
    let one = ps
        .first()
        .is_some_and(|&a| ps.iter().all(|p| p.distance(a) <= 2.0 * tol));
    if flat || one {
        Ok(all)
    } else {
        Err(ReplaceUnsupported::Undecided { vertex }.into())
    }
}

/// Whether a plane along the rulings of a round of radius `bend`, at the angle of sine `turn` to its
/// tangent plane at one of them, touches the round there by the tolerance: between that ruling and
/// its other one it stands no deeper than `tol` in the round, `bend (1 - cos)`.
pub(super) fn touches(bend: f64, turn: f64, tol: f64) -> bool {
    let sin2 = turn * turn;
    sin2 <= 1.0 && bend * sin2 / (1.0 + sqrt(1.0 - sin2)) <= tol
}

impl Work<'_, '_> {
    /// For each ruling at the vertex `v` between a cylinder or cone and a plane tangent to it
    /// there, where either has moved with the round's axis kept in direction: the side of the axis
    /// the round's face lies on, along the wall. So too beside any other wall tangent to a
    /// cylinder along a ruling, where one of the two has moved.
    ///
    /// # Errors
    ///
    /// Those of [`Self::foot`] on a moved wall.
    pub(super) fn round_sides(&mut self, v: VertexId) -> Result<Vec<Into>, LocalError> {
        let body = self.body;
        let Some(vx) = body.vertex(v) else {
            return Ok(Vec::new());
        };
        vx.edges()
            .filter_map(|e| {
                let fins: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
                let &[a, b] = fins.as_slice() else {
                    return None;
                };
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let ends = curve
                    .as_line()
                    .map(|l| [interval.min(), interval.max()].map(|t| l.point(t)))?;
                [(a, b), (b, a)].into_iter().find_map(|(round, wall)| {
                    let side = self.round_side((v, round, wall), (e.id(), ends))?;
                    Some(side.map(|side| Into {
                        edge: e.id(),
                        wall,
                        side,
                    }))
                })
            })
            .collect()
    }

    /// [`Self::round_sides`] for one ruling between its `ends`; `None` where it is not such a one.
    fn round_side(
        &mut self,
        (vertex, round, wall): (VertexId, FaceId, FaceId),
        (edge, ends): (EdgeId, [Point3; 2]),
    ) -> Option<Result<Side, LocalError>> {
        let (body, new) = (self.body, &self.new);
        let (face, wall_was) = (body.face(round)?, body.face(wall)?);
        let to = |f: Face<'_>, id| new.get(&id).unwrap_or_else(|| f.surface()).clone();
        let flat = match plane(&to(wall_was, wall)) {
            Some((_, n)) => Some(n.normalized()?),
            None if self.new.contains_key(&round) || self.new.contains_key(&wall) => None,
            None => return None,
        };
        let run = ends[1] - ends[0];
        // The radius of the section across the ruling, a cone's at its wide end, and the round's
        // axis as it stands now.
        let (bend, frame) = match (face.surface(), to(face, round)) {
            // A net's radius is its new surface's; the axis still runs along the ruling.
            (was, Surface::Cylinder(c))
                if c.frame().z().as_vec().cross(run).length() <= self.tol =>
            {
                let bend = match was {
                    Surface::Cylinder(was) => was.radius(),
                    _ => c.radius(),
                };
                (bend.mm(), *c.frame())
            }
            (Surface::Cone(was), Surface::Cone(c)) => {
                let (o, axis) = (was.frame().origin(), was.frame().z().as_vec());
                if axis.cross(c.frame().z().as_vec()).length() > SAME_DIRECTION {
                    return None;
                }
                let off = ends.map(|p| (p - o).cross(axis).length());
                let bend = off[0].max(off[1]) / fmath::cos(was.half_angle());
                (bend, *c.frame())
            }
            (_, Surface::Nurbs(_)) if !new.contains_key(&round) && new.contains_key(&wall) => {
                let flat = flat.map(|n| *n);
                return self.net_side((vertex, round, wall), (edge, ends), flat);
            }
            _ => return None,
        };
        // Both read at the ruling, whatever kind of surface the faces had (a net is as tangent).
        let (uv, along) = beside(face, edge)?;
        let j = face.surface().jet::<1>(uv, SIDES);
        let into = j.get(1, 0)? * -along.y + j.get(0, 1)? * along.x;
        let run = run.normalized()?;
        let into = (into - *run * into.dot(*run)).normalized()?;
        let (uv, _) = beside(wall_was, edge)?;
        let before = wall_was.surface().normal(uv, SIDES)?;
        // Where the edge has the two rulings of a wall that touches now ([`Work::turned_touch`]),
        // the round goes on from it past the wall and may not cross it again, however the wall
        // met it before.
        if !(self.rulings.contains(&edge) || touches(bend, into.dot(*before), self.tol)) {
            return None;
        }
        let (at, axis) = (frame.origin(), frame.z().as_vec());
        // The wall's two crossings lie either side of the axis along this line, however far the
        // round and the wall have moved and however the wall leans now.
        if let Some(after) = flat {
            let way = *axis.cross(*after).normalized()?;
            let side = way.dot(*into);
            return (side.abs() > SAME_DIRECTION).then_some(Ok(Side {
                vertex,
                at,
                way: Way::Flat(way * side.signum()),
            }));
        }
        // A cone's two crossings beside a wall that bends are not told so.
        if matches!(face.surface(), Surface::Cone(_)) {
            return None;
        }
        // Along the round, square to its axis, a wall's height changes by its normal there: it is
        // crossed one way on one side and the other way on the other, so the sign its normal has
        // at the ruling tells the crossings apart wherever they are and however it bends.
        // A moved wall keeps its old one's parameters or its front (either way the sign is read
        // against its own normal nearest the ruling).
        let after = self.surface(wall)?.clone();
        let normal = if self.new.contains_key(&wall) {
            let mid = ends[0] + (ends[1] - ends[0]) * 0.5;
            match self.foot(&after, mid) {
                Ok((at, _)) => after.normal(at, SIDES)?,
                Err(e) => return Some(Err(e)),
            }
        } else {
            before
        };
        let side = axis.cross(*normal).normalized()?.dot(*into);
        (side.abs() > SAME_DIRECTION).then_some(Ok(Side {
            vertex,
            at,
            way: Way::Bent {
                axis: axis * side.signum(),
                wall: after,
            },
        }))
    }

    /// [`Self::round_side`] for a round that stands and is held as a net: read from the net's own
    /// normal and curvature at the ruling. `flat` is the wall's new normal where it is a plane.
    fn net_side(
        &mut self,
        (vertex, round, wall): (VertexId, FaceId, FaceId),
        (edge, ends): (EdgeId, [Point3; 2]),
        flat: Option<Vec3>,
    ) -> Option<Result<Side, LocalError>> {
        let (face, wall_was) = (self.body.face(round)?, self.body.face(wall)?);
        let run = *(ends[1] - ends[0]).normalized()?;
        let (uv, along) = beside(face, edge)?;
        let own = *face.surface().normal(uv, SIDES)?;
        let j = face.surface().jet::<2>(uv, SIDES);
        let (du, dv) = (j.get(1, 0)?, j.get(0, 1)?);
        let into = du * -along.y + dv * along.x;
        let into = *(into - run * into.dot(run)).normalized()?;
        // The step in the parameters that goes a unit into the face, square to the ruling.
        let (e, f, g) = (du.dot(du), du.dot(dv), dv.dot(dv));
        let (p, q) = (into.dot(du), into.dot(dv));
        let det = e * g - f * f;
        let (a, b) = ((p * g - q * f) / det, (q * e - p * f) / det);
        let turned = j.get(2, 0)? * (a * a) + j.get(1, 1)? * (2.0 * a * b) + j.get(0, 2)? * (b * b);
        let curved = turned.dot(own);
        // A wall as flat as the resolution over its whole face is no round.
        let size = face.bounding_box()?;
        let size = (size.max() - size.min()).length();
        let bulge = curved.abs() * size * size;
        if bulge.is_nan() || bulge <= 2.0 * self.tol {
            return None;
        }
        let bend = 1.0 / curved.abs();
        let (uv, _) = beside(wall_was, edge)?;
        let before = wall_was.surface().normal(uv, SIDES)?;
        if !(self.rulings.contains(&edge) || touches(bend, into.dot(*before), self.tol)) {
            return None;
        }
        // Going into the face the normal turns by `-curved into`.
        let axis = run * (own.cross(into).dot(run) * -curved).signum();
        let after = self.surface(wall)?.clone();
        let wall = if let Some(n) = flat {
            Front::Flat(n * n.dot(own).signum())
        } else {
            let (at, _) = match self.foot(&after, ends[0] + (ends[1] - ends[0]) * 0.5) {
                Ok(foot) => foot,
                Err(e) => return Some(Err(e)),
            };
            let sign = after.normal(at, SIDES)?.dot(own).signum();
            Front::Of(after, sign)
        };
        Some(Ok(Side {
            vertex,
            at: ends[0],
            way: Way::Net {
                axis,
                round: self.surface(round)?.clone(),
                wall,
                bend,
            },
        }))
    }
}

/// The middle of `edge`'s use on `face`, and the way it runs there with the face on its left, seen
/// from the surface's front.
pub(super) fn beside(face: Face<'_>, edge: EdgeId) -> Option<(Point2, Vec2)> {
    let u = face.uses().find(|u| u.edge().id() == edge)?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let along = curve.jet::<1>(interval.mid(), Approach::Above).d[0];
    Some((curve.point(interval.mid()), along * u.sense().sign()))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_num::error::ErrorKind;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Cylinder;

    use super::*;

    const ZONE: f64 = 1e-5;

    /// A net wall over x from -10 to 6 and y from 0 to 20: the plane z = 10 up to x = 5.9, then
    /// rising by `rise` to its border.
    fn wall(rise: f64) -> Surface {
        let along = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let across = KnotVector::new(1, vec![0., 0., 0.99, 1., 1.]).unwrap();
        let points = [(-10., 10.), (5.9, 10.), (6., 10. + rise)]
            .into_iter()
            .flat_map(|(x, z)| [[x, 0., z], [x, 20., z]])
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(across, along, net, None).unwrap(),
        ))
    }

    /// The sides a wall gives two crossings, on a round of 4 about the y axis' parallel through
    /// (6.1, 6.1) whose face lies toward x.
    fn kept(rise: f64, crossings: [Point3; 2]) -> Result<Vec<bool>, LocalError> {
        kept_within(&mut Budget::unlimited(), &Stop::new(), rise, crossings)
    }

    fn kept_within(
        budget: &mut Budget,
        stop: &Stop,
        rise: f64,
        crossings: [Point3; 2],
    ) -> Result<Vec<bool>, LocalError> {
        keep(&crossings, &[&beside_net(rise)], ZONE, budget, stop)
    }

    fn beside_net(rise: f64) -> Side {
        Side {
            vertex: VertexId::from_raw(0),
            at: Point3::new(6.1, 0., 6.1),
            way: Way::Bent {
                axis: Vec3::Y * wall_sign(rise),
                wall: wall(rise),
            },
        }
    }

    /// A side that could not be read is not one the crossing is off: a set stop and a spent budget
    /// end the choice, also where a crossing before is on the round's side already.
    #[test]
    fn a_side_left_unread_ends_the_choice() {
        let off = sqrt(16. - 3.9 * 3.9);
        let [near, far] = [6.1 - off, 6.1 + off].map(|x| Point3::new(x, 10., 10.));
        let stop = Stop::new();
        let mut one = Budget::unlimited();
        let past = beside_net(0.).past(far, ZONE, &mut one, &stop).unwrap();
        assert!(past.unwrap() > ZONE && one.used() > 0);
        for limit in [0, one.used()] {
            let mut budget = Budget::new(limit);
            let e = kept_within(&mut budget, &stop, 0., [far, near]).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
        }
        stop.set();
        let mut budget = Budget::unlimited();
        let e = kept_within(&mut budget, &stop, 0., [far, near]).unwrap_err();
        assert!(matches!(e, LocalError::Stopped), "{e:?}");
    }

    /// So too beside a round held as a net: z = 10.5 - x^2 / 8, radius 4 at its top, cut by the wall
    /// z = 10 at x = -2 and 2, its face toward x. The round is read first, then a wall that is a net.
    #[test]
    fn a_net_round_left_unread_ends_the_choice() {
        let across = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let along = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points = [(-4., 8.5), (0., 12.5), (4., 8.5)]
            .into_iter()
            .flat_map(|(x, z)| [[x, 0., z], [x, 20., z]])
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        let round = Surface::Nurbs(Arc::new(
            NurbsSurface::new(across, along, net, None).unwrap(),
        ));
        let mid = Point2::new(0.5, 0.5);
        let up = |s: &Surface| s.normal(mid, SIDES).unwrap().z.signum();
        let (flat, sign) = (wall(0.), up(&round));
        let fronts = [Front::Flat(Vec3::Z), Front::Of(flat.clone(), up(&flat))];
        let [far, near] = [-2., 2.].map(|x| Point3::new(x, 10., 10.));

        let mut read = Budget::unlimited();
        round
            .invert(near, None, None, &mut read, &Stop::new())
            .unwrap();
        assert!(read.used() > 0);
        for (front, limits) in fronts.into_iter().zip([vec![0], vec![0, read.used()]]) {
            let side = Side {
                vertex: VertexId::from_raw(0),
                at: Point3::new(0., 0., 10.5),
                way: Way::Net {
                    axis: Vec3::Y * sign,
                    round: round.clone(),
                    wall: front,
                    bend: 4.,
                },
            };
            let choose =
                |budget: &mut Budget, stop: &Stop| keep(&[near, far], &[&side], ZONE, budget, stop);
            let on = choose(&mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(on, [true, false]);
            for limit in limits {
                let e = choose(&mut Budget::new(limit), &Stop::new()).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            }
            let stop = Stop::new();
            stop.set();
            let e = choose(&mut Budget::unlimited(), &stop).unwrap_err();
            assert!(matches!(e, LocalError::Stopped), "{e:?}");
        }
    }

    /// The sign that turns the axis crossed with the net's normal toward x.
    fn wall_sign(rise: f64) -> f64 {
        let n = wall(rise).normal(Point2::new(0.5, 0.5), SIDES).unwrap();
        Vec3::Y.cross(*n).x.signum()
    }

    /// A wall of radius 10 about the axis through (6.1, 0.1), touching the round of 4 at x = 6.1, as
    /// after both were offset. The touch lies on neither side; a crossing on the wrong side gives way
    /// to it, and one on the right side does not take its place.
    #[test]
    fn a_bent_wall_that_still_touches_the_round_is_told() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let frame = Frame::new(Point3::new(6.1, 0., 0.1), Vec3::Y, Vec3::X).unwrap();
        let ten = Length::from_mm(10.);
        let wall = Surface::Cylinder(Cylinder::new(frame, ten, Sense::Forward).unwrap());
        let touch = Point3::new(6.1, 10., 10.1);
        let foot = wall.invert(touch, None, None, &mut budget, &stop).unwrap();
        let normal = wall.normal(foot.foot().at, SIDES).unwrap();
        let side = Side {
            vertex: VertexId::from_raw(0),
            at: Point3::new(6.1, 0., 6.1),
            way: Way::Bent {
                axis: Vec3::Y * Vec3::Y.cross(*normal).x.signum(),
                wall,
            },
        };
        for (x, on) in [(-3.9, false), (16.1, true)] {
            let ps = [touch, Point3::new(x, 10., 0.1)];
            let got = keep(&ps, &[&side], ZONE, &mut budget, &stop).unwrap();
            assert_eq!(got, [true, on], "{x}");
        }
    }

    /// Row PF9483: the round's crossing past a flat net's border is on its side; past a net that
    /// bends just before its border the flat's height says nothing, and the vertex is refused.
    #[test]
    fn a_nets_border_holds_past_it_only_in_its_own_tangent_plane() {
        let off = sqrt(16. - 3.9 * 3.9);
        let (near, far) = (
            Point3::new(6.1 - off, 10., 10.),
            Point3::new(6.1 + off, 10., 10.),
        );
        assert_eq!(kept(0., [near, far]).unwrap(), [false, true]);
        assert_eq!(kept(0., [far, near]).unwrap(), [true, false]);
        for rise in [0.01, -0.01] {
            let got = kept(rise, [near, far]);
            assert!(got.is_err(), "{rise}: {got:?}");
        }
    }

    /// Row PF9517: a round that stands as a net tells its two crossings with a plane apart by its
    /// own normal, on a section that is no circle: a cubic with its top at x = 0, falling faster
    /// on the side of its face. Two crossings off that side are not told apart, and are refused.
    #[test]
    fn a_nets_own_normal_tells_its_crossings_apart() {
        // z = -x^2 (3 + x) / 30 over x from -1 to 1, as a Bezier net.
        let z = |x: f64| -x * x * (3. + x) / 30.;
        let along = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let across = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        // The ends, and the thirds from the slopes there: 0.1 at -1 and -0.3 at 1.
        let points = [
            (-1., z(-1.)),
            (-1. / 3., z(-1.) + 0.1 * 2. / 3.),
            (1. / 3., z(1.) + 0.3 * 2. / 3.),
            (1., z(1.)),
        ];
        let points = points
            .into_iter()
            .flat_map(|(x, z)| [[x, 0., z], [x, 20., z]])
            .collect();
        let net = Net::new(4, 2, points).unwrap();
        let round = NurbsSurface::new(across, along, net, None).unwrap();
        let round = Surface::Nurbs(Arc::new(round));
        let up = *round.normal(Point2::new(0.5, 0.5), SIDES).unwrap();
        let axis = Vec3::Y * up.cross(Vec3::X).y.signum();
        let side = Side {
            vertex: VertexId::from_raw(0),
            at: Point3::ORIGIN,
            way: Way::Net {
                axis,
                round,
                wall: Front::Flat(up),
                bend: 5.,
            },
        };
        let on = |x: f64| Point3::new(x, 10., z(x));
        let told = |ps: [Point3; 2]| {
            let mut budget = Budget::unlimited();
            keep(&ps, &[&side], ZONE, &mut budget, &Stop::new())
        };
        assert_eq!(told([on(-0.5), on(0.4)]).unwrap(), [false, true]);
        assert_eq!(told([on(0.01), on(-0.01)]).unwrap(), [true, false]);
        assert!(told([on(-0.5), on(-0.2)]).is_err());
    }
}
