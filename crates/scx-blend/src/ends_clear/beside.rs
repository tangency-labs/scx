// Written for solidcorex. Apache-2.0.
//! Whether a carried on end face stays inside the chain's other end beside the blend
//! (issue 3242).
//!
//! An end face `W` that is carried on over the edge bounds the material the blend leaves there. The
//! new piece of it lies between three curves: the blend's own end, and on each support the side
//! where `W` crosses it, from the edge's vertex to the rail. The blend's ends can stay clear of each
//! other while that piece passes the other end `F`: a cylinder that leans passes it on the lower
//! support only, a ball in the middle only. The body would then keep the piece of `W` past `F`,
//! outside the part it was cut from.
//!
//! - **Through a side.** On each support the sides of the two ends start at the edge and end on the
//!   rail in the chain's order, as the blend's own ends do, so they are held to the same rule
//!   ([`super::crosses`]).
//! - **Between the sides.** A ball or a torus can pass a flat `F` and come back within the piece.
//!   They then meet along a closed curve inside the part of `F` that the blend takes, which no side
//!   and no end of the blend crosses. A point of it shown to lie in that part is a pass.
//!
//! What is found is refused. Finding nothing doesn't show that nothing passes:
//!
//! - A side is the body's own edge carried on. One written as a net ends where the face does and is
//!   not followed.
//! - `W` against a curved `F` is only told through a side.
//! - Whether the blend bares more of `W` is read at the two rails, and nothing is asked of `W` between
//!   them.
//! - Two sides on one support are held against each other in space. Where the stored edges stand off
//!   the support by different amounts they can go past each other further apart than the allowance.
//! - A crossing of the sides, or a place against the outline of the part taken, that is not told is
//!   not refused.

use core::f64::consts::TAU;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Curve, CurveError, Inversion, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Plane, Surface};

use super::{
    BLOCK, Course, FACES, LINK, On, Piece, RIBS, SLACK, boxed, crosses, curved, foot, near, piece,
};
use crate::cliff::outward_at;
use crate::geom::{BlendFace, FaceEnd, GeomError};

/// Where an end face crosses a support, from the end's vertex to the rail on that support.
struct Side {
    support: FaceId,
    /// Whether the end face there is flat.
    flat: bool,
    curve: Curve,
    over: Extent1d,
    /// Whether it runs past the vertex, off the body's own edge: the end face is carried on there.
    carried: bool,
}

/// An end of the chain, cut by its end faces.
struct End<'a> {
    /// The one surface all its end faces lie on, where they do and it is no net: a seam leaves two
    /// pieces of it.
    surface: Option<&'a Surface>,
    /// The blend's own end, in one piece for each end face, from the first rail to the second.
    cuts: Vec<Piece<'a>>,
    /// The sides on the two supports, where they are read.
    sides: [Option<Side>; 2],
    /// Whether its end face looks along the edge, so that the blend bares more of it. One that looks
    /// away is the wall of an opening the blend runs out to, and loses what the blend takes.
    bared: bool,
}

/// The edge at whose end the face, carried on, passes the other end's beside the blend.
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`].
// perf: two edges read at each end of an open chain, and a box test between them where an end face
// is curved
pub(super) fn passes(
    body: &Brep,
    faces: &[BlendFace],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, GeomError> {
    budget.charge((faces.len() / FACES) as u64)?;
    let cut: Vec<(&BlendFace, usize)> = faces
        .iter()
        .flat_map(|face| {
            let ends = face.ends.iter().enumerate();
            ends.filter(|(_, end)| matches!(end, FaceEnd::Cut { .. } | FaceEnd::Cuts { .. }))
                .map(move |(at, _)| (face, at))
        })
        .collect();
    let &[first, last] = &cut[..] else {
        return Ok(None);
    };
    let [Some(a), Some(b)] = [
        End::read(body, first, tol, budget, stop)?,
        End::read(body, last, tol, budget, stop)?,
    ] else {
        return Ok(None);
    };
    for (own, other, (face, _)) in [(&a, &b, first), (&b, &a, last)] {
        if own.through_a_side(other, body, tol, budget, stop)?
            || own.between_the_sides(other, body, tol, budget, stop)?
        {
            return Ok(Some(face.lead()));
        }
    }
    Ok(None)
}

/// What a failed reading of a curve means here: a stop stands as itself, anything else says nothing.
fn unread(e: CurveError) -> Result<(), GeomError> {
    match e {
        CurveError::Exhausted(x) => Err(GeomError::Exhausted(x)),
        CurveError::Stopped => Err(GeomError::Stopped),
        _ => Ok(()),
    }
}

impl<'a> End<'a> {
    /// End `at` (0 or 1) of the blend face `blend`; `None` where no end face cuts it.
    fn read(
        body: &'a Brep,
        (blend, at): (&'a BlendFace, usize),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, GeomError> {
        let Some(end @ (FaceEnd::Cut { vertex, .. } | FaceEnd::Cuts { vertex, .. })) =
            blend.ends.get(at)
        else {
            return Ok(None);
        };
        budget.charge(1 + (end.rib_count() / RIBS) as u64)?;
        let cuts = end.cuts();
        let (Some(first), Some(last)) = (cuts.first(), cuts.last()) else {
            return Ok(None);
        };
        let mut sides = [None, None];
        let mut bared = true;
        for ((slot, rail), &(wall, _)) in sides.iter_mut().zip(&blend.rails).zip([first, last]) {
            let [low, high] = [rail.over.min(), rail.over.max()].map(|t| rail.curve.point(t));
            let (to, along) = if at == 0 {
                (low, high - low)
            } else {
                (high, low - high)
            };
            bared &= outward_at(body, wall, to).is_some_and(|out| out.dot(along) > 0.0);
            // the rail ends on the side, as near as the rail itself is known
            let reach = tol + rail.bound.unwrap_or(0.0);
            *slot = Side::read(
                body,
                (*vertex, wall, rail.face),
                (to, reach, tol),
                budget,
                stop,
            )?;
        }
        let surface = |f: FaceId| body.face(f).map(Face::surface);
        // a net is not held against another: it takes time by its poles, and none is asked of
        let one = surface(first.0)
            .filter(|s| !matches!(s, Surface::Nurbs(_)))
            .filter(|s| cuts.iter().all(|(f, _)| surface(*f) == Some(s)));
        Ok(Some(Self {
            surface: one,
            cuts: cuts.iter().map(|(_, rib)| piece(blend, rib)).collect(),
            sides,
            bared,
        }))
    }

    /// Whether this end's face passes `other`'s through one of its sides.
    fn through_a_side(
        &self,
        other: &Self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, GeomError> {
        for a in self.sides.iter().flatten().filter(|s| s.carried && !s.flat) {
            for b in other.sides.iter().flatten() {
                if a.support != b.support {
                    continue;
                }
                let [a, b] = [a.piece(body), b.piece(body)];
                if near(
                    &boxed(&[a], budget, stop)?,
                    &boxed(&[b], budget, stop)?,
                    tol,
                ) && crosses(&[a], &[b], tol, budget, stop)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether this end's face passes `other`'s plane and comes back between its sides.
    fn between_the_sides(
        &self,
        other: &Self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, GeomError> {
        let (true, Some(wall), Some(Surface::Plane(flat)), [Some(c), Some(d)]) =
            (self.bared, self.surface, other.surface, &other.sides)
        else {
            return Ok(false);
        };
        // over its whole domain, which only a surface that closes on itself has bounds for
        let domain = wall.domain();
        let whole = |d: ParamDomain| match d {
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            ParamDomain::Bounded(over) => Some(over),
            _ => None,
        };
        let (Some(u), Some(v)) = (whole(domain.u), whole(domain.v)) else {
            return Ok(false);
        };
        budget.charge((other.cuts.len() / RIBS) as u64)?;
        let mut pieces = vec![c.piece(body)];
        pieces.extend(&other.cuts);
        pieces.push(d.piece(body));
        let Some(rim) = Rim::new(&pieces, flat, tol, budget, stop)? else {
            return Ok(false);
        };
        let [x, y] = flat.foot_over(&rim.hull, tol);
        let on_flat = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi);
        let (Some(on_flat), Some(on_wall)) = (
            on_flat,
            Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()),
        ) else {
            return Ok(false);
        };
        let met = analytic::intersect(
            wall,
            &on_wall,
            &Surface::Plane(*flat),
            &on_flat,
            [Accuracy::ZERO; 2],
            body.resolution(),
        );
        let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
            return Ok(false);
        };
        for c in curves {
            // the stored span of a whole conic is its period, to the rounding of the ends
            if !matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_))
                || c.span.length() < TAU - 4.0 * TAU * f64::EPSILON
            {
                continue;
            }
            // one within is a pass, whichever it is: where the curve starts says nothing
            for quarter in 0..4 {
                let at = c.span.min() + 0.25 * TAU * f64::from(quarter);
                if rim.holds(c.curve.point(at), budget, stop)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl Side {
    fn piece<'a>(&'a self, body: &'a Brep) -> Piece<'a> {
        Piece {
            curve: &self.curve,
            over: self.over,
            on: On::Body(body, self.support),
        }
    }

    /// The body's edge between end face `wall` and `support` at vertex `v`, from `v` to `to`,
    /// carried on where it has to be. `None` where there is none, or `to` is off it by more than
    /// `reach`.
    fn read(
        body: &Brep,
        (v, wall, support): (VertexId, FaceId, FaceId),
        (to, reach, tol): (Point3, f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, GeomError> {
        let Some(vertex) = body.vertex(v) else {
            return Ok(None);
        };
        let Some(edge) = shared(vertex.edges(), [wall, support], budget, stop)? else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let (from, far) = match edge.ends() {
            [a, b] if a == v && b != v => (interval.min(), interval.max()),
            [a, b] if b == v && a != v => (interval.max(), interval.min()),
            _ => return Ok(None),
        };
        let foot = match curve.invert_within(to, None, budget, stop) {
            Ok(Inversion::Inside(foot) | Inversion::Outside(foot)) => foot,
            Err(e) => return unread(e).map(|()| None),
        };
        if foot.distance > reach {
            return Ok(None);
        }
        let to_far = (curve.point(far) - to).length() <= reach;
        let at = match curve.domain().period() {
            _ if to_far => far,
            None => foot.at,
            // on the edge where it is there, and otherwise past `v`, away from the edge
            Some(period) => {
                let turns = ((foot.at - interval.min()) / period).floor();
                let up = foot.at - turns * period;
                if up > interval.max() && from < far {
                    up - period
                } else {
                    up
                }
            }
        };
        let flat = !curved(body, wall, tol, budget, stop)?;
        let carried = if from < far { at < from } else { at > from };
        Ok(Extent1d::new(from.min(at), from.max(at)).map(|over| Self {
            support,
            flat,
            curve: curve.clone(),
            over,
            carried,
        }))
    }
}

/// The one of `edges` that lies between two `faces`, `None` for none or more. Each edge is paid for
/// before it is read, and each of its fins.
fn shared<'a>(
    mut edges: impl Iterator<Item = Edge<'a>>,
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Edge<'a>>, GeomError> {
    let mut one = None;
    loop {
        stop.check()?;
        budget.charge(1)?;
        let Some(edge) = edges.next() else {
            return Ok(one);
        };
        let mut on = [false; 2];
        for fin in edge.fins() {
            stop.check()?;
            budget.charge(1)?;
            for (on, face) in on.iter_mut().zip(faces) {
                *on |= fin.face == face;
            }
        }
        if on == [true; 2] && one.replace(edge).is_some() {
            return Ok(None);
        }
    }
}

/// The outline of the part of a flat end face that the blend takes: its two sides and the blend's own
/// end, closed.
struct Rim<'a> {
    pieces: Vec<Piece<'a>>,
    flat: &'a Plane,
    hull: Extent3d,
    /// How near a line in the plane a piece is asked for in space: the working allowance, and as far as
    /// any piece stands off the plane. Where a piece goes over the line as seen along the plane's normal,
    /// it is no further from it than it stands off the plane, so it is within this.
    reach: f64,
    /// How far a place has to stand from the outline, and the line through it from each corner, so that
    /// neither the reach nor a gap at a corner can put it on the other side.
    clear: f64,
}

impl<'a> Rim<'a> {
    /// `None` where the pieces, in order, do not close, or stand further off the plane than a gap may be
    /// wide.
    fn new(
        pieces: &[Piece<'a>],
        flat: &'a Plane,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, GeomError> {
        stop.check()?;
        budget.charge(1 + (pieces.len() / RIBS) as u64)?;
        let Some(Course(way)) = Course::of(pieces, tol) else {
            return Ok(None);
        };
        let mut gap = 0.0_f64;
        for ((a, [_, end]), (b, [start, _])) in way.iter().zip(way.iter().cycle().skip(1)) {
            gap = gap.max(a.curve.point(*end).distance(b.curve.point(*start)));
        }
        let mut off = 0.0_f64;
        for piece in pieces {
            off = off.max(off_plane(piece, flat, budget, stop)?);
        }
        let reach = tol + off;
        let b = boxed(pieces, budget, stop)?;
        let hull = Extent3d::hull([
            Point3::new(b.x.lo, b.y.lo, b.z.lo),
            Point3::new(b.x.hi, b.y.hi, b.z.hi),
        ]);
        Ok(hull
            .filter(|_| gap.max(off) <= LINK * tol)
            .map(|hull| Self {
                pieces: pieces.to_vec(),
                flat,
                hull,
                reach,
                clear: gap.max((1.0 + SLACK) * reach),
            }))
    }

    /// Whether `p`, brought onto the plane, is shown to lie within the outline as seen along the plane's
    /// normal. `false` also where it is not told.
    ///
    /// The outline is closed, so it goes over a line through `p` an odd number of times on either side of
    /// it from within, and an even number from without. Between two neighbouring places where a piece
    /// comes within [`Rim::reach`] of the line it stands on one side of it. A place counts where the piece comes from one side and
    /// leaves to the other. A graze doesn't, and neither do two crossings so near each other that the
    /// search gives them as one place. A line with such a place, with one at a corner, or with a
    /// reading that isn't proved to be of all places is not counted, and another way is tried.
    fn holds(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<bool, GeomError> {
        /// The ways tried, a radian apart.
        const WAYS: u32 = 5;
        let frame = self.flat.frame();
        let normal = Vec3::from(frame.z());
        let p = p - normal * (p - frame.origin()).dot(normal);
        // further from every piece than the search tells apart, so that no place is on both sides of `p`
        for piece in &self.pieces {
            stop.check()?;
            budget.charge(1)?;
            match foot(piece.curve, piece.over, p, budget, stop)? {
                Some(foot) if foot.distance > self.clear => {}
                _ => return Ok(false),
            }
        }
        for way in 0..WAYS {
            if let Some(odd) = self.odd(p, f64::from(way), budget, stop)? {
                return Ok(odd);
            }
        }
        Ok(false)
    }

    /// Whether the outline goes over the line through `p`, turned by `turn` from the plane's first
    /// axis, an odd number of times on either side of `p`. `None` where that is not told.
    fn odd(
        &self,
        p: Point3,
        turn: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, GeomError> {
        let frame = self.flat.frame();
        let (x, y) = (Vec3::from(frame.x()), Vec3::from(frame.y()));
        let (s, c) = fmath::sin_cos(turn);
        let (dir, across) = (x * c + y * s, y * c - x * s);
        let long = 2.0 * self.hull.max_distance_to_point(p);
        let (Ok(line), Some(over)) = (Line::new(p, dir), Extent1d::new(-long, long)) else {
            return Ok(None);
        };
        let line = Curve::Line(line);
        let mut odd = [false; 2];
        for Piece {
            curve, over: on, ..
        } in &self.pieces
        {
            stop.check()?;
            budget.charge(1)?;
            let off = |t: f64| (curve.point(t) - p).dot(across);
            let [first, last] = [off(on.min()), off(on.max())];
            if first.abs() <= self.clear || last.abs() <= self.clear {
                return Ok(None);
            }
            let met = match line.meetings(over, curve, *on, self.reach, budget, stop) {
                Ok(met) => met,
                Err(e) => return unread(e).map(|()| None),
            };
            if !met.proved {
                return Ok(None);
            }
            budget.charge((met.meets.len() / RIBS) as u64)?;
            let mut places = Vec::with_capacity(met.meets.len());
            for meeting in &met.meets {
                match *meeting {
                    Meeting::Point { t: [_, t], .. } if on.min() < t && t < on.max() => {
                        places.push(t);
                    }
                    _ => return Ok(None),
                }
            }
            places.sort_by(f64::total_cmp);
            let mut before = first;
            for (i, &t) in places.iter().enumerate() {
                let after = match places.get(i + 1) {
                    None => Some(last),
                    Some(next) => [0.5, 0.25, 0.75]
                        .map(|part| off(t + part * (next - t)))
                        .into_iter()
                        .find(|off| off.abs() > (1.0 + SLACK) * self.reach),
                };
                let Some(after) = after.filter(|after| (*after > 0.0) != (before > 0.0)) else {
                    return Ok(None);
                };
                let ahead = (curve.point(t) - p).dot(dir) > 0.0;
                for (odd, here) in odd.iter_mut().zip([ahead, !ahead]) {
                    *odd ^= here;
                }
                before = after;
            }
            if (before > 0.0) != (last > 0.0) {
                return Ok(None);
            }
        }
        let [ahead, behind] = odd;
        Ok((ahead == behind).then_some(ahead))
    }
}

/// A distance no point of `piece` stands further than off the plane `flat`.
fn off_plane(
    piece: &Piece<'_>,
    flat: &Plane,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, GeomError> {
    stop.check()?;
    let frame = flat.frame();
    let normal = Vec3::from(frame.z());
    let off = |p: Point3| (p - frame.origin()).dot(normal).abs();
    let of = match piece.curve {
        Curve::Line(_) => {
            budget.charge(1)?;
            let ends = [piece.over.min(), piece.over.max()];
            return Ok(ends
                .map(|t| off(piece.curve.point(t)))
                .into_iter()
                .fold(0.0, f64::max));
        }
        Curve::Nurbs(n) => {
            // with weights above zero, and no others are read by a search, it lies in its poles' hull
            budget.charge(1 + (n.points().len() / BLOCK) as u64)?;
            let far = n
                .points()
                .iter()
                .map(|&[x, y, z]| off(Point3::new(x, y, z)));
            return Ok(far.fold(0.0, f64::max));
        }
        Curve::Circle(c) => c.frame(),
        Curve::Ellipse(c) => c.frame(),
        Curve::Parabola(c) => c.frame(),
        Curve::Hyperbola(c) => c.frame(),
        _ => return Ok(f64::INFINITY),
    };
    // flat itself: as far off as its frame's origin, and by its lean as far as it runs from there
    budget.charge(1)?;
    let b = (piece.curve).enclose_over(piece.over.min(), piece.over.max());
    let hull = Extent3d::hull([
        Point3::new(b.x.lo, b.y.lo, b.z.lo),
        Point3::new(b.x.hi, b.y.hi, b.z.hi),
    ]);
    let lean = |axis: Vec3| axis.dot(normal);
    let lean = fmath::hypot(lean(of.x().into()), lean(of.y().into()));
    Ok(hull.map_or(f64::INFINITY, |hull| {
        off(of.origin()) + lean * hull.max_distance_to_point(of.origin())
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Circle, Curve2, Line2};
    use scx_make::{Span, extrude};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment};

    use super::*;

    const TOL: f64 = 5e-6;

    /// The arc of radius 1 about `(2, 1)` from 225 to 315 degrees and the two lines that touch it at its
    /// ends, down to `(2, 1 - sqrt 2)`, as curves with their ranges, all turned by `turn` about the
    /// origin. The arc is a circle's, or a spline's where `net`. The circle's stands `peak` off the
    /// plane, the spline's bows off it by that and ends on the lines.
    fn drop(turn: f64, net: bool, peak: f64) -> [(Curve, Extent1d); 3] {
        let (s, c) = fmath::sin_cos(turn);
        let at = |x: f64, y: f64| Point3::new(x * c - y * s, x * s + y * c, 0.0);
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let ends = [at(2.0 - h, 1.0 - h), at(2.0 + h, 1.0 - h)];
        let tip = at(2.0, 1.0 - 2.0 * h);
        let line = |a: Point3, b: Point3| {
            let line = Line::new(a, b - a).unwrap();
            (
                Curve::Line(line),
                Extent1d::new(0.0, a.distance(b)).unwrap(),
            )
        };
        let arc = if net {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let mut poles = [ends[0], tip, ends[1]].map(|p| [p.x, p.y, p.z]).to_vec();
            poles[1][2] = peak * (1.0 + h) / h;
            let n = NurbsCurve::new(knots, poles, Some(vec![1.0, h, 1.0])).unwrap();
            (Curve::Nurbs(Arc::new(n)), Extent1d::new(0.0, 1.0).unwrap())
        } else {
            let centre = at(2.0, 1.0) + Vec3::Z * peak;
            let frame = Frame::new(centre, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
            let circle = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
            let over = Extent1d::new(0.625 * TAU, 0.875 * TAU).unwrap();
            (Curve::Circle(circle), over)
        };
        [line(tip, ends[0]), arc, line(ends[1], tip)]
    }

    /// Whether `(x, y)` is within the drop: turned with it, in either order of the pieces, on the
    /// plane as its axes stand and turned by a tenth and by 45 degrees, with any of the pieces first and
    /// the plane's normal either way, with the arc off the plane to either side by `peak`. All agree.
    #[track_caller]
    fn in_drop_off(x: f64, y: f64, peak: f64) -> bool {
        let mut said = vec![];
        let on = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let (surface, on) = (Surface::Plane(Plane::new(Frame::WORLD)), Curve2::Line(on));
        for (turn, net) in [0.0, 0.613, 1.0, 2.0, -2.5]
            .into_iter()
            .flat_map(|turn| [(turn, false), (turn, true)])
        {
            let (s, c) = fmath::sin_cos(turn);
            let p = Point3::new(x * c - y * s, x * s + y * c, 0.0);
            for peak in [peak, -peak] {
                let curves = drop(turn, net, peak);
                let piece = |(curve, over)| Piece {
                    curve,
                    over,
                    on: On::Blend(&surface, &on),
                };
                let pieces: Vec<_> = curves.iter().map(|(c, o)| piece((c, *o))).collect();
                let back: Vec<_> = pieces.iter().rev().copied().collect();
                for x_axis in [
                    Vec3::X,
                    Vec3::new(1.0, 0.1, 0.0),
                    Vec3::new(1.0, 1.0, 0.0),
                    Vec3::new(c, s, 0.0),
                ] {
                    for up in [Vec3::Z, -Vec3::Z] {
                        let flat = Plane::new(Frame::new(Point3::ORIGIN, up, x_axis).unwrap());
                        for (pieces, first) in [
                            (&pieces, 0),
                            (&pieces, 1),
                            (&pieces, 2),
                            (&back, 0),
                            (&back, 1),
                            (&back, 2),
                        ] {
                            let mut pieces = pieces.clone();
                            pieces.rotate_left(first);
                            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                            let rim = Rim::new(&pieces, &flat, TOL, &mut budget, &stop).unwrap();
                            said.push(rim.unwrap().holds(p, &mut budget, &stop).unwrap());
                        }
                    }
                }
            }
        }
        assert!(said.iter().all(|s| *s == said[0]), "{x} {y}: {said:?}");
        said[0]
    }

    #[track_caller]
    fn in_drop(x: f64, y: f64) -> bool {
        in_drop_off(x, y, 0.0)
    }

    /// The line along `x` at `y = 0.05` goes over the arc twice above `(2, 0.05)`, which is outside, and
    /// passes under it there where the arc stands off the plane. The outline is read as seen along the normal.
    #[test]
    fn an_arc_off_the_plane_is_crossed_where_it_is_seen_to_be() {
        for peak in [0.0, 4e-6, 6e-6, 8e-6, 9.9e-6, 1e-4] {
            for (x, y) in [
                (2.0, 0.05),
                (2.0, 0.2),
                (1.9, 0.1),
                (1.45, 0.0),
                (2.0, -0.5),
            ] {
                assert!(!in_drop_off(x, y, peak), "{x} {y} {peak:e}");
            }
            for (x, y) in [
                (2.0, -0.05),
                (2.0, -0.2),
                (1.65, 0.0),
                (1.5, 0.12),
                (2.35, 0.0),
            ] {
                assert!(in_drop_off(x, y, peak), "{x} {y} {peak:e}");
            }
        }
    }

    /// No curve of a kind stands further off a plane than is said, and a flat one in it stands off by
    /// rounding only.
    #[test]
    fn how_far_a_piece_stands_off_a_plane_is_covered() {
        let on = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let (surface, on) = (Surface::Plane(Plane::new(Frame::WORLD)), Curve2::Line(on));
        for (curve, over) in drop(0.3, false, 8e-6).iter().chain(&drop(0.3, true, 8e-6)) {
            for (lean, most) in [(0.0, 2e-5), (1e-3, 0.02), (0.7, 10.0)] {
                let up = Vec3::new(lean, -0.4 * lean, 1.0);
                let flat = Plane::new(Frame::new(Point3::ORIGIN, up, Vec3::X).unwrap());
                let piece = Piece {
                    curve,
                    over: *over,
                    on: On::Blend(&surface, &on),
                };
                let said =
                    off_plane(&piece, &flat, &mut Budget::unlimited(), &Stop::new()).unwrap();
                let normal = Vec3::from(flat.frame().z());
                let seen = (0..=100).map(|i| {
                    let t = over.min() + f64::from(i) / 100.0 * over.length();
                    (curve.point(t) - Point3::ORIGIN).dot(normal).abs()
                });
                let seen = seen.fold(0.0, f64::max);
                assert!(
                    seen <= said + 1e-15 && said <= most,
                    "{lean}: {seen:e} {said:e}"
                );
            }
        }
    }

    /// At `y = 0` the line touches the arc at `(2, 0)`, and a little above it goes over the arc
    /// twice within the allowance of one place. The drop is `0.414 - |x - 2|` wide below that.
    #[test]
    fn a_line_that_touches_the_outline_is_not_counted_there() {
        for y in [-1e-4, -6e-6, -1e-6, 0.0, 1e-9, 1e-6, 4e-6, 6e-6, 2e-5, 1e-4] {
            for x in [1.0, 1.45, 1.58, 2.42, 2.55] {
                assert!(!in_drop(x, y), "{x} {y}");
            }
            for x in [1.6, 1.65, 2.35, 2.4] {
                assert!(in_drop(x, y), "{x} {y}");
            }
        }
        assert!(in_drop(2.0, -0.2) && in_drop(2.0, -0.41));
        assert!(!in_drop(2.0, 0.01) && !in_drop(2.0, -0.42));
    }

    /// A place on the outline is not shown to lie within it.
    #[test]
    fn a_place_on_the_outline_is_not_within() {
        assert!(
            !in_drop(2.0, 0.0) && !in_drop(2.0, -1e-6) && !in_drop(1.8, 0.8 - 2.0 * 0.5_f64.sqrt())
        );
        assert!(in_drop(2.0, -1e-5));
    }

    #[test]
    fn an_outline_is_paid_for_and_can_be_stopped() {
        let on = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let (surface, on) = (Surface::Plane(Plane::new(Frame::WORLD)), Curve2::Line(on));
        let flat = Plane::new(Frame::WORLD);
        let curves = drop(0.0, false, 0.0);
        let pieces = curves.each_ref().map(|(curve, over)| Piece {
            curve,
            over: *over,
            on: On::Blend(&surface, &on),
        });
        let asked = |budget: &mut Budget, stop: &Stop| {
            let rim = Rim::new(&pieces, &flat, TOL, budget, stop)?.unwrap();
            rim.holds(Point3::new(1.65, 0.0, 0.0), budget, stop)
        };
        let mut all = Budget::unlimited();
        assert!(asked(&mut all, &Stop::new()).unwrap());
        assert!(asked(&mut Budget::new(all.used()), &Stop::new()).unwrap());
        for short in 0..all.used() {
            let got = asked(&mut Budget::new(short), &Stop::new());
            assert!(
                matches!(got, Err(GeomError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = asked(&mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(GeomError::Stopped)), "{got:?}");
    }

    /// A plate with `holes` rows of four holes through it, one of its vertices, and the top, with all the
    /// holes, and a side that meet there.
    fn holed(rows: usize) -> (Brep, VertexId, [FaceId; 2]) {
        let doc = Document::default();
        let long = 10.0 * (rows + 1) as f64;
        let corners = [(0.0, 0.0), (long, 0.0), (long, 50.0), (0.0, 50.0)];
        let round = |p: &[(f64, f64)]| -> Vec<Segment> {
            let p: Vec<_> = p.iter().map(|&(x, y)| Point2::new(x, y)).collect();
            let next = p.iter().cycle().skip(1);
            (p.iter().zip(next))
                .map(|(a, b)| Segment::line(*a, *b))
                .collect()
        };
        let holes = (0..4 * rows)
            .map(|i| {
                let (x, y) = (10.0 * (i / 4 + 1) as f64, 10.0 * (i % 4 + 1) as f64);
                round(&[(x, y), (x, y + 3.0), (x + 3.0, y + 3.0), (x + 3.0, y)])
            })
            .collect();
        let region = Region::new(round(&corners), holes, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let mut plain = PlainCx::new();
        let body = extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc)).unwrap();
        let body = body.body;
        let corner = Point3::new(0.0, 0.0, 5.0);
        let v = (body.vertices())
            .find(|v| v.point().distance(corner) < 1e-9)
            .unwrap();
        let facing = |to: Vec3| {
            let on = |f: &Face<'_>| f.uses().any(|u| u.edge().ends().contains(&v.id()));
            (body.faces().filter(on))
                .find(|f| outward_at(&body, f.id(), corner).is_some_and(|n| n.dot(to) > 0.5))
                .unwrap()
                .id()
        };
        let faces = [facing(Vec3::Z), facing(-Vec3::X)];
        let v = v.id();
        (body, v, faces)
    }

    /// The edge at a vertex is found among those that end there, however many holes the wall has.
    #[test]
    fn the_edge_beside_a_wall_of_many_holes_is_paid_for_by_the_vertex() {
        let mut paid = vec![];
        for rows in [1, 4, 16] {
            let (body, v, faces) = holed(rows);
            let [top, side] = faces;
            assert_eq!(body.face(top).unwrap().loops().count(), 1 + 4 * rows);
            let asked = |faces: [FaceId; 2], budget: &mut Budget, stop: &Stop| {
                let edges = body.vertex(v).unwrap().edges();
                shared(edges, faces, budget, stop).map(|e| e.map(Edge::id))
            };
            let mut all = Budget::unlimited();
            let truth = body.shared_edges(top, side);
            for faces in [[top, side], [side, top]] {
                all = Budget::unlimited();
                let got = asked(faces, &mut all, &Stop::new()).unwrap();
                assert_eq!(got.as_slice(), &truth[..]);
            }
            let mut exact = Budget::new(all.used());
            assert!(asked(faces, &mut exact, &Stop::new()).unwrap().is_some());
            for short in 0..all.used() {
                let got = asked(faces, &mut Budget::new(short), &Stop::new());
                assert!(
                    matches!(got, Err(GeomError::Exhausted(_))),
                    "{short}: {got:?}"
                );
            }
            // a stop set before the first edge, and as each is handed over
            for after in 0..=3 {
                let stop = Stop::new();
                let mut read = 0;
                if after == 0 {
                    stop.set();
                }
                let edges = body.vertex(v).unwrap().edges().inspect(|_| {
                    read += 1;
                    if read == after {
                        stop.set();
                    }
                });
                let got = shared(edges, faces, &mut Budget::unlimited(), &stop);
                assert!(matches!(got, Err(GeomError::Stopped)), "{after}");
                assert_eq!(read, after);
            }
            paid.push(all.used());
        }
        assert_eq!(paid, [10; 3]);
    }

    /// The whole side is read for a short grant, and a stop, as themselves.
    #[test]
    fn a_side_on_a_wall_of_many_holes_runs_short_and_stops_as_such() {
        let (body, v, [top, side]) = holed(16);
        let to = Point3::new(0.0, 4.0, 5.0);
        let asked = |budget: &mut Budget, stop: &Stop| {
            Side::read(&body, (v, side, top), (to, TOL, TOL), budget, stop).map(|s| s.is_some())
        };
        let mut all = Budget::unlimited();
        assert!(asked(&mut all, &Stop::new()).unwrap());
        assert!(asked(&mut Budget::new(all.used()), &Stop::new()).unwrap());
        for short in 0..all.used() {
            let got = asked(&mut Budget::new(short), &Stop::new());
            assert!(
                matches!(got, Err(GeomError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            asked(&mut Budget::unlimited(), &stop),
            Err(GeomError::Stopped)
        ));
    }
}
