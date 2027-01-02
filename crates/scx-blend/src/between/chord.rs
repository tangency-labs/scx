// Written for solidcorex. Apache-2.0.
//! What of a body lies between the curve a free side is to be and that curve's chord.
//!
//! A curve that leaves the walls slowly is united on its chord, which leaves them at an angle, and
//! bent after ([`profile::bent`](super::profile::bent)). That is right only where the filling on
//! the chord takes in nothing of the body the one on the curve leaves alone. So the region between
//! the two, as high as the filling, is held against the body first: against each face but the
//! sides and the filling's ends, and, for a face that lies in an end, against its edges, since a
//! face or a part of one that lies there would be covered. Wires and lone vertices are held against
//! it too: a union takes away those in the material it adds. Where anything of these is near it the
//! curve is united as it is.

use std::collections::BTreeSet;

use scx_bodyq::{ContactError, curve_contact, faces_contact};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Use};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::Segment;
use scx_surface::{Aim, Bracket, Short};

use super::lid::Work;
use super::profile::{Bow, Free};
use super::wall::{self, Floors, Reach};
use super::{BetweenError, Loose, Place, prism};

/// How many zones the hull of the region may leave out at a corner.
const LEFT_OUT: f64 = 4.0;

/// How many zones from the region nothing may lie: more than its hull leaves out.
const CLEAR: f64 = 6.0;

/// What a filling may meet between a curve and its chord.
struct Others {
    /// The faces but the sides and the filling's ends.
    faces: Vec<FaceId>,
    /// The edges of the faces in its ends, but the sides' own, and the wires.
    edges: Vec<EdgeId>,
    /// The lone vertices.
    points: Vec<Point3>,
}

impl Place<'_> {
    /// Whether each free side is a curve to be united on its chord: nothing of the body lies
    /// between the two.
    pub(super) fn on_chords(
        &self,
        floors: &mut Floors<'_>,
        reach: &Reach,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<[bool; 2], BetweenError> {
        let square = reach.lower.lid.is_none() && reach.upper.lid.is_none();
        let mut out = [false; 2];
        if !square || !self.frees.iter().any(|f| matches!(f, Free::Curve(_))) {
            return Ok(out);
        }
        let body = floors.body();
        let before = budget.uncounted();
        let mut work = Work {
            budget: &mut *budget,
            stop: cx.stop,
        };
        let others = self.others(floors, reach, &mut work);
        cx.scratch
            .note_charged(budget.uncounted().saturating_sub(before));
        let others = others?;
        for (out, free) in out.iter_mut().zip(&self.frees) {
            if let Free::Curve(bow) = free {
                *out = self.is_clear(body, (bow, reach), &others, budget, cx)?;
            }
        }
        Ok(out)
    }

    /// Every face and edge the filling may meet beside its walls.
    fn others(
        &self,
        floors: &mut Floors<'_>,
        reach: &Reach,
        work: &mut Work<'_>,
    ) -> Result<Others, BetweenError> {
        let body = floors.body();
        let zone = body.resolution().zone().mm();
        let ends = [&reach.lower, &reach.upper];
        let mut own = BTreeSet::new();
        for side in self.sides {
            wall::outlines_paid(body, side, work.budget, work.stop)?;
            let uses = side
                .iter()
                .filter_map(|&f| body.face(f))
                .flat_map(Face::uses);
            own.extend(uses.map(|u| u.edge().id()));
        }
        let mut faces = Vec::new();
        let mut edges = BTreeSet::new();
        for f in work.faces(body)? {
            if self.sides.iter().any(|s| s.binary_search(&f).is_ok()) {
                continue;
            }
            let Some(face) = body.face(f) else { continue };
            let start = face.uses().next().map(|u| u.edge().start().point());
            let height = start.map(|p| self.seat.height(p));
            let at_end =
                height.is_some_and(|h| ends.iter().any(|end| (h - end.height).abs() <= zone));
            let past = height.is_some_and(|h| h < reach.lower.height || h > reach.upper.height);
            work.pay(
                1 + ends
                    .iter()
                    .map(|l| (l.on.len() + l.drawn_in.len()) as u64)
                    .sum::<u64>(),
            )?;
            let level = ends.iter().any(|l| l.on.contains(&f))
                || (at_end || past) && floors.level(f, work)?.is_some();
            if level {
                if at_end {
                    wall::outlines_paid(body, &[f], work.budget, work.stop)?;
                    let all = face.uses().map(|u| u.edge().id());
                    edges.extend(all.filter(|e| !own.contains(e)));
                }
            } else if !ends.iter().any(|l| l.drawn_in.contains(&f)) {
                // one drawn in stands past the end
                faces.push(f);
            }
        }
        // what no face bounds
        let loose = Loose::of(body, work)?;
        work.pay((loose.wires.len() + loose.vertices.len()) as u64)?;
        edges.extend(loose.wires);
        let points = loose.vertices.iter().filter_map(|&v| body.vertex(v));
        let points = points.map(scx_brep::Vertex::point).collect();
        Ok(Others {
            faces,
            edges: edges.into_iter().collect(),
            points,
        })
    }

    /// Whether none of `others` comes near the region between `bow` and its chord, as high as
    /// `reach`.
    fn is_clear(
        &self,
        body: &Brep,
        (bow, reach): (&Bow, &Reach),
        others: &Others,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, BetweenError> {
        let zone = body.resolution().zone().mm();
        let corners = bow.hull(LEFT_OUT * zone);
        if corners.len() < 3 {
            // too thin to be told from the chord
            return Ok(false);
        }
        let heights = [reach.lower.height, reach.upper.height];
        let next = corners.iter().cycle().skip(1);
        let outline = corners.iter().zip(next).map(|(p, q)| Segment::line(*p, *q));
        let made = prism(&self.seat, outline.collect(), heights, budget, cx)?;
        let region: Vec<FaceId> = made.body.faces().map(Face::id).collect();
        let before = budget.uncounted();
        let mut work = Work {
            budget: &mut *budget,
            stop: cx.stop,
        };
        let clear = self.keeps_off(
            body,
            (&made.body, &region),
            (&corners, heights),
            others,
            &mut work,
        );
        cx.scratch
            .note_charged(budget.uncounted().saturating_sub(before));
        clear
    }

    /// Whether `others` of `body` keep off the `region`, the faces of a prism over `corners` between
    /// the `heights`.
    fn keeps_off(
        &self,
        body: &Brep,
        (prism, region): (&Brep, &[FaceId]),
        (corners, heights): (&[Point2], [f64; 2]),
        others: &Others,
        work: &mut Work<'_>,
    ) -> Result<bool, BetweenError> {
        let zone = body.resolution().zone().mm();
        let aim = Aim::Decide {
            allowance: CLEAR * zone,
            width: zone,
        };
        let far = |gap: Bracket| gap.exceeds(CLEAR * zone) == Some(true);
        // how far past one of the region's sides or ends a point lies, the most of them all: below
        // zero in it, and never more than its distance from the region
        let past = |point: Point3| {
            let h = self.seat.height(point);
            let from = point - self.seat.origin;
            let at = Point2::new(from.dot(self.seat.x), from.dot(self.seat.y));
            let next = corners.iter().cycle().skip(1);
            let sides = corners.iter().zip(next).map(|(p, q)| {
                let along = *q - *p;
                -along.cross(at - *p) / along.length()
            });
            let [low, high] = heights;
            sides.fold((low - h).max(h - high), f64::max)
        };
        let each = 1 + corners.len() as u64;
        for &point in &others.points {
            work.pay(each)?;
            if past(point) <= CLEAR * zone {
                return Ok(false);
            }
        }
        for &id in &others.edges {
            work.pay(each)?;
            let Some(edge) = body.edge(id) else { continue };
            // a wire that touches no side of the region may lie in it whole
            let fin = edge.fins().next();
            if fin.is_none() && past(edge.start().point()) <= CLEAR * zone {
                return Ok(false);
            }
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let over =
                Extent1d::new(interval.min(), interval.max()).ok_or(BetweenError::Definition)?;
            let near = curve_contact(curve, over, prism, region, &[], aim, work.budget, work.stop);
            let gap = match near {
                Ok(near) => near.gap,
                Err(ContactError::Short {
                    reached,
                    why: Short::Precision,
                }) => reached.gap,
                Err(e) => {
                    let of = fin.map(|f| f.face).or_else(|| region.first().copied());
                    let e = BetweenError::contact(&e, of.ok_or(BetweenError::NoFaces)?);
                    return match e {
                        // no face names a wire, and one not told to be far may be near
                        BetweenError::Clearance(_) if fin.is_none() => Ok(false),
                        e => Err(e),
                    };
                }
            };
            if !far(gap) {
                return Ok(false);
            }
        }
        if others.faces.is_empty() {
            return Ok(true);
        }
        // one that touches no side of the region may lie in it whole
        for &id in &others.faces {
            work.pay(each)?;
            let Some(face) = body.face(id) else { continue };
            let point = if let Some(edge) = face.uses().next().map(Use::edge) {
                edge.start().point()
            } else {
                let Some(over) = face.uv_box() else {
                    return Ok(false);
                };
                let (u, v) = (over.x_interval(), over.y_interval());
                face.surface().point(Point2::new(u.mid(), v.mid()))
            };
            if past(point) <= 0.0 {
                return Ok(false);
            }
        }
        let near = faces_contact(
            prism,
            region,
            body,
            &others.faces,
            aim,
            work.budget,
            work.stop,
        );
        match near {
            Ok(near) => Ok(far(near.gap)),
            Err(ContactError::Short {
                reached,
                why: Short::Precision,
            }) => Ok(far(reached.gap)),
            Err(e) => {
                let face = others.faces.first().copied().ok_or(BetweenError::NoFaces)?;
                Err(BetweenError::clearance(&e, face))
            }
        }
    }
}
