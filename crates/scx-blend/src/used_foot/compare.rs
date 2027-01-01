// Written for solidcorex. Apache-2.0.
//! Whether the body the route makes of a mouth ([`super::steps`]) is what the mouth's chamfers leave of the
//! part: told by the same mouth in a part with nothing else in it.
//!
//! The plain part is the stock behind the planes over the walls and the sides the floor's rim lies on, with
//! the mouth cut out of it. Chamfered by itself it says what the chamfers take, the `cut`. The part should lose
//! what it has within the cut, all of it and nothing else. The result is a piece of the part, for each step only
//! takes away, so two readings tell: nothing of the result lies within the cut (stock left standing), and the
//! part's volume less the result's is that of the part within the cut (stock taken beside it).
//!
//! A part whose mouth no such plain part has (a side that is neither flat nor a cylinder round the part, tops at
//! two heights) is not told apart from one the route builds wrong: the ordinary blend answers for both.

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Event};
use scx_brep::{Brep, EdgeId};
use scx_make::Span;
use scx_mass::{Estimate, MassError, RelAccuracy};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Surface, same_surface};

use super::{Mouth, SINK, flat_out, read, step, steps, through};
use crate::balance::{noted, on_balance};
use crate::carry_on::{failed, stopped};
use crate::insert::InsertError;
use crate::opposite::pay;
use crate::past_opening::{edge_middle, edges_beside};
use crate::{BlendAsk, BlendOptions};

/// A solid the plain part's stock is cut to.
enum Bound {
    /// Behind the plane through the point, by its normal out of the part.
    Flat(Point3, Vec3),
    /// Within the cylinder about the frame's axis, of this radius. The frame's x axis, where the cylinder's seam is, is
    /// turned away from the mouth.
    Round(Frame, f64),
}

impl Mouth {
    /// Whether `made`, the route's body for `ask` on `body`, is what the mouth's chamfers leave of it (module
    /// docs); false also where no reading tells.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop, or a defect of a step.
    pub(super) fn is_what_the_cut_leaves(
        &self,
        body: &Brep,
        made: &Brep,
        ask: &BlendAsk,
        opts: &BlendOptions,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        cx.trace.event(Event::Phase("mouth.plain"));
        let Some(cut) = self.cut(body, ask, opts, left, cx)? else {
            return Ok(false);
        };
        cx.trace.event(Event::Phase("mouth.compare"));
        let Some(over) = cut.bounding_box() else {
            return Ok(false);
        };
        // no skin of the cut as thick as the resolution all round is told from none
        let d = over.max() - over.min();
        let skin = cx.doc.resolution().zone().mm() * 2.0 * (d.x * d.y + d.y * d.z + d.z * d.x);
        let Some(standing) = self.booled(made, &cut, BooleanOp::Intersect, left, cx)? else {
            return Ok(false);
        };
        let Some(gone) = self.booled(body, &cut, BooleanOp::Intersect, left, cx)? else {
            return Ok(false);
        };
        let mut sum = 0.0;
        for (b, sign) in [(body, 1.0), (made, -1.0), (&gone.body, -1.0)] {
            let Some(v) = volume_within(b, skin, left, cx)? else {
                return Ok(false);
            };
            sum += sign * v;
        }
        let standing = volume_within(&standing.body, skin, left, cx)?;
        Ok(sum.abs() <= skin && standing.is_some_and(|v| v <= skin))
    }

    /// What the chamfers of `ask` take of the plain part (module docs); `None` where it is not made.
    fn cut(
        &self,
        body: &Brep,
        ask: &BlendAsk,
        opts: &BlendOptions,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        let Some(over) = body.bounding_box() else {
            return Ok(None);
        };
        let Some(bounds) = noted(left, cx, |left, cx| self.stock(body, &over, left, cx))? else {
            return Ok(None);
        };
        let corners = over.corners();
        let reach = corners.map(|p| (p - self.floor.origin()).length());
        let far = reach.into_iter().fold(0.0, f64::max) + SINK * self.size;
        let deep = (SINK + 1.0) * self.size;
        let Some(mut plain) = self.square(&self.floor, far, [-deep, far], left, cx)? else {
            return Ok(None);
        };
        for bound in bounds {
            let (tool, how) = match bound {
                Bound::Flat(at, out) => {
                    let Some(frame) = Frame::toward_first(at, out, &[Vec3::X, Vec3::Y]) else {
                        return Ok(None);
                    };
                    let tool = self.square(&frame, 4.0 * far, [0.0, 4.0 * far], left, cx)?;
                    (tool, BooleanOp::Subtract)
                }
                Bound::Round(axis, r) => {
                    let foot = axis.origin() - axis.z().as_vec() * (4.0 * far);
                    let Some(foot) = Frame::new(foot, axis.z().as_vec(), axis.x().as_vec()) else {
                        return Ok(None);
                    };
                    let (r, high) = (Length::from_mm(r), Length::from_mm(8.0 * far));
                    let make = |cx: &mut Cx<'_>| scx_make::cylinder(&foot, r, high, cx);
                    let tool = match on_balance(left, cx, make, |_| 0)? {
                        Ok(made) => Some(made.body),
                        Err(e) => failed(e, self.named, cx).map(|()| None)?,
                    };
                    (tool, BooleanOp::Intersect)
                }
            };
            let Some(tool) = tool else { return Ok(None) };
            let Some(less) = self.booled(&plain, &tool, how, left, cx)? else {
                return Ok(None);
            };
            plain = less.body;
        }
        let open = vec![0.0; self.walls.len()];
        let Some(slot) = self.under(&open, [0.0, 2.0 * far], 4.0 * far, left, cx)? else {
            return Ok(None);
        };
        let Some(plain) = self.booled(&plain, &slot, BooleanOp::Subtract, left, cx)? else {
            return Ok(None);
        };
        let plain = plain.body;
        // the picks on it: where one is divided on the part it may be whole here
        let mut picks: BTreeSet<EdgeId> = BTreeSet::new();
        let beside = on_balance(left, cx, |cx| edges_beside(&plain, cx), |_| 0)??;
        for &e in &ask.edges {
            match through((&plain, &beside), body, e, left, cx)? {
                Some(there) if !there.is_empty() => picks.extend(there),
                _ => return Ok(None),
            }
        }
        let ask = [BlendAsk {
            edges: picks.into_iter().collect(),
            ..ask.clone()
        }];
        let made = match noted(left, cx, |left, cx| read(&plain, &ask, opts, left, cx))? {
            Some(m) => steps(&plain, &ask, opts, &m, left, cx)?.map(|(b, ..)| b),
            // the part's own top ends within the chamfer, the plain one's does not
            None => step(&plain, self.named, &ask[0], opts, left, cx)?.map(|b| b.done.body),
        };
        let Some(made) = made else { return Ok(None) };
        let cut = self.booled(&plain, &made, BooleanOp::Subtract, left, cx)?;
        Ok(cut.map(|c| c.body))
    }

    /// What the plain part's stock is cut to: the faces over the walls and those the floor's rim lies on, each
    /// surface once; `None` where one is neither flat nor a cylinder round the part.
    fn stock(
        &self,
        body: &Brep,
        over: &Extent3d,
        left: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec<Bound>>, InsertError> {
        let res = body.resolution();
        let mut seen: Vec<&Surface> = Vec::new();
        let mut bounds = Vec::new();
        for &(e, f) in self.tops.iter().chain(&self.rim) {
            pay(left, cx.stop, 1 + seen.len())?;
            let (Some(face), Some(at)) = (body.face(f), edge_middle(body, e)) else {
                return Ok(None);
            };
            let surface = face.surface();
            if seen.iter().any(|s| same_surface(s, surface, over, res)) {
                continue;
            }
            seen.push(surface);
            bounds.push(match surface {
                Surface::Plane(_) => {
                    let Some(out) = flat_out(body, f, at) else {
                        return Ok(None);
                    };
                    Bound::Flat(at, out)
                }
                Surface::Cylinder(c) => {
                    let (z, r) = (c.frame().z().as_vec(), at - c.frame().origin());
                    let out = crate::cliff::outward_at(body, f, at);
                    let away = z * r.dot(z) - r;
                    if out.is_none_or(|out| out.dot(away) >= 0.0) {
                        return Ok(None);
                    }
                    let Some(axis) = Frame::new(c.frame().origin(), z, away) else {
                        return Ok(None);
                    };
                    Bound::Round(axis, c.radius().mm())
                }
                _ => return Ok(None),
            });
        }
        Ok(Some(bounds))
    }

    /// The square block about `frame`'s z axis, `half` to each side, over the heights `span`; `None` where it is
    /// not made.
    fn square(
        &self,
        frame: &Frame,
        half: f64,
        span: [f64; 2],
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        let at = [[-half, -half], [half, -half], [half, half], [-half, half]];
        self.prism(frame, &at, span, left, cx)
    }

    /// The prism on the outline `at` in `frame`'s plane over the heights `span`; `None` where it is not made.
    pub(super) fn prism(
        &self,
        frame: &Frame,
        at: &[[f64; 2]],
        [low, high]: [f64; 2],
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        let corner = |p: &[f64; 2]| Point2::new(p[0], p[1]);
        let sides = at.iter().zip(at.iter().cycle().skip(1));
        let sides = sides.map(|(p, q)| Segment::line(corner(p), corner(q)));
        let Ok(region) = Region::new(sides.collect(), Vec::new(), cx.doc.resolution()) else {
            return Ok(None);
        };
        let span = Span::new(Length::from_mm(low), Length::from_mm(high));
        let make = |cx: &mut Cx<'_>| scx_make::extrude(&region, frame, span, cx);
        // the maker charges the scratch itself
        match on_balance(left, cx, make, |_| 0)? {
            Ok(made) => Ok(Some(made.body)),
            Err(e) => failed(e, self.named, cx).map(|()| None),
        }
    }
}

/// The volume of `b` to an eighth of `off`; `None` where it is not read to that.
fn volume_within(
    b: &Brep,
    off: f64,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    if b.faces().next().is_none() {
        return Ok(Some(0.0));
    }
    let Some(over) = b.bounding_box() else {
        return Ok(None);
    };
    let d = over.max() - over.min();
    let Ok(to) = RelAccuracy::new((0.125 * off / (d.x * d.y * d.z)).clamp(1e-13, 1e-3)) else {
        return Ok(None);
    };
    let read: Result<Estimate, MassError> = noted(left, cx, |left, cx| {
        scx_mass::volume(b, to, cx.scratch, left, cx.stop)
    });
    match read {
        Ok(v) => Ok((v.error <= 0.25 * off).then_some(v.value)),
        Err(e) => match e.kind() {
            kind @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => Err(stopped(kind, cx)),
            _ => Ok(None),
        },
    }
}
