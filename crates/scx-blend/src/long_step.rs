// Written for solidcorex. Apache-2.0.
//! The round at the foot of a step that is longer than what it stands on (rows `PF11899`,
//! `PF11205`): a ball too large for what is flat of the step's wall rolls over onto the round along
//! the step's top ([`crate::tangent_roll`]), and at an end where the step runs on past the plate the foot's vertex has
//! four edges: the plate's own, the foot, and two of the step's underside.
//!
//! The routed path ends a round at a vertex of three edges. Here the fill is built whole instead, as
//! the edge roll builds its own ([`crate::on_edge`]): its section, `P W` along the floor, the ball's arc `W K`,
//! `K N` along the top round and `N P` down the wall, is extruded along the foot and joined to the body by one
//! Boolean.
//!
//! | point | what it is, in the section square to the foot |
//! |---|---|
//! | `P` | the foot |
//! | `C` | the ball's centre, `r` over the floor and `r + R` from the axis `A` of the top round, whose radius is `R` |
//! | `W` | the ball's foot on the floor, square below `C` |
//! | `K` | where the ball touches the top round, on `A C` |
//! | `N` | where the wall runs smoothly into the top round, square below `A` |
//!
//! A ball exactly as large as the flat touches the wall along its far edge: `K` is `N`, and the section is
//! `P W K`. The routed path refuses that one size too.
//!
//! **Ends.** The fill ends where the floor does: on the plane, among the faces at the foot's vertex, that
//! crosses the foot. The step's underside holds the foot's direction and ends nothing. A vertex where no plane or
//! more than one crosses is left to the routed path.
//!
//! **Taken** only where the plan is this one round, one of its ends has more than three edges, and the
//! floor, the wall and the top round it rolled onto are whole beside the fill: no other edge of theirs reaches into it. So
//! no hole is filled unseen; and the union may reach these three faces and the ends' alone, or the plan is left
//! to the routed path, whose answer is unchanged.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Blend, Section};

use crate::balance::Share;
use crate::flat::{Halt, read_as, trims_paid};
use crate::on_edge::{
    Band, EndCut, curve_numbers, cut_ends, edges_paid, end_cut, faces_of, only_read, read_at,
    refused, straight, swept_past, walk,
};
use crate::{BlendAsk, InsertError, MadeBlend, MadeCorner, MadeFace, Plan};

type Built = (Brep, Changes, Vec<MadeFace>, Vec<MadeCorner>);

/// The fill as read off the body.
struct Fill {
    edge: EdgeId,
    ask: usize,
    blend: Blend,
    /// The section's plane at the foot's start, `z` along the foot, `x` into the floor.
    frame: Frame,
    length: f64,
    /// `P`, `W`, `K`, `N`, and the centres of the two arcs, `C` and `A`.
    at: [Point2; 4],
    centres: [Point2; 2],
    /// The faces the union may reach.
    reach: BTreeSet<FaceId>,
    /// The ends not square to the foot, and how far past it the section is swept for them.
    cuts: Vec<(EndCut, f64)>,
    past: f64,
}

/// The round of `plan` at such a foot, built whole; `None` leaves the plan to the routed path.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Built>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let promotes = cx.promotes();
    let Some(fill) = read(body, plan, asks, tol, promotes, budget, cx.stop)? else {
        return Ok(None);
    };
    fill.build(body, budget, cx)
}

fn read(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Fill>, Halt> {
    let ([chain], true) = (plan.chains(), plan.overflows().is_empty()) else {
        return Ok(None);
    };
    let [link] = chain.chain().links() else {
        return Ok(None);
    };
    let Ok(e) = link.one() else {
        return Ok(None);
    };
    let rolled = match plan.rolled_over() {
        [one] if one.edge == e => Some(*one),
        [] => None,
        _ => return Ok(None),
    };
    let Some(ask) = asks.get(chain.ask()) else {
        return Ok(None);
    };
    let (Some(r), Section::Circle, Some(ed)) = (ask.size.radius(), ask.section, body.edge(e))
    else {
        return Ok(None);
    };
    let Some(blend) = chain
        .trace()
        .filter(|t| t.runs().len() == 1)
        .and_then(|t| t.runs().iter().find(|run| run.covers(e)))
        .map(|run| run.blend().clone())
    else {
        return Ok(None);
    };
    // only where an end is no vertex of three edges: the routed path has the others
    // perf: PF11899: every lone round pays one step here, for four edges at each of its two vertices at most
    walk(1, budget, stop)?;
    let ends = [ed.start(), ed.end()];
    if ends.iter().all(|v| v.edges().take(4).count() < 4) {
        return Ok(None);
    }
    let mut across: Vec<BTreeSet<FaceId>> = Vec::new();
    for v in ends {
        let mut faces = BTreeSet::new();
        for x in v.edges() {
            walk(1, budget, stop)?;
            faces.extend(faces_of(body, x.id()));
        }
        across.push(faces);
    }
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = ed.shape()
    else {
        return Ok(None);
    };
    // what the reads below take of a net's trims, at the foot's vertices the two faces of the foot among them; the
    // edges about a vertex are the body's own index, read when the plan was made
    for g in across.iter().flatten() {
        trims_paid(body, *g, budget, stop)?;
    }
    let Some(rd) = read_at(body, e, interval.min(), budget, stop)? else {
        return Ok(None);
    };
    let planes_of = |f: FaceId, budget: &mut Budget| -> Result<bool, Halt> {
        let net = matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Nurbs(_))
        );
        let read = read_as(body, f, tol, budget, stop)?;
        Ok((promotes || !net) && matches!(read, Some(Surface::Plane(_))))
    };
    if !planes_of(rd.faces[0], budget)? || !planes_of(rd.faces[1], budget)? {
        return Ok(None);
    }
    let Some(du) = line.direction().normalized().map(|d| *d) else {
        return Ok(None);
    };
    let square = |v: Vec3| (v - du * v.dot(du)).normalized().map(|v| *v);
    let p3 = ed.start().point();
    let length = (ed.end().point() - p3).dot(du);
    if length.is_nan() || length <= tol {
        return Ok(None);
    }
    let (Some(a), Some(b)) = (square(rd.into[0]), square(rd.into[1])) else {
        return Ok(None);
    };
    let sides = [(rd.faces[0], a), (rd.faces[1], b)];
    // which face is the wall, its far edge, and the round beyond that the ball rolled over onto
    let (wall, far, top) = if let Some(x) = rolled {
        let net = matches!(
            body.face(x.onto).map(scx_brep::Face::surface),
            Some(Surface::Nurbs(_))
        );
        trims_paid(body, x.onto, budget, stop)?;
        let Some(Surface::Cylinder(round)) = read_as(body, x.onto, tol, budget, stop)? else {
            return Ok(None);
        };
        let axis: Vec3 = round.frame().z().into();
        if (net && !promotes) || axis.cross(du).length() * length > tol {
            return Ok(None);
        }
        (x.off, x.far, Some((x.onto, round)))
    } else {
        // as high as its flat: the ball touches the wall along its far edge
        let reach = fmath::tan(0.5 * fmath::acos(a.dot(b).clamp(-1.0, 1.0)));
        let Some((wall, far)) = flush(body, e, p3, du, sides, r.mm() / reach, tol, budget, stop)?
        else {
            return Ok(None);
        };
        (wall, far, None)
    };
    let ((floor, k), m) = match sides {
        [low, (f, m)] if f == wall => (low, m),
        [(f, m), low] if f == wall => (low, m),
        _ => return Ok(None),
    };
    let Some(frame) = Frame::new(p3, du, k) else {
        return Ok(None);
    };
    let beyond = top
        .as_ref()
        .map(|(_, c)| (c.frame().origin(), c.radius().mm()));
    let Some(section) = Contacts::of(&frame, m, beyond, r.mm(), tol) else {
        return Ok(None);
    };
    let Contacts { at, centres, up } = section;
    // the ends: the one plane at each vertex that crosses the foot
    let mut cuts: Vec<(EndCut, f64)> = Vec::new();
    let mut planes = Vec::new();
    let mut reach = BTreeSet::from([floor, wall]);
    // the round along the top, whose edge on the wall the union parts at the fill's ends
    reach.extend(faces_of(body, far));
    for (v, faces) in [ed.start(), ed.end()].into_iter().zip(across) {
        let mut found = None;
        for g in faces {
            if [floor, wall].contains(&g) {
                continue;
            }
            let cut = end_cut(body, g, v.point(), line, tol, promotes, budget, stop)?;
            let Some((cut, n)) = cut.and_then(|c| match &c.by {
                Surface::Plane(p) => {
                    let n: Vec3 = p.frame().z().into();
                    Some((c, n))
                }
                _ => None,
            }) else {
                return Ok(None);
            };
            // a plane along the foot ends nothing
            if n.dot(du).abs() * length <= tol {
                continue;
            }
            if found.replace((g, cut, n)).is_some() {
                return Ok(None);
            }
        }
        let Some((g, cut, n)) = found else {
            return Ok(None);
        };
        reach.insert(g);
        planes.push((v.point(), n));
        cuts.push((cut, (v.point() - p3).dot(du)));
    }
    let [a, b] = planes[..] else {
        return Ok(None);
    };
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let lift = |q: Point2| x * q.x + y * q.y;
    let [_, w, contact, n] = at;
    let pairs = [[w, contact], [w, n]].map(|q| q.map(lift));
    let mut past = 0.0_f64;
    if cuts
        .iter()
        .all(|(c, _)| pairs.iter().all(|v| c.square(du, *v, tol)))
    {
        cuts.clear();
    }
    for v in pairs {
        let Some(s) = swept_past(&cuts, du, v, tol) else {
            return Ok(None);
        };
        past = past.max(s.past);
    }
    // the three faces whole beside the fill
    let band = |into: Vec3| Band {
        o: p3,
        du,
        into,
        ends: [a, b],
    };
    let none = BTreeSet::new();
    let whole = |s: Option<bool>| s == Some(true);
    let wide = |q: Point2| (q.x * q.x + q.y * q.y).sqrt();
    let smooth = BTreeSet::from([far]);
    if !whole(band(k).is_own(body, (e, floor), wide(w), &none, tol, budget, stop)?)
        || !whole(band(m).is_own(body, (e, wall), wide(n), &smooth, tol, budget, stop)?)
    {
        return Ok(None);
    }
    let over = [-past, length + past];
    let sides = [(lift(up[0]), n), (lift(up[1]), contact)];
    if let Some((top, _)) = top {
        for g in edges_paid(body, top, budget, stop)? {
            walk(1, budget, stop)?;
            let sides = sides.map(|(d, q)| (d, p3 + lift(q)));
            if g != far && !clear_of(body, g, p3, du, over, sides, tol, budget, stop)? {
                return Ok(None);
            }
        }
    }
    Ok(Some(Fill {
        edge: e,
        ask: chain.ask(),
        blend,
        frame,
        length,
        at,
        centres,
        reach,
        cuts,
        past,
    }))
}

/// The face of the foot `e` among `sides`, each with the way into it, that ends `high` from the foot to within
/// `tol`, and the edge along the foot it ends on; the first that does.
#[allow(clippy::too_many_arguments)]
fn flush(
    body: &Brep,
    e: EdgeId,
    o: Point3,
    du: Vec3,
    sides: [(FaceId, Vec3); 2],
    high: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, EdgeId)>, Halt> {
    for (f, into) in sides {
        for x in edges_paid(body, f, budget, stop)? {
            if x == e || straight(body, x, tol, budget, stop)?.is_none() {
                continue;
            }
            let Some(edge) = body.edge(x) else {
                continue;
            };
            let ends = [edge.start().point(), edge.end().point()].map(|q| q - o);
            if ends.iter().all(|q| (q.dot(into) - high).abs() <= tol)
                && (ends[1] - ends[0]).dot(du).abs() > tol
            {
                return Ok(Some((f, x)));
            }
        }
    }
    Ok(None)
}

/// Whether edge `g` of the top round keeps off the strip of it the fill lies on: its whole box, or its two
/// ends where it is a line, or a circle about the round's own axis, past one of the strip's sides. Those are
/// the ends `over` along the foot and, up the round, the lines `up` at a point each, the first where the strip starts and
/// the second where it ends: the round turns less than half way between, so a point of it past
/// the square to it at a side is off the strip there.
///
/// # Errors
///
/// [`Halt`] where the budget runs out, a unit a stored knot and pole of a curve whose box is read, or the call is
/// stopped.
#[allow(clippy::too_many_arguments)]
fn clear_of(
    body: &Brep,
    g: EdgeId,
    o: Point3,
    du: Vec3,
    [from, to]: [f64; 2],
    [(low, start), (high, end)]: [(Vec3, Point3); 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(edge) = body.edge(g) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(true);
    };
    let ends = [edge.start().point(), edge.end().point()];
    let is_line = matches!(curve, Curve::Line(_));
    let level = is_line
        || matches!(curve, Curve::Circle(c) if {
            let z: Vec3 = c.frame().z().into();
            z.cross(du).length() * c.radius().mm() <= tol
        });
    // one box for the three sides
    let whole = if is_line {
        None
    } else {
        walk(1 + curve_numbers(edge.shape()), budget, stop)?;
        edge.bounding_box()
    };
    let range = |o: Point3, d: Vec3, by_ends: bool| {
        if by_ends {
            let [a, b] = ends.map(|q| (q - o).dot(d));
            Some([a.min(b), a.max(b)])
        } else {
            whole.map(|b| b.span_along(o, d))
        }
    };
    let (Some(along), Some(before), Some(after)) = (
        range(o, du, level),
        range(start, low, is_line),
        range(end, high, is_line),
    ) else {
        return Ok(false);
    };
    Ok(along[1] <= from + tol || along[0] >= to - tol || before[1] <= tol || after[0] >= -tol)
}

/// The section's points (module docs).
#[derive(Debug)]
struct Contacts {
    /// `P`, `W`, `K`, `N`.
    at: [Point2; 4],
    /// `C`, `A`.
    centres: [Point2; 2],
    /// The way up the round at `N` and at `K`.
    up: [Point2; 2],
}

impl Contacts {
    /// In `frame`, `x` along the floor from the foot and `m` up the wall, beside the round `beyond` the wall, by a point
    /// of its axis and its radius: the points of a ball of radius `r`. `None` where the wall does not run smoothly
    /// into that round, or the ball does not touch it past there. With no such round the ball touches the wall,
    /// `K` is `N`, and `A` is read by nothing.
    fn of(frame: &Frame, m: Vec3, beyond: Option<(Point3, f64)>, r: f64, tol: f64) -> Option<Self> {
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let flat = |v: Vec3| Point2::new(v.dot(x), v.dot(y));
        let m = flat(m);
        let high = r * m.y.signum();
        let p = Point2::new(0.0, 0.0);
        let Some((axis, big)) = beyond else {
            let s = r * (1.0 + m.x) / m.y.abs();
            let n = Point2::new(m.x * s, m.y * s);
            return s.is_finite().then(|| Self {
                at: [p, Point2::new(s, 0.0), n, n],
                centres: [Point2::new(s, high), n],
                up: [m, m],
            });
        };
        let a = flat(axis - frame.origin());
        let up = a.x * m.x + a.y * m.y;
        let n = Point2::new(m.x * up, m.y * up);
        let off = fmath::hypot(a.x - n.x, a.y - n.y);
        if up <= tol || (off - big).abs() > tol {
            return None;
        }
        let rise = high - a.y;
        let along = (r + big) * (r + big) - rise * rise;
        if along <= 0.0 {
            return None;
        }
        let c = Point2::new(a.x + along.sqrt(), high);
        let s = big / (r + big);
        let to = Point2::new((c.x - a.x) * s, (c.y - a.y) * s);
        let k = Point2::new(a.x + to.x, a.y + to.y);
        if (k.x - n.x) * m.x + (k.y - n.y) * m.y <= tol || c.x <= tol {
            return None;
        }
        // square to `A K`, on the side the wall goes
        let t = Point2::new(-to.y / big, to.x / big);
        let t = if t.x * m.x + t.y * m.y < 0.0 {
            Point2::new(-t.x, -t.y)
        } else {
            t
        };
        Some(Self {
            at: [p, Point2::new(c.x, 0.0), k, n],
            centres: [c, a],
            up: [m, t],
        })
    }
}

impl Fill {
    /// The section's region, counter-clockwise.
    fn section(&self, res: scx_num::units::Resolution) -> Option<Region> {
        let [p, w, k, n] = self.at;
        let [c, a] = self.centres;
        let arc = |o: Point2, from: Point2, to: Point2| {
            let turn = (from.x - o.x) * (to.y - o.y) - (from.y - o.y) * (to.x - o.x);
            let sense = if turn > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(o, from, to, sense)
        };
        // no arc along the top round where the ball touches the wall
        let over = k != n;
        let segs: Vec<Segment> = if w.x * n.y - w.y * n.x > 0.0 {
            [Segment::line(p, w), arc(c, w, k)]
                .into_iter()
                .chain(over.then(|| arc(a, k, n)))
                .chain([Segment::line(n, p)])
                .collect()
        } else {
            [Segment::line(p, n)]
                .into_iter()
                .chain(over.then(|| arc(a, n, k)))
                .chain([arc(c, k, w), Segment::line(w, p)])
                .collect()
        };
        Region::new(segs, Vec::new(), res).ok()
    }

    /// The body with the fill joined to it.
    ///
    /// perf: one extrude and one Boolean, and a split for each end not square to the foot.
    fn build(
        self,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Built>, InsertError> {
        let Some(section) = self.section(cx.doc.resolution()) else {
            return Ok(None);
        };
        let to = [-self.past, self.length + self.past];
        let span = Span {
            start: Length::from_mm(to[0]),
            end: Length::from_mm(to[1]),
        };
        let swept = Share::One.run(
            budget,
            cx,
            |cx| extrude(&section, &self.frame, span, cx),
            |_| 0,
        )?;
        let mut fill = match swept {
            Ok(m) => m.body,
            Err(e) => return refused(e.kind(), cx),
        };
        if !self.cuts.is_empty() {
            let (o, du): (Point3, Vec3) = (self.frame.origin(), self.frame.z().into());
            let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
            // a point near the foot, half way along: on no arc
            let [_, w, _, n] = self.at;
            let inside =
                o + x * (0.1 * (w.x + n.x)) + y * (0.1 * (w.y + n.y)) + du * (0.5 * self.length);
            let caps = to.map(|z| (o + du * z, du));
            let cuts = self.cuts.iter().map(|(c, _)| c);
            let Some(cut) = cut_ends(fill, cuts, inside, &caps, Share::One, budget, cx)? else {
                return Ok(None);
            };
            fill = cut;
        }
        let [c, _] = self.centres;
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        let centre = self.frame.origin() + x * c.x + y * c.y;
        let du: Vec3 = self.frame.z().into();
        let tol = cx.doc.resolution().approx().mm();
        // the ball's own cylinder, by its axis
        let round = fill.faces().find(|f| match f.surface() {
            Surface::Cylinder(cy) => (cy.frame().origin() - centre).cross(du).length() <= tol,
            _ => false,
        });
        let Some(round) = round.map(scx_brep::Face::id) else {
            return Ok(None);
        };
        walk(1, budget, cx.stop)?;
        let done = Share::One.run(
            budget,
            cx,
            |cx| boolean(body, &fill, BooleanOp::Union, cx),
            |r| r.as_ref().map_or(0, |d| d.report.work),
        )?;
        let done = match done {
            Ok(done) => done,
            Err(e) => return refused(e.kind(), cx),
        };
        let ch = &done.changes.faces;
        let barred = |f: FaceId| body.face(f).is_some() && !self.reach.contains(&f);
        let mut replaced = Vec::new();
        for (f, _) in &ch.replaced {
            walk(1, budget, cx.stop)?;
            // a net elsewhere that the Boolean writes as its analytic surface is not reached
            if barred(*f) && !only_read(body, &done.body, *f, cx.doc.resolution(), budget, cx.stop)?
            {
                replaced.push(*f);
            }
        }
        let touched = (replaced.into_iter())
            .chain(ch.removed.iter().copied())
            .chain(ch.split.iter().map(|x| x.from))
            .chain(
                (ch.merged.iter())
                    .flat_map(|m| core::iter::once(m.survivor).chain(m.absorbed.iter().copied())),
            );
        for f in touched {
            walk(1, budget, cx.stop)?;
            if barred(f) {
                return Ok(None);
            }
        }
        for _ in &ch.created {
            walk(1, budget, cx.stop)?;
        }
        let (changes, rounds) = crate::crease::own(done.changes, &[(round, self.edge)]);
        let made: Vec<MadeFace> = (changes.faces.created.iter())
            .filter(|(face, _)| rounds.contains(face))
            .map(|(face, _)| MadeFace {
                wedge: None,
                face: *face,
                edge: self.edge,
                chain: 0,
                ask: self.ask,
                blend: MadeBlend::Rolled(self.blend.clone()),
            })
            .collect();
        if made.is_empty() {
            return Ok(None);
        }
        Ok(Some((done.body, changes, made, Vec::new())))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::sync::Arc;

    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A side of many poles is boxed once for the three places it is held against, its knots and poles paid for
    /// before; short of them the budget is spent, and a stop is a stop.
    #[test]
    fn a_side_s_box_is_paid_for_once_before_it_is_read() {
        let doc = scx_brep::Document::default();
        let plain = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Block, 1, 6);
        let mut draft = plain.unwrap().draft;
        let g = draft.edges().next().unwrap();
        let (id, a, b) = (g.id(), g.start().unwrap().point(), g.end().unwrap().point());
        for n in [8_u32, 128, 8192] {
            let at = |i: u32| f64::from(i) / f64::from(n - 1);
            let mut knots = vec![0.0];
            knots.extend((0..n).map(at));
            knots.push(1.0);
            let poles = (0..n).map(|i| a + (b - a) * at(i));
            let poles = poles.map(|p| [p.x, p.y, p.z]).collect();
            let knots = KnotVector::new(1, knots).unwrap();
            draft.edge_mut(id).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap())),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let body = draft.clone().finish(&doc).map_err(|u| u.cause).unwrap().0;
            let stop = Stop::new();
            let clear = |budget: &mut Budget| {
                let sides = [(Vec3::Y, a), (Vec3::Z, a)];
                clear_of(
                    &body,
                    id,
                    a,
                    Vec3::X,
                    [1e3, 2e3],
                    sides,
                    1e-5,
                    budget,
                    &stop,
                )
            };
            let cost = 2 * u64::from(n) + 3;
            let mut all = Budget::unlimited();
            assert!(matches!(clear(&mut all), Ok(true)));
            assert_eq!(all.used(), cost);
            for limit in [0, 7, cost - 1] {
                let cut = clear(&mut Budget::new(limit));
                assert!(matches!(cut, Err(Halt::Exhausted(_))), "{limit}");
            }
            stop.set();
            let halted = clear(&mut Budget::unlimited());
            assert!(matches!(halted, Err(Halt::Stopped)));
        }
    }
}
