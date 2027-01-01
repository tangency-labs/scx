// Written for solidcorex. Apache-2.0.
//! What a chamfer takes of a flat beside an edge that bends, or whose other face does (row
//! `PF13305`): no point of it further from the edge than the chamfer's foot there, so a piece of a
//! ring along an arc. Past an end where the flat's next side leans outward the chamfer runs on to
//! that side; what it takes there is held by the edge's own line or circle carried on, up to where the
//! flat's boundary is a foot in. That it may stop before is not counted on. The spline copy of an arc is
//! read as the arc, where its own continuation is proved to keep to it. How another curve would run on is
//! not read: such an edge is clear only where nothing lies past its ends.

use scx_curve::{Circle, CurveError, Line};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_nurbs::{Approach, CompatibleCurves};

use super::super::{
    BlendAsk, Brep, Budget, Curve, EdgeId, EdgeShape, Extent1d, FaceId, InsertError, Ivl, Stop,
    UseGeom, Vec3,
};
use crate::flat::pay;
use crate::{PlanError, TraceError};

/// How closely the angle between an edge's faces is bounded, in its cosine.
const WEDGE_GAP: f64 = 1e-3;

/// How far a rail may come inside unseen over half the resolution, in shares of that half. The
/// continuation of an arc's spline copy may be as far off its circle, and is counted against the rail.
const SPARE: f64 = 0.125;

/// The points of a flat within a distance of the edge a chamfer is asked on.
pub(super) struct Band<'a> {
    along: Piece<'a>,
    /// Past an end: the edge there carried on, and how far.
    past: Vec<(Guide, f64)>,
    /// Whether it may take more, past an end, than those hold.
    open: bool,
}

/// A curve, and how near it the chamfer's foot may come.
struct Piece<'a> {
    curve: &'a Curve,
    over: Extent1d,
    /// Less the reach by which a rail may come inside unseen.
    near: f64,
}

impl<'a> Band<'a> {
    /// What the chamfer `ask` of the convex edge `e` takes of its face `f` at most. `None` where it
    /// takes nothing: `e` is not convex, or has no curve.
    // perf: one reading of the edge's bend; where the foot depends on the angle between the faces, that
    // angle's bounds; a unit a side walked past the ends
    pub(super) fn of(
        body: &'a Brep,
        (e, ask): (EdgeId, &BlendAsk),
        (f, faces): (FaceId, [FaceId; 2]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let tol = body.resolution().approx().mm();
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let size = ask.size.scale().mm();
        match crate::plan::convex(body, e, size, budget, stop) {
            Ok(true) => {}
            Ok(false) => return Ok(None),
            Err(PlanError::Exhausted(x)) => return Err(x.into()),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(cause) => return Err(InsertError::Plan(cause)),
        }
        let on = usize::from(faces[1] == f);
        let foot = foot_at_most(body, (e, ask), (faces, on), budget, stop)?;
        // a rail may come inside by half the resolution
        let within = (1.0 + SPARE) * tol;
        let along = Piece {
            curve,
            over: *interval,
            near: foot - within,
        };
        let mut ends = Vec::new();
        if let Some(face) = body.face(f) {
            for l in face.loops() {
                pay(1 + l.len() as u64, budget, stop)?;
            }
        }
        // one without a bound takes any place
        let mut open = !foot.is_finite();
        if !open
            && let Some(own) = edge.uses_on(|x| x.id() == f).next()
            // a rim whole has no end
            && own.next().position() != own.position()
        {
            for on in [false, true] {
                pay(scx_curve::enclosure_units(curve), budget, stop)?;
                let Some(guide) = Guide::of(own, curve, *interval, (on, tol), budget, stop)? else {
                    open = true;
                    continue;
                };
                let picked = (on, ask.edges.as_slice());
                let edge = (own, curve, *interval);
                match guide.past(edge, (foot, tol), picked, budget, stop)? {
                    Beyond::Ends => {}
                    Beyond::To(past)
                        if past <= guide.furthest()
                            && guide.keeps_on((curve, *interval), past, budget, stop)? =>
                    {
                        ends.push((guide, past));
                    }
                    // what it takes there is not known
                    Beyond::To(_) | Beyond::Open => open = true,
                }
            }
        }
        Ok(Some(Self {
            along,
            past: ends,
            open,
        }))
    }

    /// Whether `rail` over `over` may come inside by more than the resolution: `true` wherever it is
    /// not proved to stay out, so also for one at the foot over a long way, whose proof is given up. The
    /// pick is then carried, which gives the body the two blends alone do.
    // perf: at most 4096 pairs of pieces beside the edge and `PIECES` pieces past each end, paid by their
    // enclosures
    pub(super) fn may_hold(
        &self,
        rail: &Curve,
        over: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if self.open {
            return Ok(true);
        }
        let p = &self.along;
        if p.near <= 0.0 {
            return Ok(false);
        }
        let near = Length::from_mm(p.near);
        match p
            .curve
            .proved_apart_within(p.over, rail, over, near, budget, stop)
        {
            Ok(true) => {}
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(CurveError::Exhausted(x)) => return Err(x.into()),
            // not proved, or not to be read
            Ok(false) | Err(_) => return Ok(true),
        }
        for (guide, past) in &self.past {
            if guide.may_hold((rail, over), (*past, p.near), budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The furthest that the chamfer `ask` of `e` sets its foot back on `faces[on]` anywhere along `e`.
/// Infinite where the angle between the faces that it depends on is not bounded.
// perf: nothing where the distance is the one asked; else the angle's bounds
fn foot_at_most(
    body: &Brep,
    (e, ask): (EdgeId, &BlendAsk),
    (faces, on): ([FaceId; 2], usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, InsertError> {
    use crate::{Chamfer, Size};
    let at = |wedge: f64| super::foot(&ask.size, e, (faces, on), wedge).unwrap_or(f64::INFINITY);
    if matches!(
        ask.size,
        Size::Chamfer(Chamfer::Equal(_) | Chamfer::Distances { .. })
    ) {
        return Ok(at(core::f64::consts::FRAC_PI_2));
    }
    pay(1, budget, stop)?;
    let stopped = |_| stop.is_set();
    let least = crate::wedge::narrowest_wedge(body, e, WEDGE_GAP, &stopped, budget);
    let most = crate::wedge::widest_wedge(body, e, WEDGE_GAP, &|_| stop.is_set(), budget);
    pay(1, budget, stop)?;
    let bound = |r: Result<f64, TraceError>| match r {
        Ok(w) => Ok(Some(w)),
        Err(TraceError::Exhausted(x)) => Err(InsertError::from(x)),
        Err(TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    };
    // each setback, as the wedge opens, only falls or falls and then rises: it is greatest at an end
    Ok(match (bound(least.map(|w| w.bound))?, bound(most)?) {
        (Some(a), Some(b)) => at(a).max(at(b)),
        _ => f64::INFINITY,
    })
}

/// What a chamfer takes past an end of its edge.
enum Beyond {
    /// Nothing: the flat's boundary goes back there, or sets out over the edge.
    Ends,
    /// No point further on than this along the edge's own line or circle.
    To(f64),
    /// Not bounded.
    Open,
}

/// How far a side of the flat is followed, in pieces.
const PIECES: usize = 4096;

/// The sine of the angle up to which a side runs on smoothly from an edge.
const SMOOTH: f64 = 1e-3;

/// An edge at one of its ends. The coordinates of `local`: for a circle about its centre, `x` out to the
/// end and `y` ahead; else from the end, `x` ahead and `y` into the face.
struct Guide {
    local: Affine,
    frame: Frame,
    /// The circle's radius, and whether the face lies outside it.
    round: Option<(f64, bool)>,
    /// The circle that a spline is the copy of, and whether the end is that of its greatest parameter.
    copy: Option<(Circle, bool)>,
    /// How far off that circle the spline may be, counted in every depth.
    off: f64,
    /// Whether the edge runs on as that line or circle. For another the coordinates are the end's tangent
    /// and normal, and nothing is said of what lies ahead.
    exact: bool,
    ahead: Vec3,
    into: Vec3,
}

/// A side of the flat in the coordinates of a guide, a line's by its ends.
struct Side {
    curve: Curve,
    over: Extent1d,
    /// Whether it is run from the greater end of `over`.
    back: bool,
    units: u64,
}

/// What the boundary did up to a place.
#[derive(Default)]
struct Walked {
    /// The furthest place ahead so far.
    past: f64,
    /// Whether it has been inside, or set out to be. It has then left only where it is a foot in.
    inside: bool,
    /// Whether it set out over the edge.
    outward: bool,
    pieces: usize,
}

/// What a side says of the band.
enum Seen {
    /// It is over: here the boundary is a foot in, or away.
    Done(Beyond),
    On,
}

impl Guide {
    /// The edge of `own` at the end that the use runs to for `on`, else at its start.
    ///
    /// The spline copy of an arc ([`copied_arc`]) is read as its arc; [`Self::keeps_on`] asks whether it
    /// runs on so.
    // perf: the proof that a rational curve is an arc, paid by its pieces
    fn of(
        own: scx_brep::Use<'_>,
        curve: &Curve,
        over: Extent1d,
        (on, tol): (bool, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let copied = copied_arc(curve, over, tol, budget, stop)?;
        Ok(Self::read(own, curve, over, (on, tol), copied))
    }

    fn read(
        own: scx_brep::Use<'_>,
        curve: &Curve,
        over: Extent1d,
        (on, tol): (bool, f64),
        copied: Option<Circle>,
    ) -> Option<Self> {
        let with = own.sense() == Sense::Forward;
        let (t, side, out) = if on == with {
            (over.max(), Approach::Below, 1.0)
        } else {
            (over.min(), Approach::Above, -1.0)
        };
        let ahead = Vec3::from(curve.tangent_dir(t, side)?) * out;
        let UseGeom::Pcurve { curve: on_face, .. } = own.geom() else {
            return None;
        };
        let n = own
            .face()
            .surface()
            .normal(on_face.point(t), [Approach::Above; 2])?
            .as_vec();
        // the face lies to the left of its use
        let into = n.cross(if on { ahead } else { -ahead });
        let end = curve.point(t);
        let circle = match curve {
            Curve::Circle(c) => Some(c),
            _ => copied.as_ref(),
        };
        let (frame, round) = if let Some(c) = circle {
            let out = end - c.frame().origin();
            let frame = Frame::new(c.frame().origin(), out.cross(ahead), out)?;
            (frame, Some((c.radius().mm(), out.dot(into) > 0.0)))
        } else {
            (Frame::new(end, ahead.cross(into), ahead)?, None)
        };
        Some(Self {
            local: frame.to_affine().inverse()?,
            frame,
            round,
            exact: circle.is_some() || matches!(curve, Curve::Line(_)),
            copy: copied.map(|c| (c, on == with)),
            off: if copied.is_some() { SPARE * tol } else { 0.0 },
            ahead,
            into,
        })
    }

    /// The side `u`, run as the boundary is for `on`. `None` where it can't be read.
    // perf: `read_side`
    fn side(
        &self,
        u: scx_brep::Use<'_>,
        on: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Side>, InsertError> {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(None);
        };
        let back = (u.sense() == Sense::Forward) != on;
        self.read_side((curve, *interval), back, budget, stop)
    }

    /// [`Self::side`] of a curve, run from the greater end of `interval` for `back`.
    // perf: a unit a pole
    fn read_side(
        &self,
        (curve, interval): (&Curve, Extent1d),
        back: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Side>, InsertError> {
        let poles = match curve {
            Curve::Nurbs(n) => n.points().len() as u64,
            _ => 1,
        };
        pay(poles, budget, stop)?;
        Ok((|| {
            let (curve, shift) = curve.transformed(&self.local).ok()?;
            let over = Extent1d::new(shift.apply(interval.min()), shift.apply(interval.max()))?;
            Some(Side {
                units: scx_curve::enclosure_units(&curve),
                curve,
                over,
                back,
            })
        })())
    }

    /// Between what places ahead a piece of a side lies, and between what depths in the face. A
    /// piece that may cross the half turn from the end is at every place ahead and behind. `None` where
    /// it has no enclosure.
    fn place(&self, side: &Side, [a, b]: [f64; 2]) -> Option<Placed> {
        let held = side.curve.enclose_over(a, b);
        let (x, y) = (held.x, held.y);
        if !(x.is_finite() && y.is_finite()) {
            return None;
        }
        let wide = (x.hi - x.lo).max(y.hi - y.lo);
        let Some((r, outside)) = self.round else {
            return Some(Placed {
                ahead: x,
                deep: y,
                wide,
            });
        };
        let turn = |x: f64, y: f64| r * scx_num::fmath::atan2(y, x);
        // the half turn from the end, where the places ahead and behind meet, or the centre
        let half = x.lo <= 0.0 && y.lo <= 0.0 && y.hi >= 0.0;
        // a box clear of the centre and of the half turn is seen between its corners
        let around = |at: [f64; 4]| {
            let hull = at
                .into_iter()
                .fold(Ivl::from(at[0]), |h, t| h.hull(Ivl::from(t)));
            hull + Ivl::new(-1e-12 * r, 1e-12 * r)
        };
        let mut ahead = if half {
            let most = r * core::f64::consts::PI * (1.0 + 1e-12);
            Ivl::new(-most, most)
        } else {
            around([
                turn(x.lo, y.lo),
                turn(x.lo, y.hi),
                turn(x.hi, y.lo),
                turn(x.hi, y.hi),
            ])
        };
        let mut from = (x.square() + y.square()).sqrt();
        match &side.curve {
            Curve::Line(_) => {
                // the turn about a point only grows or only falls along a line, and the distance from it
                // falls and then grows
                let [p, q] = [a, b].map(|t| side.curve.point(t)).map(|p| [p.x, p.y]);
                if !half {
                    let [t, u] = [turn(p[0], p[1]), turn(q[0], q[1])];
                    ahead = ahead.narrowed(around([t, u, t, u]));
                }
                let d = [q[0] - p[0], q[1] - p[1]];
                let long = d[0] * d[0] + d[1] * d[1];
                if long > 0.0 {
                    let t = (-(p[0] * d[0] + p[1] * d[1]) / long).clamp(0.0, 1.0);
                    let far = |x: f64, y: f64| (x * x + y * y).sqrt();
                    let least = far(p[0] + t * d[0], p[1] + t * d[1]);
                    let most = far(p[0], p[1]).max(far(q[0], q[1]));
                    let slack = 1e-12 * most;
                    from = from.narrowed(Ivl::new(least - slack, most + slack));
                }
            }
            Curve::Circle(c) => {
                // near one centre
                let o = c.frame().origin();
                let off = (o.x * o.x + o.y * o.y).sqrt() + 1e-12 * r;
                let s = c.radius().mm();
                from = from.narrowed(Ivl::new((s - off).max(0.0), s + off));
            }
            _ => {}
        }
        let deep = if outside {
            from - Ivl::from(r)
        } else {
            Ivl::from(r) - from
        } + Ivl::new(-self.off, self.off);
        Some(Placed { ahead, deep, wide })
    }

    /// Follows `side` in the band `foot` deep, piece by piece from where the boundary comes to it, and
    /// says where that first is a foot in: no part of the flat that hangs together with the end within the
    /// band lies further on than the boundary up to there. That it comes back to the edge carried on, or out
    /// over it, says nothing of where the chamfer stops, once it has been in: the flat goes on beside it.
    /// A boundary that sets out over the edge, or on smoothly, and is proved out by more than the resolution
    /// has nothing past the end.
    ///
    /// Every place is held by an enclosure; one that is not read apart from an edge of the band counts as
    /// within it.
    // perf: at most `PIECES` pieces an end, each paid before it is read
    fn follow(
        &self,
        side: &Side,
        walked: &mut Walked,
        (foot, tol): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Seen, InsertError> {
        let open = Ok(Seen::Done(Beyond::Open));
        // out by the whole resolution, of which `tol` is half
        let zone = 2.0 * tol;
        let mut left = vec![[side.over.min(), side.over.max()]];
        while let Some([a, b]) = left.pop() {
            walked.pieces += 1;
            if walked.pieces > PIECES {
                return open;
            }
            #[cfg(test)]
            crate::trace::sets_the_stop(stop, budget.used());
            let spans = side.curve.spans_over(a, b) as u64;
            pay(side.units.saturating_mul(spans), budget, stop)?;
            let mid = a + 0.5 * (b - a);
            let least = !(a < mid && mid < b);
            let read = self.place(side, [a, b]).filter(|p| {
                // round behind the end, from ahead of it
                self.round.is_none_or(|(r, _)| {
                    walked.past <= tol || p.ahead.lo > -r * core::f64::consts::FRAC_PI_2
                })
            });
            let small = least || read.as_ref().is_some_and(|p| p.wide < 0.25 * tol);
            if let Some(Placed { ahead, deep, wide }) = read {
                let ahead = ahead.hi;
                let near = deep.hi <= tol && (deep.lo >= -zone || small);
                if !self.exact {
                    if walked.outward {
                        if deep.hi < -zone {
                            return Ok(Seen::Done(Beyond::Ends));
                        }
                        if near {
                            continue;
                        }
                    }
                    // behind the end is all that can be told
                    if ahead <= tol {
                        continue;
                    }
                    if small {
                        return open;
                    }
                } else if deep.lo >= foot {
                    return Ok(Seen::Done(walked.ends(tol)));
                } else if !walked.inside && deep.hi <= tol {
                    if deep.hi < -zone {
                        return Ok(Seen::Done(Beyond::Ends));
                    }
                    if near {
                        continue;
                    }
                } else {
                    // how much further on than the piece its enclosure may reach
                    let spare = if deep.hi > tol {
                        0.125 * foot
                    } else if matches!(side.curve, Curve::Line(_)) {
                        f64::INFINITY
                    } else {
                        0.125 * self.round.map_or(f64::INFINITY, |(r, _)| r.max(foot))
                    };
                    let within = (walked.inside || deep.lo > tol)
                        && deep.hi < foot
                        && (ahead <= walked.past.max(tol) || wide < spare);
                    if small || within {
                        walked.inside |= deep.hi > tol;
                        walked.past = walked.past.max(ahead);
                        continue;
                    }
                }
            } else if small || least {
                return open;
            }
            let [near, far] = if side.back {
                [[mid, b], [a, mid]]
            } else {
                [[a, mid], [mid, b]]
            };
            left.extend([far, near]);
        }
        Ok(Seen::On)
    }

    /// How a side leaves the end: ahead and into the face, a direction. `None` where it has none.
    fn sets_out(&self, u: scx_brep::Use<'_>, on: bool) -> Option<[f64; 2]> {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let d = if (u.sense() == Sense::Forward) == on {
            Vec3::from(curve.tangent_dir(interval.min(), Approach::Above)?)
        } else {
            -Vec3::from(curve.tangent_dir(interval.max(), Approach::Below)?)
        };
        Some([d.dot(self.ahead), d.dot(self.into)])
    }

    /// What of the band lies past the end, by the flat's boundary from there on: where that is a foot
    /// into the face the chamfer is out of it.
    ///
    /// Behind the end nothing lies past. Nor does it where the boundary sets out over the edge: the
    /// chamfer ends on that side's plane carried on over the edge, which leans back along it
    /// ([`crate::turned_wall`]). Nor where it runs on smoothly, and out: the end is square there. A side
    /// that sets out so but bends back before it is out by the resolution is followed like any other. For an
    /// edge that is no line or circle only that much is read, and the boundary has left once it is proved a
    /// foot from the edge itself.
    // perf: `follow` for each side, and for an edge that is no line or circle one proof a side
    fn past(
        &self,
        (own, curve, over): (scx_brep::Use<'_>, &Curve, Extent1d),
        (foot, tol): (f64, f64),
        (on, picked): (bool, &[EdgeId]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Beyond, InsertError> {
        let first = next(own, on);
        pay(1 + picked.len() as u64, budget, stop)?;
        let Some([ahead, into]) = self.sets_out(first, on) else {
            return Ok(Beyond::Open);
        };
        if into.abs() <= SMOOTH && ahead > 0.0 && picked.contains(&first.edge().id()) {
            // on to an edge of the same chamfer
            return Ok(Beyond::Ends);
        }
        let mut walked = Walked {
            inside: into > SMOOTH,
            outward: into < -SMOOTH,
            ..Walked::default()
        };
        let mut u = first;
        while u.position() != own.position() {
            pay(1, budget, stop)?;
            if !matches!(u.edge().shape(), EdgeShape::Collapsed) {
                let Some(side) = self.side(u, on, budget, stop)? else {
                    return Ok(Beyond::Open);
                };
                if let Seen::Done(end) =
                    self.follow(&side, &mut walked, (foot, tol), budget, stop)?
                {
                    return Ok(end);
                }
                if !self.exact && self.is_away(&side, (curve, over), foot, budget, stop)? {
                    return Ok(Beyond::Ends);
                }
            }
            u = next(u, on);
        }
        Ok(walked.ends(tol))
    }

    /// Whether the far end of `side` is proved a foot from the edge.
    // perf: one proof of a point and a curve
    fn is_away(
        &self,
        side: &Side,
        (curve, over): (&Curve, Extent1d),
        foot: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if !foot.is_finite() {
            return Ok(false);
        }
        let end = if side.back {
            side.over.min()
        } else {
            side.over.max()
        };
        let p = self.frame.to_world(side.curve.point(end));
        // a line through the point, shorter than a rail may come inside unseen
        let Some((line, bit)) = Line::new(p, self.ahead).ok().zip(Extent1d::new(0.0, 1e-9)) else {
            return Ok(false);
        };
        let line = Curve::Line(line);
        match curve.proved_apart_within(over, &line, bit, Length::from_mm(foot), budget, stop) {
            Ok(away) => Ok(away),
            Err(CurveError::Stopped) => Err(InsertError::Stopped),
            Err(CurveError::Exhausted(x)) => Err(x.into()),
            Err(_) => Ok(false),
        }
    }

    /// How far on a place ahead says anything: less than half round.
    fn furthest(&self) -> f64 {
        self.round.map_or(f64::INFINITY, |(r, _)| {
            r * core::f64::consts::PI * (1.0 - 1e-9)
        })
    }

    /// Whether the edge's own curve is proved to run on for `past` ahead of the end as the line or circle
    /// the depths are read against, within [`Self::off`].
    // perf: nothing for a line or a circle; else `keeps_to`
    fn keeps_on(
        &self,
        (curve, over): (&Curve, Extent1d),
        past: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        match &self.copy {
            Some((circle, high)) => {
                keeps_to((curve, over, *high), circle, (past, self.off), budget, stop)
            }
            None => Ok(self.exact),
        }
    }

    /// Whether the rail may come into the band `near` deep between the end and `past` ahead of it: `true`
    /// wherever it is not proved to stay out, or behind, or further on.
    // perf: at most `PIECES` pieces, each paid before it is read
    fn may_hold(
        &self,
        rail: (&Curve, Extent1d),
        (past, near): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(side) = self.read_side(rail, false, budget, stop)? else {
            return Ok(true);
        };
        let mut left = vec![[side.over.min(), side.over.max()]];
        let mut pieces = 0;
        while let Some([a, b]) = left.pop() {
            pieces += 1;
            if pieces > PIECES {
                return Ok(true);
            }
            let spans = side.curve.spans_over(a, b) as u64;
            pay(side.units.saturating_mul(spans), budget, stop)?;
            if self.place(&side, [a, b]).is_some_and(|p| {
                p.deep.lo >= near || p.deep.hi < 0.0 || p.ahead.lo > past || p.ahead.hi < 0.0
            }) {
                continue;
            }
            let mid = a + 0.5 * (b - a);
            if !(a < mid && mid < b) {
                return Ok(true);
            }
            left.extend([[a, mid], [mid, b]]);
        }
        Ok(false)
    }
}

/// The circle a spline runs along, proved within a thousandth of `tol`.
// perf: the proof of each piece, paid before it is made
fn copied_arc(
    curve: &Curve,
    over: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Circle>, InsertError> {
    if !matches!(curve, Curve::Nurbs(_)) {
        return Ok(None);
    }
    let found = curve.as_arc_by(over, 1e-3 * tol, &mut |n| pay(n, budget, stop))?;
    Ok(found.map(|(circle, _, _)| circle))
}

/// How many lengths [`keeps_to`] carries a curve on by at most.
const TRIES: usize = 96;

/// How much further than asked [`keeps_to`] proves at most, in radians.
const MORE: f64 = 0.01;

/// Whether the spline copy `curve` of an arc of `circle` over `over` is proved to stay within `off` of it
/// for `past` on from its end at the greatest of `over` for `high`, else at the least.
///
/// It is carried on as itself, whatever its weights and its parameter are and wherever `over` ends in it,
/// and the longer curve is proved to stay on the circle. The length to carry it on by is searched for,
/// since a rational curve's parameter says nothing of its turn.
// perf: at most `TRIES` longer curves, a unit a pole each, and one proof along what is added
fn keeps_to(
    (curve, over, high): (&Curve, Extent1d, bool),
    circle: &Circle,
    (past, off): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(false);
    };
    let need = past / circle.radius().mm();
    let (end, way) = if high {
        (over.max(), 1.0)
    } else {
        (over.min(), -1.0)
    };
    let axis = Vec3::from(circle.frame().z()) * way;
    let o = circle.frame().origin();
    let from = curve.point(end) - o;
    let (mut short, mut long) = (0.0, None);
    let mut by = over.length();
    for _ in 0..TRIES {
        #[cfg(test)]
        crate::trace::sets_the_stop(stop, budget.used());
        pay(1 + n.points().len() as u64, budget, stop)?;
        let far = end + way * by;
        let to = Extent1d::new(end.min(far), end.max(far));
        let Some(to) = to.filter(|t| t.length() > 0.0) else {
            return Ok(false);
        };
        let on = run_on(n, to).map(|(on, err)| {
            let v = on.point(far) - o;
            let turn = scx_num::fmath::atan2(axis.dot(from.cross(v)), from.dot(v));
            (on, err, turn.rem_euclid(core::f64::consts::TAU))
        });
        match on {
            Some((_, _, turn)) if turn < need => short = by,
            Some((on, err, turn)) if turn <= need + MORE => {
                if err >= off {
                    return Ok(false);
                }
                let kept =
                    on.stays_on_circle_by(to, circle, off - err, &mut |k| pay(k, budget, stop))?;
                return Ok(kept.is_some_and(|(turned, _)| turned >= need));
            }
            // too far, or no weight is left there
            _ => long = Some(by),
        }
        by = long.map_or(2.0 * by, |l| 0.5 * (short + l));
    }
    Ok(false)
}

/// The rational curve `n` with its end piece carried on over `to`, and how far that is at most from the
/// exact continuation, by rounding. `None` where a weight is not positive there.
// perf: a copy of the curve
fn run_on(n: &scx_nurbs::NurbsCurve<3>, to: Extent1d) -> Option<(Curve, f64)> {
    let (points, weights) = n.weighted_points().zip(n.weights())?;
    let one = CompatibleCurves::from_homogeneous(
        n.knot_vector().clone(),
        1,
        points.to_vec(),
        weights.to_vec(),
    );
    let (long, err) = one.ok()?.extended_bounded(to, 0.0).ok()?;
    let long = long.curve(0)?;
    let least = long
        .weights()?
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min)
        - err;
    let far = long
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    // of a point `P / w` whose three coordinates and weight are each within `err`
    let off = 2.0 * err * (1.0 + 2.0 * far) / least;
    (least > 0.0 && off.is_finite()).then(|| (Curve::Nurbs(std::sync::Arc::new(long)), off))
}

/// The use after `u`, the way the boundary is run for `on`.
fn next(u: scx_brep::Use<'_>, on: bool) -> scx_brep::Use<'_> {
    if on { u.next() } else { u.prev() }
}

/// A piece of a side: its places ahead, its depths in the face, and its size.
struct Placed {
    ahead: Ivl,
    deep: Ivl,
    wide: f64,
}

impl Walked {
    /// What lies past the end where the boundary has left the band.
    fn ends(&self, tol: f64) -> Beyond {
        if self.past > tol {
            Beyond::To(self.past)
        } else {
            Beyond::Ends
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;

    use super::*;
    use crate::{Chamfer, Size};

    /// A plate on `outline`, 2 thick, the edge of its upper face at `at` and that face.
    fn plate(outline: Vec<scx_planar::Segment>, at: [f64; 2]) -> (Brep, EdgeId, FaceId) {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let region = scx_planar::Region::new(outline, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(2.0));
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body;
        let high = |f: &scx_brep::Face<'_>| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - 2.0).abs() < 1e-9)
        };
        let top = body.faces().find(high).unwrap().id();
        let at = Point3::new(at[0], at[1], 2.0);
        let near = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return f64::INFINITY;
            };
            (curve.point(interval.mid()) - at).length()
        };
        let edge = body
            .edges()
            .filter(|e| e.uses_on(|x| x.id() == top).next().is_some())
            .min_by(|a, b| near(a).total_cmp(&near(b)))
            .unwrap();
        assert!(near(&edge) < 1e-6);
        let edge = edge.id();
        (body, edge, top)
    }

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// Half a disc of radius 10 about the origin, `x` from `-10` to 10, on a foot whose sides are
    /// `out` further out at `y = -8`, further in for `out < 0`.
    fn half_disc(out: f64) -> (Brep, EdgeId, FaceId) {
        let line = scx_planar::Segment::line;
        plate(
            vec![
                scx_planar::Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(-10.0, 0.0), Sense::Forward),
                line(p(-10.0, 0.0), p(-10.0 - out, -8.0)),
                line(p(-10.0 - out, -8.0), p(10.0 + out, -8.0)),
                line(p(10.0 + out, -8.0), p(10.0, 0.0)),
            ],
            [0.0, 10.0],
        )
    }

    fn chamfer(e: EdgeId, size: Size) -> BlendAsk {
        BlendAsk {
            edges: vec![e],
            size,
            section: Section::Chord,
        }
    }

    fn equal(mm: f64) -> Size {
        Size::Chamfer(Chamfer::Equal(Length::from_mm(mm)))
    }

    fn holds(
        (body, e, f): &(Brep, EdgeId, FaceId),
        size: Size,
        rail: &Curve,
        over: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let faces = crate::flat_corner::two_faces(body, *e).unwrap();
        let ask = chamfer(*e, size);
        let band = Band::of(body, (*e, &ask), (*f, faces), budget, stop)?.unwrap();
        band.may_hold(rail, over, budget, stop)
    }

    fn held(part: &(Brep, EdgeId, FaceId), size: Size, rail: &Curve, over: Extent1d) -> bool {
        holds(
            part,
            size,
            rail,
            over,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn straight(a: [f64; 2], b: [f64; 2]) -> (Curve, Extent1d) {
        let [a, b] = [a, b].map(|[x, y]| Point3::new(x, y, 2.0));
        let l = Line::new(a, b - a).unwrap();
        (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
    }

    /// The upper half of the circle of radius `r` about `(0, y)`.
    fn round_rail(y: f64, r: f64) -> (Curve, Extent1d) {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let f = Frame::new(Point3::new(0.0, y, 2.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let over = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        (Curve::Circle(c), over)
    }

    fn copy(c: &Curve, over: Extent1d) -> Curve {
        Curve::Nurbs(std::sync::Arc::new(c.nurbs_over(over).unwrap()))
    }

    /// A rail runs under the foot along an arc where it comes nearer to the arc than the foot, wherever
    /// that is; with one place at the foot it does not.
    #[test]
    fn a_rail_under_the_foot_along_an_arc() {
        let part = half_disc(0.0);
        for ((rail, over), want) in [
            (straight([-0.5, 8.4], [0.5, 8.4]), false),
            (straight([-0.5, 8.6], [0.5, 8.6]), true),
            // its middle out, its ends in
            (straight([-5.0, 8.4], [5.0, 8.4]), true),
            (straight([-7.0, 4.0], [7.0, 4.0]), false),
            (straight([-8.0, 4.0], [8.0, 4.0]), true),
            // beside the foot all along, and past it
            (round_rail(0.0, 8.4), false),
            (round_rail(0.0, 8.499), false),
            (round_rail(0.0, 8.500_1), true),
            // at the foot at its top alone, and past it there
            (round_rail(4.5, 4.0), false),
            (round_rail(4.501, 4.0), true),
        ] {
            for rail in [copy(&rail, over), rail] {
                let read = |r: &Curve| held(&part, equal(1.5), r, over);
                assert_eq!(read(&rail), want, "{rail:?}");
            }
        }
    }

    /// Where the side beside the arc turns into the flat by less than a right angle the chamfer goes on
    /// past the arc's end; where it runs on smoothly, no further than the foot.
    #[test]
    fn past_the_end_of_an_arc() {
        // 1.56 from the arc's end at (10, 0), and 0.92 inside its circle
        let (rail, over) = straight([9.0, -1.2], [8.0, -1.2]);
        assert!(held(&half_disc(-6.0), equal(1.5), &rail, over));
        assert!(!held(&half_disc(0.0), equal(1.5), &rail, over));
        // past where that side is a foot inside the circle
        let (rail, over) = straight([6.9, -4.0], [5.0, -4.0]);
        assert!(!held(&half_disc(-6.0), equal(1.5), &rail, over));
    }

    /// A side may go into the band in its middle and out of it again before its far end. The chamfer
    /// runs on to where it first is a foot in, wherever that end is.
    #[test]
    fn a_side_that_goes_in_and_out_again() {
        for out in [-3.8, -3.9999, -4.0, -4.0001, -4.2] {
            let half = |x: f64| {
                let (rail, over) = straight([x * 9.46, -1.0], [x * 9.475, -1.0]);
                let part = half_disc(out);
                // the rail's radii are 9.5127 to 9.5277, and the side beside it is at 9.577
                [0.35, 0.5, 0.6].map(|foot| {
                    let edge = Point3::new(x * 10.0, 0.0, 2.0);
                    assert!(
                        part.0
                            .vertices()
                            .any(|v| (v.point() - edge).length() < 1e-9)
                    );
                    let back = straight([x * 9.475, -1.0], [x * 9.46, -1.0]);
                    let read = held(&part, equal(foot), &rail, over);
                    assert_eq!(held(&part, equal(foot), &back.0, back.1), read);
                    let copied = copy(&rail, over);
                    assert_eq!(held(&part, equal(foot), &copied, over), read);
                    read
                })
            };
            for x in [1.0, -1.0] {
                assert_eq!(half(x), [false, true, true], "{out} {x}");
            }
        }
    }

    /// The same where the sides are arcs that bow into the flat, their far ends outside.
    #[test]
    fn a_bowed_side_that_goes_in_and_out_again() {
        let arc = scx_planar::Segment::arc;
        let part = plate(
            vec![
                arc(p(0.0, 0.0), p(10.0, 0.0), p(-10.0, 0.0), Sense::Forward),
                arc(
                    p(-13.0, -4.0),
                    p(-10.0, 0.0),
                    p(-10.0, -8.0),
                    Sense::Reversed,
                ),
                scx_planar::Segment::line(p(-10.0, -8.0), p(10.0, -8.0)),
                arc(p(13.0, -4.0), p(10.0, -8.0), p(10.0, 0.0), Sense::Reversed),
            ],
            [0.0, 10.0],
        );
        for x in [1.0, -1.0] {
            // the side is at 9.637 there
            let (rail, over) = straight([x * 9.55, -0.3], [x * 9.56, -0.3]);
            let read = [0.35, 0.5, 0.6].map(|foot| held(&part, equal(foot), &rail, over));
            assert_eq!(read, [false, true, true], "{x}");
        }
    }

    /// Where the side comes back out over the edge carried on before it is a foot in, the pick is still
    /// carried for a rail further on: the chamfer is not proved to stop there.
    #[test]
    fn a_side_that_never_is_a_foot_in() {
        // at most 0.967 inside, and back 50.8 degrees round
        let part = half_disc(-3.8);
        let at = |turn: f64, r: f64| {
            let turn = turn.to_radians();
            [
                r * scx_num::fmath::cos(turn),
                -r * scx_num::fmath::sin(turn),
            ]
        };
        for (turn, r, want) in [
            (40.0, 9.1, true),
            (40.0, 8.9, false),
            (50.0, 9.1, true),
            // the side is out again there, but the flat goes on beside it to where the bottom is a foot in,
            // 62.8 degrees round
            (51.5, 9.1, true),
            (62.0, 9.1, true),
            (63.5, 9.1, false),
        ] {
            let (rail, over) = straight(at(turn, r), at(turn, r - 0.05));
            assert_eq!(held(&part, equal(1.0), &rail, over), want, "{turn} {r}");
        }
        let (rail, over) = straight([-1.0, -5.0], [1.0, -5.0]);
        assert!(!held(&part, equal(1.0), &rail, over));
    }

    /// [`half_disc`] with a spline of the same ends for its arc, its inner poles at `(10 - lean, high)`.
    fn half_spline(out: f64, [lean, high]: [f64; 2]) -> (Brep, EdgeId, FaceId) {
        let line = scx_planar::Segment::line;
        plate(
            vec![
                scx_planar::Segment::Cubic {
                    start: p(10.0, 0.0),
                    c1: p(10.0 - lean, high),
                    c2: p(-10.0 + lean, high),
                    end: p(-10.0, 0.0),
                },
                line(p(-10.0, 0.0), p(-10.0 - out, -8.0)),
                line(p(-10.0 - out, -8.0), p(10.0 + out, -8.0)),
                line(p(10.0 + out, -8.0), p(10.0, 0.0)),
            ],
            [0.0, 0.75 * high],
        )
    }

    /// How a spline runs on past its end is not known: a rail anywhere on the flat may be under the
    /// foot, unless the sides go back or out at both ends.
    #[test]
    fn past_the_end_of_a_spline() {
        let (rail, over) = straight([-1.0, -5.0], [1.0, -5.0]);
        for (out, lean, want) in [
            // the sides turn in by less than a right angle to the edge's run
            (-2.0, [0.9, 9.0], true),
            (0.0, [0.9, 9.0], true),
            // on smoothly
            (0.8, [0.9, 9.0], true),
            // out
            (3.0, [0.9, 9.0], false),
            // back: more than a right angle
            (-8.0, [6.0, 3.0], false),
        ] {
            let part = half_spline(out, lean);
            assert_eq!(held(&part, equal(1.0), &rail, over), want, "{out} {lean:?}");
        }
    }

    /// [`half_disc`] on the corners `side` down the right and their mirror images.
    fn half_disc_on(side: &[[f64; 2]]) -> (Brep, EdgeId, FaceId) {
        let mut at = vec![p(-10.0, 0.0)];
        at.extend(side.iter().map(|q| p(-q[0], q[1])));
        at.extend(side.iter().rev().map(|q| p(q[0], q[1])));
        at.push(p(10.0, 0.0));
        let mut outline = vec![scx_planar::Segment::arc(
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(-10.0, 0.0),
            Sense::Forward,
        )];
        outline.extend(at.windows(2).map(|w| scx_planar::Segment::line(w[0], w[1])));
        plate(outline, [0.0, 10.0])
    }

    /// The same part with splines for all its faces.
    fn twin((body, e, f): &(Brep, EdgeId, FaceId)) -> (Brep, EdgeId, FaceId) {
        let middle = |b: &Brep, e: EdgeId| {
            let e = b.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                unreachable!()
            };
            curve.point(interval.mid())
        };
        let high = |f: &scx_brep::Face<'_>| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - 2.0).abs() < 1e-9)
        };
        assert!(high(&body.face(*f).unwrap()));
        let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        let out = scx_bodyq::nurbs_twin_of(body, &all).unwrap().body;
        let top = out.faces().find(high).unwrap().id();
        let at = middle(body, *e);
        let edge = out
            .edges()
            .map(scx_brep::Edge::id)
            .find(|&x| (middle(&out, x) - at).length() < 1e-6)
            .unwrap();
        (out, edge, top)
    }

    /// A side that comes close to the circle carried on, from within, from on it or a little over it, and
    /// turns back in has not left the band: the rail further on is under the foot.
    #[test]
    fn a_near_return_is_no_way_out() {
        for d in [5e-6, 5e-5, 0.0, -5e-6, -5e-5, -5e-3] {
            let part = half_disc_on(&[[9.0, -1.0], [8.0, -6.0 + d], [5.0, -8.0]]);
            for part in [twin(&part), part] {
                for x in [1.0, -1.0] {
                    let (rail, over) = straight([x * 7.0, -6.5], [x * 7.01, -6.5]);
                    let back = straight([x * 7.01, -6.5], [x * 7.0, -6.5]);
                    assert!(held(&part, equal(1.5), &rail, over), "{d} {x}");
                    assert!(held(&part, equal(1.5), &back.0, back.1), "{d} {x}");
                    // 0.440 to 0.448 deep
                    assert!(!held(&part, equal(0.4), &rail, over), "{d} {x}");
                }
                // a foot in on the third line, 12.26 round
                let (rail, over) = straight([2.0, -7.0], [2.01, -7.0]);
                assert!(!held(&part, equal(1.5), &rail, over), "{d}");
            }
        }
    }

    /// A side that sets out over the edge and bends back in before it is out by the resolution is read
    /// like one that sets out inward; one that gets out ends the chamfer.
    #[test]
    fn a_short_way_out_at_the_end() {
        let (rail, over) = straight([9.0, -1.2], [8.0, -1.2]);
        for (out, want) in [(4e-6, true), (9e-6, true), (1.5e-5, false), (0.01, false)] {
            let side = [[10.0 + out, -20.0 * out], [4.0, -8.0]];
            let part = half_disc_on(&side);
            for part in [twin(&part), part] {
                assert_eq!(held(&part, equal(1.5), &rail, over), want, "{out}");
            }
            // beside a spline, which runs down nearly along x = 10 at its ends
            let q = |x: f64, k: usize| p(x * side[k][0], side[k][1]);
            let line = scx_planar::Segment::line;
            let cubic = scx_planar::Segment::Cubic {
                start: p(10.0, 0.0),
                c1: p(9.9, 12.0),
                c2: p(-9.9, 12.0),
                end: p(-10.0, 0.0),
            };
            let outline = vec![
                cubic,
                line(p(-10.0, 0.0), q(-1.0, 0)),
                line(q(-1.0, 0), q(-1.0, 1)),
                line(q(-1.0, 1), q(1.0, 1)),
                line(q(1.0, 1), q(1.0, 0)),
                line(q(1.0, 0), p(10.0, 0.0)),
            ];
            let part = plate(outline, [0.0, 9.0]);
            assert_eq!(held(&part, equal(1.5), &rail, over), want, "spline {out}");
        }
    }

    /// `n`, one quadratic piece, with its weights times `1, k, k^2`: the same points at other parameters.
    fn paced(c: &Curve, k: f64) -> Curve {
        let Curve::Nurbs(n) = c else { unreachable!() };
        let w = n.weights().unwrap();
        assert_eq!(w.len(), 3);
        let w = vec![w[0], w[1] * k, w[2] * k * k];
        let n = scx_nurbs::NurbsCurve::new(n.knot_vector().clone(), n.points().to_vec(), Some(w));
        Curve::Nurbs(std::sync::Arc::new(n.unwrap()))
    }

    /// The spline copy of an arc is proved to run on along its circle for as far as is asked and as its
    /// parameter gets, whatever its pace and wherever the edge ends in it. One that bends off is not.
    #[test]
    fn a_copied_arc_carried_on() {
        let f = Frame::new(
            Point3::new(3.0, -2.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let circle = Curve::Circle(Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap());
        let keeps = |c: &Curve, over: Extent1d, past: f64| {
            let (mut b, stop) = (Budget::unlimited(), Stop::new());
            let on = copied_arc(c, over, 1e-5, &mut b, &stop).unwrap().unwrap();
            [false, true]
                .map(|high| keeps_to((c, over, high), &on, (past, 6.25e-7), &mut b, &stop).unwrap())
        };
        for turn in [0.3, 1.5, 3.0, 5.0] {
            let over = Extent1d::new(0.2, 0.2 + turn).unwrap();
            let c = copy(&circle, over);
            for past in [1e-3, 1.0, 5.0, 10.0] {
                assert_eq!(keeps(&c, over, past), [true; 2], "{turn} {past}");
            }
        }
        let whole = Extent1d::new(0.0, 1.5).unwrap();
        let c = copy(&circle, whole);
        let mut short = 0;
        for k in [0.1, 0.5, 1.0, 3.0, 20.0] {
            let c = paced(&c, k);
            // with `t` for the parameter of equal end weights, this one has `t / (k - (k - 1) t)`: at
            // `t = k / (k - 1)` it has gone to its infinity, and the curve gets no further round than there
            let half = scx_num::fmath::tan(0.25 * 1.5);
            let turn_at = |t: f64| 0.75 + 2.0 * scx_num::fmath::atan((2.0 * t - 1.0) * half);
            let last = turn_at(k / (k - 1.0));
            for (a, b) in [(0.0, 1.0), (0.2, 1.0), (0.0, 0.6), (0.3, 0.7)] {
                let over = Extent1d::new(1.5 * a, 1.5 * b).unwrap();
                let turn = |t: f64| {
                    let v = c.point(t) - Point3::new(3.0, -2.0, 1.0);
                    scx_num::fmath::atan2(v.y, v.x)
                };
                for past in [1e-3, 1.0, 5.0, 10.0] {
                    let want = [
                        k >= 1.0 || turn(over.min()) - 0.1 * past > last,
                        k <= 1.0 || turn(over.max()) + 0.1 * past < last,
                    ];
                    short += want.iter().filter(|w| !**w).count();
                    assert_eq!(keeps(&c, over, past), want, "{k} {a} {b} {past}");
                }
            }
        }
        assert!(short > 4, "{short}");
        // a copy 1.1e-8 off at its middle pole, which a longer way on shows
        let Curve::Nurbs(n) = &c else { unreachable!() };
        let mut at = n.points().to_vec();
        for (x, o) in at[1].iter_mut().zip([3.0, -2.0, 1.0]) {
            *x += 8e-10 * (*x - o);
        }
        let w = n.weights().unwrap().to_vec();
        let off = scx_nurbs::NurbsCurve::new(n.knot_vector().clone(), at, Some(w)).unwrap();
        let off = Curve::Nurbs(std::sync::Arc::new(off));
        assert_eq!(keeps(&off, whole, 1.0), [true; 2]);
        assert_eq!(keeps(&off, whole, 25.0), [false; 2]);
        // an edge that ends inside a spline whose next piece is no arc
        let mut knots = n.knots().to_vec();
        let last = knots.pop().unwrap();
        knots.extend([last + 1.0; 3]);
        let mut at = n.points().to_vec();
        at.extend([[-8.0, 9.0, 1.0], [-20.0, 9.0, 1.0]]);
        let mut w = n.weights().unwrap().to_vec();
        w.extend([1.0, 1.0]);
        let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
        let longer = scx_nurbs::NurbsCurve::new(knots, at, Some(w)).unwrap();
        let longer = Curve::Nurbs(std::sync::Arc::new(longer));
        assert_eq!(keeps(&longer, whole, 1.0), [true, false]);
    }

    /// The same edge, by its spline copy at another pace, reads a rail past its end alike.
    #[test]
    fn a_copy_reads_past_its_end_as_the_arc() {
        let part = half_disc(-3.8);
        let copied = twin(&part);
        for (y, x) in [
            (-1.0, 9.47),
            (-6.5, 6.9),
            (-6.5, 5.0),
            (-7.5, 3.0),
            (-7.9, 1.0),
        ] {
            for foot in [0.35, 0.6, 1.0, 1.5] {
                let (rail, over) = straight([x, y], [x + 0.01, y]);
                let read = [&part, &copied].map(|p| held(p, equal(foot), &rail, over));
                assert_eq!(read[0], read[1], "{x} {y} {foot}");
            }
        }
    }

    /// A chamfer by its width or by a radius sets its foot back as one by that distance does.
    #[test]
    fn the_foot_of_other_sizes() {
        let part = half_disc(0.0);
        let sizes = [
            Size::ChordWidth(Length::from_mm(1.5 * 2.0_f64.sqrt())),
            Size::Radius(Length::from_mm(1.5)),
        ];
        for size in sizes {
            for (y, want) in [(8.49, false), (8.51, true)] {
                let (rail, over) = straight([-0.1, y], [0.1, y]);
                assert_eq!(held(&part, size.clone(), &rail, over), want, "{size:?} {y}");
            }
        }
    }

    /// The least grant that answers is what is spent; every shorter one is Exhausted. A stop comes out
    /// as itself.
    #[test]
    fn the_band_is_paid_for_and_stops() {
        paid_for_and_stops(&half_disc(-6.0));
    }

    /// The same where a spline copy is carried on.
    #[test]
    fn carrying_a_copy_on_is_paid_for_and_stops() {
        paid_for_and_stops(&twin(&half_disc(-3.8)));
    }

    fn paid_for_and_stops(part: &(Brep, EdgeId, FaceId)) {
        for size in [equal(1.5), Size::Radius(Length::from_mm(1.5))] {
            for (rail, over) in [round_rail(0.0, 8.4), straight([-5.0, 8.6], [5.0, 8.6])] {
                let ask = |b: &mut Budget, s: &Stop| holds(part, size.clone(), &rail, over, b, s);
                let mut all = Budget::unlimited();
                let want = ask(&mut all, &Stop::new()).unwrap();
                let least = all.used();
                let exact = ask(&mut Budget::new(least), &Stop::new());
                assert_eq!(exact.unwrap(), want);
                let step = 1 + least as usize / 64;
                for k in (0..least).step_by(step).chain([least - 1]) {
                    let short = ask(&mut Budget::new(k), &Stop::new());
                    let out = matches!(short, Err(InsertError::Exhausted(_)));
                    assert!(out, "{k} of {least}: {short:?}");
                }
                let stop = Stop::new();
                stop.set();
                let stopped = ask(&mut Budget::unlimited(), &stop);
                assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
                // and one set while a side is followed
                let mut late = 0;
                for at in 1..=least {
                    match crate::trace::stops_after(at, |s| ask(&mut Budget::unlimited(), s)) {
                        Err(InsertError::Stopped) => late += 1,
                        other => assert_eq!(other.unwrap(), want, "{at}"),
                    }
                }
                assert!(late > 20, "{late} of {least}");
            }
        }
    }

    /// The work for a rail at the foot all along, which may be read either way, is bounded.
    #[test]
    fn a_rail_at_the_foot_all_along_costs_little() {
        let part = half_disc(0.0);
        let (rail, over) = round_rail(0.0, 8.5);
        let mut all = Budget::unlimited();
        holds(&part, equal(1.5), &rail, over, &mut all, &Stop::new()).unwrap();
        assert!(all.used() < 20_000, "{}", all.used());
    }
}
