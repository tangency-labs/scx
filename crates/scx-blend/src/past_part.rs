// Written for solidcorex. Apache-2.0.
//! Whether a blend's contact line runs past the part within a wall's column
//! ([`runs_past_part`], rows PF5459, PF6593): what decides whether
//! [`crate::round_into_wall`] fills that column before the blend.
//!
//! On each face of a picked edge the lines in from the edge to the contact sweep a strip of the
//! face's plane. Along such a line the part ends at some first exit, and the exit lies in a
//! column or in the open. Which of them it is changes along the edge only where a corner of the
//! part's outline or a column's lies, where the two outlines cross, or where the contact line
//! crosses either. The edge is cut at those places ([`spans`]) and read once in each span, so a
//! narrow opening between two columns has a reading of its own. On a line the exit is likewise
//! read between the crossings of the line with the part and with every column ([`station`]): the
//! first stretch outside the part is wholly inside or wholly outside each column, however short
//! the overlap. Spans and stretches no longer than the resolution are not read.
//!
//! A law's contact is no line: which column holds the exit is still one answer in each span, and
//! whether the contact passes the exit there is read down from the law's enclosure ([`by_law`]).
//!
//! A reading that fails is [`Held::Unknown`], apart from in and out, and a column it leaves
//! undecided declines the route ([`decide`]). So does a set of places that may be incomplete
//! ([`Places::whole`]): an outline that is neither straight nor a circle, or a curved face
//! that passes through the strip's plane, but a cylinder along it, whose two lines there are known. One place read in the open settles the face whatever was not read;
//! that none was found does not, but where the places the contact line itself passes on to or off the part
//! are all known ([`Places::contact`]), and it is on the part between each two: then the part ends at none.
//!
//! pin-shape: the pin reads its loop at 17 points and fills on their word. Those spans are read
//! beside the cuts where the places may be incomplete, and under `Proofs::Sample` they decide,
//! owing [`Owed::PartEnd`](scx_num::cert::Owed::PartEnd), where every one of them lies in the
//! same columns ([`agreed`]). Under `Proofs::Prove` the route declines there.

mod sampled;

use scx_bodyq::{PointClass, pick};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, EntityKind, RegionId};
use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::cert::DecisionSite;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Measure;
use scx_surface::{CurveSurfaceHit, Cylinder, Plane, Surface, intersect_curve};

use crate::carry_on::{Wedge, stopped, stops, wedge};
use crate::insert::InsertError;
use crate::round_into_wall::Pick;
use crate::{BlendAsk, Size};

/// The pin's spans along the picked edge, read where the strip's places may be incomplete.
const SPANS: u32 = 16;

/// How often a span is halved to tell whether a law's contact passes the exit in it.
const HALVINGS: u32 = 10;

/// Whether a column holds the place where a line leaves the part.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Held {
    In,
    Out,
    /// The reading failed: neither of the two.
    Unknown,
}

/// What was read at a place along the edge: the columns' answers where the part ends, and whether
/// the contact is known to lie past that end there.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Reading {
    held: Vec<Held>,
    past: bool,
}

/// The places a strip is read at.
struct Places {
    /// Along the edge, sorted, its ends included.
    cuts: Vec<f64>,
    /// Whether the first exit's column changes at none but these.
    whole: bool,
    /// Whether the contact passes on to or off the part at none but these.
    contact: bool,
}

/// The strip of a face's plane between a picked edge and its blend's contact line.
struct Strip {
    /// The edge's start, its unit direction, and the unit direction into the face.
    start: Point3,
    along: Vec3,
    into: Vec3,
    /// The face's normal.
    normal: Vec3,
    length: f64,
    /// The contact's greatest distance from the edge, or more.
    depth: f64,
    /// Whether the contact is a line at `depth` all along.
    level: bool,
    tol: f64,
}

impl Strip {
    fn at(&self, along: f64, into: f64) -> Point3 {
        self.start + self.along * along + self.into * into
    }

    /// How far along the edge, into the face and off its plane `p` lies.
    fn place(&self, p: Point3) -> [f64; 3] {
        let d = p - self.start;
        [d.dot(self.along), d.dot(self.into), d.dot(self.normal)]
    }

    /// Where `plane` cuts the strip's plane, as far as that lies in the strip or within its
    /// tolerance of it.
    fn cut_by(&self, plane: &Plane) -> CutBy {
        let n = plane.frame().z().as_vec();
        // `a x + b y = c`, `x` along the edge and `y` into the face
        let (a, b) = (n.dot(self.along), n.dot(self.into));
        let c = n.dot(plane.frame().origin() - self.start);
        let steep = scx_num::fmath::hypot(a, b);
        // along the strip's plane or nearly: clear of the strip, or on it all over, where the
        // face's own edges are its outline
        let sway = steep * (self.length + self.depth + 4.0 * self.tol);
        if c.abs() - sway > self.tol || c.abs() + sway <= self.tol {
            return CutBy::Misses;
        }
        // the line is placed to the tolerance over the whole strip
        if steep * self.tol <= 1e-12 * (self.length + self.depth) {
            return CutBy::Unclear;
        }
        let (from, way) = (
            [a * c / (steep * steep), b * c / (steep * steep)],
            [-b / steep, a / steep],
        );
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for ((from, way), far) in from.into_iter().zip(way).zip([self.length, self.depth]) {
            let (least, most) = (-self.tol, far + self.tol);
            if way == 0.0 {
                if from < least || from > most {
                    return CutBy::Misses;
                }
                continue;
            }
            let (s, t) = ((least - from) / way, (most - from) / way);
            (lo, hi) = (lo.max(s.min(t)), hi.min(s.max(t)));
        }
        let at = |s: f64| self.at(from[0] + way[0] * s, from[1] + way[1] * s);
        if lo < hi {
            CutBy::Line([at(lo), at(hi)])
        } else {
            CutBy::Misses
        }
    }

    /// Where the cylinder `c` cuts the strip's plane, its axis along that plane: in the two lines of
    /// it there, each the plane's square to the strip's along it (row PF12540). `None` where the
    /// axis leans to the plane more than moves a line by the tolerance over the strip, to first order.
    ///
    /// They are places to look at, not proved crossings: where the cylinder all but touches the plane
    /// and its axis leans a little, one may end within the strip. A place where nothing changes adds a
    /// division and no material.
    fn cut_by_cylinder(&self, c: &Cylinder) -> Option<[CutBy; 2]> {
        let (axis, r) = (c.frame().z().as_vec(), c.radius().mm());
        let from = self.start - c.frame().origin();
        let off = from.dot(self.normal);
        let half = ((r - off) * (r + off)).max(0.0).sqrt();
        // how far the axis comes nearer the plane from its origin to the strip's far end
        let reach = from.length() + self.length + self.depth;
        let lean = axis.dot(self.normal).abs() * reach;
        // (written so that a not-a-number is no line)
        if !(half > 0.0 && lean * r <= 1e-3 * self.tol * half) {
            return None;
        }
        let across = Vec3::from(self.normal.cross(axis).normalized()?);
        let foot = c.frame().origin() + self.normal * off;
        let mut cuts = [CutBy::Misses; 2];
        for (cut, side) in cuts.iter_mut().zip([-half, half]) {
            let frame = Frame::new(foot + across * side, across, axis)?;
            *cut = self.cut_by(&Plane::new(frame));
        }
        Some(cuts)
    }

    /// The two points where the circle `c`, carried on all round, passes through the strip's plane
    /// (row PF12540). `None` where it leans to the plane, or comes near to touching it, so that a
    /// rounding moves them far.
    fn met_by_circle(&self, c: &Circle) -> Option<[Point3; 2]> {
        let (centre, axis, r) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
        let steep = self.normal - axis * self.normal.dot(axis);
        let (sine, to) = steep.length_and_unit()?;
        let to = Vec3::from(to);
        let off = (self.start - centre).dot(self.normal) / sine;
        let half = ((r - off) * (r + off)).max(0.0).sqrt();
        // (written so that a not-a-number is no point)
        if !(sine >= 0.5 && half >= 1e-3 * r) {
            return None;
        }
        let across = axis.cross(to) * half;
        let foot = centre + to * off;
        Some([foot - across, foot + across])
    }

    /// The part of the line between `ends` that lies in the strip or within its tolerance of it,
    /// each end along the edge and into the face.
    fn within(&self, ends: [Point3; 2]) -> Option<[[f64; 2]; 2]> {
        let [p, q] = ends.map(|p| {
            let [x, y, _] = self.place(p);
            [x, y]
        });
        let way = [q[0] - p[0], q[1] - p[1]];
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for ((from, way), far) in p.into_iter().zip(way).zip([self.length, self.depth]) {
            let (least, most) = (-self.tol, far + self.tol);
            if way == 0.0 {
                if from < least || from > most {
                    return None;
                }
                continue;
            }
            let (s, t) = ((least - from) / way, (most - from) / way);
            (lo, hi) = (lo.max(s.min(t)), hi.min(s.max(t)));
        }
        let at = |s: f64| [p[0] + way[0] * s, p[1] + way[1] * s];
        (lo < hi).then(|| [at(lo), at(hi)])
    }

    /// How far along the edge the straight outlines `a` and `b` cross in the strip. `None` where
    /// they do not, and where one runs along the other within the tolerance: nothing changes
    /// there between their corners, which are places already.
    fn crossing(&self, a: [Point3; 2], b: [Point3; 2]) -> Option<f64> {
        let (a, b) = (self.within(a)?, self.within(b)?);
        let off = |p: [f64; 2], [c, d]: [[f64; 2]; 2]| {
            let (u, v) = (d[0] - c[0], d[1] - c[1]);
            (u * (p[1] - c[1]) - v * (p[0] - c[0])) / scx_num::fmath::hypot(u, v)
        };
        // each line's ends lie either side of the other, or on it
        let meets = |of: [[f64; 2]; 2], line| {
            let [p, q] = of.map(|p| off(p, line));
            let on = |d: f64| d.abs() <= self.tol;
            ((!on(p) || !on(q)) && (p * q <= 0.0 || on(p) || on(q))).then_some([p, q])
        };
        let ([p, q], _) = (meets(a, b)?, meets(b, a)?);
        let share = if p == q {
            0.0
        } else {
            (p / (p - q)).clamp(0.0, 1.0)
        };
        Some(a[0][0] + (a[1][0] - a[0][0]) * share)
    }

    /// Whether the box of `points` misses the strip.
    fn misses(&self, points: &[[f64; 3]]) -> bool {
        let clear = |k: usize, lo: f64, hi: f64| {
            let of = |p: &[f64; 3]| p.get(k).copied().unwrap_or(0.0);
            points.iter().all(|p| of(p) < lo - self.tol)
                || points.iter().all(|p| of(p) > hi + self.tol)
        };
        clear(0, 0.0, self.length) || clear(1, 0.0, self.depth) || clear(2, 0.0, 0.0)
    }
}

/// Where a plane cuts a strip's plane, within the strip.
#[derive(Debug, Clone, Copy, PartialEq)]
enum CutBy {
    Misses,
    /// Along the line between these.
    Line([Point3; 2]),
    /// The two planes are too near parallel to tell.
    Unclear,
}

/// A piece of a body's outline in a strip's plane.
struct InPlane {
    /// `None` for a face's own line through the plane, which is no edge.
    curve: Option<(Curve, Extent1d)>,
    ends: [Point3; 2],
    straight: bool,
    /// A circle's centre, along the edge and into the face, and its radius.
    circle: Option<([f64; 2], f64)>,
}

/// For each of the columns `aboves` (their prisms), whether the contact line of a picked edge's
/// blend on its flat face runs past what the part `without` the walls' solid carries on of that
/// face, the part ending within the column (row PF5459). Not one is, on a face where the part
/// ends in the open anywhere along the edge: the blend meets the face's own far edge there, as
/// on the part without any wall (row PF6593). Read on each picked edge that is straight between
/// planes ([`crate::carry_on::wedge`]), at the blend's own setback on each face (row PF5612,
/// t2's 1218zz91 audit): an equal chamfer's distance on both, an unequal or angle chamfer's or a
/// chord width's own on each ([`Size::setbacks`]), a round's radius over the tangent of half the
/// faces' angle, a law's value at the point; no other edge fills a column.
///
/// Read beside the picked edge as it is on `drawn`, the part with its walls. Without them the edge can run
/// on past its end, and there the contact of an edge that is not square to the part's side leaves the
/// part beside that side. That is no floor too thin for the blend, and a column filled for it stands over
/// the edge's other face past the end, where the blend then stops short (issue 4060). (A law's edge is
/// not run on.)
///
/// `None` where a failed reading leaves a column undecided. Every reading draws on one budget.
///
/// # Errors
///
/// That budget spent, or a stop.
pub(crate) fn runs_past_part(
    (drawn, without): (&Brep, &Brep),
    aboves: &[Brep],
    each: &[Pick],
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<bool>>, InsertError> {
    let mut budget = cx.budget();
    let past = read_all((drawn, without), aboves, each, asks, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    past
}

fn read_all(
    (drawn, without): (&Brep, &Brep),
    aboves: &[Brep],
    each: &[Pick],
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<bool>>, InsertError> {
    let mut past = vec![false; aboves.len()];
    if aboves.is_empty() {
        return Ok(Some(past));
    }
    let tol = cx.doc.resolution().approx().mm();
    for p in each {
        let Some(ask) = asks.get(p.ask) else {
            continue;
        };
        let Some(w) = wedge(without, p.edge, p.reach, budget, cx)? else {
            continue;
        };
        let angle = scx_num::fmath::acos(w.into[0].dot(w.into[1]).clamp(-1.0, 1.0));
        let tan_h = scx_num::fmath::tan(0.5 * angle);
        if !(tan_h > 0.0 && tan_h.is_finite()) {
            continue;
        }
        // the law on the edge, read at each point's share of it
        let law = match &ask.size {
            Size::Law(l) => {
                let Some(edge) = without.edge(p.edge) else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let ends = [edge.start().id(), edge.end().id()];
                let Ok(on) = l.on(p.edge, curve, [interval.min(), interval.max()], ends) else {
                    continue;
                };
                Some((on, l.measure(), [interval.min(), interval.max()]))
            }
            _ => None,
        };
        let fixed: [f64; 2] = match &ask.size {
            Size::Radius(r) => [r.mm() / tan_h; 2],
            Size::Law(_) => [0.0; 2],
            size => match size.setbacks(p.edge, w.faces, angle) {
                Ok(Some(b)) => b,
                _ => continue,
            },
        };
        // each reading below may go through a net's stated estimate ([`outside`])
        for b in aboves.iter().chain([without]) {
            cx.rest_on_nets(b);
        }
        for ((into, normal), fixed) in w.into.into_iter().zip(w.normals).zip(fixed) {
            // the setback over the size, and over the shares `t` of the edge
            let back = |v: f64, measure| match measure {
                Measure::Radius => v / tan_h,
                Measure::ChordWidth => v / (2.0 * scx_num::fmath::sin(0.5 * angle)),
            };
            let over = |[a, b]: [f64; 2]| match &law {
                None => Some([fixed; 2]),
                Some((on, measure, [ta, tb])) => {
                    let at = |t: f64| ta + (tb - ta) * t;
                    let v = on.range(at(a), at(b))?;
                    Some([back(v.lo.max(0.0), *measure), back(v.hi, *measure)])
                }
            };
            let Some([_, depth]) = over([0.0, 1.0]) else {
                return Ok(None);
            };
            let [from, to] = if law.is_none() {
                own_stretch(drawn, &w)
            } else {
                [0.0, (w.end - w.start).length()]
            };
            let strip = Strip {
                start: w.start + w.along * from,
                along: w.along,
                into,
                normal,
                length: to - from,
                depth,
                level: law.is_none(),
                tol,
            };
            if !(strip.depth > tol && strip.depth.is_finite() && strip.length > tol) {
                continue;
            }
            let Some(places) = places(without, aboves, &strip, budget, cx)? else {
                return Ok(None);
            };
            let mut readings = Vec::new();
            for [a, b] in stretches(&places.cuts, tol) {
                let read = if strip.level {
                    let s = 0.5 * (a + b);
                    let line = [strip.at(s, 0.0), strip.at(s, strip.depth)];
                    station(without, aboves, line, tol, budget, cx)?
                        .map(|held| Reading { held, past: true })
                } else {
                    by_law(without, aboves, &strip, &over, [a, b], HALVINGS, budget, cx)?
                };
                let Some(read) = read else {
                    continue;
                };
                let open = read.open();
                readings.push(read);
                // one place in the open settles the face
                if open {
                    break;
                }
            }
            let whole = places.whole || (readings.is_empty() && places.contact);
            let fills = if whole || readings.iter().any(Reading::open) {
                decide(&readings, aboves.len())
            } else {
                // sampled (Owed::PartEnd): only where the readings agree, so a declined side
                // leaves no mark
                let agreed = agreed(&readings, aboves.len());
                let d = cx.fork_decision_when(
                    DecisionSite::PartEnd,
                    agreed,
                    |_, agreed| Ok::<_, InsertError>(agreed.is_some()),
                    |_, _| Ok(None),
                    |_, licence, agreed| sampled::filled(licence, agreed),
                )?;
                cx.settle(d, None)
            };
            let Some(fills) = fills else {
                return Ok(None);
            };
            for (past, fill) in past.iter_mut().zip(fills) {
                *past |= fill;
            }
        }
    }
    Ok(Some(past))
}

/// Where along the edge of `w`, from its start, that edge runs as it is on `drawn`; all of it where it is
/// no edge there.
fn own_stretch(drawn: &Brep, w: &Wedge) -> [f64; 2] {
    let whole = (w.end - w.start).length();
    let at = |v| {
        Some(
            (drawn.vertex(v)?.point() - w.start)
                .dot(w.along)
                .clamp(0.0, whole),
        )
    };
    let ends = drawn.edge(w.edge).map(scx_brep::Edge::ends);
    match ends.map(|[a, b]| (at(a), at(b))) {
        Some((Some(a), Some(b))) => [a.min(b), a.max(b)],
        _ => [0.0, whole],
    }
}

impl Reading {
    /// Whether the part is known to end in the open here, short of the contact.
    fn open(&self) -> bool {
        self.past && self.held.iter().all(|&h| h == Held::Out)
    }
}

/// Which of `columns` columns are filled for a face whose places read `readings`, every place
/// there is: none where the part ends in the open at any of them, else each column that holds an
/// end the contact passes. `None` where a reading leaves either undecided.
fn decide(readings: &[Reading], columns: usize) -> Option<Vec<bool>> {
    if readings.iter().any(Reading::open) {
        return Some(vec![false; columns]);
    }
    // no column known to hold this end: it may be in the open
    if !readings.iter().all(|r| r.held.contains(&Held::In)) {
        return None;
    }
    (0..columns)
        .map(|c| {
            let read = |past: &[bool], h: Held| {
                readings
                    .iter()
                    .any(|r| past.contains(&r.past) && r.held.get(c) == Some(&h))
            };
            if read(&[true], Held::In) {
                Some(true)
            } else if read(&[false], Held::In) || read(&[true, false], Held::Unknown) {
                None
            } else {
                Some(false)
            }
        })
        .collect()
}

/// [`decide`] where the places may not be all there are: a column is filled where it holds the
/// part's end at every one of them. `None` where a column holds it at some and not at others, for
/// its own end is then in the strip and what lies past it was not all read, or where a reading
/// failed.
fn agreed(readings: &[Reading], columns: usize) -> Option<Vec<bool>> {
    let Some(first) = readings.first() else {
        return Some(vec![false; columns]);
    };
    if !(readings.iter().all(|r| r.past && r.held == first.held)
        && first.held.contains(&Held::In)
        && !first.held.contains(&Held::Unknown))
    {
        return None;
    }
    Some(first.held.iter().map(|&h| h == Held::In).collect())
}

/// Whether a law's contact passes the part's end between `a` and `b` along the edge, no place of
/// the strip between them, and the columns that hold that end: `None` where it does not. `over` is
/// the least and greatest setback over shares of the edge.
///
/// Between two places the part's outlines run on without meeting, each one way in from the edge, so
/// a line at each end that finds the part whole as far as the greatest setback between them says
/// the same of every line between. Else the stretch is halved, `halvings` times at most; what that
/// leaves is not known to be past ([`Reading::past`]).
fn by_law(
    without: &Brep,
    aboves: &[Brep],
    strip: &Strip,
    over: &impl Fn([f64; 2]) -> Option<[f64; 2]>,
    [a, b]: [f64; 2],
    halvings: u32,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Reading>, InsertError> {
    let tol = strip.tol;
    let share = |s: f64| s / strip.length;
    let unknown = || {
        Ok(Some(Reading {
            held: vec![Held::Unknown; aboves.len()],
            past: false,
        }))
    };
    let mid = 0.5 * (a + b);
    let Some([_, back]) = over([share(mid); 2]) else {
        return unknown();
    };
    if back > tol {
        let line = [strip.at(mid, 0.0), strip.at(mid, back)];
        if let Some(held) = station(without, aboves, line, tol, budget, cx)? {
            return Ok(Some(Reading { held, past: true }));
        }
    }
    let Some([_, most]) = over([share(a), share(b)]) else {
        return unknown();
    };
    if most <= tol {
        return Ok(None);
    }
    // off the places themselves, where the outlines turn or meet
    let mut short = None;
    for s in [a + tol, b - tol] {
        let line = [strip.at(s, 0.0), strip.at(s, most)];
        short = short.or(first_exit(without, aboves, line, tol, budget, cx)?);
    }
    let Some(held) = short else {
        return Ok(None);
    };
    if halvings == 0 || b - a <= 4.0 * tol {
        return Ok(Some(Reading { held, past: false }));
    }
    let mut left = None;
    for half in [[a, mid], [mid, b]] {
        let read = by_law(without, aboves, strip, over, half, halvings - 1, budget, cx)?;
        match read {
            // one answer holds from place to place
            Some(r) if r.past => return Ok(Some(r)),
            r => left = left.or(r),
        }
    }
    Ok(left)
}

/// `got`'s value, `None` where the reading failed.
///
/// # Errors
///
/// A spent budget or a stop.
fn known<T, E>(
    got: Result<T, E>,
    kind: impl Fn(&E) -> ErrorKind,
    cx: &Cx<'_>,
) -> Result<Option<T>, InsertError> {
    match got {
        Ok(v) => Ok(Some(v)),
        Err(e) if stops(kind(&e)) => Err(stopped(kind(&e), cx)),
        Err(_) => Ok(None),
    }
}

/// Whether `p` is outside `body`, off its boundary; `None` where it is not read.
fn outside(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let got = scx_bodyq::classify_witness_under(body, p, cx.settings.proofs, budget, cx.stop);
    let class = known(got, scx_bodyq::BodyqError::kind, cx)?;
    Ok(class.map(|c| matches!(c, PointClass::In(r) if r == RegionId::OUTSIDE)))
}

/// The stretches between consecutive `cuts` (sorted) longer than `tol`, a cut within `tol` of the
/// one before it the same cut.
fn stretches(cuts: &[f64], tol: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    let mut last: Option<f64> = None;
    for &c in cuts {
        match last {
            Some(l) if c - l <= tol => {}
            Some(l) => {
                out.push([l, c]);
                last = Some(c);
            }
            None => last = Some(c),
        }
    }
    out
}

/// Whether each column holds the place where the line from the edge to the contact (`line`)
/// first leaves the part; `None` where the contact is on the part.
fn station(
    without: &Brep,
    aboves: &[Brep],
    line: [Point3; 2],
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Held>>, InsertError> {
    match outside(without, line[1], budget, cx)? {
        Some(true) => first_exit(without, aboves, line, tol, budget, cx),
        Some(false) => Ok(None),
        None => Ok(Some(vec![Held::Unknown; aboves.len()])),
    }
}

/// Whether each column holds the place where `line` first leaves the part; `None` where it does
/// not by more than the resolution.
fn first_exit(
    without: &Brep,
    aboves: &[Brep],
    line: [Point3; 2],
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Held>>, InsertError> {
    let unknown = || Ok(Some(vec![Held::Unknown; aboves.len()]));
    let [from, contact] = line;
    let Some((back, into)) = (contact - from).length_and_unit() else {
        return Ok(None);
    };
    let into = Vec3::from(into);
    let Some(mut cuts) = crossings(without, from, into, back, budget, cx)? else {
        return unknown();
    };
    let mut read = Vec::with_capacity(aboves.len());
    for above in aboves {
        let own = crossings(above, from, into, back, budget, cx)?;
        read.push(own.is_some());
        cuts.extend(own.into_iter().flatten());
    }
    cuts.extend([0.0, back]);
    cuts.sort_by(f64::total_cmp);
    for [a, b] in stretches(&cuts, tol) {
        let p = from + into * (0.5 * (a + b));
        match outside(without, p, budget, cx)? {
            Some(true) => {}
            Some(false) => continue,
            None => return unknown(),
        }
        let mut held = Vec::with_capacity(aboves.len());
        for (above, read) in aboves.iter().zip(read) {
            let out = if read {
                outside(above, p, budget, cx)?
            } else {
                None
            };
            held.push(match out {
                Some(true) => Held::Out,
                Some(false) => Held::In,
                None => Held::Unknown,
            });
        }
        return Ok(Some(held));
    }
    // the part ends within the resolution of the line's end, if it does
    Ok(None)
}

/// How far along the line from `from` along `into`, before `back`, it crosses `body`: its faces,
/// and the edges and corners of the faces it runs in. `None` where that is not read.
fn crossings(
    body: &Brep,
    from: Point3,
    into: Vec3,
    back: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<f64>>, InsertError> {
    let mut cuts = Vec::new();
    for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
        let hits = pick(body, from, into, kind, Length::ZERO, budget, cx.stop);
        let Some(hits) = known(hits, scx_bodyq::BodyqError::kind, cx)? else {
            return Ok(None);
        };
        cuts.extend(hits.iter().map(|h| h.depth).filter(|&d| d < back));
    }
    Ok(Some(cuts))
}

/// The places along the edge where the first exit may pass from one column to another or to the open
/// (see the module). `None` where a crossing is not read.
fn places(
    without: &Brep,
    aboves: &[Brep],
    strip: &Strip,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Places>, InsertError> {
    let mut cuts = vec![0.0, strip.length];
    let (part, through, turned) = in_plane(without, strip, &mut cuts);
    // a curved side of the part passes through the strip's plane somewhere, by its box: the contact line itself
    // then tells where it passes on to or off the part
    // perf: PF13634: there, one more picking ray of the part, its faces, edges and corners
    let contact = strip.level
        && if through {
            let from = strip.at(0.0, strip.depth);
            let met = crossings(without, from, strip.along, strip.length, budget, cx)?;
            let read = met.is_some();
            cuts.extend(met.into_iter().flatten());
            read
        } else {
            true
        };
    let mut whole = !through && !turned;
    let mut columns = Vec::new();
    for above in aboves {
        let (edges, through, turned) = in_plane(above, strip, &mut cuts);
        whole &= !through && !turned;
        columns.push(edges);
    }
    let level = [
        strip.at(0.0, strip.depth),
        strip.at(strip.length, strip.depth),
    ];
    for (i, edges) in core::iter::once(&part).chain(&columns).enumerate() {
        for e in edges {
            if strip.level && !across(e, level, strip, &mut cuts, budget, cx)? {
                return Ok(None);
            }
            // each pair of outlines once
            for other in columns.iter().skip(i).flatten() {
                let read = if other.straight {
                    across(e, other.ends, strip, &mut cuts, budget, cx)?
                } else if e.straight {
                    across(other, e.ends, strip, &mut cuts, budget, cx)?
                } else if let (Some(a), Some(b)) = (e.circle, other.circle) {
                    cuts.extend(circles_meet(a, b, strip.tol));
                    true
                } else {
                    whole = false;
                    true
                };
                if !read {
                    return Ok(None);
                }
            }
        }
    }
    if !whole {
        cuts.extend((1..SPANS).map(|i| strip.length * f64::from(i) / f64::from(SPANS)));
    }
    cuts.retain(|c| (0.0..=strip.length).contains(c));
    cuts.sort_by(f64::total_cmp);
    Ok(Some(Places {
        cuts,
        whole,
        contact,
    }))
}

/// The first coordinates of the points where two circles, each its centre and radius, meet, or come
/// within `tol` of touching.
fn circles_meet((c, r): ([f64; 2], f64), (d, q): ([f64; 2], f64), tol: f64) -> Vec<f64> {
    let (x, y) = (d[0] - c[0], d[1] - c[1]);
    let apart = scx_num::fmath::hypot(x, y);
    if apart <= tol || apart > r + q + tol || apart < (r - q).abs() - tol {
        return Vec::new();
    }
    // from the first centre to the line through both points, and along that line to each
    let to = (apart * apart + r * r - q * q) / (2.0 * apart);
    let half = (r * r - to * to).max(0.0).sqrt();
    let foot = c[0] + x * to / apart;
    let off = y * half / apart;
    vec![foot - off, foot + off]
}

/// The edges of `body` in the strip's plane that its box meets, their corners added to `cuts`
/// (and the sides and the middle of a circle, where a line in from the edge touches it and where its
/// way in from the edge turns), with the corners of the edges that stand on the plane and where
/// straight ones and circles pass through it. A flat face that passes through the plane is outlined there by a
/// line, all of which is given ([`Strip::cut_by`]), and a cylinder along the plane by two
/// ([`Strip::cut_by_cylinder`]): the places past the face's own ends are places
/// where nothing changes. And whether the body passes through the plane in the strip any other
/// way, so its outline there is not all known, and whether a curved edge there is no circle, whose
/// turns are not cut at.
fn in_plane(body: &Brep, strip: &Strip, cuts: &mut Vec<f64>) -> (Vec<InPlane>, bool, bool) {
    let mut out = Vec::new();
    let (mut through, mut turned) = (false, false);
    let corners = |b: Extent3d| -> Vec<[f64; 3]> {
        let (lo, hi) = (b.min(), b.max());
        (0..8_u8)
            .map(|i| {
                let of = |bit: u8, lo: f64, hi: f64| if i & bit == 0 { lo } else { hi };
                strip.place(Point3::new(
                    of(1, lo.x, hi.x),
                    of(2, lo.y, hi.y),
                    of(4, lo.z, hi.z),
                ))
            })
            .collect()
    };
    let off = |points: &[[f64; 3]], side: f64| points.iter().any(|p| p[2] * side > strip.tol);
    for f in body.faces() {
        // the surface's own box: the face's is grown by its accuracy and the resolution, so
        // that every side standing on the plane would reach past it
        let Some(b) = f.surface_box() else {
            through = true;
            continue;
        };
        let c = corners(b);
        if strip.misses(&c) || !(off(&c, 1.0) && off(&c, -1.0)) {
            continue;
        }
        let lines = match f.surface() {
            Surface::Plane(plane) => [strip.cut_by(plane), CutBy::Misses],
            Surface::Cylinder(c) => strip.cut_by_cylinder(c).unwrap_or([CutBy::Unclear; 2]),
            _ => [CutBy::Unclear; 2],
        };
        for line in lines {
            match line {
                CutBy::Misses => {}
                CutBy::Line(ends) => {
                    cuts.extend(ends.map(|p| strip.place(p)[0]));
                    out.push(InPlane {
                        curve: None,
                        ends,
                        straight: true,
                        circle: None,
                    });
                }
                CutBy::Unclear => through = true,
            }
        }
    }
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if edge
            .bounding_box()
            .is_some_and(|b| strip.misses(&corners(b)))
        {
            continue;
        }
        let ends = [edge.start().point(), edge.end().point()];
        let straight = crate::flat::line_of(curve, *interval, strip.tol).is_some();
        let flat = |p: Point3| strip.place(p)[2].abs() <= strip.tol;
        for p in ends.into_iter().filter(|&p| flat(p)) {
            cuts.push(strip.place(p)[0]);
        }
        let (lo, hi) = (interval.min(), interval.max());
        let lies = ends.into_iter().all(flat)
            && (straight
                || (1..8_u8).all(|i| flat(curve.point(lo + (hi - lo) * f64::from(i) / 8.0))));
        if !lies {
            if straight {
                let [a, b] = ends.map(|p| strip.place(p));
                if a[2].min(b[2]) < -strip.tol && a[2].max(b[2]) > strip.tol {
                    let share = a[2] / (a[2] - b[2]);
                    cuts.push(a[0] + (b[0] - a[0]) * share);
                }
            } else {
                let b = curve.enclose_tight_over(lo, hi);
                let c = Extent3d::from_corners(
                    Point3::new(b.x.lo, b.y.lo, b.z.lo),
                    Point3::new(b.x.hi, b.y.hi, b.z.hi),
                );
                let passes = c.is_none_or(|b| {
                    let c = corners(b);
                    off(&c, 1.0) && off(&c, -1.0)
                });
                if passes {
                    let met = match curve {
                        Curve::Circle(c) => strip.met_by_circle(c),
                        _ => None,
                    };
                    through |= met.is_none();
                    cuts.extend(met.into_iter().flatten().map(|p| strip.place(p)[0]));
                }
            }
            continue;
        }
        let circle = if let Curve::Circle(c) = curve {
            let ([x, y, _], r) = (strip.place(c.frame().origin()), c.radius().mm());
            cuts.extend([x - r, x, x + r]);
            Some(([x, y], r))
        } else {
            turned |= !straight;
            None
        };
        out.push(InPlane {
            curve: Some((curve.clone(), *interval)),
            ends,
            straight,
            circle,
        });
    }
    (out, through, turned)
}

/// Adds to `cuts` where the edge `e` crosses the line through `line` in the strip's plane.
/// `false` where that is not read.
fn across(
    e: &InPlane,
    line: [Point3; 2],
    strip: &Strip,
    cuts: &mut Vec<f64>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let [a, b] = line;
    if e.straight {
        cuts.extend(strip.crossing(e.ends, line));
        return Ok(true);
    }
    // the plane standing on the line, square to the face
    let plane = (b - a)
        .length_and_unit()
        .and_then(|(_, d)| Frame::new(a, Vec3::from(d).cross(strip.normal), strip.normal));
    let far = 4.0
        * (strip.length
            + strip.depth
            + (b - a).length()
            + e.ends.iter().map(|p| (*p - a).length()).fold(0.0, f64::max));
    let (Some(plane), Some(wide)) = (plane, Extent2d::from_bounds(-far, -far, far, far)) else {
        return Ok(false);
    };
    let Some((curve, interval)) = &e.curve else {
        return Ok(false);
    };
    let hits = intersect_curve(
        curve,
        interval,
        &Surface::Plane(Plane::new(plane)),
        &wide,
        cx.doc.resolution(),
        budget,
        cx.stop,
    );
    let Some(hits) = known(hits, scx_surface::SurfaceError::kind, cx)? else {
        return Ok(false);
    };
    // an edge along the line changes nothing between its corners, which are cuts already
    cuts.extend(hits.iter().filter_map(|h| match h {
        CurveSurfaceHit::Point { point, .. } => Some(strip.place(*point)[0]),
        CurveSurfaceHit::Overlap { .. } => None,
    }));
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::indexing_slicing
    )]

    use std::sync::Arc;

    use super::{CutBy, Held, Reading, Strip, circles_meet, decide, runs_past_part};
    use crate::insert::InsertError;
    use crate::past_opening::prism;
    use crate::round_into_wall::Pick;
    use crate::{BlendAsk, Chamfer, EdgeLaw, Size};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings, decided, settle};
    use scx_brep::{Brep, Document};
    use scx_num::budget::Stop;
    use scx_num::cert::{Owed, Proofs};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::Segment;
    use scx_surface::Plane;
    use scx_surface::blend::{LawRound, Measure, Section};

    /// A piece of an outline: a line's two points or a cubic's four.
    type Piece = Vec<[f64; 2]>;
    /// An outline, counter-clockwise.
    type Ring = Vec<Piece>;

    fn slab([x0, x1]: [f64; 2], [y0, y1]: [f64; 2]) -> Ring {
        vec![
            vec![[x0, y0], [x1, y0]],
            vec![[x1, y0], [x1, y1]],
            vec![[x1, y1], [x0, y1]],
            vec![[x0, y1], [x0, y0]],
        ]
    }

    /// The prism of `ring` between z -20 and 0, turned end for end about `x = 8` where `turned`.
    fn solid(ring: &[Piece], turned: bool) -> Brep {
        let at = |&[x, y]: &[f64; 2]| Point2::new(if turned { 16.0 - x } else { x }, y);
        let mut outer: Vec<Segment> = ring
            .iter()
            .map(|c| match c.iter().map(at).collect::<Vec<_>>()[..] {
                [a, b] => Segment::line(a, b),
                [start, c1, c2, end] => Segment::Cubic { start, c1, c2, end },
                _ => panic!("{c:?}"),
            })
            .collect();
        if turned {
            outer = outer.iter().rev().map(Segment::reversed).collect();
        }
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        prism(&frame, outer, Vec::new(), [-20.0, 0.0], &mut cx)
            .unwrap()
            .unwrap()
    }

    /// What is asked of the edge `y = 0, z = 0` of the part: a chamfer of 16, or a round by a law's
    /// Bernstein values from `x = 0`.
    #[derive(Clone, Copy)]
    enum Ask {
        Chamfer,
        Law([f64; 3]),
    }

    struct Read {
        past: Result<Option<Vec<bool>>, InsertError>,
        charged: u64,
        /// Whether the answer owes [`Owed::PartEnd`].
        owes: bool,
    }

    /// The columns filled for `ask` on `part`, whose top is the plane `z = 0`.
    fn read(part: &[Piece], columns: &[Ring], turned: bool, ask: Ask, settings: &Settings) -> Read {
        let mut part = solid(part, turned);
        let aboves: Vec<Brep> = columns.iter().map(|c| solid(c, turned)).collect();
        let on = |p: Point3| p.y.abs() < 1e-9 && p.z.abs() < 1e-9;
        let edge = part
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap();
        let first = if turned { 16.0 } else { 0.0 };
        let from = [edge.start(), edge.end()]
            .into_iter()
            .find(|v| (v.point().x - first).abs() < 1e-9)
            .unwrap()
            .id();
        let edge = edge.id();
        let (size, reach) = match ask {
            Ask::Chamfer => (Size::Chamfer(Chamfer::Equal(Length::from_mm(16.0))), 16.0),
            Ask::Law(v) => {
                let law = EdgeLaw::new(
                    Measure::Radius,
                    LawRound::CrossSection,
                    &v.map(Length::from_mm),
                    from,
                );
                let most = v.into_iter().fold(0.0, f64::max);
                (Size::Law(Arc::new(law.unwrap())), most)
            }
        };
        let asks = [BlendAsk {
            edges: vec![edge],
            size,
            section: Section::Chord,
        }];
        let each = [Pick {
            edge,
            ask: 0,
            reach,
        }];
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mark = scratch.owed_mark();
        let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
        let past = runs_past_part((&part, &part), &aboves, &each, &asks, &mut cx);
        let charged = scratch.charged();
        let _ = settle(&mut part, &mut scratch, mark);
        let owes = decided(&part).iter().any(|&(_, o)| o == Owed::PartEnd);
        Read {
            past,
            charged,
            owes,
        }
    }

    /// The columns filled for a chamfer of 16 on a part 16 long and 10 deep, and the work charged;
    /// `limit` the budget.
    fn past(
        columns: &[[[f64; 2]; 2]],
        turned: bool,
        limit: Option<u64>,
    ) -> (Result<Option<Vec<bool>>, InsertError>, u64) {
        let columns: Vec<Ring> = columns.iter().map(|&[x, y]| slab(x, y)).collect();
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let part = slab([0.0, 16.0], [0.0, 10.0]);
        let got = read(&part, &columns, turned, Ask::Chamfer, &settings);
        assert!(!got.owes);
        (got.past, got.charged)
    }

    /// `columns` read in both orders and from both ends of the edge.
    fn reads(columns: &[[[f64; 2]; 2]], want: &[bool]) {
        let back: Vec<_> = columns.iter().rev().copied().collect();
        let want_back: Vec<bool> = want.iter().rev().copied().collect();
        for turned in [false, true] {
            assert_eq!(past(columns, turned, None).0.unwrap().unwrap(), want);
            assert_eq!(past(&back, turned, None).0.unwrap().unwrap(), want_back);
        }
    }

    /// The part ends at 10 of the 16 to the contact, 0.005 short of the column's far side: less
    /// than the 16 / 1024 the exit was once placed to, which read it in the open.
    #[test]
    fn a_column_reaching_a_hair_past_the_part_holds_its_end() {
        reads(&[[[-1.0, 17.0], [9.0, 10.005]]], &[true]);
        // and one that stops at the part's end or short of it holds nothing
        reads(&[[[-1.0, 17.0], [9.0, 10.0]]], &[false]);
        reads(&[[[-1.0, 17.0], [9.0, 9.995]]], &[false]);
    }

    /// Two columns with an opening 0.4 wide between them, inside one of the 16 spans along the
    /// edge: the part ends in the open there, so neither is filled. Closed, both are.
    #[test]
    fn a_narrow_opening_between_two_columns_is_read() {
        let pair = |to: f64| [[[-1.0, 8.3], [9.0, 20.0]], [[to, 17.0], [9.0, 20.0]]];
        reads(&pair(8.7), &[false, false]);
        reads(&pair(8.3), &[true, true]);
        reads(&pair(8.0), &[true, true]);
    }

    /// A column that runs past the part beside one the part's end never reaches.
    #[test]
    fn only_the_column_that_holds_the_end_is_filled() {
        reads(
            &[[[-1.0, 17.0], [9.0, 20.0]], [[-1.0, 17.0], [11.0, 20.0]]],
            &[true, false],
        );
    }

    /// Two columns, one reading of the first failed: undecided unless another reading settles it,
    /// whatever the order of the columns and of the stations.
    #[test]
    fn a_failed_reading_is_neither_open_nor_held() {
        use Held::{In, Out, Unknown};
        type Case = (&'static [[Held; 2]], Option<[bool; 2]>);
        let cases: [Case; 6] = [
            // the other column holds that end: the face is not open, the first column undecided
            (&[[Unknown, In], [Out, In]], None),
            // the first holds another end, so it is filled either way
            (&[[Unknown, In], [In, Out]], Some([true, true])),
            // no column known to hold that end: it may be open, and may not pass for it
            (&[[Unknown, Out], [In, Out]], None),
            (&[[Unknown, Unknown], [In, In]], None),
            // open elsewhere: nothing is filled either way
            (&[[Unknown, In], [Out, Out]], Some([false, false])),
            (&[[In, Out], [Out, In]], Some([true, true])),
        ];
        for (stations, want) in cases {
            for swap in [false, true] {
                for back in [false, true] {
                    let mut s: Vec<Reading> = stations
                        .iter()
                        .map(|s| Reading {
                            held: s.to_vec(),
                            past: true,
                        })
                        .collect();
                    let mut want = want.map(|w| w.to_vec());
                    if swap {
                        for s in &mut s {
                            s.held.reverse();
                        }
                        if let Some(w) = &mut want {
                            w.reverse();
                        }
                    }
                    if back {
                        s.reverse();
                    }
                    assert_eq!(decide(&s, 2), want, "{stations:?} {swap} {back}");
                }
            }
        }
        assert_eq!(decide(&[], 2), Some(vec![false, false]));
    }

    /// Every reading draws on one budget: one unit short of the whole is spent, though each
    /// reading alone takes far less.
    #[test]
    fn the_readings_share_one_budget() {
        let columns = [[[-1.0, 8.3], [9.0, 20.0]], [[8.0, 17.0], [9.0, 20.0]]];
        let (want, used) = past(&columns, false, None);
        let want = want.unwrap();
        assert!(used > 1);
        let (got, again) = past(&columns, false, Some(used));
        assert_eq!((got.unwrap(), again), (want, used));
        for short in [used - 1, used / 2] {
            let (got, _) = past(&columns, false, Some(short));
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        }
    }

    /// A place where the contact is not known to be past the part's end neither opens the side nor
    /// fills a column by itself.
    #[test]
    fn an_end_the_contact_may_not_reach_settles_nothing() {
        use Held::{In, Out};
        let at = |held: [Held; 2], past: bool| Reading {
            held: held.to_vec(),
            past,
        };
        let sure = at([In, Out], true);
        for (other, want) in [
            (at([In, Out], false), Some(vec![true, false])),
            (at([Out, In], false), None),
            (at([Out, Out], false), None),
            (at([Out, Out], true), Some(vec![false, false])),
        ] {
            assert_eq!(decide(&[sure.clone(), other.clone()], 2), want, "{other:?}");
            assert_eq!(decide(&[other.clone(), sure.clone()], 2), want, "{other:?}");
        }
    }

    /// A round by a law that reaches 10.002 at 33/64 of the edge and is past 10, where the part
    /// ends, for less than 1/32 of it: between every two of the 17 stations and of the points half
    /// way between them. The column there is filled, not two that leave that end in the open, and
    /// none where the law stops at 9.998.
    #[test]
    fn a_law_past_the_part_between_stations_is_read() {
        let t0 = 33.0 / 64.0;
        // `top - 10 (t - t0)^2`
        let law = |top: f64| {
            let first = top - 10.0 * t0 * t0;
            [
                first,
                first + 10.0 * t0,
                top - 10.0 * (1.0 - t0) * (1.0 - t0),
            ]
        };
        let part = slab([0.0, 16.0], [0.0, 10.0]);
        let one = vec![slab([-1.0, 17.0], [9.0, 20.0])];
        // the peak is at x 8.25
        let two = vec![
            slab([-1.0, 7.9], [9.0, 20.0]),
            slab([8.6, 17.0], [9.0, 20.0]),
        ];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            for turned in [false, true] {
                for (columns, top, want) in [
                    (&one, 10.002, vec![true]),
                    (&one, 9.998, vec![false]),
                    (&two, 10.002, vec![false, false]),
                ] {
                    let got = read(&part, columns, turned, Ask::Law(law(top)), &settings);
                    let what = format!("{proofs:?} {turned} {top}");
                    assert_eq!(got.past.unwrap(), Some(want), "{what}");
                    assert!(!got.owes, "{what}");
                }
            }
        }
    }

    /// The part's far side a curve, between y 9.83 and 10.17.
    fn curved() -> Ring {
        vec![
            vec![[0.0, 0.0], [16.0, 0.0]],
            vec![[16.0, 0.0], [16.0, 10.0]],
            vec![[16.0, 10.0], [11.0, 9.4], [5.0, 10.6], [0.0, 10.0]],
            vec![[0.0, 10.0], [0.0, 0.0]],
        ]
    }

    /// A column that holds the end of a part with a curved far side all along the edge. That it does
    /// is not proved, as that side's turns are not all read: Prove declines, and Sample fills on the
    /// pin's spans, owing it.
    #[test]
    fn a_column_past_a_curved_side_is_filled_under_sample_only() {
        let column = vec![slab([-1.0, 17.0], [9.0, 20.0])];
        for turned in [false, true] {
            for (proofs, want) in [
                (Proofs::Prove, None),
                (Proofs::Defer, None),
                (Proofs::Sample, Some(vec![true])),
            ] {
                let settings = Settings::new().with_proofs(proofs);
                let got = read(&curved(), &column, turned, Ask::Chamfer, &settings);
                assert_eq!(got.owes, want.is_some(), "{proofs:?} {turned}");
                assert_eq!(got.past.unwrap(), want, "{proofs:?} {turned}");
            }
        }
    }

    /// Two columns with curved sides facing each other, an opening from x 8.51 to 8.77 between them
    /// where the part's curved side ends, which no span's middle reads. A column's own end is in
    /// the strip, so neither mode fills either, and nothing is owed: the route is declined, or the
    /// opening read at one of the other places. Straight between them the
    /// opening is read, and the side is settled in both.
    #[test]
    fn an_opening_between_curves_is_never_filled() {
        let columns = |left: Piece, right: Piece| -> Vec<Ring> {
            let ([a, b], [c, d]) = (
                [left[0], left[left.len() - 1]],
                [right[0], right[right.len() - 1]],
            );
            vec![
                vec![
                    vec![[-1.0, 9.0], a],
                    left,
                    vec![b, [-1.0, 20.0]],
                    vec![[-1.0, 20.0], [-1.0, 9.0]],
                ],
                vec![
                    vec![d, [17.0, 9.0]],
                    vec![[17.0, 9.0], [17.0, 20.0]],
                    vec![[17.0, 20.0], c],
                    right,
                ],
            ]
        };
        let curves = columns(
            vec![[7.0, 9.0], [9.82, 9.5], [9.82, 14.0], [7.0, 20.0]],
            vec![[10.0, 20.0], [7.7, 14.0], [7.7, 9.5], [10.0, 9.0]],
        );
        let lines = columns(
            vec![[8.51, 9.0], [8.51, 20.0]],
            vec![[8.77, 20.0], [8.77, 9.0]],
        );
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            for turned in [false, true] {
                for (columns, straight) in [(&curves, false), (&lines, true)] {
                    let back: Vec<Ring> = columns.iter().rev().cloned().collect();
                    for columns in [columns, &back] {
                        let got = read(&curved(), columns, turned, Ask::Chamfer, &settings);
                        let past = got.past.unwrap();
                        let open = past == Some(vec![false, false]);
                        // between the curves it is read, or the route is declined
                        let ok = open || (!straight && past.is_none());
                        assert!(ok, "{proofs:?} {turned}: {past:?}");
                        assert!(!got.owes, "{proofs:?} {turned}");
                    }
                }
            }
        }
    }

    #[test]
    fn two_circles_meet_where_both_are() {
        let near = |got: Vec<f64>, want: &[f64]| {
            assert_eq!(got.len(), want.len(), "{got:?}");
            for (g, w) in got.iter().zip(want) {
                assert!((g - w).abs() < 1e-9, "{got:?}");
            }
        };
        near(
            circles_meet(([0.0, 0.0], 5.0), ([0.0, 6.0], 5.0), 1e-5),
            &[-4.0, 4.0],
        );
        near(
            circles_meet(([0.0, 0.0], 5.0), ([8.0, 0.0], 5.0), 1e-5),
            &[4.0, 4.0],
        );
        near(
            circles_meet(([0.0, 0.0], 5.0), ([10.0, 0.0], 5.0), 1e-5),
            &[5.0, 5.0],
        );
        near(
            circles_meet(([0.0, 0.0], 5.0), ([11.0, 0.0], 5.0), 1e-5),
            &[],
        );
        near(
            circles_meet(([0.0, 0.0], 5.0), ([1.0, 0.0], 3.0), 1e-5),
            &[],
        );
    }

    /// A flat side that passes through the strip's plane outlines the part there without an edge, by
    /// the line the two planes share, as far as it lies in the strip.
    #[test]
    fn a_flat_side_through_the_plane_is_an_outline_there() {
        let strip = Strip {
            start: Point3::new(1.0, 2.0, 3.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            into: Vec3::new(0.0, 1.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
            length: 16.0,
            depth: 8.0,
            level: true,
            tol: 1e-5,
        };
        let plane = |at: [f64; 2], n: [f64; 3]| {
            let z = Vec3::new(n[0], n[1], n[2]);
            let x = if n[2] == 0.0 {
                Vec3::new(0.0, 0.0, 1.0)
            } else {
                Vec3::new(-n[1], n[0], 0.0)
            };
            let o = Point3::new(1.0 + at[0], 2.0 + at[1], 3.0);
            Plane::new(Frame::new(o, z, x).unwrap())
        };
        let on = |p: Plane| {
            let ends = match strip.cut_by(&p) {
                CutBy::Line(ends) => ends,
                CutBy::Misses => return None,
                CutBy::Unclear => panic!("near parallel"),
            };
            let mut at = ends.map(|p| {
                let [x, y, off] = strip.place(p);
                assert!(off.abs() < 1e-12);
                [x, y]
            });
            at.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
            Some(at)
        };
        let near = |got: Option<[[f64; 2]; 2]>, want: [[f64; 2]; 2]| {
            let got = got.unwrap();
            for (a, b) in got.iter().flatten().zip(want.iter().flatten()) {
                assert!((a - b).abs() < 1e-4, "{got:?} against {want:?}");
            }
        };
        // along the edge, across it, and slanting out through the contact
        near(
            on(plane([0.0, 5.0], [0.0, 1.0, 0.0])),
            [[0.0, 5.0], [16.0, 5.0]],
        );
        near(
            on(plane([4.0, 0.0], [1.0, 0.0, 0.0])),
            [[4.0, 0.0], [4.0, 8.0]],
        );
        near(
            on(plane([2.0, 0.0], [1.0, -1.0, 0.0])),
            [[2.0, 0.0], [10.0, 8.0]],
        );
        // leaning over the face: the same line in it
        near(
            on(plane([0.0, 5.0], [0.0, 1.0, 0.7])),
            [[0.0, 5.0], [16.0, 5.0]],
        );
        // past the strip, and one that lies along it
        assert!(on(plane([0.0, 9.0], [0.0, 1.0, 0.0])).is_none());
        assert!(on(plane([-1.0, 0.0], [1.0, 0.0, 0.0])).is_none());
        // nearly parallel: on the strip all over within its tolerance, or not told
        let tilted = |by: f64| strip.cut_by(&plane([0.0, 0.0], [by, 0.0, 1.0]));
        assert_eq!(tilted(1e-9), CutBy::Misses);
        assert_eq!(tilted(1e-6), CutBy::Unclear);
    }
}
