// Written for solidcorex. Apache-2.0.
//! A network whose curves of one direction are closed: rings round a tube (the pin's
//! `nurbs::network` with closed curves, #35147; solidcraft#34061).
//!
//! **Seams** ([`seamed`]). Each ring is cut to run from its seam: where the first curve across
//! (as given) crosses it, so that curve is the surface's seam; with none across, the first
//! ring's start and the point of each next ring nearest the seam before it. The rings are put in
//! their order along the first curve across, the curves across in theirs round the first ring.
//! Three curves across or more say which way round each ring runs; fewer do not, and each then
//! runs the way of the one before it, the way whose points at the same length from the seams
//! are nearer. A seam within the zone of a ring's own start is that start.
//!
//! **The surface** ([`tube`]). The seam curve is taken again at the end, so a tube is the
//! network of `n + 1` curves across whose last is its first, and its common parameters run
//! from 0 to 1 as an open one's. The operator across the rings is then periodic cubic
//! interpolation ([`scx_nurbs::fit::interpolate_periodic`]), so the surface runs across its
//! seam as smoothly as across every other curve of the network, and its first and last columns
//! are one curve exactly.
//!
//! **Pace.** Points of two rings are joined where they are at the same share of the ring's
//! length from its seam (the pin reads every curve by length). Rings whose own parameters
//! already do that within the zone (circles about one axis, read from one angle) keep their
//! exact forms: circles and lines on a cylinder are that cylinder. The others are refitted
//! through a map from the common parameter to their own, one node at each of a table's lengths.
//! The table only chooses which points are joined, and bounds nothing: every ring and every
//! curve across is proved on the finished surface. A pairing no refit follows within the zone is
//! refused ([`PatchRefusal::PastTolerance`], with the bound reached). One that is only uneven
//! gives a surface that still holds every curve, its rulings between them leaning.
//!
//! **Order.** The rings and the curves across are put in order once, in [`seamed`], before
//! anything is built; [`tube`] keeps that order and refuses crossings that disagree with it.

use super::{
    Accuracy, BREAK_GAP, Budget, Cx, Extent1d, GordonFaces, KnotVector, Length, MAX_CURVES, Made,
    Monotone, Network, Node, NurbsCurve, NurbsSurface, PatchError, PatchRefusal, PatchSide, Point2,
    Point3, SpanBound, SpanCertificate, Stop, Strand, collapsed, common, crossings, defect, end_at,
    homogeneous, strand, surface_face, target, unit, unit_of, worse,
};
use crate::patch::{ArcForm, at, ends, form_of, raw_form};
use scx_brep::Document;
use scx_curve::{Circle, Curve};
use scx_num::frame::Frame;
use scx_nurbs::Approach;
use std::sync::Arc;

/// Steps of the length table over each span between a ring's knots.
const PACE_STEPS: usize = 32;
/// The Gauss-Legendre points and weights on `[-1, 1]` a step's length is integrated at.
const GAUSS: [(f64, f64); 3] = [
    (-0.774_596_669_241_483_4, 5.0 / 9.0),
    (0.0, 8.0 / 9.0),
    (0.774_596_669_241_483_4, 5.0 / 9.0),
];
/// Points at which two rings are compared for the way round they run (the pin's `SAMPLES` of
/// `ring_directions`), and for how far apart they are.
const RING_SAMPLES: usize = 32;
/// Golden-section steps to the nearest point of a ring (the pin's `nearest_on_ring`).
const NEAREST_STEPS: usize = 80;

/// The curves of a tube, each ring cut at its seam and turned, both families in order.
/// Made only by [`seamed`], so what it holds is one ring or curve for each one given, and
/// each order names every one of them once.
#[derive(Debug, Clone)]
pub struct Seamed {
    rings: Vec<PatchSide>,
    /// How far each of `rings` stands for the ring it was cut from.
    given: Vec<Given>,
    across: Vec<PatchSide>,
    ring_order: Vec<usize>,
    across_order: Vec<usize>,
}

impl Seamed {
    /// The rings as cut, along the curves across.
    #[must_use]
    pub fn rings(&self) -> &[PatchSide] {
        &self.rings
    }

    /// The curves across, round the rings; the first is the seam.
    #[must_use]
    pub fn across(&self) -> &[PatchSide] {
        &self.across
    }

    /// Which of the rings given each of [`Self::rings`] is.
    #[must_use]
    pub fn ring_order(&self) -> &[usize] {
        &self.ring_order
    }

    /// Which of the curves across given each of [`Self::across`] is.
    #[must_use]
    pub fn across_order(&self) -> &[usize] {
        &self.across_order
    }
}

/// A ring as it was given, beside the ring as cut that stands for it in the network. The
/// surface is proved against this one: a ring's ends may be up to the zone apart, and the cut
/// ring, joined there at one point, has neither of them.
#[derive(Debug, Clone)]
pub(super) enum Given {
    /// The ring was not cut.
    Same,
    /// `form` was cut at its parameter `from`: the cut ring runs from there to the form's end,
    /// then from its start, or the same backwards where `back`.
    Cut {
        form: Box<NurbsCurve<3>>,
        from: f64,
        back: bool,
    },
    /// A circle turned to its seam: every point of the one given is within `gap` of it.
    Turned { gap: f64 },
}

/// A stretch of a ring as given: its parameters at both ends, each with the surface's.
type Stretch = [(f64, f64); 2];

impl Given {
    /// The proved bound of the given ring's distance from `surface`: `strand` the ring as cut,
    /// its `nodes` `(u, s)` the surface's parameter and the strand's unit parameter, from 0 to
    /// 1, along the surface's curve at `v`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn bound(
        &self,
        strand: &Strand,
        surface: &NurbsSurface<3>,
        nodes: &[(f64, f64)],
        v: f64,
        accuracy: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SpanBound, PatchError> {
        let limit = accuracy.length().mm();
        let (form, from, back) = match self {
            Self::Same => {
                return super::bound(surface, strand, nodes, |x| [x, v], accuracy, budget, stop);
            }
            Self::Turned { gap } => {
                let got = super::bound(surface, strand, nodes, |x| [x, v], accuracy, budget, stop)?;
                return Ok(match got {
                    SpanBound::Bounded(x) if *gap > 0.0 => {
                        SpanBound::Bounded(Length::from_mm((x.mm() + gap).next_up()))
                    }
                    got => got,
                });
            }
            Self::Cut { form, from, back } => (form, *from, *back),
        };
        let mut certificate = SpanCertificate::new(surface, form);
        let mut out = SpanBound::Bounded(Length::from_mm(0.0));
        let node = |(x, t): (f64, f64)| Node {
            t,
            uv: Point2::new(x, v),
        };
        for [a, b] in stretches(form, from, back, nodes)? {
            let got = certificate.bound(node(a), node(b), accuracy, budget, stop)?;
            out = worse(out, got);
            if !matches!(out, SpanBound::Bounded(x) if x.mm() <= limit) {
                break;
            }
        }
        Ok(out)
    }
}

/// The stretches of the ring `form`, cut at `from`, between the `nodes` `(x, s)` of the ring as
/// cut, `s` its unit parameter. They cover the whole of `form`'s domain: from `from` to its end
/// and from its start to `from`, the stretch the old joint lies in parted there. The pairing
/// inside is straight, which any pairing may be ([`SpanCertificate`]).
fn stretches(
    form: &NurbsCurve<3>,
    from: f64,
    back: bool,
    nodes: &[(f64, f64)],
) -> Result<Vec<Stretch>, PatchError> {
    let (lo, hi) = (form.domain().min(), form.domain().max());
    let width = hi - lo;
    let ends = (nodes.first().map(|n| n.1), nodes.last().map(|n| n.1));
    if ends != (Some(0.0), Some(1.0)) || !(lo < from && from < hi) {
        return Err(defect("a cut ring's nodes from end to end"));
    }
    // how far round from the cut the old joint is
    let joint = (hi - from) / width;
    // the parameter a share `y` of the way round from the cut, before the joint and after it
    let before = |y: f64| {
        if y >= joint {
            hi
        } else {
            (from + y * width).clamp(from, hi)
        }
    };
    let after = |y: f64| {
        if y <= joint {
            lo
        } else if y >= 1.0 {
            from
        } else {
            (lo + (y - joint) * width).clamp(lo, from)
        }
    };
    let mut out = Vec::with_capacity(nodes.len());
    for w in nodes.windows(2) {
        let &[(xa, sa), (xb, sb)] = w else {
            return Err(defect("a pair of nodes"));
        };
        // always the way the given ring runs
        let [(x0, y0), (x1, y1)] = if back {
            [(xb, 1.0 - sb), (xa, 1.0 - sa)]
        } else {
            [(xa, sa), (xb, sb)]
        };
        if y1 <= joint {
            out.push([(x0, before(y0)), (x1, before(y1))]);
        } else if y0 >= joint {
            out.push([(x0, after(y0)), (x1, after(y1))]);
        } else {
            let x = x0 + (x1 - x0) * ((joint - y0) / (y1 - y0));
            let x = x.clamp(x0.min(x1), x0.max(x1));
            out.push([(x0, before(y0)), (x, hi)]);
            out.push([(x, lo), (x1, after(y1))]);
        }
    }
    Ok(out)
}

/// What the network does to a closed curve: the maps of the rings and where their refits break.
pub(super) struct Round {
    /// Each ring's map from the common parameter to its own.
    pub(super) maps: Vec<Monotone>,
    /// The refit's first breaks: the crossings and the rings' joints.
    pub(super) base: Vec<f64>,
    /// Whether the rings keep pace with one another on their own parameters.
    pub(super) paced: bool,
    /// Each ring as it was given.
    pub(super) given: Vec<Given>,
}

/// Whether `side` (curve `k`) is a ring: its ends within the zone of each other, and not one
/// point.
///
/// # Errors
///
/// As a patch side's form ([`PatchRefusal::Interval`], [`PatchError::Compatible`]).
pub fn is_ring(k: usize, side: &PatchSide, doc: &Document) -> Result<bool, PatchError> {
    let zone = doc.resolution().zone().mm();
    let form = raw_form(k, side, ArcForm::Exact)?;
    let [a, b] = ends(&form)?;
    Ok(a.distance(b) <= zone && !collapsed(&form, zone))
}

/// Where the ring `c` and the curve `d` across it cross, once, on their unit parameters. The
/// two ends of a ring are one point, so a crossing beside it is found from both: of two either
/// side of the ring's start, within the zone's reach of each other, the nearer to `d` stands
/// (the pin's `round_the_end`).
fn meet(
    c: &NurbsCurve<3>,
    d: &NurbsCurve<3>,
    (u, v): (usize, usize),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), PatchError> {
    let found = crossings(c, d, zone, budget, stop)?
        .ok_or(PatchError::Refused(PatchRefusal::Touching { u, v }))?;
    let gap = |&(s, t): &(f64, f64)| Ok::<_, PatchError>(at(c, s)?.distance(at(d, t)?));
    let (s, t) = match found.as_slice() {
        [one] => *one,
        [a, b]
            if (unit_of(c, a.0) - unit_of(c, b.0)).abs() > 0.5
                && at(c, a.0)?.distance(at(c, b.0)?) <= 2.0 * zone =>
        {
            if gap(b)? < gap(a)? {
                *b
            } else {
                *a
            }
        }
        _ => {
            return Err(PatchError::Refused(PatchRefusal::Crossings {
                u,
                v,
                count: found.len(),
            }));
        }
    };
    Ok((unit_of(c, s), unit_of(d, t)))
}

/// A ring's length from its start at rising unit parameters, as shares of the whole.
struct Pace {
    own: Vec<f64>,
    share: Vec<f64>,
    length: f64,
}

/// The unit parameters a ring is measured at: [`PACE_STEPS`] a span between its knots.
fn steps(c: &NurbsCurve<3>) -> Vec<f64> {
    let knots: Vec<f64> = c
        .knot_vector()
        .breakpoints()
        .map(|(t, _)| unit_of(c, t))
        .collect();
    let mut out = super::samples(&knots, PACE_STEPS);
    out.dedup();
    out
}

/// `xs` sorted, without the ones within [`BREAK_GAP`] of a kept one; those of `keep` stay.
fn told_apart(mut xs: Vec<f64>, keep: &[f64]) -> Vec<f64> {
    xs.retain(|x| keep.iter().all(|k| (k - x).abs() > BREAK_GAP));
    xs.extend_from_slice(keep);
    xs.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::with_capacity(xs.len());
    for x in xs {
        if out.last().is_none_or(|l| x - l > BREAK_GAP) || keep.contains(&x) {
            out.push(x);
        }
    }
    out.dedup();
    out
}

impl Pace {
    /// `c` measured at its [`steps`], `also` and its ends: the speed integrated over each step.
    fn new(c: &NurbsCurve<3>, also: &[f64]) -> Result<Self, PatchError> {
        let mut keep = vec![0.0, 1.0];
        keep.extend(also.iter().copied().filter(|s| *s > 0.0 && *s < 1.0));
        keep.sort_by(f64::total_cmp);
        keep.dedup();
        let own = told_apart(steps(c), &keep);
        let mut share = Vec::with_capacity(own.len());
        let mut sum = 0.0;
        share.push(sum);
        for w in own.windows(2) {
            let [a, b] = w else {
                return Err(defect("a step of a ring"));
            };
            let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
            for (x, weight) in GAUSS {
                sum += weight * half * speed(c, mid + half * x, Approach::Above)?;
            }
            share.push(sum);
        }
        if sum.is_nan() || sum <= 0.0 {
            return Err(defect("a ring of no length"));
        }
        for x in &mut share {
            *x /= sum;
        }
        if let Some(l) = share.last_mut() {
            *l = 1.0;
        }
        Ok(Self {
            own,
            share,
            length: sum,
        })
    }

    /// The value of `to` where `from` is `x`, both rising, straight between their entries.
    fn read(from: &[f64], to: &[f64], x: f64) -> f64 {
        let k = from
            .partition_point(|&y| y <= x)
            .clamp(1, from.len().max(2) - 1);
        let g = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(0.0);
        let (x0, x1, y0, y1) = (g(from, k - 1), g(from, k), g(to, k - 1), g(to, k));
        if x1 > x0 {
            y0 + (y1 - y0) * ((x - x0) / (x1 - x0)).clamp(0.0, 1.0)
        } else {
            y0
        }
    }

    fn share_at(&self, own: f64) -> f64 {
        Self::read(&self.own, &self.share, own)
    }

    fn own_at(&self, share: f64) -> f64 {
        Self::read(&self.share, &self.own, share)
    }
}

/// The length of `c`'s derivative by its unit parameter at `s`, read from `side`.
fn speed(c: &NurbsCurve<3>, s: f64, side: Approach) -> Result<f64, PatchError> {
    let d = c.domain();
    let width = d.max() - d.min();
    let t = if s >= 1.0 {
        d.max()
    } else {
        d.min() + width * s
    };
    let [_, [x, y, z]] = c
        .derivs::<2>(t, side)
        .map_err(|_| defect("a ring's derivative"))?;
    Ok((x * x + y * y + z * z).sqrt() * width)
}

/// The point of `c` at the unit parameter `s`.
fn point(c: &NurbsCurve<3>, s: f64) -> Result<Point3, PatchError> {
    let d = c.domain();
    at(c, d.min() + (d.max() - d.min()) * s)
}

/// The unit parameter of the point of the ring `c` nearest `p`: its nearest measured point, then
/// golden-section search over the steps either side (the pin's `nearest_on_ring`).
fn nearest(c: &NurbsCurve<3>, p: Point3) -> Result<f64, PatchError> {
    let s = steps(c);
    let mut best = (f64::INFINITY, 0);
    for (i, &x) in s.iter().enumerate() {
        let d = point(c, x)?.distance(p);
        if d < best.0 {
            best = (d, i);
        }
    }
    // round the ring: its last step is its first point again
    let count = s.len().saturating_sub(1).max(1);
    let i = best.1 % count;
    let get = |k: usize| s.get(k).copied().unwrap_or(0.0);
    let (mut lo, mut hi) = (
        if i == 0 {
            get(count - 1) - 1.0
        } else {
            get(i - 1)
        },
        get(i + 1),
    );
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..NEAREST_STEPS {
        let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if point(c, a.rem_euclid(1.0))?.distance(p) < point(c, b.rem_euclid(1.0))?.distance(p) {
            hi = b;
        } else {
            lo = a;
        }
    }
    Ok((0.5 * (lo + hi)).rem_euclid(1.0))
}

/// `s`, or the knot of the ring `c` nearest it where their points are within the `zone`: a seam
/// is a located point, found to about `sqrt(2 eps)` of a flat minimum, and a cut that near a
/// knot would leave a span as short.
fn at_joint(c: &NurbsCurve<3>, s: f64, zone: f64) -> Result<f64, PatchError> {
    let knot = c
        .knot_vector()
        .breakpoints()
        .map(|(t, _)| unit_of(c, t))
        .min_by(|a, b| (a - s).abs().total_cmp(&(b - s).abs()));
    match knot {
        Some(k) if point(c, k)?.distance(point(c, s)?) <= zone => Ok(k),
        _ => Ok(s),
    }
}

/// The ring `side` (its form `c`) cut to run from its unit parameter `s`, the other way round
/// where `back`. A whole circle is the same circle from another angle, its form as even as
/// before; another curve is cut there and joined at its old start, its ends at their middle.
/// With it, how the ring given is read from the cut one.
fn cut_at(
    side: &PatchSide,
    c: &NurbsCurve<3>,
    s: f64,
    back: bool,
    zone: f64,
) -> Result<(PatchSide, Given), PatchError> {
    let s = at_joint(c, s, zone)?;
    let p = point(c, s)?;
    let own_start = p.distance(point(c, 0.0)?) <= zone;
    let turn = core::f64::consts::TAU;
    let over = side.interval;
    let circle = match &side.curve {
        Curve::Circle(k) if (over.max() - over.min() - turn).abs() <= 4.0 * f64::EPSILON * turn => {
            Some(k)
        }
        _ => None,
    };
    let (cut, given) = if own_start {
        (side.clone(), Given::Same)
    } else if let Some(k) = circle {
        let f = k.frame();
        let d = p - f.origin();
        let angle = scx_num::fmath::atan2(d.dot(f.y().as_vec()), d.dot(f.x().as_vec()));
        // the circle may run the other way round its frame
        let off = |t: f64| side.curve.point(t).distance(p);
        let from = if off(-angle) < off(angle) {
            -angle
        } else {
            angle
        };
        // its frame turned with it: the exact form breaks at the quarters of the frame, and
        // from an angle a hair off them it would start or end in a span that long
        let f = Frame::new(
            f.origin(),
            f.z().as_vec(),
            side.curve.point(from) - f.origin(),
        )
        .ok_or(defect("a circle's frame"))?;
        let turned =
            Circle::new(f, k.radius(), k.sense()).map_err(|_| defect("a circle turned"))?;
        let gap = scx_curve::circle_gap::arc_gap(k, side.interval, &turned);
        let over = Extent1d::new(0.0, turn).ok_or(defect("a circle's turn"))?;
        (
            PatchSide::new(Curve::Circle(turned), over),
            Given::Turned { gap },
        )
    } else {
        let d = c.domain();
        let t = d.min() + (d.max() - d.min()) * s;
        let part = |a: f64, b: f64| {
            let over = Extent1d::new(a, b).ok_or(defect("a ring's part"))?;
            c.trimmed(over).map_err(PatchError::Compatible)
        };
        let whole = part(t, d.max())?
            .joined(&part(d.min(), t)?, zone)
            .map_err(PatchError::Compatible)?;
        let over = whole.domain();
        (
            PatchSide::new(Curve::Nurbs(Arc::new(whole)), over),
            Given::Cut {
                form: Box::new(c.clone()),
                from: t,
                back,
            },
        )
    };
    if !back {
        return Ok((cut, given));
    }
    let over = Extent1d::new(-cut.interval.max(), -cut.interval.min())
        .ok_or(defect("a ring turned round"))?;
    Ok((PatchSide::new(cut.curve.reversed(), over), given))
}

/// Whether the ring `b` runs against `a`: its points at the same share of its length from its
/// seam are nearer `a`'s the other way round (the pin's `ring_directions`).
fn runs_against(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> Result<bool, PatchError> {
    let (pa, pb) = (Pace::new(a, &[])?, Pace::new(b, &[])?);
    let (mut same, mut other) = (0.0, 0.0);
    for i in 0..RING_SAMPLES {
        let x = i as f64 / RING_SAMPLES as f64;
        let q = point(a, pa.own_at(x))?;
        same += point(b, pb.own_at(x))?.distance(q);
        other += point(b, pb.own_at(1.0 - x))?.distance(q);
    }
    Ok(other < same)
}

/// The rings and the curves across them in order, each ring cut at its seam and turned (module
/// docs). A ring may be a point, the first or last.
///
/// # Errors
///
/// [`PatchError::Refused`]: fewer than two rings or more than [`MAX_CURVES`] of either; a
/// ring that is open ([`PatchRefusal::Open`]); a
/// curve across that meets a ring nowhere, twice or along a stretch; curves across that three
/// or more of them meet in another order round one ring than round the first
/// ([`PatchRefusal::Order`]). Curves are counted with the rings first. The forms' errors and the
/// crossing search's.
pub fn seamed(
    rings: &[PatchSide],
    across: &[PatchSide],
    cx: &mut Cx<'_>,
) -> Result<Seamed, PatchError> {
    let mut budget = cx.budget();
    let made = seamed_within(rings, across, *cx.doc, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    made
}

fn seamed_within(
    rings: &[PatchSide],
    across: &[PatchSide],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Seamed, PatchError> {
    let (m, n) = (rings.len(), across.len());
    if !(super::MIN_CURVES..=MAX_CURVES).contains(&m) || n > MAX_CURVES {
        return Err(PatchError::Refused(PatchRefusal::Curves { us: m, vs: n }));
    }
    let zone = doc.resolution().zone().mm();
    let cu: Vec<NurbsCurve<3>> = rings
        .iter()
        .enumerate()
        .map(|(k, s)| raw_form(k, s, ArcForm::Exact))
        .collect::<Result<_, _>>()?;
    let dv: Vec<NurbsCurve<3>> = across
        .iter()
        .enumerate()
        .map(|(l, s)| form_of(m + l, s, zone, false, ArcForm::Exact))
        .collect::<Result<_, _>>()?;
    closed(&cu, zone)?;
    let met = meets(&cu, &dv, zone, budget, stop)?;
    let (mut ring_order, mut across_order): (Vec<usize>, Vec<usize>) =
        ((0..m).collect(), (0..n).collect());
    let get = |k: usize, l: usize| met.get(k).and_then(|r| r.get(l)).copied();
    // how far round ring `k` from its seam curve `l` crosses it
    let round = |k: usize, l: usize| match (get(k, l), get(k, 0)) {
        (Some((s, _)), Some((from, _))) => (s - from).rem_euclid(1.0),
        _ => 0.0,
    };
    let is_point = |k: usize| cu.get(k).is_some_and(|c| collapsed(c, zone));
    if n > 0 {
        let along = |k: usize| get(k, 0).map_or(0.0, |x| x.1);
        ring_order.sort_by(|a, b| along(*a).total_cmp(&along(*b)));
        // the first ring given stays first: the tube runs from it, or towards it
        if ring_order.last() == Some(&0) {
            ring_order.reverse();
        }
        if let Some(&first) = ring_order.iter().find(|k| !is_point(**k)) {
            across_order.sort_by(|a, b| round(first, *a).total_cmp(&round(first, *b)));
        }
    }
    let mut out: Vec<PatchSide> = Vec::with_capacity(m);
    let mut given: Vec<Given> = Vec::with_capacity(m);
    let mut before: Option<NurbsCurve<3>> = None;
    for &k in &ring_order {
        let (Some(side), Some(c)) = (rings.get(k), cu.get(k)) else {
            return Err(defect("a ring"));
        };
        if is_point(k) {
            out.push(side.clone());
            given.push(Given::Same);
            continue;
        }
        let s = match (get(k, 0), &before) {
            (Some((s, _)), _) => s,
            (None, Some(b)) => nearest(c, point(b, 0.0)?)?,
            (None, None) => 0.0,
        };
        let (mut cut, mut own) = cut_at(side, c, s, false, zone)?;
        let back = if n >= 3 {
            let at: Vec<f64> = across_order.iter().skip(1).map(|&l| round(k, l)).collect();
            if at.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
                false
            } else if at.windows(2).all(|w| matches!(w, [a, b] if a > b)) {
                true
            } else {
                return Err(PatchError::Refused(PatchRefusal::Order(k)));
            }
        } else if let Some(b) = &before {
            runs_against(b, &raw_form(k, &cut, ArcForm::Exact)?)?
        } else {
            false
        };
        if back {
            (cut, own) = cut_at(side, c, s, true, zone)?;
        }
        before = Some(raw_form(k, &cut, ArcForm::Exact)?);
        out.push(cut);
        given.push(own);
    }
    let across = across_order
        .iter()
        .filter_map(|&l| across.get(l).cloned())
        .collect();
    Ok(Seamed {
        rings: out,
        given,
        across,
        ring_order,
        across_order,
    })
}

/// [`PatchRefusal::Open`] for the first of the `rings` whose ends are further apart than the
/// `zone`.
fn closed(rings: &[NurbsCurve<3>], zone: f64) -> Result<(), PatchError> {
    for (k, c) in rings.iter().enumerate() {
        let [a, b] = ends(c)?;
        if a.distance(b) > zone {
            return Err(PatchError::Refused(PatchRefusal::Open(k)));
        }
    }
    Ok(())
}

/// Each ring's crossing with each curve across: at a point standing for a ring, the end of the
/// curve across that is there.
#[allow(clippy::type_complexity)]
fn meets(
    cu: &[NurbsCurve<3>],
    dv: &[NurbsCurve<3>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<(f64, f64)>>, PatchError> {
    let m = cu.len();
    cu.iter()
        .enumerate()
        .map(|(k, c)| {
            let apex = collapsed(c, zone);
            dv.iter()
                .enumerate()
                .map(|(l, d)| {
                    if apex {
                        let t = end_at(d, point(c, 0.0)?, zone).ok_or(PatchError::Refused(
                            PatchRefusal::Touching { u: k, v: m + l },
                        ))?;
                        return Ok((0.0, t));
                    }
                    meet(c, d, (k, l), zone, budget, stop)
                })
                .collect()
        })
        .collect()
}

/// The monotone map round a ring through `(xs, ys)`, which run from 0 to 1 both: a node more
/// each way, a period on, so its slopes at 0 and 1 are one (the pin's `placement` of a ring).
fn round_map(xs: &[f64], ys: &[f64]) -> Result<Monotone, PatchError> {
    let n = xs.len();
    let around = |v: &[f64]| -> Option<Vec<f64>> {
        let (before, after) = (*v.get(n.checked_sub(2)?)? - 1.0, *v.get(1)? + 1.0);
        Some(
            core::iter::once(before)
                .chain(v.iter().copied())
                .chain(core::iter::once(after))
                .collect(),
        )
    };
    let (Some(xs), Some(ys)) = (around(xs), around(ys)) else {
        return Err(defect("a ring's map of fewer than two points"));
    };
    Monotone::new(&xs, &ys)
}

/// Whether the rings keep pace on their own parameters: at each measured parameter of either,
/// every ring is at the same share of its length as the first, within the `zone` along it.
fn keep_pace(rings: &[&NurbsCurve<3>], zone: f64) -> Result<bool, PatchError> {
    let Some((first, rest)) = rings.split_first() else {
        return Ok(true);
    };
    for c in rest {
        let (a, b) = (Pace::new(first, &steps(c))?, Pace::new(c, &steps(first))?);
        let long = a.length.max(b.length);
        let even = |s: &f64| (a.share_at(*s) - b.share_at(*s)).abs() * long <= zone;
        if !a.own.iter().chain(&b.own).all(even) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The inner knots of the `rings` on `[0, 1]`, one for each run of them within `near` of its
/// first: rings cut and crossed alike have the same knots but for rounding, and two knots of
/// one surface that near are not told apart by it.
fn shared_knots(rings: &[&NurbsCurve<3>], near: f64) -> Vec<f64> {
    let mut all: Vec<f64> = rings
        .iter()
        .flat_map(|c| c.knot_vector().breakpoints().map(|(t, _)| unit_of(c, t)))
        .filter(|t| *t > 0.0 && *t < 1.0)
        .collect();
    all.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::with_capacity(all.len());
    for t in all {
        if out.last().is_none_or(|l| t - l > near) {
            out.push(t);
        }
    }
    out
}

/// The one of `knots` within `near` of `t`, else `t`.
fn at_knot(knots: &[f64], t: f64, near: f64) -> f64 {
    knots
        .iter()
        .copied()
        .find(|k| (k - t).abs() <= near)
        .unwrap_or(t)
}

/// `work` (on `[0, 1]`) with its inner knots at the shared `knots` they are within `near` of.
/// The curve moves with them, by less than the zone for a knot moved that far along it; what it
/// moves is counted, since the surface is proved against the ring as given. A curve whose own
/// knots would run together keeps them.
fn on_knots(work: &NurbsCurve<4>, knots: &[f64], near: f64) -> NurbsCurve<4> {
    let moved = work
        .knots()
        .iter()
        .map(|&t| {
            if t > 0.0 && t < 1.0 {
                at_knot(knots, t, near)
            } else {
                t
            }
        })
        .collect();
    KnotVector::new(work.degree(), moved)
        .and_then(|kv| NurbsCurve::new(kv, work.points().to_vec(), None))
        .unwrap_or_else(|_| work.clone())
}

/// The surface closed round through a tube's curves (module docs): its `u` round the rings from
/// the seam, its `v` along the curves across. The bounds are of the rings and curves in the
/// order given to [`seamed`].
///
/// # Errors
///
/// As [`gordon`](super::gordon).
pub fn tube(s: &Seamed, cx: &mut Cx<'_>) -> Result<Made<GordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = tube_within(s, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

fn tube_within(
    s: &Seamed,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<GordonFaces>, PatchError> {
    let doc = *cx.doc;
    let stop = cx.stop;
    let accuracy = target(doc)?;
    let net = network(s, doc, budget, stop)?;
    let (made, fit) = surface_face(&net, accuracy, None, cx, budget, stop)?;
    let (face, us, mut vs) = made.faces;
    // the seam curve's second bound
    vs.truncate(s.across.len());
    Ok(Made {
        body: made.body,
        faces: GordonFaces { face, us, vs, fit },
    })
}

/// The tube's network: `n + 1` curves across, the seam's again last.
///
/// perf: the crossings are searched again on the rings as cut, once more than [`seamed`] did.
fn network(
    s: &Seamed,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Network, PatchError> {
    let (m, n) = (s.rings.len(), s.across.len());
    let zone = doc.resolution().zone().mm();
    let cu: Vec<NurbsCurve<3>> = s
        .rings
        .iter()
        .enumerate()
        .map(|(k, x)| raw_form(k, x, ArcForm::Exact))
        .collect::<Result<_, _>>()?;
    let dv: Vec<NurbsCurve<3>> = s
        .across
        .iter()
        .enumerate()
        .map(|(l, x)| form_of(m + l, x, zone, false, ArcForm::Exact))
        .collect::<Result<_, _>>()?;
    // the document may be another than the one the rings were cut in
    closed(&cu, zone)?;
    let apex: Vec<bool> = cu.iter().map(|c| collapsed(c, zone)).collect();
    let points = apex.iter().filter(|p| **p).count();
    if points > 1 || (points == 1 && n == 0) {
        return Err(PatchError::Refused(PatchRefusal::PointMisplaced));
    }
    if let Some(k) = apex.iter().position(|p| *p)
        && k != 0
        && k + 1 != m
    {
        return Err(PatchError::Refused(PatchRefusal::PointInside(k)));
    }
    let met = meets(&cu, &dv, zone, budget, stop)?;
    let live: Vec<&NurbsCurve<3>> = cu
        .iter()
        .zip(&apex)
        .filter(|(_, p)| !**p)
        .map(|(c, _)| c)
        .collect();
    let paced = keep_pace(&live, zone)?;
    // Each ring's crossings on its own parameter from its seam (0) round to it again (1), and
    // their shares of its length.
    let mut rows: Vec<(Vec<f64>, Pace)> = Vec::with_capacity(m);
    for (c, row) in cu
        .iter()
        .zip(&met)
        .zip(&apex)
        .filter(|x| !*x.1)
        .map(|x| x.0)
    {
        let mut own: Vec<f64> = vec![0.0];
        own.extend(row.iter().skip(1).map(|x| x.0));
        own.push(1.0);
        if !own.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
            return Err(PatchError::Refused(PatchRefusal::Order(rows.len())));
        }
        let pace = Pace::new(c, &own)?;
        rows.push((own, pace));
    }
    let shares: Vec<Vec<f64>> = rows
        .iter()
        .map(|(own, pace)| {
            if paced {
                own.clone()
            } else {
                own.iter().map(|x| pace.share_at(*x)).collect()
            }
        })
        .collect();
    let mut round_at = common(shares.iter().map(Vec::as_slice), n.max(1) + 1)?;
    let longest = rows.iter().map(|r| r.1.length).fold(0.0, f64::max);
    let near = (zone / longest).max(BREAK_GAP);
    let knots = if paced {
        shared_knots(&live, near)
    } else {
        Vec::new()
    };
    for x in &mut round_at {
        if *x > 0.0 && *x < 1.0 {
            *x = at_knot(&knots, *x, near);
        }
    }
    let mut base = round_at.clone();
    let mut maps = Vec::with_capacity(m);
    let mut live_rows = rows.iter();
    for (c, p) in cu.iter().zip(&apex) {
        if *p {
            maps.push(Monotone::new(&[0.0, 1.0], &[0.0, 1.0])?);
            continue;
        }
        let (own, pace) = live_rows.next().ok_or(defect("a ring's crossings"))?;
        let at_cross: Vec<f64> = own.iter().map(|x| pace.share_at(*x)).collect();
        let outer = round_map(&round_at, &at_cross)?;
        let (mut xs, mut ys, mut slopes) = (Vec::new(), Vec::new(), Vec::new());
        for (&s, &a) in pace.own.iter().zip(&pace.share) {
            let x = match own.iter().position(|o| *o == s) {
                Some(j) => round_at.get(j).copied().unwrap_or(a),
                None => outer.inverse(a),
            };
            if xs.last().is_none_or(|l| x > *l) {
                // the ring's own parameter runs at the length over the speed there, on either
                // side of a joint its own
                let rate = pace.length * outer.jet(x)[1];
                let on = |side| speed(c, s, side).map(|v| rate / v);
                let (mut before, mut after) = (on(Approach::Below)?, on(Approach::Above)?);
                if s <= 0.0 {
                    before = after;
                } else if s >= 1.0 {
                    after = before;
                }
                if !(before.is_finite() && after.is_finite()) {
                    return Err(defect("a ring that stands still"));
                }
                xs.push(x);
                ys.push(s);
                slopes.push([before, after]);
            }
        }
        let map = Monotone::with_slopes(&xs, &ys, slopes)?;
        // A joint of the ring is a break of its refit; one as near a break already taken as
        // the zone along the ring, or as breaks are told apart, is that one (the pin's
        // `joint_breaks`).
        let near = (zone / pace.length).max(BREAK_GAP);
        let kv = c.knot_vector();
        for (t, _) in kv.breakpoints().filter(|&(_, k)| k >= kv.degree()) {
            let x = map.inverse(unit_of(c, t));
            if base.iter().all(|b| (b - x).abs() > near) {
                base.push(x);
            }
        }
        maps.push(map);
    }
    base.sort_by(f64::total_cmp);
    let mut us = Vec::with_capacity(m);
    let mut owns = rows.into_iter();
    for (c, p) in cu.into_iter().zip(&apex) {
        us.push(if *p {
            let mut s = Strand::collapsed(c)?;
            s.own.clone_from(&round_at);
            s
        } else {
            let (own, _) = owns.next().ok_or(defect("a ring's crossings"))?;
            Strand {
                work: on_knots(&unit(&homogeneous(&c)?)?, &knots, near),
                rail: c,
                own,
                point: false,
            }
        });
    }
    let mut vs = Vec::with_capacity(n + 1);
    for (l, d) in dv.into_iter().enumerate() {
        let own = met
            .iter()
            .map(|r| r.get(l).map(|x| x.1))
            .collect::<Option<Vec<f64>>>()
            .ok_or(defect("a curve across's crossings"))?;
        vs.push(strand(d, own, m + l, zone)?);
    }
    let v_at = if n == 0 {
        apart(&us, &maps, zone)?
    } else {
        common(vs.iter().map(|d| d.own.as_slice()), m)?
    };
    if let Some(seam) = vs.first().cloned() {
        vs.push(seam);
    }
    let mut cross = Vec::with_capacity(m);
    for (k, c) in us.iter().enumerate() {
        let mut row = Vec::with_capacity(n + 1);
        for (d, &s) in vs.iter().zip(&c.own).take(n) {
            let t = *d.own.get(k).ok_or(defect("a crossing's parameter"))?;
            let p = c.point(s)?;
            row.push(if c.point { p } else { p.lerp(d.point(t)?, 0.5) });
        }
        if let Some(&seam) = row.first() {
            row.push(seam);
        }
        cross.push(row);
    }
    Ok(Network {
        us,
        vs,
        u_at: if n == 0 { Vec::new() } else { round_at },
        v_at,
        cross,
        order: [
            s.ring_order.clone(),
            s.across_order
                .iter()
                .copied()
                .chain((n > 0).then_some(n))
                .collect(),
        ],
        round: Some(Round {
            maps,
            base,
            paced,
            given: s.given.clone(),
        }),
    })
}

/// The parameters across a loft of rings: the running mean distance between neighbours at the
/// same common parameters, over the whole.
fn apart(rings: &[Strand], maps: &[Monotone], zone: f64) -> Result<Vec<f64>, PatchError> {
    let mut out = vec![0.0];
    let mut total = 0.0;
    for (k, (w, g)) in rings.windows(2).zip(maps.windows(2)).enumerate() {
        let ([a, b], [ga, gb]) = (w, g) else {
            return Err(defect("a pair of rings"));
        };
        let mut sum = 0.0;
        for i in 0..RING_SAMPLES {
            let x = i as f64 / RING_SAMPLES as f64;
            sum += a.point(ga.at(x))?.distance(b.point(gb.at(x))?);
        }
        let step = sum / RING_SAMPLES as f64;
        if step.is_nan() || step <= zone {
            return Err(PatchError::Refused(PatchRefusal::Touching {
                u: k,
                v: k + 1,
            }));
        }
        total += step;
        out.push(total);
    }
    for v in &mut out {
        *v /= total;
    }
    if let Some(l) = out.last_mut() {
        *l = 1.0;
    }
    Ok(out)
}
