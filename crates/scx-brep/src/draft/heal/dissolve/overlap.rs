// Written for solidcorex. Apache-2.0.
//! Exact trim transfer between overlapping strips or across a closed cut.
use super::{Brep, EdgeId, EdgeShape, FaceId, FaceRecord, Surface, continuation};
use crate::{EdgeUse, UseGeom};
use scx_curve::{AngleAxis, AngleLine2, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{
    KnotLine, Net, NurbsSurface,
    ParamAxis::{self, U, V},
};

mod basis;
pub(super) mod chain;
mod sections;
pub(super) use sections::Witness;

type Strip = NurbsSurface<3>;
const ROUND: f64 = 64. * f64::EPSILON;

fn station(f: &FaceRecord, e: EdgeId, axis: ParamAxis) -> Option<f64> {
    let u = f.loops.iter().flat_map(|l| &l.uses).find(|u| u.edge == e)?;
    let UseGeom::Pcurve {
        curve: Curve2::Line(line),
        ..
    } = &u.geom
    else {
        return None;
    };
    match axis {
        U if line.direction().x == 0. => Some(line.origin().x),
        V if line.direction().y == 0. => Some(line.origin().y),
        _ => None,
    }
}

// A full-multiplicity cut owns a shared row even in a coupled net.
// Require an unambiguous station and at least one span on both sides.
fn end(n: &Strip, at: f64) -> Option<(f64, usize)> {
    let d = n.degree(U);
    let kv = n.knot_vector(U);
    if d < 2 || !kv.is_clamped() {
        return None;
    }
    let (lo, hi) = kv.ends();
    let mut cut = None;
    let mut row = 0;
    for (x, m) in kv.interior_breakpoints() {
        row += m;
        if (at - x).abs() <= ROUND * (hi - lo) && (m != d || cut.replace((x, row)).is_some()) {
            return None;
        }
    }
    cut
}

fn coordinate(n: &Strip, i: usize, j: usize) -> Option<([f64; 3], f64)> {
    let w = match n.weights() {
        Some(w) => *w.get(i, j)?,
        None => 1.,
    };
    let p = *n
        .weighted_points()
        .unwrap_or_else(|| n.points())
        .get(i, j)?;
    (w > 0.).then_some((p, w))
}

// Order translated knots by exact distance from their cut. Rounding the
// difference before comparing two stations could hide an entire interval.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Station(f64, f64);

impl Station {
    fn interval(self) -> Ivl {
        Ivl::difference(self.0, -self.1)
    }
}

struct Piece<'a> {
    net: &'a Strip,
    first: usize,
    last: usize,
    start: Station,
    end: Station,
}

impl<'a> Piece<'a> {
    fn new(net: &'a Strip, first: usize, cut: f64, forward: bool) -> Option<Self> {
        let d = net.degree(U);
        let t = net.knots(U);
        let last = if forward {
            let &y = t.get(first + d + 1)?;
            t.partition_point(|&x| x <= y)
                .checked_sub(d + 1)?
                .min(net.points().nrows() - 1)
        } else {
            let &y = t.get(first + d)?;
            t.partition_point(|&x| x < y).checked_sub(d + 1)?
        };
        let station = |row: usize| {
            let &x = net.knots(U).get(row + d)?;
            let (hi, lo) = if forward {
                scx_num::eft::two_sum(x, -cut)
            } else {
                scx_num::eft::two_sum(cut, -x)
            };
            (hi.is_finite() && lo.is_finite()).then_some(Station(hi, lo))
        };
        let (start, end) = (station(first)?, station(last)?);
        (start < end).then_some(Self {
            net,
            first,
            last,
            start,
            end,
        })
    }

    fn offset(&self) -> usize {
        self.first.min(self.last)
    }

    fn coupled(&self) -> bool {
        let d = self.net.degree(U);
        let s = self.offset() + d;
        let t = self.net.knots(U);
        t.get(s - d + 1) != t.get(s) || t.get(s + 1) != t.get(s + d)
    }

    fn index(&self, k: usize) -> usize {
        self.offset()
            + if self.first < self.last {
                k
            } else {
                self.net.degree(U) - k
            }
    }

    // Extract the common window, keeping the suffix then its prefix.
    // These controls are only a certificate. No split enters the output.
    fn restrict(&self, row: &mut [Control], lo: Station, hi: Station) -> Option<()> {
        if lo != self.start {
            let f = self
                .end
                .interval()
                .sub_ulp(lo.interval())
                .div_ulp(self.end.interval().sub_ulp(self.start.interval()));
            row.reverse();
            prefix(row, f)?;
            row.reverse();
        }
        if hi != self.end {
            let f = hi
                .interval()
                .sub_ulp(lo.interval())
                .div_ulp(self.end.interval().sub_ulp(lo.interval()));
            prefix(row, f)?;
        }
        Some(())
    }
}

type Control = [Ivl; 4];

fn prefix(row: &mut [Control], fraction: Ivl) -> Option<()> {
    if !(fraction.lo > 0. && fraction.hi <= 1.) {
        return None;
    }
    for k in 1..row.len() {
        let mut previous = *row.get(k - 1)?;
        for point in row.get_mut(k..)? {
            let old = *point;
            for (p, q) in point.iter_mut().zip(previous) {
                // Both endpoints vary monotonically at a fixed positive
                // fraction. Enclose the two extreme interpolations separately.
                let at = |x, y| Ivl::from(x).add_ulp(fraction.mul_ulp(Ivl::difference(y, x)));
                *p = at(q.lo, p.lo).hull(at(q.hi, p.hi));
            }
            previous = old;
        }
    }
    Some(())
}

// An independently rounded pad can lose low bits on translation.
// Accept this witness only if the *entire* interval projects to the
// very same stored pole. Reject half-way cases in either direction.
fn rounds_to(value: Ivl, origin: f64, pole: f64) -> bool {
    let delta = value - (Ivl::from(pole) - Ivl::from(origin));
    delta.lo > (pole.next_down() - pole) * 0.5 && delta.hi < (pole.next_up() - pole) * 0.5
}

fn matches(a: &Piece<'_>, b: &Piece<'_>, zone: f64, factored: bool) -> Option<bool> {
    let d = a.net.degree(U);
    let lo = if a.start > b.start { a.start } else { b.start };
    let hi = if a.end < b.end { a.end } else { b.end };
    if lo >= hi {
        return None;
    }
    let mut exact_image = factored && !a.coupled() && lo == a.start && hi == a.end;
    let mut dw = 0_f64;
    let mut dp = 0_f64;
    let mut weight = f64::INFINITY;
    let origin = *a.net.points().get(a.first, 0)?;
    let mut span = 0_f64;
    let mut left = Vec::with_capacity(d + 1);
    let mut right = Vec::with_capacity(d + 1);
    for j in 0..a.net.points().ncols() {
        for (piece, row) in [(a, &mut left), (b, &mut right)] {
            row.clear();
            for k in 0..=d {
                let i = piece.index(k);
                let (p, w) = coordinate(piece.net, i, j)?;
                weight = weight.min(w);
                let poles = piece.net.points().get(i, j)?;
                let mut h = [Ivl::from(w); 4];
                for (((x, y), o), &pole) in h.iter_mut().zip(p).zip(origin).zip(poles) {
                    *x = if factored {
                        if (pole * w).to_bits() != y.to_bits() {
                            return None;
                        }
                        Ivl::difference(pole, o).mul_ulp(Ivl::from(w))
                    } else {
                        continuation::centred(y, o, w)
                    };
                    span = span.max(x.mag() / w);
                }
                row.push(h);
            }
            if piece.coupled() {
                let back = piece.first > piece.last;
                if back {
                    row.reverse();
                }
                let offset = piece.offset();
                let knots = piece.net.knots(U).get(offset..=offset + 2 * d + 1)?;
                *row = continuation::blossom(knots, d, row)?;
                if back {
                    row.reverse();
                }
            }
            piece.restrict(row, lo, hi)?;
        }
        for (k, (x, y)) in left.iter().zip(&right).enumerate() {
            if exact_image {
                let pole = a.net.points().get(a.index(k), j)?;
                exact_image = y[3].lo > 0.
                    && y.iter()
                        .zip(origin)
                        .zip(pole)
                        .all(|((&v, o), &p)| rounds_to(v / y[3], o, p));
            }
            for (i, (&u, &v)) in x.iter().zip(y).enumerate() {
                let e = (u - v).mag();
                if !e.is_finite() {
                    return None;
                }
                if i == 3 {
                    dw = dw.max(e);
                } else {
                    dp = dp.max(e);
                }
            }
        }
    }
    let error = Ivl::from(dp) + Ivl::from(span) * Ivl::from(dw);
    (span.is_finite()
        && weight.is_finite()
        && dw <= ROUND * weight
        && (Ivl::from(2.) * error).hi
            < (Ivl::from(zone / 16.) * (Ivl::from(weight) - Ivl::from(dw))).lo)
        .then_some(dp <= ROUND * span * weight || exact_image)
}

// Walk both knot partitions in lockstep. Every span that disappears
// must be covered, including padding outside the trimmed face. The
// evaluator's stored homogeneous net always has to pass the gap bound.
fn overlap(
    a: &Strip,
    b: &Strip,
    forward: bool,
    s: (f64, usize),
    t: (f64, usize),
    zone: f64,
    reference: Option<&Witness>,
) -> Option<()> {
    let mut pad = Piece::new(a, s.1, s.0, forward)?;
    let mut source = Piece::new(b, t.1, t.0, forward)?;
    let end = if forward { a.points().nrows() - 1 } else { 0 };
    loop {
        if !(matches(&pad, &source, zone, false)?
            || reference.is_some()
            || a.is_rational() && matches(&pad, &source, zone, true)?)
        {
            return None;
        }
        let here = pad.end;
        if here <= source.end {
            if pad.last == end {
                return Some(());
            }
            pad = Piece::new(a, pad.last, s.0, forward)?;
        }
        if source.end <= here {
            source = Piece::new(b, source.last, t.0, forward)?;
        }
    }
}

fn combine(a: &Strip, b: &Strip, s: f64, t: f64, zone: f64) -> Option<(Strip, [f64; 2])> {
    join(a, b, s, t, zone, None)
}

fn join(
    a: &Strip,
    b: &Strip,
    s: f64,
    t: f64,
    zone: f64,
    reference: Option<&Witness>,
) -> Option<(Strip, [f64; 2])> {
    if a.degree(U) != b.degree(U)
        || a.degree(V) != b.degree(V)
        || a.knots(V).len() != b.knots(V).len()
        || a.is_rational() != b.is_rational()
        || [a, b].iter().any(|n| {
            !std::ptr::eq(*n, n.formula()) || n.period(U).is_some() || n.period(V).is_some()
        })
    {
        return None;
    }
    let abutting = a.knot_vector(U).ends().1 == s && b.knot_vector(U).ends().0 == t;
    let ((s, m), (t, start)) = if abutting {
        if a.knot_vector(V) != b.knot_vector(V)
            || s != t
            || !a.knot_vector(U).is_clamped()
            || !b.knot_vector(U).is_clamped()
        {
            return None;
        }
        let last = a.points().nrows() - 1;
        for j in 0..a.points().ncols() {
            if coordinate(a, last, j)? != coordinate(b, 0, j)? {
                return None;
            }
        }
        ((s, last), (t, 0))
    } else {
        (end(a, s)?, end(b, t)?)
    };
    let du = t - s;
    let dv = b.domain().y_interval().mid() - a.domain().y_interval().mid();
    // Distinct knot values preserve the same locus after independent
    // affine reparameterization of Bezier spans. With a smoother knot
    // the basis couples adjacent spans, so insist on an exact translation.
    if a.knots(V) != b.knots(V)
        && [a, b].iter().any(|n| {
            !n.knot_vector(V).is_clamped()
                || n.knot_vector(V)
                    .interior_breakpoints()
                    .any(|(_, m)| m != n.degree(V))
        })
        && !a
            .knots(V)
            .iter()
            .zip(b.knots(V))
            .all(|(&x, &y)| scx_num::eft::two_sum(x, dv) == (y, 0.))
    {
        return None;
    }
    let (lo, hi) = b.knot_vector(V).ends();
    if !a
        .knots(V)
        .iter()
        .zip(b.knots(V))
        .all(|(&x, &y)| (x + dv - y).abs() <= ROUND * (hi - lo))
    {
        return None;
    }
    if !abutting {
        overlap(a, b, true, (s, m), (t, start), zone, reference)?;
        overlap(b, a, false, (t, start), (s, m), zone, reference)?;
    }
    let d = a.degree(U);
    // A coupled basis depends on relative knot spacings. In a retained
    // coupled block, require an exact translation, including the join.
    if a.knot_vector(U)
        .interior_breakpoints()
        .any(|(x, n)| x < s && n != d)
        && (s + du != t
            || a.knots(U)
                .iter()
                .take_while(|&&x| x <= s)
                .any(|&x| scx_num::eft::two_sum(x, du).1 != 0.))
    {
        return None;
    }
    let mut knots: Vec<_> = a
        .knots(U)
        .iter()
        .take_while(|&&x| x < s)
        .map(|&x| x + du)
        .collect();
    knots.extend(
        b.knots(U)
            .iter()
            .copied()
            .filter(|&x| x >= t)
            .skip(usize::from(abutting)),
    );
    let kv = KnotVector::new(d, knots).ok()?;
    let (rows, cols) = (kv.point_count(), a.points().ncols());
    let mut points = Vec::new();
    let mut weights = Vec::new();
    if rows != m + b.points().nrows() - start {
        return None;
    }
    // Retain both representations when the recorded products reproduce
    // every homogeneous control bit for bit. Otherwise wP is authoritative.
    let mut poles = Vec::new();
    let mut reproduce = a.is_rational();
    for i in 0..rows {
        for j in 0..cols {
            let (net, row) = if i < m { (a, i) } else { (b, start + i - m) };
            let (p, w) = coordinate(net, row, j)?;
            if reproduce {
                let pole = *net.points().get(row, j)?;
                reproduce = pole
                    .iter()
                    .zip(p)
                    .all(|(&x, y)| (x * w).to_bits() == y.to_bits());
                poles.push(pole);
            }
            points.push(p);
            weights.push(w);
        }
    }
    let ([x, _, u, v], [_, y, r, h]) = (*a.side_origins(), *b.side_origins());
    let sides = [x, y, u.joined(r), v.joined(h)];
    let points = Net::new(rows, cols, points).ok()?;
    // No two distinct stations may coalesce through rounding a shift.
    let expected = a
        .knot_vector(U)
        .interior_breakpoints()
        .take_while(|&(x, _)| x < s)
        .map(|(_, m)| m)
        .chain(abutting.then_some(d))
        .chain(
            b.knot_vector(U)
                .interior_breakpoints()
                .filter(|&(x, _)| x >= t)
                .map(|(_, m)| m),
        );
    if !kv.is_clamped() || kv.interior_breakpoints().map(|(_, m)| m).ne(expected) {
        return None;
    }
    let other = b.knot_vector(V).clone();
    let n = if reproduce {
        Strip::remade(
            kv,
            other,
            Net::new(rows, cols, poles).ok()?,
            Some(Net::new(rows, cols, weights).ok()?),
            sides,
        )
    } else if a.is_rational() {
        Strip::remade_homogeneous(
            kv,
            other,
            points,
            Net::new(rows, cols, weights).ok()?,
            sides,
        )
    } else {
        Strip::remade(kv, other, points, None, sides)
    }
    .ok()?;
    continuation::check(
        &n,
        U,
        KnotLine {
            own: t,
            at: t,
            times: d,
        },
        zone,
        reference,
    )
    .then_some((n, [du, dv]))
}

// A full-turn rational arc repeats the same parameter map every
// quadrant. Two independent charts can differ by whole spans, even
// when neither surface is periodic. Translate the angle, not its
// nonlinear parameter. The caller certifies every resulting trim.
fn translated_trim(curve: &Curve2, shift: [f64; 2]) -> Option<Curve2> {
    if let Curve2::AngleLine(a) = curve
        && a.arcs().is_turn()
    {
        let [own, other] = match a.axis() {
            AngleAxis::U => shift,
            AngleAxis::V => [shift[1], shift[0]],
        };
        let span = a.arcs().length() / 4.;
        let steps = (own / span).round();
        if steps * span == own {
            return AngleLine2::new(
                a.arcs(),
                a.axis(),
                a.start() + steps * core::f64::consts::FRAC_PI_2,
                a.sense(),
                a.other() + other,
                a.rate(),
            )
            .ok()
            .map(Curve2::AngleLine);
        }
    }
    crate::pcurve::shifted(
        curve,
        shift.map(f64::signum),
        shift.map(|x| (x != 0.).then_some(x.abs())),
    )
}

fn transfer(body: &Brep, f: &FaceRecord, target: &Surface, shift: [f64; 2]) -> Option<FaceRecord> {
    transfer_scaled(body, f, target, shift, [1.; 2])
}

fn transfer_scaled(
    body: &Brep,
    f: &FaceRecord,
    target: &Surface,
    shift: [f64; 2],
    scale: [f64; 2],
) -> Option<FaceRecord> {
    let zone = body.resolution().zone().mm();
    let mut out = f.clone();
    out.surface = target.clone();
    let mut budget = Budget::new(65536);
    let stop = Stop::new();
    for lp in &mut out.loops {
        for EdgeUse {
            edge, geom, bound, ..
        } in &mut lp.uses
        {
            let UseGeom::Pcurve { curve, interval } = geom else {
                return None;
            };
            if scale != [1.; 2] {
                use scx_num::vector2d::{Point2, Vec2};
                let Curve2::Line(l) = curve else {
                    return None;
                };
                let (p, v) = (l.origin(), l.direction());
                *curve = Curve2::Line(
                    scx_curve::Line2::new(
                        Point2::new(p.x * scale[0] + shift[0], p.y * scale[1] + shift[1]),
                        Vec2::new(v.x * scale[0], v.y * scale[1]),
                    )
                    .ok()?,
                );
            } else if shift != [0.; 2] {
                if !matches!(curve, Curve2::Line(_) | Curve2::AngleLine(_)) {
                    return None;
                }
                *curve = translated_trim(curve, shift)?;
            }
            let EdgeShape::Curve {
                curve: c,
                interval: i,
            } = body.edge(*edge)?.shape()
            else {
                return None;
            };
            if interval != i {
                return None;
            }
            let gap =
                crate::pcurve::certified_gap(target, curve, c, i, zone / 16., &mut budget, &stop)
                    .ok()?
                    .upper();
            if !gap.is_finite()
                || gap
                    > bound
                        .as_ref()
                        .map_or(zone, |r| r.acc.length().mm().min(zone))
            {
                return None;
            }
        }
    }
    Some(out)
}

// A later selection can meet faces still on the same net without
// the period flag. Require the exact same net after proving closure.
pub(super) fn marked(body: &Brep, id: FaceId, to: &Surface) -> Option<FaceRecord> {
    let source = body.face(id)?;
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (source.surface(), to) else {
        return None;
    };
    for axis in [U, V] {
        if a.period(axis).is_none()
            && b.period(axis).is_some()
            && a.closes_smoothly(axis)
            && a.as_ref().clone().with_period(axis).ok()?.eq(b.as_ref())
        {
            return transfer(body, source.record(), to, [0.; 2]);
        }
    }
    None
}

// A common station at opposite ends of the same parameter domain.
// Require disjoint trims: a complete wrap needs its own seam.
fn cut(body: &Brep, first: FaceId, second: FaceId, e: EdgeId) -> Option<(ParamAxis, f64, bool)> {
    let (a, b) = (body.face(first)?, body.face(second)?);
    let (x, y) = (a.record(), b.record());
    let Surface::Nurbs(n) = &x.surface else {
        return None;
    };
    if x.surface != y.surface || !std::ptr::eq(n.as_ref(), n.formula()) {
        return None;
    }
    for axis in [U, V] {
        let (Some(p), Some(q)) = (station(x, e, axis), station(y, e, axis)) else {
            continue;
        };
        let (lo, hi) = n.knot_vector(axis).ends();
        let period = hi - lo;
        if (p.min(q) - lo).abs() > ROUND * period || (p.max(q) - hi).abs() > ROUND * period {
            continue;
        }
        let (l, r) = if p < q {
            (a.uv_box()?, b.uv_box()?)
        } else {
            (b.uv_box()?, a.uv_box()?)
        };
        let (end, start) = match axis {
            U => (l.x_max(), r.x_min()),
            V => (l.y_max(), r.y_min()),
        };
        let zone = body.resolution().zone().mm();
        if end >= start || !n.closes(axis) || n.cut_gap(axis)? > zone {
            return None;
        }
        return Some((axis, period, p < q));
    }
    None
}

impl Brep {
    /// Whether this edge is the cut between disjoint trims at opposite
    /// ends of the same smoothly closed spline. This tests the parameter
    /// layout only. It does not certify geometric continuation on its own.
    #[must_use]
    pub fn is_nurbs_cut(&self, edge: EdgeId) -> bool {
        let Some([a, b]) = self.edge_face_pair(edge) else {
            return false;
        };
        if a == b {
            return false;
        }
        let Some((axis, _, _)) = cut(self, a, b, edge) else {
            return false;
        };
        matches!(self.face(a).map(crate::Face::surface), Some(Surface::Nurbs(n)) if n.closes_smoothly(axis))
    }
}

// Identical nets can meet at opposite ends of the domain, even
// without a recorded period. Keep every knot and control point in
// place. Lift the low strip one period and certify all its trims.
pub(super) fn across_cut(
    body: &Brep,
    first: FaceId,
    second: FaceId,
    e: EdgeId,
) -> Option<[FaceRecord; 2]> {
    let (axis, period, first_low) = cut(body, first, second, e)?;
    let (x, y) = (body.face(first)?.record(), body.face(second)?.record());
    let Surface::Nurbs(n) = &x.surface else {
        return None;
    };
    let zone = body.resolution().zone().mm();
    let marked = n.as_ref().clone().with_period(axis).ok()?;
    if !continuation::across(&marked, axis, zone) {
        return None;
    }
    let target = Surface::Nurbs(marked.into());
    let delta = match axis {
        U => [period, 0.],
        V => [0., period],
    };
    let [dx, dy] = if first_low {
        [delta, [0.; 2]]
    } else {
        [[0.; 2], delta]
    };
    Some([
        transfer(body, x, &target, dx)?,
        transfer(body, y, &target, dy)?,
    ])
}

// A later pass may encounter exactly the knot the join just proved.
// Bind that result to the one divider, one immutable net and one knot.
// This is local to the group under consideration, never part of a body.
pub(super) struct Joint {
    edge: EdgeId,
    support: std::sync::Arc<Strip>,
    axis: ParamAxis,
    at: f64,
}

impl Joint {
    pub(super) fn proves(&self, edge: EdgeId, n: &Strip, axis: ParamAxis, k: KnotLine) -> bool {
        self.edge == edge
            && std::ptr::eq(n, self.support.as_ref())
            && self.axis == axis
            && self.at == k.own
            && k.times == n.degree(axis)
    }
}

pub(super) fn pair(
    body: &Brep,
    x: &FaceRecord,
    y: &FaceRecord,
    e: EdgeId,
) -> Option<([FaceRecord; 2], Option<Joint>)> {
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (&x.surface, &y.surface) else {
        return None;
    };
    for axis in [U, V] {
        let (Some(p), Some(q)) = (station(x, e, axis), station(y, e, axis)) else {
            continue;
        };
        let swapped;
        let (a, b) = if axis == V {
            swapped = (a.swapped(), b.swapped());
            (&swapped.0, &swapped.1)
        } else {
            (a.as_ref(), b.as_ref())
        };
        for (i, (l, r, u, v)) in [(a, b, p, q), (b, a, q, p)].into_iter().enumerate() {
            let zone = body.resolution().zone().mm();
            let faces = if i == 0 { [x, y] } else { [y, x] };
            if let Some((mut pair, proof)) = basis::pair(body, faces, axis, [l, r], [u, v], e) {
                if i == 1 {
                    pair.reverse();
                }
                return Some((pair, proof));
            }
            if end(l, u).is_none() || end(r, v).is_none() {
                continue;
            }
            let Some((n, mut shift)) = combine(l, r, u, v, zone).or_else(|| {
                let witness = sections::witness(body, faces, axis, [l, r], [u, v], zone)?;
                join(l, r, u, v, zone, Some(&witness))
            }) else {
                continue;
            };
            let n = if axis == V {
                shift.swap(0, 1);
                n.swapped()
            } else {
                n
            };
            let (at, _) = end(r, v)?;
            let joint = Joint {
                edge: e,
                support: n.into(),
                axis,
                at,
            };
            let target = Surface::Nurbs(joint.support.clone());
            let mut shifts = [shift, [0.; 2]];
            if i == 1 {
                shifts.reverse();
            }
            let [dx, dy] = shifts;
            return Some((
                [
                    transfer(body, x, &target, dx)?,
                    transfer(body, y, &target, dy)?,
                ],
                Some(joint),
            ));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    #[allow(clippy::unwrap_used)]
    fn translated_overlaps_are_checked_beyond_the_common_edge() {
        // Two padded parabolic strips, on different parameter windows.
        let make = |lo: f64, hi: f64, du: f64, dv: f64, drift: f64| {
            let u = KnotVector::new(
                2,
                vec![lo + du, lo + du, lo + du, du, du, hi + du, hi + du, hi + du],
            )
            .unwrap();
            let v = KnotVector::new(1, vec![dv, dv, 1. + dv, 1. + dv]).unwrap();
            let mut pts = Vec::new();
            for (x, z) in [
                (lo, lo * lo),
                (lo / 2., 0.),
                (0., 0.),
                (hi / 2., 0.),
                (hi, hi * hi + drift),
            ] {
                pts.push([x, 0., z]);
                pts.push([x, 1., z]);
            }
            Strip::new(u, v, Net::new(5, 2, pts).unwrap(), None).unwrap()
        };
        let left = make(-1., 0.25, 0., 0., 0.);
        let right = make(-0.25, 1., 2., 5., 0.);
        let (n, d) = combine(&left, &right, 0., 2., 1e-5).unwrap();
        assert_eq!(d, [2., 5.]);
        assert_eq!(n.knot_vector(U).ends(), (1., 3.));
        // Extra simple knots couple controls on both sides of each
        // padded strip. The output must retain the original simple knots.
        let l = left
            .insert_knot(U, -0.5, 1)
            .unwrap()
            .insert_knot(U, 0.125, 1)
            .unwrap();
        let r = right
            .insert_knot(U, 1.875, 1)
            .unwrap()
            .insert_knot(U, 2.5, 1)
            .unwrap();
        let joined = combine(&l, &r, 0., 2., 1e-5).unwrap().0;
        assert_eq!(joined.knots(U), &[1., 1., 1., 1.5, 2., 2., 2.5, 3., 3., 3.]);
        let broken = make(-0.25, 1., 2., 5., 1e-10);
        assert!(combine(&left, &broken, 0., 2., 1e-5).is_none());
        let pad = make(-1., 0.25, 0., 0., 1e-10);
        assert!(combine(&pad, &right, 0., 2., 1e-5).is_none());
    }

    // A rational transverse direction and independent Bezier partitions
    // of the same quadratic or cubic graph. No shared parameter origin.
    #[allow(clippy::unwrap_used)]
    fn graph(stops: &[f64], d: usize, shift: f64, world: f64) -> Strip {
        let mut knots = vec![*stops.first().unwrap() + shift];
        for &x in stops {
            knots.extend(std::iter::repeat_n(x + shift, d));
        }
        knots.push(*stops.last().unwrap() + shift);
        let u = KnotVector::new(d, knots).unwrap();
        let v = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (i, pair) in stops.windows(2).enumerate() {
            let (x, y) = (*pair.first().unwrap(), *pair.last().unwrap());
            for k in usize::from(i > 0)..=d {
                let t = x
                    + (y - x) * f64::from(u32::try_from(k).unwrap())
                        / f64::from(u32::try_from(d).unwrap());
                let mut z = 1.;
                for j in 0..d {
                    z *= if j < k { y } else { x };
                }
                for (v, w) in [(0., 1.), (0.5, 0.8), (1., 1.)] {
                    points.push([world + t, -world + v, world + z + v]);
                    weights.push(w);
                }
            }
        }
        let rows = u.point_count();
        Strip::new(
            u,
            v,
            Net::new(rows, 3, points).unwrap(),
            Some(Net::new(rows, 3, weights).unwrap()),
        )
        .unwrap()
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn every_window_of_independently_partitioned_padding_is_checked() {
        for (d, world) in [(2, 0.), (2, 1e6), (3, 0.)] {
            let a = graph(&[-2., -1., 0., 0.25, 1.5, 1.75], d, 2., world);
            let b = graph(&[-1.5, -0.5, 0., 1., 2.], d, -3., world);
            let (joined, shift) = combine(&a, &b, 2., -3., 1e-5).unwrap();
            assert_eq!(shift, [-5., 0.]);
            assert_eq!(
                joined.knots(U),
                graph(&[-2., -1., 0., 1., 2.], d, -3., world).knots(U)
            );
            for i in 0..=4 * d {
                let (net, row) = if i < 2 * d { (&a, i) } else { (&b, i) };
                assert_eq!(
                    joined.weighted_points().unwrap().row(i),
                    net.weighted_points().unwrap().row(row)
                );
            }
            // Only a middle control of the last discarded piece moves.
            let mut poles = a.points().clone();
            poles.row_mut(5 * d - 1).unwrap().get_mut(1).unwrap()[2] += 1e-8;
            let bent = a.with_points(poles).unwrap();
            assert!(combine(&bent, &b, 2., -3., 1e-5).is_none());
            let overhang = graph(&[-2., -1., 0., 1., 2.25], d, 2., world);
            assert!(combine(&overhang, &b, 2., -3., 1e-5).is_none());
        }
    }
}
