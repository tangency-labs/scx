// Written for solidcorex. Apache-2.0.
//! Whether a curve that turns in its own plane keeps apart from its turned copy: its distance
//! from the axis runs one way along it, up to the resolution.
//!
//! **The rule.** Go along the curve towards the end farther from the axis. With `r` the
//! distance from the axis, `T` the curve's unit tangent and `g = p . T` the part of the radius
//! along it (`p` from the axis; on a straight edge the distance still to go to the foot of the
//! axis on it):
//!
//! - `r` never comes back by more than the zone from the greatest it had before, **summed over
//!   however many pieces that takes**;
//! - `g` is nowhere below minus the zone, so no stretch turns back for longer than the
//!   resolution (as [`super::line_turns_back`] has it for a line);
//! - the curve gets on: `g` passes the zone somewhere, or its ends' distances differ by it.
//!
//! **The proof.** The curve is read over a stretch `[a, b]` of one knot span by its Bezier
//! coefficients there, each the polar form of the stored control points at `a` and `b`, in
//! intervals: nothing is carried from one halving to the next. An edge on a part of a longer
//! spline is read the same way, its end spans from the edge's own parameters on: a cut
//! spline's control points are rounded, and that rounding would be lost ([`Flat`]). A conic's
//! poles and weights are intervals from the start ([`super::conic_spans`]). The points
//! are taken less the first one, so a short curve far from the axis keeps its chord, and
//! crossed with the axis, which takes off their height. With `X / W` the curve so, `C` the
//! axis, `Y = X - W C` and `V = X' W - X W'` (`X'` and `W'` by the derivative's own control
//! points):
//!
//! - `r^2 - |C|^2 = (X . X - 2 W X . C) / W^2`, within the ratios of its coefficients (positive
//!   weights). Taken less `|C|^2` it keeps its digits however far the axis is.
//! - `g = Y . V / (W |V|)`, and `(r^2)' = 2 Y . V / W^3`: the least coefficient of `Y . V`
//!   bounds how far `r` comes back over the stretch.
//!
//! Where the curve stands still (neighbouring control points are one) it has no `T` to read `g`
//! by. A stretch about such a point is let be once it is shorter than [`STILL`] of the zone, all
//! of them together shorter than 1/64 of it; anywhere else `g` has to be told.
//!
//! A stretch that does not tell is halved. A curve within [`SLACK`] of the zone, or whose
//! rounding does not tell, is not proved.

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::binomial;

use crate::MakeError;
use crate::sweep_solid::SweepSolidError;

use super::AxisSide;
use super::conic_spans::ConicSpans;

/// How closely a stretch's distances are read, as a part of the zone.
const SLACK: f64 = 1.0 / 1024.0;

/// The longest stretch about a point without speed that `g` is not asked of, as a part of the
/// zone.
const STILL: f64 = 1.0 / 65536.0;

/// The work of the proofs about one turned curve ([`one_way`], [`clear_of_turn_axis`], and
/// [`super::turns_once`] for one no plane through the axis holds), on the budget all walls of
/// the operation share.
pub(super) struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The halvings this curve may still take.
    splits: u32,
}

impl<'a> Work<'a> {
    /// The halvings one curve may take: some twenty for each place it turns at, so room for a
    /// spline of hundreds of them. Past it the curve is not proved.
    pub(super) const MOST: u32 = 1 << 14;

    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            splits: Self::MOST,
        }
    }

    /// Pays for reading `units` control points, or pieces held against one, before they are read;
    /// the stop is asked first.
    pub(super) fn read(&mut self, units: usize) -> Result<(), SweepSolidError> {
        self.stop.check().map_err(MakeError::from)?;
        self.budget
            .charge(units as u64)
            .map_err(|e| MakeError::from(scx_curve::CurveError::Exhausted(e)))?;
        Ok(())
    }

    /// Takes one halving, `false` where none is left. Its two pieces pay when they are read.
    pub(super) const fn split(&mut self) -> bool {
        if self.splits == 0 {
            return false;
        }
        self.splits -= 1;
        true
    }
}

pub(super) type Triple = [Ivl; 3];

fn dot(a: &Triple, b: &Triple) -> Ivl {
    a.iter()
        .zip(b)
        .fold(Ivl::from(0.0), |sum, (x, y)| sum + *x * *y)
}

/// The square, none of its numbers below 0.
fn square(a: &Triple) -> Ivl {
    a.iter().fold(Ivl::from(0.0), |sum, x| sum + x.square())
}

/// `d x a`, `a` as it is given.
fn crossed(&[x, y, z]: &Triple, a: Vec3) -> Triple {
    [
        y.times_point(a.z) - z.times_point(a.y),
        z.times_point(a.x) - x.times_point(a.z),
        x.times_point(a.y) - y.times_point(a.x),
    ]
}

/// An edge's curve in a plane square to the axis.
pub(super) enum Flat<'a> {
    /// A spline as it is stored, and the part of its domain the edge runs over: its control
    /// points and weights are the curve.
    Stored {
        form: &'a NurbsCurve<3>,
        range: [f64; 2],
    },
    /// The edge's arc of a conic, enclosed.
    Conic(ConicSpans),
}

/// The spans an edge runs over, each control point about `from + base`.
struct Spans {
    degree: usize,
    knots: Vec<f64>,
    range: [f64; 2],
    from: Point3,
    base: [f64; 3],
    points: Vec<(Triple, Ivl)>,
    twins: Vec<bool>,
}

/// The spans of the curve the edge runs over, about their first control point, crossed with
/// the axis.
pub(super) struct Spline {
    degree: usize,
    knots: Vec<f64>,
    /// The edge's part of them.
    range: [f64; 2],
    /// Each control point times its weight, and the weight.
    points: Vec<(Triple, Ivl)>,
    /// Whether each control point is the same as the next.
    twins: Vec<bool>,
    /// The axis, and the square of its distance from the first control point.
    centre: Triple,
    centre_sq: Ivl,
    /// The zone times the length of the axis's direction (which is a unit but for rounding).
    zone: Ivl,
    /// The factors of the Bernstein products of the degrees `(p, p)`, `(p, p - 1)` and
    /// `(p, 2 p - 1)`.
    even: Vec<Vec<Ivl>>,
    odd: Vec<Vec<Ivl>>,
    high: Vec<Vec<Ivl>>,
}

/// What the coefficients over a stretch tell.
struct Stretch {
    /// `r^2 - |C|^2` at its two ends, and over it.
    ends: [Ivl; 2],
    hull: Ivl,
    /// How far `r^2` comes back over it at most.
    back: f64,
    /// `g` is proved nowhere below minus the zone.
    level: bool,
    /// `g` is proved nowhere above the zone.
    never_on: bool,
    /// The curve is proved to move all along it, so that `g` is to be told.
    moves: bool,
    at_ends: AtEnds,
    /// No two of its points are farther apart.
    long: f64,
}

/// What `g` is proved to be at an end of a stretch.
struct AtEnds {
    /// Above the zone.
    on: bool,
    /// Below minus the zone.
    fold: bool,
}

/// No two points of the stretch with these control points are farther apart: twice the farthest
/// of them from the first.
fn long(cut: &[(Triple, Ivl)]) -> Option<f64> {
    let at = |(x, w): &(Triple, Ivl)| x.map(|x| x / *w);
    let [a, b, c] = at(cut.first()?);
    Some(
        cut.iter()
            .map(|q| {
                let [x, y, z] = at(q);
                2.0 * square(&[x - a, y - b, z - c]).sqrt().hi
            })
            .fold(0.0_f64, f64::max),
    )
}

/// The factors `C(p, i) C(q, j) / C(p + q, i + j)`.
fn factors(p: usize, q: usize) -> Option<Vec<Vec<Ivl>>> {
    (0..=p)
        .map(|i| {
            (0..=q)
                .map(|j| {
                    let up = Ivl::from(binomial(p, i)?) * Ivl::from(binomial(q, j)?);
                    Some(up / Ivl::from(binomial(p + q, i + j)?))
                })
                .collect()
        })
        .collect()
}

/// The Bernstein coefficients of the sum of products `a_i . b_j` that `by` weighs, taken by
/// `of`.
fn product<A, B>(a: &[A], b: &[B], by: &[Vec<Ivl>], of: impl Fn(&A, &B) -> Ivl) -> Vec<Ivl> {
    let mut out = vec![Ivl::from(0.0); (a.len() + b.len()).saturating_sub(1)];
    for (i, (x, row)) in a.iter().zip(by).enumerate() {
        for ((y, c), slot) in b.iter().zip(row).zip(out.iter_mut().skip(i)) {
            *slot = *slot + of(x, y) * *c;
        }
    }
    out
}

impl Spans {
    /// `None` for a spline of degree 0 or a range past its domain.
    fn stored(form: &NurbsCurve<3>, [lo, hi]: [f64; 2]) -> Option<Self> {
        let p = form.degree();
        let count = form.points().len();
        let u = form.knots();
        let within = lo < hi && *u.get(p)? <= lo && hi <= *u.get(count)?;
        if p == 0 || !within {
            return None;
        }
        // the first and the last span the edge runs over
        let spans = |k: &usize| u.get(*k).zip(u.get(k + 1)).is_some_and(|(a, b)| a < b);
        let first = (p..count)
            .filter(spans)
            .find(|&k| u.get(k + 1).is_some_and(|&b| lo < b))?;
        let last = (first..count)
            .filter(spans)
            .find(|&k| u.get(k + 1).is_some_and(|&b| hi <= b))?;
        let stored = form.points().get(first - p..=last)?;
        let base = *stored.first()?;
        let [bx, by, bz] = base;
        let points = stored
            .iter()
            .zip(first - p..)
            .map(|(&[x, y, z], i)| {
                let w = form
                    .weights()
                    .and_then(|w| w.get(i).copied())
                    .unwrap_or(1.0);
                let d = [
                    Ivl::difference(x, bx),
                    Ivl::difference(y, by),
                    Ivl::difference(z, bz),
                ];
                (d, Ivl::from(w))
            })
            .collect();
        Some(Self {
            degree: p,
            knots: u.get(first - p..=last + p + 1)?.to_vec(),
            range: [lo, hi],
            from: Point3::ORIGIN,
            base,
            points,
            twins: stored
                .iter()
                .zip(stored.iter().skip(1))
                .map(|(p, q)| p == q)
                .collect(),
        })
    }

    /// The arc's spans, about the middle of what holds its first pole.
    fn conic(c: &ConicSpans) -> Option<Self> {
        let base = c.poles.first()?.0.map(Ivl::mid);
        let [bx, by, bz] = base.map(Ivl::from);
        Some(Self {
            degree: 2,
            knots: c.knots.clone(),
            range: [*c.knots.first()?, *c.knots.last()?],
            from: c.from,
            base,
            points: c
                .poles
                .iter()
                .map(|&([x, y, z], w)| ([x - bx, y - by, z - bz], w))
                .collect(),
            // a conic moves all along
            twins: vec![false; c.poles.len() - 1],
        })
    }
}

impl Spline {
    /// Pays for the control points first. `None` for a curve of degree 0, with a weight not
    /// positive in a span the edge runs over, of so high a degree that a binomial coefficient
    /// is not exact, or for a range past the curve's domain.
    pub(super) fn new(
        flat: &Flat<'_>,
        origin: Point3,
        axis: Vec3,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>, SweepSolidError> {
        work.read(match flat {
            Flat::Stored { form, .. } => form.points().len(),
            Flat::Conic(c) => c.poles.len(),
        })?;
        let spans = match flat {
            Flat::Stored { form, range } => Spans::stored(form, *range),
            Flat::Conic(c) => Spans::conic(c),
        };
        Ok(spans.and_then(|s| Self::read(s, origin, axis, zone)))
    }

    fn read(spans: Spans, origin: Point3, axis: Vec3, zone: f64) -> Option<Self> {
        let Spans {
            degree: p,
            knots,
            range,
            from,
            base,
            points,
            twins,
        } = spans;
        let points: Vec<(Triple, Ivl)> = points
            .iter()
            .map(|&(d, w)| (crossed(&d, axis).map(|x| x * w), w))
            .collect();
        if !points.iter().all(|(_, w)| w.lo > 0.0) {
            return None;
        }
        // `(origin - from) - base`
        let away = |o: f64, f: f64, b: f64| Ivl::difference(o, f) - Ivl::from(b);
        let [bx, by, bz] = base;
        let centre = crossed(
            &[
                away(origin.x, from.x, bx),
                away(origin.y, from.y, by),
                away(origin.z, from.z, bz),
            ],
            axis,
        );
        let length = square(&[axis.x, axis.y, axis.z].map(Ivl::from)).sqrt();
        Some(Self {
            degree: p,
            knots,
            range,
            points,
            twins,
            centre,
            centre_sq: square(&centre),
            zone: length.times_point(zone),
            even: factors(p, p)?,
            odd: factors(p, p - 1)?,
            high: factors(p, 2 * p - 1)?,
        })
    }

    /// The edge's part of the span from knot `k`, `None` where it has none.
    fn part(&self, k: usize) -> Option<(f64, f64)> {
        let (&lo, &hi) = self.knots.get(k).zip(self.knots.get(k + 1))?;
        let [from, to] = self.range;
        let (a, b) = (lo.max(from), hi.min(to));
        (a < b).then_some((a, b))
    }

    /// `r^2 - |C|^2` at the edge's two ends.
    fn ends(&self) -> Option<[Ivl; 2]> {
        let last = self.points.len().checked_sub(1)?;
        let at = |k: usize, high: usize| {
            let (a, b) = self.part(k)?;
            let d = self.points.get(k.checked_sub(self.degree)?..=k)?;
            let (x, w) = self.polar(d.to_vec(), k, [a, b], high)?;
            let x = x.map(|x| x / w);
            let f = square(&x) - Ivl::from(2.0) * dot(&x, &self.centre);
            f.is_finite().then_some(f)
        };
        Some([at(self.degree, 0)?, at(last, self.degree)?])
    }

    /// The same edge run the other way.
    fn reversed(mut self) -> Self {
        self.points.reverse();
        self.twins.reverse();
        self.knots.reverse();
        for k in &mut self.knots {
            *k = -*k;
        }
        let [a, b] = self.range;
        self.range = [-b, -a];
        self
    }

    /// The control points of the stretch `[a, b]` of the span from knot `k`.
    fn cut(&self, k: usize, a: f64, b: f64) -> Option<Vec<(Triple, Ivl)>> {
        let d = self.points.get(k.checked_sub(self.degree)?..=k)?;
        (0..=self.degree)
            .map(|high| self.polar(d.to_vec(), k, [a, b], high))
            .collect()
    }

    /// The control points of a stretch, times their weights, from the axis.
    fn about_axis(&self, cut: &[(Triple, Ivl)]) -> Vec<Triple> {
        let [cx, cy, cz] = self.centre;
        cut.iter()
            .map(|&([x, y, z], w)| [x - cx * w, y - cy * w, z - cz * w])
            .collect()
    }

    /// The polar form over the span from knot `k` of the control points `d`, one more than its
    /// degree: at `b` for `high` of its arguments, at `a` for the others (de Boor's scheme). The
    /// curve's own, or its derivative's, which has the curve's knots but the first and the last.
    fn polar(
        &self,
        mut d: Vec<(Triple, Ivl)>,
        k: usize,
        [a, b]: [f64; 2],
        high: usize,
    ) -> Option<(Triple, Ivl)> {
        let p = d.len().checked_sub(1)?;
        for r in 1..=p {
            let t = if r <= high { b } else { a };
            for j in (r..=p).rev() {
                let (lo, hi) = (*self.knots.get(j + k - p)?, *self.knots.get(j + 1 + k - r)?);
                let wide = Ivl::difference(hi, lo);
                let part = |x: Ivl| (x / wide).meet(Ivl::new(0.0, 1.0));
                let up = part(Ivl::difference(t, lo))?;
                let down = part(Ivl::difference(hi, t))?;
                let ((x0, w0), (x1, w1)) = (*d.get(j - 1)?, *d.get(j)?);
                let mix = |u: Ivl, v: Ivl| u * down + v * up;
                let ([x, y, z], [l, m, n]) = (x0, x1);
                *d.get_mut(j)? = ([mix(x, l), mix(y, m), mix(z, n)], mix(w0, w1));
            }
        }
        d.last().copied()
    }

    /// The differences of neighbouring control points of the stretch `[a, b]` of the span from
    /// knot `k`: `b - a` times the polar form of the derivative (without its factor `p`), so a
    /// stretch however short, as where an edge starts a hair before a knot, keeps its
    /// direction, which the difference of two rounded points would lose.
    fn steps(&self, k: usize, [a, b]: [f64; 2]) -> Option<Vec<(Triple, Ivl)>> {
        let p = self.degree;
        let from = k.checked_sub(p)?;
        let held = self.points.get(from..=k)?;
        let d: Vec<(Triple, Ivl)> = held
            .iter()
            .zip(held.iter().skip(1))
            .zip(from..)
            .map(|((&([x, y, z], v), &([l, m, n], w)), j)| {
                let wide = Ivl::difference(*self.knots.get(j + p + 1)?, *self.knots.get(j + 1)?);
                Some((
                    [(l - x) / wide, (m - y) / wide, (n - z) / wide],
                    (w - v) / wide,
                ))
            })
            .collect::<Option<_>>()?;
        let long = Ivl::difference(b, a);
        (0..p)
            .map(|high| {
                let (x, w) = self.polar(d.clone(), k, [a, b], high)?;
                Some((x.map(|x| x * long), w * long))
            })
            .collect()
    }

    /// The distance from the axis where its square is `f` more than `|C|^2`.
    fn distance(&self, f: f64) -> Ivl {
        (Ivl::from(f) + self.centre_sq).sqrt()
    }

    /// The least `r^2 - |C|^2` that is back by no more than the zone from the greatest, `f`.
    fn allowed(&self, f: f64) -> Ivl {
        Ivl::from(f) - self.zone * (Ivl::from(2.0) * self.distance(f) - self.zone)
    }

    /// The stretch `[a, b]` of the span from knot `k`; `None` where its rounding tells
    /// nothing.
    fn stretch(&self, k: usize, a: f64, b: f64) -> Option<Stretch> {
        let p = self.degree;
        let c = self.cut(k, a, b)?;
        let x: Vec<Triple> = c.iter().map(|(x, _)| *x).collect();
        let w: Vec<Ivl> = c.iter().map(|(_, w)| *w).collect();
        let y = self.about_axis(&c);
        let (dx, dw): (Vec<Triple>, Vec<Ivl>) = self.steps(k, [a, b])?.into_iter().unzip();

        // r^2 - |C|^2, by the ratios of its coefficients
        let xx = product(&x, &x, &self.even, dot);
        let xc: Vec<Ivl> = x.iter().map(|x| dot(x, &self.centre)).collect();
        let wxc = product(&w, &xc, &self.even, |w, x| *w * *x);
        let ww = product(&w, &w, &self.even, |v, w| *v * *w);
        if !ww.iter().all(|w| w.lo > 0.0) {
            return None;
        }
        let f: Vec<Ivl> = xx
            .iter()
            .zip(&wxc)
            .zip(&ww)
            .map(|((x, c), w)| (*x - Ivl::from(2.0) * *c) / *w)
            .collect();
        let hull = f.iter().copied().reduce(Ivl::hull)?;

        // V, its component along each axis a product of its own
        let mut v = vec![[Ivl::from(0.0); 3]; 2 * p];
        for axis in 0..3 {
            let of = |t: &Triple| t.get(axis).copied().unwrap_or(Ivl::whole());
            let up = product(&w, &dx, &self.odd, |w, d| *w * of(d));
            let down = product(&x, &dw, &self.odd, |x, d| of(x) * *d);
            for ((slot, u), d) in v.iter_mut().zip(up).zip(down) {
                *slot.get_mut(axis)? = u - d;
            }
        }
        let n = product(&y, &v, &self.high, dot);
        // a direction the tangent keeps near, a little shorter than a unit: `|V|` is at
        // least `V` along it
        let mean = v.iter().fold(Vec3::ZERO, |m, v| {
            let [x, y, z] = v.map(Ivl::mid);
            m + Vec3::new(x, y, z)
        });
        let along = mean
            .normalized()
            .map_or(Vec3::ZERO, |m| m.as_vec() * (1.0 - 1e-12));
        let along = [along.x, along.y, along.z].map(Ivl::from);
        let speed: Vec<Ivl> = v.iter().map(|v| dot(v, &along) * self.zone).collect();
        let reach = product(&w, &speed, &self.high, |w, s| *w * *s);
        let level = n.iter().zip(&reach).all(|(n, s)| (*n + *s).lo >= 0.0);
        let never_on = n.iter().zip(&reach).all(|(n, s)| (*n - *s).hi <= 0.0);

        // g at the ends
        let at = |n: Option<&Ivl>, w: Option<&Ivl>, v: Option<&Triple>| {
            Some((*n?, *w? * square(v?).sqrt() * self.zone))
        };
        let g = [
            at(n.first(), w.first(), v.first())?,
            at(n.last(), w.last(), v.last())?,
        ];
        let least_w = w.iter().fold(f64::INFINITY, |m, w| m.min(w.lo));
        let least_n = n.iter().fold(0.0_f64, |m, n| m.min(n.lo));
        #[allow(clippy::cast_precision_loss)]
        let back = Ivl::from(-least_n) * Ivl::from(2.0 * p as f64)
            / (Ivl::from(least_w) * Ivl::from(least_w) * Ivl::from(least_w));
        let long = long(&c)?;
        let told = hull.is_finite()
            && back.is_finite()
            && long.is_finite()
            && n.iter().chain(&reach).all(|x| x.is_finite());
        told.then_some(Stretch {
            ends: [*f.first()?, *f.last()?],
            hull,
            back: back.hi,
            level,
            never_on,
            moves: speed.iter().all(|s| s.lo > 0.0),
            at_ends: AtEnds {
                on: g.iter().any(|(n, z)| n.lo > z.hi),
                fold: g.iter().any(|(n, z)| n.hi < -z.hi),
            },
            long,
        })
    }
}

/// How the edge lies against the axis: clear of it where the squared distance is proved past the
/// zone's by the ratios of its coefficients, stretch by stretch, halved until it is; meeting it
/// where an end of a stretch is proved within the zone. A stretch far shorter than the zone
/// that is neither is not decided.
pub(super) fn clear_of_turn_axis(
    spline: &Spline,
    work: &mut Work<'_>,
) -> Result<AxisSide, SweepSolidError> {
    let p = spline.degree;
    let zone_sq = spline.zone.square();
    let mut side = AxisSide::Clear;
    for k in p..spline.points.len() {
        let mut stretches: Vec<(f64, f64)> = spline.part(k).into_iter().collect();
        while let Some((a, b)) = stretches.pop() {
            work.read(p + 1)?;
            let Some(cut) = spline.cut(k, a, b) else {
                return Ok(AxisSide::Undecided);
            };
            let y = spline.about_axis(&cut);
            let w: Vec<Ivl> = cut.iter().map(|(_, w)| *w).collect();
            let r: Vec<Ivl> = product(&y, &y, &spline.even, dot)
                .iter()
                .zip(product(&w, &w, &spline.even, |v, w| *v * *w))
                .map(|(r, w)| if w.lo > 0.0 { *r / w } else { Ivl::whole() })
                .collect();
            if r.iter().all(|r| r.lo > zone_sq.hi) {
                continue;
            }
            if [r.first(), r.last()]
                .into_iter()
                .flatten()
                .any(|r| r.hi <= zone_sq.lo)
            {
                return Ok(AxisSide::Meets);
            }
            let middle = a + 0.5 * (b - a);
            let short = long(&cut).is_none_or(|l| l.is_nan() || l <= SLACK * spline.zone.lo);
            if short || middle <= a || b <= middle || !work.split() {
                // another stretch may still be proved to meet the axis
                side = AxisSide::Undecided;
                continue;
            }
            stretches.push((middle, b));
            stretches.push((a, middle));
        }
    }
    Ok(side)
}

/// Whether the edge is proved to run one way from the axis (module docs). `false` says that it
/// turns back or that it is not told, as where its ends' distances are not told apart (a closed
/// one's are the same).
pub(super) fn one_way(spline: Spline, work: &mut Work<'_>) -> Result<bool, SweepSolidError> {
    // the ends' two readings
    work.read(2 * (spline.degree + 1))?;
    let Some([start, stop]) = spline.ends() else {
        return Ok(false);
    };
    let (spline, first, last) = if (stop - start).lo > 0.0 {
        (spline, start, stop)
    } else if (stop - start).hi < 0.0 {
        (spline.reversed(), stop, start)
    } else {
        return Ok(false);
    };
    let p = spline.degree;
    let zone = spline.zone;
    // the ends' distances differ by the zone, or `g` passes it at some place met below
    let wide = zone * (Ivl::from(2.0) * spline.distance(first.hi) + zone);
    let mut on = (last - first).lo >= wide.hi;
    // the greatest `r^2 - |C|^2` so far, below and above
    let mut top = Ivl::from(first.lo);
    // the length left for the stretches about points without speed
    let mut spare = zone.lo / 64.0;
    for k in p..spline.points.len() {
        let Some((lo, hi)) = spline.part(k) else {
            continue;
        };
        let twins = spline.twins.get(k - p..k);
        let twins = twins.is_some_and(|t| t.contains(&true));
        // with whether a longer stretch around it is proved to move
        let mut stretches = vec![(lo, hi, false)];
        while let Some((a, b, moves)) = stretches.pop() {
            work.read(p + 1)?;
            let Some(s) = spline.stretch(k, a, b) else {
                return Ok(false);
            };
            let [f0, f1] = s.ends;
            top.lo = top.lo.max(f0.lo);
            if s.at_ends.fold || f1.hi < spline.allowed(top.lo).lo {
                return Ok(false);
            }
            on |= s.at_ends.on;
            let most = s.hull.hi.min(f1.hi + s.back).next_up();
            let least = s.hull.lo.max(f0.lo - s.back).next_down();
            let near = 2.0 * spline.distance(top.lo).lo * zone.lo;
            // the greatest distance is read closely, the way back to it and the way back
            // inside the stretch are within the zone
            let known = top.lo.max(f1.lo);
            let within = most <= known + SLACK * near
                && least >= spline.allowed(top.hi.max(f0.hi)).hi
                && s.back.min(s.hull.hi - s.hull.lo).next_up()
                    <= (Ivl::from(f0.lo) - spline.allowed(f0.lo)).lo;
            let moves = moves || s.moves;
            let still = !s.level && twins && !moves && s.long <= spare.min(STILL * zone.lo);
            if within && (s.level || still) && (on || s.never_on) {
                if still {
                    spare -= s.long;
                }
                top = Ivl::new(known, top.hi.max(most));
                continue;
            }
            let middle = a + 0.5 * (b - a);
            if middle <= a || b <= middle || !work.split() {
                return Ok(false);
            }
            stretches.push((middle, b, moves));
            stretches.push((a, middle, moves));
        }
    }
    Ok(on)
}
