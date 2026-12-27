// Written for solidcorex. Apache-2.0.
//! Cubic knot spans merged to within a bound ([`CompatibleCurves::coarsened`],
//! [`NurbsCurve::coarsened`]).
//!
//! A curve or surface fitted or marched to a tolerance (a fillet's, a drafted wall's, their
//! edges) has hundreds of short cubic spans joined at knots of multiplicity 3, smooth but for
//! rounding, where a few would do: an algorithm that works span by span pays for every one, and
//! one that must not reach across a knot where the shape is only C0 must treat every one as a
//! corner. Such an algorithm reads the merged shape instead, and charges its gap.
//!
//! The pin has no such function: its mesher samples the shape.

use scx_num::vector3d::sqrt;

use crate::{CompatibleCurves, KnotVector, NurbsCurve};

/// A shape near another at the same parameters ([`CompatibleCurves::coarsened`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Coarse<T> {
    /// The shape with fewer spans, over the same domain.
    pub shape: T,
    /// A bound on the distance between the two at each parameter.
    pub gap: f64,
    /// A bound on the distance between their first derivatives along the merged direction at
    /// each parameter: on a knot of either, between the derivatives from the same side.
    pub slope: f64,
    /// The same of the derivatives across it, the curves' points being a surface's lines; 0 for
    /// a curve.
    pub across: f64,
    /// Each stretch of the shape that is not this one's own spans, in order, with its own
    /// bounds: `slope` and `across` are the largest of them. Elsewhere the two are the same
    /// at each parameter, derivatives and all.
    pub moved: Vec<Moved>,
}

/// A stretch of a [`Coarse`] shape and how far it is from the shape it was made from there: a
/// run of spans merged, or a span of a curve whose knots were raised.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moved {
    /// The stretch's first knot.
    pub from: f64,
    /// Its last knot.
    pub to: f64,
    /// [`Coarse::slope`] over the stretch.
    pub slope: f64,
    /// [`Coarse::across`] over the stretch.
    pub across: f64,
}

impl Moved {
    fn of(from: f64, to: f64, gap: Gap) -> Self {
        Self {
            from,
            to,
            slope: gap.along,
            across: gap.across,
        }
    }
}

/// Rounding in a run's comparison, in units of its largest homogeneous coordinate: each
/// compared point is a few products and sums of coordinates no larger.
const ROUND: f64 = 64.0 * f64::EPSILON;

/// A homogeneous control point: `w P` and `w`.
type Point = [f64; 4];

/// The cubic spans of one direction joined at triple knots, as rows of homogeneous points.
struct Rows<'a> {
    /// The points row by row, one per curve.
    points: Vec<Point>,
    columns: usize,
    /// The degree and knots of the other direction, the rows being a surface's.
    across: Option<&'a KnotVector>,
    /// The knots were raised to multiplicity 3 in rounded arithmetic ([`beziers`]).
    raised: bool,
}

/// A distinct knot, its multiplicity and its first index.
type Break = (f64, usize, usize);

/// A merge's knots and rows, the largest of its gaps and each stretch's own ([`Rows::merged`]).
type Merge = (Vec<f64>, Vec<Point>, Gap, Vec<Moved>);

/// How far a merged run's surface lies from the run's.
#[derive(Clone, Copy, Debug, Default)]
struct Gap {
    at: f64,
    along: f64,
    across: f64,
}

impl Gap {
    fn max(self, o: Self) -> Self {
        Self {
            at: self.at.max(o.at),
            along: self.along.max(o.along),
            across: self.across.max(o.across),
        }
    }
}

/// `f` of each coordinate of `a` and `b`.
fn each([ax, ay, az, aw]: Point, [bx, by, bz, bw]: Point, f: impl Fn(f64, f64) -> f64) -> Point {
    [f(ax, bx), f(ay, by), f(az, bz), f(aw, bw)]
}

fn add(a: Point, b: Point, k: f64) -> Point {
    each(a, b, |a, b| a + k * b)
}

fn sub(a: Point, b: Point) -> Point {
    each(a, b, |a, b| a - b)
}

/// The lengths of the point's first three coordinates and of its last.
fn size([x, y, z, w]: Point) -> (f64, f64) {
    (sqrt(x * x + y * y + z * z), w.abs())
}

/// The larger of each.
fn most(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0.max(b.0), a.1.max(b.1))
}

/// The weights of a Bezier cubic's points in its blossom at `t`.
fn weights([r, s, t]: [f64; 3]) -> [f64; 4] {
    let (x, y, z) = (1.0 - r, 1.0 - s, 1.0 - t);
    [
        x * y * z,
        r * y * z + x * s * z + x * y * t,
        x * s * t + r * y * t + r * s * z,
        r * s * t,
    ]
}

/// The sum of `c` by `k`.
fn blend(&[a, b, c, d]: &[Point; 4], [k, l, m, n]: [f64; 4]) -> Point {
    let sum = each(a, b, |a, b| k * a + l * b);
    let sum = each(sum, c, |s, c| s + m * c);
    each(sum, d, |s, d| s + n * d)
}

/// [`size`], the first length squared.
fn square([x, y, z, w]: Point) -> (f64, f64) {
    (x * x + y * y + z * z, w.abs())
}

/// A run of spans merged: how many, its cubic per column, and how far it lies from them.
struct Run {
    spans: usize,
    cubics: Vec<[Point; 4]>,
    gap: Gap,
}

impl Rows<'_> {
    /// The longest run found from the first of `breaks` (each its knot, multiplicity and first
    /// knot's index), of two spans or more.
    fn longest(&self, breaks: &[Break], tolerance: f64) -> Option<Run> {
        let (&(_, times, first), rest) = breaks.split_first()?;
        // Breaks the run can end at: the first that is not triple may end it only as the
        // clamped end, of multiplicity 4.
        let triple = rest.iter().take_while(|b| b.1 == 3).count();
        let most = triple + usize::from(rest.get(triple).is_some_and(|b| b.1 == 4));
        if times < 3 || most < 2 {
            return None;
        }
        let knots: Vec<f64> = breaks.iter().take(most + 1).map(|b| b.0).collect();
        let first = first.saturating_sub(1);
        // The longest whose middles look near enough, by doubling and then halving, which is
        // cheap; then that or the first shorter whose bound is.
        let (mut near, mut fails) = (1, most + 1);
        while near + 1 < fails {
            let spans = if fails > most {
                (2 * near).min(most)
            } else {
                near.midpoint(fails)
            };
            if self.looks_near(first, knots.get(..=spans)?, tolerance) {
                near = spans;
            } else {
                fails = spans;
            }
        }
        while near > 1 {
            let breaks = knots.get(..=near)?;
            let cubics = self.cubics(first, first + 3 * near, breaks)?;
            if let Some(gap) = self.gap(first, breaks, &cubics, tolerance) {
                return Some(Run {
                    spans: near,
                    cubics,
                    gap,
                });
            }
            near -= near.div_ceil(8);
        }
        None
    }

    /// Whether the run between `breaks` from the row `first` on is within `tolerance` of its
    /// cubics at three breaks inside: no proof, but a run that is not does not pass
    /// [`Rows::gap`].
    fn looks_near(&self, first: usize, breaks: &[f64], tolerance: f64) -> bool {
        let spans = breaks.len() - 1;
        let Some(cubics) = self.cubics(first, first + 3 * spans, breaks) else {
            return false;
        };
        let (Some(&a), Some(&b)) = (breaks.first(), breaks.last()) else {
            return false;
        };
        let place = |[x, y, z, w]: Point| [x / w, y / w, z / w, 0.0];
        [spans / 4, spans / 2, 3 * spans / 4]
            .into_iter()
            .filter(|&k| k > 0)
            .all(|k| {
                let t = breaks.get(k).map_or(a, |t| (t - a) / (b - a));
                self.row(first + 3 * k).is_some_and(|row| {
                    row.iter().zip(&cubics).all(|(&p, c)| {
                        size(sub(place(p), place(blend(c, weights([t; 3]))))).0 <= tolerance
                    })
                })
            })
    }

    /// The row at `i`.
    fn row(&self, i: usize) -> Option<&[Point]> {
        self.points.chunks_exact(self.columns).nth(i)
    }

    /// The knots and rows with each run merged, the largest of the runs' gaps and each run's
    /// (and each raised span's) own; `None` where there is no run.
    fn merged(&self, breaks: &[Break], tolerance: f64) -> Option<Merge> {
        let mut gap = Gap::default();
        let mut moved = Vec::new();
        let (mut kept, mut out) = (Vec::new(), Vec::new());
        // The next row to copy; rows between a run's ends are replaced by its two.
        let mut next = 0;
        let mut i = 0;
        while let Some(&(at, times, first)) = breaks.get(i) {
            kept.extend(core::iter::repeat_n(at, times));
            let Some(run) = self.longest(breaks.get(i..)?, tolerance) else {
                i += 1;
                if self.raised
                    && let Some(&(end, ..)) = breaks.get(i)
                {
                    // The span itself, for the rounding of its raising.
                    let first = first.saturating_sub(1);
                    let cubics = self.cubics(first, first + 3, &[at, end])?;
                    let own = self.gap(first, &[at, end], &cubics, f64::INFINITY)?;
                    gap = gap.max(own);
                    moved.push(Moved::of(at, end, own));
                }
                continue;
            };
            gap = gap.max(run.gap);
            moved.push(Moved::of(at, breaks.get(i + run.spans)?.0, run.gap));
            // The row at a break of a clamped vector, each break inside a run being triple.
            let start = first.saturating_sub(1);
            out.extend_from_slice(
                self.points
                    .get(next * self.columns..(start + 1) * self.columns)?,
            );
            out.extend(run.cubics.iter().map(|c| c[1]));
            out.extend(run.cubics.iter().map(|c| c[2]));
            next = start + 3 * run.spans;
            i += run.spans;
        }
        if next == 0 {
            return None;
        }
        out.extend_from_slice(self.points.get(next * self.columns..)?);
        Some((kept, out, gap, moved))
    }

    /// The Hermite cubics over the spans between `breaks`, which run from the row `first` to
    /// the row `last`, one per column: the run's ends and its end derivatives.
    fn cubics(&self, first: usize, last: usize, breaks: &[f64]) -> Option<Vec<[Point; 4]>> {
        let ([a, a1, ..], [.., b1, b]) = (breaks, breaks) else {
            return None;
        };
        let (p0, p1) = (self.row(first)?, self.row(first + 1)?);
        let (q1, q0) = (self.row(last - 1)?, self.row(last)?);
        let (h0, h1) = ((b - a) / (a1 - a), (b - a) / (b - b1));
        Some(
            p0.iter()
                .zip(p1)
                .zip(q1.iter().zip(q0))
                .map(|((&p0, &p1), (&q1, &q0))| {
                    [p0, add(p0, sub(p1, p0), h0), add(q0, sub(q1, q0), h1), q0]
                })
                .collect(),
        )
    }

    /// A bound on how far the surface of `cubics` lies from the run's of spans `breaks` (their
    /// ends, ascending) from row `first` on; `None` where a weight may not be positive or the
    /// distance passes `tolerance`.
    ///
    /// **Why.** In homogeneous coordinates about `c`, `S = c + A/w` and the merged
    /// `S' = c + A'/w'`. With `dA = A - A'`, `dw = w - w'`: `w (S - S') = dA - (S' - c) dw`,
    /// and, by its derivative, `w D(S - S') = D dA - (S' - c) D dw - DS' dw - (S - S') Dw`.
    /// On each span `dA` and `dw` are Bezier polynomials along the run and B-splines across
    /// it, so each is at most its largest coefficient (the merged cubic's on the span by
    /// blossoming), as is `S' - c` at most its farthest control point, `w` at least its least
    /// weight, and each derivative at most its own largest coefficient.
    fn gap(
        &self,
        first: usize,
        breaks: &[f64],
        cubics: &[[Point; 4]],
        tolerance: f64,
    ) -> Option<Gap> {
        let (&a, &b) = (breaks.first()?, breaks.last()?);
        let origin = {
            let [x, y, z, w] = *cubics.first()?.first()?;
            [x / w, y / w, z / w]
        };
        let about = |[x, y, z, w]: Point| {
            let [a, b, c] = origin;
            [x - a * w, y - b * w, z - c * w, w]
        };
        // The merged surface's reach about the origin and first derivatives, and the least
        // weight of the run's own.
        let (mut reach, mut least) = (0.0f64, f64::INFINITY);
        let mut large = 0.0f64;
        for c in cubics.iter().flatten() {
            let w = c[3];
            if w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
            reach = reach.max(size(about(*c)).0 / w);
            large = large
                .max(size(*c).0)
                .max(w * (1.0 + size([origin[0], origin[1], origin[2], 0.0]).0));
        }
        let round = ROUND * large;
        let whole = b - a;
        let columns = self.columns;
        // The largest of `dA` squared and `dw`, then of `dA` and `dw`.
        let (mut off, mut d) = ((0.0f64, 0.0f64), (0.0f64, 0.0f64));
        // The largest factor of a difference across the run.
        let mut rate = 0.0f64;
        let (mut along, mut across) = ((0.0f64, 0.0f64), (0.0f64, 0.0f64));
        // The run's own weight derivatives.
        let (mut w_along, mut w_across) = (0.0f64, 0.0f64);
        let degree = self.across.map_or(0, KnotVector::degree);
        let q = degree as f64;
        let gaps: Vec<f64> = (0..columns.saturating_sub(1))
            .map(|j| {
                let k = self.across.map_or(&[][..], KnotVector::knots);
                let w = k.get(j + degree + 1).zip(k.get(j + 1));
                w.map_or(0.0, |(b, a)| b - a)
            })
            .collect();
        let mut rows: [Vec<Point>; 4] = core::array::from_fn(|_| Vec::with_capacity(columns));
        for (k, w) in breaks.windows(2).enumerate() {
            let [s, e] = *w else { continue };
            let (x, y) = ((s - a) / whole, (e - a) / whole);
            // A span's first row is the last one's last.
            rows.swap(0, 3);
            for (i, t) in [[x, x, x], [x, x, y], [x, y, y], [y, y, y]]
                .into_iter()
                .enumerate()
                .skip(usize::from(k > 0))
            {
                let own = self.row(first + 3 * k + i)?;
                let by = weights(t);
                let row = rows.get_mut(i)?;
                row.clear();
                row.extend(own.iter().zip(cubics).map(|(&p, c)| {
                    least = least.min(p[3]);
                    let x = about(sub(p, blend(c, by)));
                    off = most(off, square(x));
                    x
                }));
                for ((x, p), &g) in row.windows(2).zip(own.windows(2)).zip(&gaps) {
                    if let ([x0, x1], [p0, p1]) = (x, p)
                        && g > 0.0
                    {
                        let (xyz, w) = square(sub(*x1, *x0));
                        let k = q / g;
                        across = most(across, (xyz * k * k, w * k));
                        w_across = w_across.max((p1[3] - p0[3]).abs() * k);
                        rate = rate.max(k);
                    }
                }
            }
            let mut step = ((0.0f64, 0.0f64), 0.0f64);
            for i in 0..3 {
                let (x, y) = (rows.get(i)?, rows.get(i + 1)?);
                let (own, next) = (
                    self.row(first + 3 * k + i)?,
                    self.row(first + 3 * k + i + 1)?,
                );
                for ((x, y), (p, n)) in x.iter().zip(y).zip(own.iter().zip(next)) {
                    step.0 = most(step.0, square(sub(*y, *x)));
                    step.1 = step.1.max((n[3] - p[3]).abs());
                }
            }
            let k = 3.0 / (e - s);
            let ((xyz, w), own) = step;
            along = most(
                along,
                ((sqrt(xyz) + 2.0 * round) * k, (w + 2.0 * round) * k),
            );
            w_along = w_along.max((own + 2.0 * round) * k);
            d = (sqrt(off.0), off.1);
            if least.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
                || d.0 + reach * d.1 > tolerance * least
            {
                return None;
            }
        }
        let d = (d.0 + round, d.1 + round);
        let more = 2.0 * round * rate;
        let across = (sqrt(across.0) + more, across.1 + more);
        let w_across = w_across + more;
        let at = (d.0 + reach * d.1) / least;
        // The merged surface's own first derivatives: by the same quotient, `w' DS' = DA' -
        // (S' - c) Dw'`.
        let mut low = f64::INFINITY;
        let (mut by_run, mut by_side) = ((0.0f64, 0.0f64), (0.0f64, 0.0f64));
        for c in cubics {
            for w in c.windows(2) {
                if let [p, n] = *w {
                    let (xyz, w) = size(sub(about(n), about(p)));
                    by_run = most(by_run, (xyz * 3.0 / whole, w * 3.0 / whole));
                }
            }
            low = c.iter().fold(low, |l, p| l.min(p[3]));
        }
        for (pair, &g) in cubics.windows(2).zip(&gaps) {
            if let [c, n] = pair
                && g > 0.0
            {
                for (p, n) in c.iter().zip(n) {
                    let (xyz, w) = size(sub(about(*n), about(*p)));
                    by_side = most(by_side, (xyz * q / g, w * q / g));
                }
            }
        }
        let slope = |by: (f64, f64), diff: (f64, f64), w: f64| {
            let own = (by.0 + reach * by.1) / low;
            (diff.0 + reach * diff.1 + own * d.1 + at * w) / least
        };
        let up = 1.0 + ROUND;
        let gap = Gap {
            at: at * up,
            along: slope(by_run, along, w_along) * up,
            across: slope(by_side, across, w_across) * up,
        };
        (gap.at <= tolerance && gap.along.is_finite() && gap.across.is_finite()).then_some(gap)
    }
}

impl CompatibleCurves<3> {
    /// These curves with runs of their cubic spans merged, each run's the Hermite cubic of its
    /// ends, where the merged shape stays within `tolerance` of this one at every parameter:
    /// `None` where the curves are not cubic or no two spans merge. The shape is the surface
    /// whose lines they are, with the degree and knots `across` of its other direction, or the
    /// curves themselves. Each run is the longest found from the last one's end by doubling and
    /// then halving, so a knot where the shape bends by more than the tolerance allows stays, and
    /// a shape smooth across its knots comes back with few.
    ///
    /// Only knots of multiplicity 3 are merged across (the shape passes through its points
    /// there); a knot of any other stays, as does the shape at each end of a run.
    #[must_use]
    pub fn coarsened(&self, across: Option<&KnotVector>, tolerance: f64) -> Option<Coarse<Self>> {
        let knots = self.knot_vector();
        let breaks = breaks_of(knots);
        if knots.degree() != 3
            || !knots.is_clamped()
            || !breaks.windows(3).any(|w| matches!(w, [_, (_, 3, _), _]))
        {
            return None;
        }
        let n = knots.point_count();
        let columns = self.count();
        let mut points = Vec::with_capacity(n * columns);
        for i in 0..n {
            for j in 0..columns {
                let k = j * n + i;
                points.push(match self.weighted_points().zip(self.weights()) {
                    Some((p, w)) => with_weight(*p.get(k)?, *w.get(k)?),
                    None => with_weight(*self.points().get(k)?, 1.0),
                });
            }
        }
        let rows = Rows {
            points,
            columns,
            across,
            raised: false,
        };
        let (kept, out, gap, moved) = rows.merged(&breaks, tolerance)?;
        let n = out.len() / columns;
        let by_curve = || (0..columns).flat_map(|j| out.iter().skip(j).step_by(columns));
        let xyz = by_curve().map(|&[x, y, z, _]| [x, y, z]).collect();
        let knots = KnotVector::new(3, kept)
            .ok()
            .filter(|k| k.point_count() == n)?;
        let shape = if self.weights().is_some() {
            let w = by_curve().map(|p| p[3]).collect();
            Self::from_homogeneous(knots, columns, xyz, w)
        } else {
            Self::new(knots, columns, xyz, None)
        }
        .ok()?;
        Some(Coarse {
            shape,
            gap: gap.at,
            slope: gap.along,
            across: gap.across,
            moved,
        })
    }
}

impl NurbsCurve<3> {
    /// [`CompatibleCurves::coarsened`] of this curve, merged across knots of any multiplicity:
    /// each is raised to 3 first, which moves nothing but by rounding, charged in the bounds.
    #[must_use]
    pub fn coarsened(&self, tolerance: f64) -> Option<Coarse<Self>> {
        let knots = self.knot_vector();
        if knots.degree() != 3 || !knots.is_clamped() || knots.span_count() < 2 {
            return None;
        }
        let points: Vec<Point> = match self.weighted_points().zip(self.weights()) {
            Some((p, w)) => p.iter().zip(w).map(|(&p, &w)| with_weight(p, w)).collect(),
            None => self.points().iter().map(|&p| with_weight(p, 1.0)).collect(),
        };
        let (breaks, points) = beziers(knots, &points)?;
        let rows = Rows {
            points,
            columns: 1,
            across: None,
            raised: true,
        };
        let (kept, out, gap, moved) = rows.merged(&breaks, tolerance)?;
        let xyz = out.iter().map(|&[x, y, z, _]| [x, y, z]).collect();
        let knots = KnotVector::new(3, kept).ok()?;
        let shape = if self.weights().is_some() {
            Self::from_homogeneous(knots, xyz, out.iter().map(|p| p[3]).collect())
        } else {
            Self::new(knots, xyz, None)
        }
        .ok()?;
        Some(Coarse {
            shape,
            gap: gap.at,
            slope: gap.along,
            across: 0.0,
            moved,
        })
    }
}

fn with_weight([x, y, z]: [f64; 3], w: f64) -> Point {
    [x, y, z, w]
}

/// Each break of `knots`, its multiplicity and its first knot's index.
fn breaks_of(knots: &KnotVector) -> Vec<Break> {
    let mut at = 0;
    knots
        .breakpoints()
        .map(|(k, m)| {
            at += m;
            (k, m, at - m)
        })
        .collect()
}

/// The cubic of clamped `knots` and `points` with every inner knot raised to multiplicity 3:
/// its breaks as [`breaks_of`], and its points, each the blossom of its span at the span's
/// ends (a convex combination of four points, taken in three steps). `None` where an inner
/// knot's multiplicity is over 3.
fn beziers(knots: &KnotVector, points: &[Point]) -> Option<(Vec<Break>, Vec<Point>)> {
    let old = breaks_of(knots);
    let mut breaks = Vec::with_capacity(old.len());
    let mut out: Vec<Point> = Vec::with_capacity(3 * old.len());
    out.push(*points.first()?);
    for (i, w) in old.windows(2).enumerate() {
        let [(a, m, first), (b, n, _)] = *w else {
            continue;
        };
        if n > 3 && i + 2 < old.len() {
            return None;
        }
        // The span's knots `t[0..6]` about `[a, b] = [t[2], t[3]]` and its four points.
        let start = (first + m).checked_sub(3)?;
        let t: [f64; 6] = knots.knots().get(start..start + 6)?.try_into().ok()?;
        let p: [Point; 4] = points.get(start - 1..start + 3)?.try_into().ok()?;
        out.push(de_boor(t, p, [a, a, b]));
        out.push(de_boor(t, p, [a, b, b]));
        out.push(de_boor(t, p, [b, b, b]));
        breaks.push((
            a,
            if i == 0 { 4 } else { 3 },
            if i == 0 { 0 } else { 3 * i + 1 },
        ));
    }
    breaks.push((old.last()?.0, 4, 3 * breaks.len() + 1));
    Some((breaks, out))
}

/// The blossom at `s` of the cubic of the points `p` on the knots `t` (`p[i]` is the blossom at
/// `t[i], t[i+1], t[i+2]`).
fn de_boor(t: [f64; 6], p: [Point; 4], s: [f64; 3]) -> Point {
    let [t0, t1, t2, t3, t4, t5] = t;
    let [p0, p1, p2, p3] = p;
    let [r, s, u] = s;
    let mix = |a: Point, b: Point, x: f64, lo: f64, hi: f64| -> Point {
        let k = (x - lo) / (hi - lo);
        each(a, b, |a, b| (1.0 - k) * a + k * b)
    };
    let (a, b, c) = (
        mix(p0, p1, r, t0, t3),
        mix(p1, p2, r, t1, t4),
        mix(p2, p3, r, t2, t5),
    );
    mix(mix(a, b, s, t1, t3), mix(b, c, s, t2, t4), u, t2, t3)
}

#[cfg(test)]
mod tests {
    use scx_base::hash::Rng;
    use scx_num::fmath::{cos, sin};

    use super::*;
    use crate::Approach;

    const SIDES: [Approach; 2] = [Approach::Above, Approach::Below];

    /// A smooth homogeneous curve `(w C, w)` at `t` and its derivative; `bend` is how much its
    /// weight varies.
    fn smooth(t: f64, bend: f64) -> [[f64; 4]; 2] {
        let (c, s) = (cos(1.3 * t), sin(1.3 * t));
        let (w, dw) = (1.0 + bend * sin(2.0 * t), 2.0 * bend * cos(2.0 * t));
        let (p, d) = ([9.0 * c, 9.0 * s, 2.0 * t], [-11.7 * s, 11.7 * c, 2.0]);
        let v = |k: usize| p[k] * w;
        let dv = |k: usize| d[k] * w + p[k] * dw;
        [[v(0), v(1), v(2), w], [dv(0), dv(1), dv(2), dw]]
    }

    /// The Hermite cubic of [`smooth`] over `breaks`, with triple knots; its derivative leaving
    /// break `corner` is turned by `turn`.
    fn fitted(breaks: &[f64], bend: f64, corner: usize, turn: f64) -> NurbsCurve<3> {
        let mut knots = vec![breaks[0]];
        let mut out = vec![smooth(breaks[0], bend)[0]];
        for (i, w) in breaks.windows(2).enumerate() {
            let h = (w[1] - w[0]) / 3.0;
            let ([p, mut d], [q, e]) = (smooth(w[0], bend), smooth(w[1], bend));
            if i == corner {
                d[2] += turn;
            }
            out.push(core::array::from_fn(|k| p[k] + h * d[k]));
            out.push(core::array::from_fn(|k| q[k] - h * e[k]));
            out.push(q);
            knots.extend([w[0]; 3]);
        }
        knots.extend([breaks[breaks.len() - 1]; 4]);
        curve(knots, &out, bend != 0.0)
    }

    fn curve(knots: Vec<f64>, homogeneous: &[[f64; 4]], rational: bool) -> NurbsCurve<3> {
        let points = homogeneous
            .iter()
            .map(|&[x, y, z, w]| [x / w, y / w, z / w])
            .collect();
        let weights = rational.then(|| homogeneous.iter().map(|p| p[3]).collect());
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, weights).unwrap()
    }

    fn off(a: [f64; 3], b: [f64; 3]) -> f64 {
        sqrt(a.iter().zip(b).map(|(a, b)| (a - b) * (a - b)).sum())
    }

    /// The largest distance and derivative difference of `a` and `b` at the same parameters,
    /// sampled in every span of both and at their ends, from both sides.
    fn apart(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> [f64; 2] {
        let mut most = [0.0_f64; 2];
        let breaks: Vec<f64> = a.knot_vector().breakpoints().map(|(k, _)| k).collect();
        for w in breaks.windows(2) {
            for i in 0..=24 {
                let t = if i == 24 {
                    w[1]
                } else {
                    w[0] + (w[1] - w[0]) * f64::from(i) / 24.0
                };
                for side in SIDES {
                    let (p, q) = (
                        a.derivs::<2>(t, side).unwrap(),
                        b.derivs::<2>(t, side).unwrap(),
                    );
                    most = [most[0].max(off(p[0], q[0])), most[1].max(off(p[1], q[1]))];
                }
            }
        }
        most
    }

    /// Breaks over `[0, 2]`, some spans a ten-millionth of others.
    fn uneven(rng: &mut Rng, n: usize) -> Vec<f64> {
        let mut at = 0.0;
        let mut out = vec![0.0];
        for i in 0..n {
            at += if i % 9 == 4 {
                1e-7
            } else {
                0.2 + rng.next_f64()
            };
            out.push(at);
        }
        out.iter().map(|t| 2.0 * t / at).collect()
    }

    #[test]
    fn a_merged_curve_is_as_near_as_it_says() {
        let mut rng = Rng::new(7);
        for bend in [0.0, 0.3] {
            for tolerance in [1e-1, 1e-3, 1e-5] {
                for n in [2, 17, 120] {
                    let c = fitted(&uneven(&mut rng, n), bend, usize::MAX, 0.0);
                    // Only a hundred spans are sure to be shorter than the tolerance allows.
                    let Some(m) = c.coarsened(tolerance) else {
                        assert!(n < 120);
                        continue;
                    };
                    let [gap, slope] = apart(&c, &m.shape);
                    assert!(gap <= m.gap && m.gap <= tolerance, "{gap} {}", m.gap);
                    assert!(slope <= m.slope, "{slope} {}", m.slope);
                    let spans = m.shape.knot_vector().span_count();
                    assert!(spans < n);
                    // A hundred spans of a smooth curve become a few, and the bound says little
                    // more than the sampled gap.
                    if n == 120 {
                        assert!(spans <= if tolerance > 1e-4 { 12 } else { 40 }, "{spans}");
                    }
                    assert!(m.gap <= 4.0 * gap + 1e-12, "{gap} {}", m.gap);
                }
            }
        }
    }

    /// Each stretch [`Coarse::moved`] lists holds its own move, the largest of them is the
    /// whole's, and together they are the curve's domain (its knots raised, every span is
    /// listed): a stretch far from a turned derivative is charged far less than the stretch
    /// across it, where reading the whole's bound everywhere would charge the turn to all.
    #[test]
    fn each_stretch_holds_its_own_move() {
        let mut breaks: Vec<f64> = (0..=40).map(|i| f64::from(i) / 20.0).collect();
        // Short spans about a turn near the end, as a fitted net's end has.
        breaks.splice(37..37, [1.8001, 1.8002, 1.8003]);
        let c = fitted(&breaks, 0.2, 38, 3.0);
        let m = c.coarsened(1e-3).unwrap();
        let mut at = breaks[0];
        for s in &m.moved {
            assert_eq!(s.from, at, "{:?}", m.moved);
            assert!(s.to > s.from);
            at = s.to;
        }
        assert_eq!(at, 2.0);
        let most = m.moved.iter().map(|s| s.slope).fold(0.0, f64::max);
        assert_eq!(most, m.slope);
        for s in &m.moved {
            let [gap, slope] = apart_within(&c, &m.shape, s.from, s.to);
            assert!(gap <= m.gap, "{gap} {}", m.gap);
            assert!(slope <= s.slope, "{s:?}: {slope}");
        }
        let far = m
            .moved
            .iter()
            .filter(|s| s.to <= 1.0)
            .map(|s| s.slope)
            .fold(0.0, f64::max);
        assert!(far < 0.1 * m.slope, "{far} {}", m.slope);
    }

    /// [`apart`] over `[from, to]` alone: the derivatives read from inside it at its ends.
    fn apart_within(a: &NurbsCurve<3>, b: &NurbsCurve<3>, from: f64, to: f64) -> [f64; 2] {
        let mut most = [0.0_f64; 2];
        for i in 0..=96 {
            let t = from + (to - from) * f64::from(i) / 96.0;
            let side = if i == 96 {
                Approach::Below
            } else {
                Approach::Above
            };
            let (p, q) = (
                a.derivs::<2>(t, side).unwrap(),
                b.derivs::<2>(t, side).unwrap(),
            );
            most = [most[0].max(off(p[0], q[0])), most[1].max(off(p[1], q[1]))];
        }
        most
    }

    /// A corner stays a knot of the merged curve, however many spans merge about it, and the
    /// merged curve has the corner.
    #[test]
    fn a_corner_stays() {
        let breaks: Vec<f64> = (0..=64).map(|i| f64::from(i) / 32.0).collect();
        let c = fitted(&breaks, 0.2, 23, 3.0);
        let m = c.coarsened(1e-4).unwrap();
        let knots = m.shape.knot_vector();
        assert!(knots.breakpoints().any(|(k, n)| k == breaks[23] && n == 3));
        assert!(knots.span_count() < 24);
        let turn = |c: &NurbsCurve<3>| {
            let [a, b] = SIDES.map(|s| c.derivs::<2>(breaks[23], s).unwrap()[1]);
            off(a, b)
        };
        assert!((turn(&c) - turn(&m.shape)).abs() <= 2.0 * m.slope);
    }

    /// Simple and double knots are merged across too, with the bounds held.
    #[test]
    fn a_curve_with_simple_and_double_knots_merges() {
        for repeat in [1, 2] {
            let mut knots = vec![0.0; 4];
            for i in 1..60 {
                knots.extend(vec![f64::from(i) / 30.0; repeat]);
            }
            knots.extend([2.0; 4]);
            let points: Vec<[f64; 4]> = (0..knots.len() - 4)
                .map(|i| smooth((knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0, 0.2)[0])
                .collect();
            let c = curve(knots, &points, true);
            let m = c.coarsened(1e-2).unwrap();
            let [gap, slope] = apart(&c, &m.shape);
            assert!(gap <= m.gap && m.gap <= 1e-2, "{gap} {}", m.gap);
            assert!(slope <= m.slope, "{slope} {}", m.slope);
            assert!(m.shape.knot_vector().span_count() < 20);
        }
    }

    /// Nothing to merge: one span, another degree, or a tolerance the shape does not meet.
    #[test]
    fn a_curve_that_cannot_merge_gives_none() {
        assert!(
            fitted(&[0.0, 2.0], 0.0, usize::MAX, 0.0)
                .coarsened(1.0)
                .is_none()
        );
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        assert!(
            NurbsCurve::new(line, points, None)
                .unwrap()
                .coarsened(1.0)
                .is_none()
        );
        let wide = fitted(&[0.0, 0.7, 1.3, 2.0], 0.0, usize::MAX, 0.0);
        assert!(wide.coarsened(1e-9).is_none());
    }
}
