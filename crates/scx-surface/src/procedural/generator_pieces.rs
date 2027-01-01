// Written for solidcorex. Apache-2.0.
//! A generator read piece by piece from its definition (rows PF7701 and PF10146), and a screw's
//! sweep of one: the lines of constant `u` and `v` its formula changes at, and its partials on
//! one piece between them enclosed over a box, as
//! [`NurbsSurface::partials_over_piece`](scx_nurbs_surface::NurbsSurface::partials_over_piece)
//! gives a net's. A proof along an edge reads these, never the fitted net, whose second partials
//! say nothing of the surface's own.
//!
//! **A screw's sweep.** `S(u, v)` is the generator's point `G(v)` turned about the axis by the
//! angle of `u` and lifted with it. The angle's formula changes at the screw's stations (and at
//! a radial law's angles, which are stations), the generator's at its own knots or quarter
//! turns. A meridian section is read from the curve it is the section of, not from its fit.
//! The end pieces go on past the sweep's ends by the same formulas, as the surface does.

use scx_num::domain::ParamDomain;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::{Closed, Definition, Motion, Procedural, Profile, Shape, Sweep, TURN};
use crate::approximate::{BoxJet, factorial};

/// The highest total order [`Procedural::partials_over_piece`] gives: a proof's Taylor sum to
/// order 6 of the second partials.
pub const MAX_WALL_ORDER: usize = 8;

/// The storage of a surface's jet: its partials to order [`MAX_WALL_ORDER`].
const W: usize = MAX_WALL_ORDER + 1;

/// The lines of constant `u` or `v` a formula changes at, increasing, two neighbours bounding
/// one piece ([`Procedural::pieces`]). A stored list is not copied but looked up in place: a screw
/// may have 12 000 stations a turn, and one point is on one of its pieces.
#[derive(Debug, Clone)]
pub enum Lines<'a> {
    /// The lines themselves.
    Listed(Vec<f64>),
    /// Finite lines as stored, a value perhaps more than once, between two infinite ones: the end
    /// pieces go on for ever.
    Within(&'a [f64]),
}

impl Lines<'_> {
    /// Line `i`, a repeated one counted each time; `None` past the last.
    #[must_use]
    pub fn get(&self, i: usize) -> Option<f64> {
        match self {
            Self::Listed(k) => k.get(i).copied(),
            Self::Within(k) => match i.checked_sub(1) {
                None => Some(f64::NEG_INFINITY),
                Some(at) if at == k.len() => Some(f64::INFINITY),
                Some(at) => k.get(at).copied(),
            },
        }
    }

    /// The piece holding `x`, on `side` of a line `x` lies on: its lower line's number, the next
    /// one's its upper. `None` past the first and last lines, and for no finite `x`.
    #[must_use]
    pub fn piece(&self, x: f64, side: Approach) -> Option<usize> {
        if !x.is_finite() {
            return None;
        }
        let up_to = |k: &[f64]| match side {
            Approach::Above => k.partition_point(|&k| k <= x),
            Approach::Below => k.partition_point(|&k| k < x),
        };
        match self {
            Self::Listed(k) => {
                let up = up_to(k);
                (up < k.len()).then(|| up.checked_sub(1)).flatten()
            }
            Self::Within(k) => Some(up_to(k)),
        }
    }

    /// The finite lines strictly between `from` and `to`, as stored.
    #[must_use]
    pub fn between(&self, from: f64, to: f64) -> &[f64] {
        let k = match self {
            Self::Listed(k) => k.as_slice(),
            Self::Within(k) => k,
        };
        let from = k.partition_point(|&k| k <= from || k == f64::NEG_INFINITY);
        let to = k.partition_point(|&k| k < to && k != f64::INFINITY);
        k.get(from..to).unwrap_or_default()
    }

    /// Whether the lines are a stored list of any length, whose walk is to be charged for.
    #[must_use]
    pub const fn stored(&self) -> bool {
        matches!(self, Self::Within(_))
    }
}

/// The generator's line `k` on the copy `m` periods from its own.
fn line(k: f64, m: f64, period: f64) -> f64 {
    k + m * period
}

/// `u` moved back `m` periods onto the generator's own copy. [`line`] is rounded, so a value
/// within that of a line may be the next piece's: the box is taken wider by it on each side,
/// and the pieces' boxes together hold every value of `u`.
fn moved(turn: ParamDomain, u: Ivl, m: f64) -> Ivl {
    if m == 0.0 {
        return u;
    }
    let slack = 2.0 * f64::EPSILON * (u.mag() + turn.period().unwrap_or(0.0) * m.abs());
    turn.turned_back(u + Ivl::new(-slack, slack), m)
}

/// `inner` between two infinite lines: the end pieces go on for ever.
fn forever(inner: Vec<f64>) -> Vec<f64> {
    let mut lines = vec![f64::NEG_INFINITY];
    lines.extend(inner);
    lines.push(f64::INFINITY);
    lines
}

/// The knots strictly inside `n`'s domain, each once, between two infinite lines.
fn curve_lines(n: &NurbsCurve<3>) -> Vec<f64> {
    let kv = n.knot_vector();
    let d = kv.domain();
    let inner = kv.breakpoints().map(|(k, _)| k);
    forever(inner.filter(|&k| k > d.min() && k < d.max()).collect())
}

/// [`curve_lines`] as `n` stores them.
fn stored_lines(n: &NurbsCurve<3>) -> Lines<'_> {
    let kv = n.knot_vector();
    let (d, k) = (kv.domain(), kv.knots());
    let from = k.partition_point(|&k| k <= d.min());
    let to = k.partition_point(|&k| k < d.max());
    Lines::Within(k.get(from..to).unwrap_or_default())
}

/// `n` over `t` on its piece `(lo, hi)` alone ([`curve_lines`], or a stretch between two), a
/// function of `u` (`axis` 0) or `v` (1); `None` where a knot lies inside the piece.
fn curve_on<const V: usize, const K: usize>(
    n: &NurbsCurve<3>,
    (lo, hi): (f64, f64),
    t: Ivl,
    axis: usize,
) -> Option<Point3<BoxJet<V>>> {
    let kv = n.knot_vector();
    let d = kv.domain();
    let span = kv.span(lo.max(d.min()), Approach::Above).ok()?;
    let end = *kv.knots().get(span + 1)?;
    if hi > end && end < d.max() {
        return None;
    }
    curve_span::<V, K>(n, span, t, axis)
}

/// [`curve_on`] on the knot span `span`.
fn curve_span<const V: usize, const K: usize>(
    n: &NurbsCurve<3>,
    span: usize,
    t: Ivl,
    axis: usize,
) -> Option<Point3<BoxJet<V>>> {
    let (p, d) = n.jet_on_piece::<Ivl, K>(span, t)?;
    let coordinate = |k: usize| {
        BoxJet::from_partials(|i, j| {
            let (along, across) = if axis == 0 { (i, j) } else { (j, i) };
            let of = match (along, across) {
                (0, 0) => p.get(k),
                (i, 0) => d.get(i - 1).and_then(|d| d.get(k)),
                _ => return Ivl::from(0.0),
            };
            of.copied().unwrap_or_else(Ivl::whole)
        })
    };
    Some(Point3::new(coordinate(0), coordinate(1), coordinate(2)))
}

impl Profile {
    /// The lines the generator's formula changes at, increasing, each once: two neighbours bound
    /// one analytic piece. They are the definition's own, not
    /// the ends of its range: a conic's formula changes at every quarter turn, so
    /// past a range that ends at one (or just short of one) the generator is the next quarter's;
    /// its lines are given to a turn past either end of the range, where a use on a closed
    /// surface may lie. So are a NURBS generator's where it repeats (`turn`), its two ends among
    /// them (row PF8949). Else a NURBS generator's end pieces, and a line's one, go on for ever:
    /// the first and last lines are then infinite.
    pub(super) fn pieces(&self, turn: Option<ParamDomain>) -> Vec<f64> {
        match &self.shape {
            Shape::Closed(Closed::Line { .. }) => forever(Vec::new()),
            Shape::Closed(Closed::Conic { .. }) => {
                let past = 1.0 + 2.0 * TURN.span();
                TURN.breaks(self.range.min() - past, self.range.max() + past)
                    .unwrap_or_default()
            }
            Shape::Nurbs(n) => {
                if let Some(period) = turn.and_then(|t| t.period()) {
                    let kv = n.knot_vector();
                    let mut lines: Vec<f64> = [-1.0, 0.0, 1.0]
                        .iter()
                        .flat_map(|&m| kv.breakpoints().map(move |(k, _)| line(k, m, period)))
                        .collect();
                    lines.dedup();
                    return lines;
                }
                curve_lines(n)
            }
            Shape::Meridian(m) => curve_lines(m.source()),
        }
    }

    /// No fewer than the lines [`Profile::pieces`] lists, counted without listing them.
    fn pieces_most(&self) -> usize {
        match &self.shape {
            Shape::Closed(Closed::Line { .. }) => 2,
            Shape::Closed(Closed::Conic { .. }) => {
                let past = 1.0 + 2.0 * TURN.span();
                // four quarters a turn, and the ends
                (4.0 * (self.range.max() - self.range.min() + 2.0 * past)).ceil() as usize + 2
            }
            Shape::Nurbs(n) => 3 * n.knots().len() + 2,
            Shape::Meridian(m) => m.source().knots().len() + 2,
        }
    }

    /// [`Profile::pieces`] of a generator that does not repeat, a stored list not copied.
    fn lines(&self) -> Lines<'_> {
        match &self.shape {
            Shape::Closed(Closed::Line { .. }) => Lines::Within(&[]),
            Shape::Closed(Closed::Conic { .. }) => Lines::Listed(self.pieces(None)),
            Shape::Nurbs(n) => stored_lines(n),
            Shape::Meridian(m) => stored_lines(m.source()),
        }
    }

    /// The generator over `t` on its piece `piece` alone (two neighbours of
    /// [`Profile::pieces`], or a stretch between them), continued past the piece where `t`
    /// reaches out of it, as a function of `u` (`axis` 0) or `v` (1) to total order `K`,
    /// `V = K + 1`. `None` for a piece the formula changes inside of.
    pub(super) fn on_piece<const V: usize, const K: usize>(
        &self,
        turn: Option<ParamDomain>,
        piece: (f64, f64),
        t: Ivl,
        axis: usize,
    ) -> Option<Point3<BoxJet<V>>> {
        // The formula is the one above the piece's lower end, exactly: a middle rounded onto
        // the upper end of a piece a unit wide would name the next one's.
        let (lo, hi) = piece;
        match &self.shape {
            Shape::Closed(c) => {
                if matches!(c, Closed::Conic { .. })
                    && !(lo.is_finite()
                        && hi.is_finite()
                        && TURN.piece(lo, Approach::Above) == TURN.piece(hi, Approach::Below))
                {
                    return None;
                }
                let p = c.box_jet(t, lo);
                Some(if axis == 0 { p } else { p.map(BoxJet::swapped) })
            }
            Shape::Nurbs(n) => {
                let Some(turn) = turn else {
                    return curve_on::<V, K>(n, piece, t, axis);
                };
                // the copy the piece lies on, and its span there
                let kv = n.knot_vector();
                let (period, m) = (turn.period()?, turn.turns(lo + (hi - lo) / 2.0)?);
                let ks = kv.knots();
                let s = (kv.degree()..ks.len() - kv.degree() - 1).find(|&s| {
                    let at = |i: usize| ks.get(i).map(|&k| line(k, m, period));
                    matches!((at(s), at(s + 1)), (Some(a), Some(b)) if a <= lo && hi <= b)
                })?;
                curve_span::<V, K>(n, s, moved(turn, t, m), axis)
            }
            Shape::Meridian(m) => Some(m.carried(curve_on::<V, K>(m.source(), piece, t, axis)?)),
        }
    }

    /// The Taylor coefficients of [`Profile::on_piece`] over `t`, to order `K`, `V = K + 1`.
    fn series<const V: usize, const K: usize>(
        &self,
        piece: (f64, f64),
        t: Ivl,
    ) -> Option<Vec<Vec3<Ivl>>> {
        let p = self.on_piece::<V, K>(None, piece, t, 0)?;
        let at = |k: usize| Vec3::new(p.x.at(k, 0), p.y.at(k, 0), p.z.at(k, 0));
        Some((0..=K).map(at).collect())
    }
}

impl Sweep {
    /// The partials of a screw's sweep ([`Procedural::partials_over_piece`]); `None` along a path.
    fn over_piece<const N: usize>(
        &self,
        [along, across]: [(f64, f64); 2],
        [u, v]: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let Motion::Screw(screw) = &self.motion else {
            return None;
        };
        let span = screw.span_of(along.0, Approach::Above);
        if span != screw.span_of(along.1, Approach::Below) {
            return None;
        }
        // no storage past the order asked: a normal's reading asks for 1, a bend's for 2
        let of = match N {
            0 | 1 => self.profile.series::<2, 1>(across, v)?,
            2 => self.profile.series::<3, 2>(across, v)?,
            _ => self.profile.series::<W, MAX_WALL_ORDER>(across, v)?,
        };
        let c = screw.coefficients::<N>(span, u, &of);
        Some(SurfaceJet::from_fn(|i, j| {
            let scale = Ivl::from(factorial(i) * factorial(j));
            c.get(i, j).map_or([Ivl::whole(); 3], |c| {
                [c.x * scale, c.y * scale, c.z * scale]
            })
        }))
    }
}

/// The Taylor coefficients of a screw's turn over a range of its `u`
/// ([`Sweep::turn_over_piece`]).
#[derive(Debug, Clone)]
pub struct TurnSeries {
    /// Those of `(cos theta, sin theta)`.
    pub cos_sin: Vec<(Ivl, Ivl)>,
    /// Those of the angle `theta` itself.
    pub theta: Vec<Ivl>,
}

impl Sweep {
    /// The Taylor coefficients to order `n` over `u` of the angle a screw with no radial law
    /// turns the generator by, on the piece `along` of [`Procedural::pieces`] (or a stretch of
    /// one), its formula continued past the piece where `u` reaches out of it. With them and
    /// [`Sweep::generator_over_piece`]'s a point of the sweep is
    /// `o + k (k . w + pitch theta / tau) + cos theta r + sin theta (k x r)`, `w = P - o`,
    /// `r = w - k (k . w)`, on the axis `o`, `k` as stored.
    ///
    /// `None` along a path, with a radial law, for a generator that is a fit of its section
    /// ([`Sweep::section_bound`]), and for a stretch across a station.
    #[must_use]
    pub fn turn_over_piece(&self, along: (f64, f64), u: Ivl, n: usize) -> Option<TurnSeries> {
        let Motion::Screw(screw) = &self.motion else {
            return None;
        };
        if screw.law().is_some() || matches!(self.profile.shape, Shape::Meridian(_)) {
            return None;
        }
        let span = screw.span_of(along.0, Approach::Above);
        if span != screw.span_of(along.1, Approach::Below) {
            return None;
        }
        let (cos_sin, theta) = screw.span(span).turn_series(u, n);
        Some(TurnSeries { cos_sin, theta })
    }

    /// The Taylor coefficients over `v` of the generator, to order `K` (`V = K + 1`), on the
    /// piece `across` of [`Procedural::pieces`] (or a stretch of one), its formula continued
    /// past the piece where `v` reaches out of it. `None` for a stretch the formula changes
    /// inside of.
    #[must_use]
    pub fn generator_over_piece<const V: usize, const K: usize>(
        &self,
        across: (f64, f64),
        v: Ivl,
    ) -> Option<Vec<Vec3<Ivl>>> {
        self.profile.series::<V, K>(across, v)
    }
}

impl Procedural {
    /// The lines of constant `u` and of constant `v` the definition's formula changes at, each
    /// increasing, two neighbours bounding one analytic piece, the first and last infinite
    /// where the end pieces go on for ever; `None` for a definition not read piece by piece, any
    /// but a drafted wall's and a screw's sweep's. A sweep's are looked up where they are stored,
    /// at no cost by their number.
    #[must_use]
    pub fn pieces(&self) -> Option<[Lines<'_>; 2]> {
        match &self.def {
            Definition::DraftWall(w) => Some([Lines::Listed(w.pieces()), Lines::Within(&[])]),
            Definition::Sweep(s) => match &s.motion {
                Motion::Screw(screw) => {
                    let inner = screw.stations().get(1..screw.spans()).unwrap_or_default();
                    Some([Lines::Within(inner), s.profile.lines()])
                }
                Motion::Path(_) => None,
            },
            _ => None,
        }
    }

    /// No fewer than the lines [`Procedural::pieces`] makes a list of, counted without making it:
    /// what a caller pays before it asks for them. A list looked up where it is stored counts 0.
    #[must_use]
    pub fn pieces_most(&self) -> usize {
        match &self.def {
            Definition::DraftWall(w) => w.profile.pieces_most(),
            Definition::Sweep(s) => match (&s.motion, &s.profile.shape) {
                (Motion::Screw(_), Shape::Closed(Closed::Conic { .. })) => s.profile.pieces_most(),
                _ => 0,
            },
            _ => 0,
        }
    }

    /// The partials `S^(i,j)`, `i + j <= N`, over the box `uv` of the piece `piece` of the
    /// definition (two neighbours of [`Procedural::pieces`] each way, or a stretch between
    /// them), certified: each interval holds that partial of the piece's formula, continued past
    /// the piece where the box reaches out of it, at every point of the box.
    ///
    /// `None` for `N` above [`MAX_WALL_ORDER`], a box that is not finite, a `piece` the formula
    /// changes inside of, and a definition with no pieces.
    #[must_use]
    pub fn partials_over_piece<const N: usize>(
        &self,
        piece: [(f64, f64); 2],
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let finite = uv.iter().all(|x| x.lo.is_finite() && x.hi.is_finite());
        if N > MAX_WALL_ORDER || !finite || piece.iter().any(|p| p.0 >= p.1) {
            return None;
        }
        let ([along, _], [u, v]) = (piece, uv);
        match &self.def {
            Definition::DraftWall(w) => w.partials_over_piece(along, u, v),
            Definition::Sweep(s) => s.over_piece(piece, uv),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests;
