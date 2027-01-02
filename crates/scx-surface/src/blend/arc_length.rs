// Written for solidcorex. Apache-2.0.
//! The edge parameter a varying [`super::Law`] reads, taken to arc length (row `PF5833`, the
//! pin's `fillet_law::arc_length` of #34847).
//!
//! A law placed on an edge runs in the edge's parameter `t`; on a curve whose parameter is
//! not proportional to its length (an ellipse by its angle, a rational arc, a spline) a law
//! "linear from `r0` to `r1`" is then not linear along the edge. A law with an
//! [`ArcLengthMap`] reads, in place of `t`, the parameter `u(t)` that runs in proportion to
//! the arc length and keeps the edge's interval `[t0, t1]` fixed:
//!
//! `u(t) = t0 + (t1 - t0) (s(t) - s(t0)) / (s(t1) - s(t0))`,
//!
//! `s` the arc length along the curve. The law as a function of `u` is the law it was, so
//! the user's Bernstein law is kept apart from the map (no fit knots, no new faces).
//!
//! On a curve of constant speed (a line, a circle by its angle, a spline whose speed is
//! proved to be one over every knot span: [`even`]) `u(t) = t` and no map is made
//! ([`Unmapped::ConstantSpeed`]); a table whose samples alone are flat is a map like any
//! other, sampled. Otherwise the map is the pin's table: `s`,
//! `s' = |C'|` and `s'' = C'·C''/|C'|` at nodes along the curve (32 per knot span of a NURBS
//! curve, 32 over the edge for an analytic one), `s` integrated between nodes by 8-point
//! Gauss-Legendre, read between them by the quintic Hermite of the nodes' values (each piece
//! refined until its length and its slopes hold: [`refine`]). The table runs on past the
//! edge's ends along the curve's own continuation (a NURBS curve's end pieces, an analytic
//! curve itself), as far as the round's run-on reads the law; past the table `s` continues
//! linearly with its end slope.
//!
//! The table is sampled: its lengths hold to `1e-12` at the points [`refine`] checks and
//! nowhere else, and knots nearer each other than that in length are read as one place, which may
//! move every length past them by as much again. That it increases is proved on every piece ([`rises`]), of a table made
//! here and of one read back, so its inverse is unique; that says nothing of the true
//! length between those points. A geometry read
//! through it is the Sample arm of the law's site, `Owed::LawArcLength` (Prove pending: an
//! enclosure of the prefix and total lengths, `Curve::length_bracket`, and of the map's
//! derivatives).

use core::cmp::Ordering;
use core::convert::Infallible;

use scx_curve::Curve;
use scx_num::consts::GAUSS_LEGENDRE_8;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_nurbs::Approach;

/// Nodes per knot span of a NURBS curve, and over the edge for a curve with no knots (the
/// pin's `PIECES_PER_SPAN`, `PIECES_NO_KNOTS`).
const PIECES_PER_SPAN: usize = 32;

/// Relative spread of the speed below which a curve is taken as parametrised in proportion
/// to its arc length (the pin's `CONSTANT_SPEED`).
const CONSTANT_SPEED: f64 = 1.0e-12;

/// How many times [`refine`] may halve a piece of the table (the pin's `MAX_REFINE`).
const MAX_REFINE: u32 = 12;

/// The shortest piece the table's quadrature and halving read, in units of the last place of
/// its ends: the outermost point of a quarter piece's quadrature lies a two-hundredth of the
/// piece from its end, so a shorter piece's points round onto its ends, or past a knot. Such a
/// piece is held whole ([`bridged`]).
const LEAST_PIECE_ULPS: f64 = 512.0;

/// The share of the arc length a piece of the table is held to (the pin's `TABLE_FIT`).
const TABLE_FIT: f64 = 1.0e-12;

/// How far past each end of its edge, as a share of the edge's interval, the table follows
/// the curve's continuation: as far as the trace's run-on reaches (the pin's `LAW_RUN_ON`).
pub const LAW_RUN_ON: f64 = 0.5;

/// `s'` and `s''` on one side of a node.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Slopes {
    ds: f64,
    dds: f64,
}

/// One node of the table: the curve parameter, the arc length from the table's start and
/// its first two derivatives from below and from above (they differ at a knot where the
/// curve is only C1 or C0).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Node {
    t: f64,
    s: f64,
    below: Slopes,
    above: Slopes,
}

/// Why no [`ArcLengthMap`] is made for an edge: the law then reads the edge's own parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unmapped {
    /// The curve's speed is constant over the table (a line, a circle) or proved so ([`even`]):
    /// `u(t) = t` already.
    ConstantSpeed,
    /// The interval is empty or not finite.
    Interval,
    /// The curve has no speed (zero or not finite) at a node on the edge.
    NoSpeed,
    /// A piece of the table on the edge does not refine to an increasing map that holds the
    /// length ([`refine`]; a curve whose weights vary wildly), is too short in the parameter to
    /// be read ([`bridged`]), or the edge's length is lost beside the table's lengths.
    NotRefined,
    /// The table's length over the edge is not above zero.
    NoLength,
    /// A table given whole ([`ArcLengthMap::from_table`]) is not one: fewer than two nodes,
    /// a value not finite, parameters or lengths not rising, a speed not above zero, a
    /// piece between two nodes not proved increasing, nodes that do not cover the interval,
    /// or an `s0` and scale that do not take the interval's ends to themselves.
    Table,
}

/// The map from an edge's parameter to the parameter that runs in proportion to its arc
/// length (module docs). Compared by content: two maps of one edge, trim, direction and
/// continuation are equal.
#[derive(Debug, Clone, PartialEq)]
pub struct ArcLengthMap {
    /// The edge interval `[t0, t1]` the map keeps fixed, `t0 < t1`.
    interval: [f64; 2],
    /// The table, ascending in `t` (at least two nodes).
    nodes: Vec<Node>,
    /// `s(t0)`.
    s0: f64,
    /// `(t1 - t0) / (s(t1) - s(t0))`.
    scale: f64,
}

/// The curve's first two derivatives for the table, and the places its pieces run between.
struct Source<'a> {
    curve: &'a Curve,
    /// Ascending, none meeting another.
    joints: Vec<Joint>,
}

impl Source<'_> {
    /// `C'(t)` and `C''(t)` from `side`, within a [`Joint`] those beside it; `None` where not
    /// finite.
    fn derivatives(&self, t: f64, side: Approach) -> Option<([f64; 3], [f64; 3])> {
        let (t, side) = self.beside(t, side);
        let j = self.curve.jet::<2>(t, side);
        let [d1, d2] = j.d;
        let d1 = [d1.x, d1.y, d1.z];
        let d2 = [d2.x, d2.y, d2.z];
        d1.iter()
            .chain(&d2)
            .all(|x| x.is_finite())
            .then_some((d1, d2))
    }

    /// `s'` and `s''` at `t` from `side`; `None` where the curve has no speed there.
    fn slopes(&self, t: f64, side: Approach) -> Option<Slopes> {
        let (d1, d2) = self.derivatives(t, side)?;
        let ds = norm(d1);
        if !(ds > 0.0 && ds.is_finite()) {
            return None;
        }
        Some(Slopes {
            ds,
            dds: dot(d1, d2) / ds,
        })
    }

    /// The node at `t` (its `s` left 0); `None` where the curve has no speed there.
    fn node(&self, t: f64) -> Option<Node> {
        Some(Node {
            t,
            s: 0.0,
            below: self.slopes(t, Approach::Below)?,
            above: self.slopes(t, Approach::Above)?,
        })
    }

    /// The joint holding `t`, if any.
    fn joint(&self, t: f64) -> Option<&Joint> {
        let i = self.joints.partition_point(|j| j.to < t);
        self.joints.get(i).filter(|j| j.from <= t)
    }

    /// Where the curve is read for `t` from `side`: `t` itself, or the side of the [`Joint`] it
    /// lies in that the piece it is read for lies on.
    fn beside(&self, t: f64, side: Approach) -> (f64, Approach) {
        match self.joint(t) {
            Some(j) if t < j.at => (j.from, Approach::Below),
            Some(j) if t > j.at => (j.to, Approach::Above),
            Some(j) => match side {
                Approach::Below => (j.from, side),
                Approach::Above => (j.to, side),
            },
            None => (t, side),
        }
    }

    /// The curve's speed over the piece from `a` to `b`, enclosed: over what of it lies in no
    /// [`Joint`], where the table reads the speed beside that.
    fn speed_between(&self, a: f64, b: f64) -> Ivl {
        let (from, side) = self.beside(a, Approach::Above);
        let (to, _) = self.beside(b, Approach::Below);
        let [d] = if from < to {
            self.curve
                .enclose_derivs_continued::<1>(Ivl::new(from, to))
                .d
        } else {
            // (all of it in one joint, on one side of its place)
            self.curve.jet::<1>(from, side).d.map(|d| d.map(Ivl::from))
        };
        d.dot(d).sqrt()
    }

    /// The arc length from `a` to `b` (Gauss-Legendre); `None` where an evaluation fails.
    fn length(&self, a: f64, b: f64) -> Option<f64> {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        let mut sum = 0.0;
        // the positive nodes, each with its mirror image
        for &(x, w) in GAUSS_LEGENDRE_8.iter().skip(4) {
            for t in [mid - half * x, mid + half * x] {
                // (inside the piece: one side is the other)
                let (d1, _) = self.derivatives(t, Approach::Above)?;
                sum += w * norm(d1);
            }
        }
        Some(sum * half)
    }
}

fn norm(v: [f64; 3]) -> f64 {
    dot(v, v).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl ArcLengthMap {
    /// The map of `curve` over the edge interval `interval` (either order), its table run
    /// on `run_on` of the interval past each end (the pin's `ArcLengthMap::for_edge`).
    ///
    /// # Errors
    ///
    /// [`Unmapped`] where no map is made: a law there keeps the edge's parameter, as the
    /// pin's does ([`Unmapped::ConstantSpeed`] is no loss: the parameter already runs with
    /// the length).
    pub fn for_edge(curve: &Curve, interval: [f64; 2], run_on: f64) -> Result<Self, Unmapped> {
        match Self::for_edge_paid(curve, interval, run_on, &mut || Ok::<(), Infallible>(())) {
            Ok(made) => made,
            Err(never) => match never {},
        }
    }

    /// [`ArcLengthMap::for_edge`], `pay` called before each knot span's first nodes and before
    /// each piece's refinement step (a caller's budget and stop).
    ///
    /// # Errors
    ///
    /// What `pay` returns; within, as [`ArcLengthMap::for_edge`].
    pub fn for_edge_paid<E>(
        curve: &Curve,
        interval: [f64; 2],
        run_on: f64,
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Result<Self, Unmapped>, E> {
        let (source, nodes) = match Self::nodes(curve, interval, run_on, pay)? {
            Ok(made) => made,
            Err(why) => return Ok(Err(why)),
        };
        Self::refined(&source, interval, &nodes, pay)
    }

    /// The table's nodes before refinement, their lengths left 0, and what they are read from.
    fn nodes<'a, E>(
        curve: &'a Curve,
        interval: [f64; 2],
        run_on: f64,
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Result<(Source<'a>, Vec<Node>), Unmapped>, E> {
        let (t0, t1) = (interval[0].min(interval[1]), interval[0].max(interval[1]));
        if !(t0.is_finite() && t1.is_finite() && t1 > t0) {
            return Ok(Err(Unmapped::Interval));
        }
        // a line's and a circle's speed is constant (by its angle), and an ellipse's whose axes
        // agree within 1e-12 of the larger is taken as a circle's: no table to build
        let round = |a: f64, b: f64| (a - b).abs() <= CONSTANT_SPEED * a.max(b);
        match curve {
            Curve::Line(_) | Curve::Circle(_) => return Ok(Err(Unmapped::ConstantSpeed)),
            Curve::Ellipse(e) if round(e.semi_x().mm(), e.semi_y().mm()) => {
                return Ok(Err(Unmapped::ConstantSpeed));
            }
            _ => {}
        }
        let reach = (run_on.max(0.0) * (t1 - t0)).max(0.0);
        let (a, b) = (t0 - reach, t1 + reach);
        // the breakpoints: the table's ends, the edge's ends and every knot between, those less
        // than a rounding of the length apart taken as one ([`Joint`]; the pin merges knots a
        // rounding apart in the parameter, but a span that short may hold any share of the
        // length)
        let knots = match curve {
            Curve::Nurbs(n) => n.knots(),
            _ => &[],
        };
        let mut fixed = vec![a, t0, t1, b];
        fixed.dedup();
        let mut knots = knots.to_vec();
        knots.retain(|&t| t > a && t < b);
        knots.dedup();
        let source = Source {
            curve,
            joints: Joint::all(curve, [t0, t1], &fixed, &knots, pay)?,
        };
        let cuts: Vec<f64> = source.joints.iter().map(|j| j.at).collect();
        // the nodes on the edge itself must all evaluate; past its ends the table starts after
        // the last node before it that does not, and stops at the first past it
        let mut nodes: Vec<Node> = Vec::new();
        'spans: for pair in cuts.windows(2) {
            let [lo, hi] = *pair else {
                continue;
            };
            pay()?;
            let pieces = if narrow(lo, hi) { 1 } else { PIECES_PER_SPAN };
            for i in 0..pieces {
                let t = lo + (hi - lo) * (i as f64) / (pieces as f64);
                match source.node(t) {
                    Some(n) => nodes.push(n),
                    None if t < t0 => nodes.clear(),
                    None if t <= t1 => return Ok(Err(Unmapped::NoSpeed)),
                    None => break 'spans,
                }
            }
            if hi == b {
                match source.node(b) {
                    Some(n) => nodes.push(n),
                    None if b <= t1 => return Ok(Err(Unmapped::NoSpeed)),
                    None => {}
                }
            }
        }
        if nodes.len() < 2 {
            return Ok(Err(Unmapped::NoSpeed));
        }
        let (lo, hi) = nodes.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), n| {
            (
                lo.min(n.below.ds).min(n.above.ds),
                hi.max(n.below.ds).max(n.above.ds),
            )
        });
        // flat at the nodes: no map only where the speed is proved the same between them too, and
        // that over every span of the curve, those inside a joint with the rest: the table reads
        // nothing there, but the edge's own parameter does, and its caller takes the edge's length
        // from the speed at one of its ends
        if hi - lo <= CONSTANT_SPEED * hi {
            let mut spans = knots;
            spans.extend(fixed);
            spans.sort_by(f64::total_cmp);
            spans.dedup();
            if even(curve, &spans, pay)? {
                return Ok(Err(Unmapped::ConstantSpeed));
            }
        }
        Ok(Ok((source, nodes)))
    }

    /// The map of the table `nodes` refined.
    fn refined<E>(
        source: &Source<'_>,
        interval: [f64; 2],
        nodes: &[Node],
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Result<Self, Unmapped>, E> {
        let (t0, t1) = (interval[0].min(interval[1]), interval[0].max(interval[1]));
        // the arc length from the edge's start, so that a short piece beside it keeps its own
        // length whatever the run-in's, each piece refined until the interpolant is increasing
        // and holds the length; a run-on piece that cannot be ends the table there, a piece on
        // the edge leaves the law on the edge's parameter
        let split = nodes.partition_point(|n| n.t < t0);
        let (before, on) = nodes.split_at(split);
        let Some((&first, rest)) = on.split_first() else {
            return Ok(Err(Unmapped::NoSpeed));
        };
        let mut refined = run_in(source, before, first, pay)?;
        let mut start = first;
        refined.push(start);
        for &next in rest {
            match held(source, start, next, pay)? {
                Some(more) => {
                    if let Some(&end) = more.last() {
                        start = end;
                    }
                    refined.extend(more);
                }
                None if next.t <= t1 => return Ok(Err(Unmapped::NotRefined)),
                None => break,
            }
        }
        if refined.len() < 2 {
            return Ok(Err(Unmapped::NotRefined));
        }
        let mut map = Self {
            interval: [t0, t1],
            nodes: refined,
            s0: 0.0,
            scale: 1.0,
        };
        let (s_start, s_end) = (
            map.arc(t0, Approach::Above)[0],
            map.arc(t1, Approach::Above)[0],
        );
        if s_end.partial_cmp(&s_start) != Some(Ordering::Greater) {
            return Ok(Err(Unmapped::NoLength));
        }
        map.s0 = s_start;
        map.scale = (t1 - t0) / (s_end - s_start);
        // (the pieces were proved increasing as they were refined)
        Ok(if map.normalised() {
            Ok(map)
        } else {
            Err(Unmapped::NotRefined)
        })
    }

    /// The edge interval `[t0, t1]` the map keeps fixed.
    #[must_use]
    pub const fn interval(&self) -> [f64; 2] {
        self.interval
    }

    /// The curve's length over the interval, as the table has it.
    #[must_use]
    pub fn length(&self) -> f64 {
        let [t0, t1] = self.interval;
        (t1 - t0) / self.scale
    }

    /// `s(t0)` and `(t1 - t0) / (s(t1) - s(t0))`: the table's length taken to `u`.
    #[must_use]
    pub const fn normal(&self) -> [f64; 2] {
        [self.s0, self.scale]
    }

    /// The table, a row per node: `t`, `s`, then `s'` and `s''` from below and from above.
    pub fn table(&self) -> impl Iterator<Item = [f64; 6]> + '_ {
        self.nodes
            .iter()
            .map(|n| [n.t, n.s, n.below.ds, n.below.dds, n.above.ds, n.above.dds])
    }

    /// The map of a table given whole (as [`ArcLengthMap::table`] gives it, with
    /// [`ArcLengthMap::interval`] and [`ArcLengthMap::normal`]): a record read back.
    ///
    /// # Errors
    ///
    /// [`Unmapped::Interval`] for an interval empty or not finite, [`Unmapped::Table`] for
    /// rows that are not a table ([`Unmapped::Table`]'s docs).
    pub fn from_table(
        interval: [f64; 2],
        rows: &[[f64; 6]],
        normal: [f64; 2],
    ) -> Result<Self, Unmapped> {
        let [t0, t1] = interval;
        if !(t0.is_finite() && t1.is_finite() && t1 > t0) {
            return Err(Unmapped::Interval);
        }
        let [s0, scale] = normal;
        let fine = rows.len() >= 2
            && s0.is_finite()
            && scale.is_finite()
            && scale > 0.0
            && rows.iter().all(|row @ &[_, _, below, _, above, _]| {
                row.iter().all(|x| x.is_finite()) && below > 0.0 && above > 0.0
            })
            && rows.windows(2).all(|w| match w {
                [[ta, sa, ..], [tb, sb, ..]] => tb > ta && sb > sa,
                _ => false,
            });
        if !fine {
            return Err(Unmapped::Table);
        }
        let nodes = rows
            .iter()
            .map(|&[t, s, bd, bdd, ad, add]| Node {
                t,
                s,
                below: Slopes { ds: bd, dds: bdd },
                above: Slopes { ds: ad, dds: add },
            })
            .collect();
        let map = Self {
            interval,
            nodes,
            s0,
            scale,
        };
        let rising = map.nodes.windows(2).all(|w| match w {
            [a, b] => rises(*a, *b),
            _ => false,
        });
        if rising && map.normalised() {
            Ok(map)
        } else {
            Err(Unmapped::Table)
        }
    }

    /// Whether the table covers the edge's interval and `s0` and the scale take its two ends
    /// to themselves, within a rounding of the interval's own length, whatever the size of its
    /// ends: `(s(t0) - s0) scale` is 0 and `(s(t1) - s0) scale` is `t1 - t0`, read before the
    /// origin `t0` is added. `false` too where the edge's length is lost in the rounding of the
    /// table's lengths, or a value is not finite.
    fn normalised(&self) -> bool {
        let [t0, t1] = self.interval;
        let [first, last] = self.reach();
        let width = t1 - t0;
        let slack = 1.0e-12 * width;
        let [sa, sb] = [t0, t1].map(|t| self.arc(t, Approach::Above)[0]);
        let share = |s: f64| (s - self.s0) * self.scale;
        // the lengths' own rounding, taken to the parameter
        let lost = f64::EPSILON * sa.abs().max(sb.abs()).max(self.s0.abs()) * self.scale;
        width.is_finite()
            && first <= t0
            && last >= t1
            && lost <= slack
            && share(sa).abs() <= slack
            && (share(sb) - width).abs() <= slack
    }

    /// The table's first and last parameters: past them `s` runs on linearly.
    #[must_use]
    pub fn reach(&self) -> [f64; 2] {
        [
            self.nodes.first().map_or(self.interval[0], |n| n.t),
            self.nodes.last().map_or(self.interval[1], |n| n.t),
        ]
    }

    /// The parameters of the table's nodes, ascending (the curve's knots among them, those less
    /// than a rounding of the length apart as one).
    pub fn node_parameters(&self) -> impl Iterator<Item = f64> + '_ {
        self.nodes.iter().map(|n| n.t)
    }

    /// The table's piece holding `t` from `side` (clamped to the table's pieces), or `None`
    /// past the table (or for a table of fewer than two nodes).
    fn piece_at(&self, t: f64, side: Approach) -> Option<(Node, Node)> {
        let (first, last) = (self.nodes.first()?, self.nodes.last()?);
        if t < first.t || t > last.t || t.is_nan() {
            return None;
        }
        let i = match side {
            Approach::Below => self.nodes.partition_point(|n| n.t < t),
            Approach::Above => self.nodes.partition_point(|n| n.t <= t),
        };
        self.piece(i)
    }

    /// The table's piece ending at node `i`, clamped to the table's pieces.
    fn piece(&self, i: usize) -> Option<(Node, Node)> {
        let last = self.nodes.len().checked_sub(1)?;
        let i = i.clamp(1, last.max(1));
        Some((*self.nodes.get(i - 1)?, *self.nodes.get(i)?))
    }

    /// `s(t)`, `s'(t)` and `s''(t)` from the table, at a node from `side`.
    fn arc(&self, t: f64, side: Approach) -> [f64; 3] {
        if let Some((n0, n1)) = self.piece_at(t, side) {
            return hermite(n0, n1, t);
        }
        match (self.nodes.first(), self.nodes.last()) {
            (Some(first), _) if t < first.t => [
                first.s + first.above.ds * (t - first.t),
                first.above.ds,
                0.0,
            ],
            (_, Some(last)) => [last.s + last.below.ds * (t - last.t), last.below.ds, 0.0],
            _ => [f64::NAN; 3],
        }
    }

    /// `u(t)`, `u'(t)` and `u''(t)`, at a node of the table from `side` (where the curve is
    /// only C1 its `u''` has two values).
    #[must_use]
    pub fn values(&self, t: f64, side: Approach) -> [f64; 3] {
        let [s, ds, dds] = self.arc(t, side);
        [
            self.interval[0] + (s - self.s0) * self.scale,
            ds * self.scale,
            dds * self.scale,
        ]
    }

    /// `u(t)` alone (from above at a node; `u` is continuous).
    #[must_use]
    pub fn map(&self, t: f64) -> f64 {
        self.values(t, Approach::Above)[0]
    }

    /// The `t` with `u(t) = u`: the table's piece holding `s(u)`, then Newton from the chord
    /// kept inside the piece by bisection (the pin's `ArcLengthMap::inverse`). The table's
    /// `s` rises node to node, and its Hermite is proved increasing inside every piece
    /// ([`rises`]), so the bracket holds one root.
    #[must_use]
    pub fn inverse(&self, u: f64) -> f64 {
        let s = self.s0 + (u - self.interval[0]) / self.scale;
        let (Some(first), Some(last)) = (self.nodes.first(), self.nodes.last()) else {
            return f64::NAN;
        };
        if s <= first.s {
            return first.t + (s - first.s) / first.above.ds;
        }
        if s >= last.s {
            return last.t + (s - last.s) / last.below.ds;
        }
        let Some((n0, n1)) = self.piece(self.nodes.partition_point(|n| n.s <= s)) else {
            return f64::NAN;
        };
        let (mut lo, mut hi) = (n0.t, n1.t);
        let mut t = n0.t + (n1.t - n0.t) * (s - n0.s) / (n1.s - n0.s);
        for _ in 0..50 {
            let [v, d, _] = hermite(n0, n1, t);
            let f = v - s;
            if f.abs() <= 1.0e-15 * (1.0 + s.abs()) {
                break;
            }
            if f > 0.0 {
                hi = t;
            } else {
                lo = t;
            }
            let next = t - f / d;
            t = if d > 0.0 && next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        t
    }

    /// `u(t)` and `u'(t)` in `t`'s ring: on each piece of the table `t`'s range meets (a
    /// point meets one, from above at a node; a range, closed, also the piece that only ends
    /// at one of its ends where the slopes differ there), the piece's quintic Hermite taken
    /// in the ring on `t` clipped to it, the pieces' values joined; past the table the linear
    /// run-on. The ring's arithmetic, the Hermite's own coefficients included, encloses the
    /// table's interpolant; the interpolant itself is
    /// the sampled map (module docs).
    #[must_use]
    pub fn over<T: Ranged>(&self, t: T) -> [T; 2] {
        let (lo, hi) = t.ends();
        let lift = T::lift;
        let affine = |s: T, ds: T| {
            [
                lift(self.interval[0]) + (s - lift(self.s0)) * lift(self.scale),
                ds * lift(self.scale),
            ]
        };
        let (Some(first), Some(last)) = (self.nodes.first(), self.nodes.last()) else {
            return [T::undefined(), T::undefined()];
        };
        if !(lo.is_finite() && hi.is_finite()) {
            return [T::undefined(), T::undefined()];
        }
        let mut out: Option<[T; 2]> = None;
        let mut put = |v: [T; 2]| {
            out = Some(match out {
                None => v,
                Some([a, b]) => [a.join(v[0]), b.join(v[1])],
            });
        };
        if lo < first.t {
            let part = t.clip(lo, first.t);
            put(affine(
                lift(first.s) + (part - lift(first.t)) * lift(first.above.ds),
                lift(first.above.ds),
            ));
        }
        if hi > last.t {
            let part = t.clip(last.t, hi);
            put(affine(
                lift(last.s) + (part - lift(last.t)) * lift(last.below.ds),
                lift(last.below.ds),
            ));
        }
        if hi >= first.t && lo <= last.t {
            // a point (lo == hi) reads its piece from above, as `map` does
            let mut i0 = self.nodes.partition_point(|n| n.t <= lo).max(1);
            let mut i1 = self.nodes.partition_point(|n| n.t < hi).max(i0);
            // a ring of ranges holds both readings at a node where they differ; an `f64` (no
            // range: it joins nothing but itself) reads from above
            if T::from_ivl(Ivl::from(lo)).is_some() || lo < hi {
                let kinked = |i: usize| self.nodes.get(i).is_some_and(|n| n.below != n.above);
                if i0 >= 2 && kinked(i0 - 1) && self.nodes.get(i0 - 1).is_some_and(|n| n.t == lo) {
                    i0 -= 1;
                }
                if i1 + 1 < self.nodes.len()
                    && kinked(i1)
                    && self.nodes.get(i1).is_some_and(|n| n.t == hi)
                {
                    i1 += 1;
                }
            }
            for i in i0..=i1 {
                let Some((n0, n1)) = self.piece(i) else {
                    continue;
                };
                let part = if lo == hi {
                    t
                } else {
                    t.clip(lo.max(n0.t), hi.min(n1.t))
                };
                let [s, ds] = hermite_over(n0, n1, part);
                put(affine(s, ds));
            }
        }
        out.unwrap_or_else(|| [T::undefined(), T::undefined()])
    }
}

/// The quintic Hermite basis at `x` in `[0, 1]`: value, slope and curvature at 0, then
/// at 1; and its first derivative by `x`.
fn basis<T: Ranged>(x: T) -> ([T; 6], [T; 6]) {
    let c = T::lift;
    let (x2, x3) = (x * x, x * x * x);
    let (x4, x5) = (x3 * x, x3 * x2);
    let b = [
        c(1.0) - c(10.0) * x3 + c(15.0) * x4 - c(6.0) * x5,
        x - c(6.0) * x3 + c(8.0) * x4 - c(3.0) * x5,
        c(0.5) * (x2 - c(3.0) * x3 + c(3.0) * x4 - x5),
        c(10.0) * x3 - c(15.0) * x4 + c(6.0) * x5,
        c(-4.0) * x3 + c(7.0) * x4 - c(3.0) * x5,
        c(0.5) * (x3 - c(2.0) * x4 + x5),
    ];
    let d = [
        c(-30.0) * x2 + c(60.0) * x3 - c(30.0) * x4,
        c(1.0) - c(18.0) * x2 + c(32.0) * x3 - c(15.0) * x4,
        c(0.5) * (c(2.0) * x - c(9.0) * x2 + c(12.0) * x3 - c(5.0) * x4),
        c(30.0) * x2 - c(60.0) * x3 + c(30.0) * x4,
        c(-12.0) * x2 + c(28.0) * x3 - c(15.0) * x4,
        c(0.5) * (c(3.0) * x2 - c(8.0) * x3 + c(5.0) * x4),
    ];
    (b, d)
}

/// The Hermite's six coefficients of a piece: value, slope and curvature (scaled to the
/// piece's width) at each end, each from inside the piece.
fn coefficients<T: Ring>(n0: Node, n1: Node) -> [T; 6] {
    let c = T::lift;
    let h = c(n1.t) - c(n0.t);
    [
        c(n0.s),
        c(n0.above.ds) * h,
        c(n0.above.dds) * h * h,
        c(n1.s),
        c(n1.below.ds) * h,
        c(n1.below.dds) * h * h,
    ]
}

/// How many times [`rises`] halves a piece whose slope its bound does not yet show positive.
const RISE_HALVINGS: u32 = 12;

/// Whether the Hermite from `n0` to `n1` is proved increasing over the whole piece: its
/// slope, a quartic, has Bernstein values above zero there in outward rounded arithmetic, or
/// on each half taken again ([`RISE_HALVINGS`]). `false` where it is not shown.
fn rises(n0: Node, n1: Node) -> bool {
    let c = Ivl::from;
    let [c0, c1, c2, c3, c4, c5] = coefficients::<Ivl>(n0, n1);
    let quarter = c(0.25);
    let slope = [
        c1,
        c1 + c2 * quarter,
        c(5.0) * (c3 - c0) - c(2.0) * (c1 + c4) + (c5 - c2) * quarter,
        c4 - c5 * quarter,
        c4,
    ];
    let mut left = vec![(slope, 0_u32)];
    while let Some((b, depth)) = left.pop() {
        if b.iter().all(|x| x.lo > 0.0) {
            continue;
        }
        let [b0, .., b4] = b;
        // an end's value is the slope itself there
        if depth == RISE_HALVINGS || !(b0.lo > 0.0 && b4.lo > 0.0) {
            return false;
        }
        let half = c(0.5);
        let (mut low, mut high, mut row) = (b, b, b);
        for k in 1..5 {
            for i in 0..5 - k {
                if let Some(&[x, y]) = row.get(i..i + 2).and_then(|w| w.first_chunk::<2>())
                    && let Some(slot) = row.get_mut(i)
                {
                    *slot = (x + y) * half;
                }
            }
            if let (Some(slot), Some(&x)) = (low.get_mut(k), row.first()) {
                *slot = x;
            }
            if let (Some(slot), Some(&x)) = (high.get_mut(4 - k), row.get(4 - k)) {
                *slot = x;
            }
        }
        left.push((low, depth + 1));
        left.push((high, depth + 1));
    }
    true
}

/// `s` and `s'` of the piece from `n0` to `n1` at `t`, in `t`'s ring: the Hermite in powers
/// of `x - m`, `x = (t - n0.t) / h` and `m` the middle of `x`'s range, by Horner's steps. In
/// that form an interval of `t` reads the piece's lengths about one point, near the line they
/// lie close to, where the Hermite basis taken apart in interval arithmetic would sum each
/// node's whole length over every basis function's range (an enclosure of the map wider
/// than the edge).
fn hermite_over<T: Ranged>(n0: Node, n1: Node, t: T) -> [T; 2] {
    let h = n1.t - n0.t;
    let width = T::lift(n1.t) - T::lift(n0.t);
    let x = (t - T::lift(n0.t)) / width;
    let (lo, hi) = t.ends();
    let m = 0.5 * ((lo - n0.t) / h + (hi - n0.t) / h);
    let m = if m.is_finite() { m } else { 0.0 };
    // the coefficients and their shift in the ring too, so their roundings are enclosed
    let q = shifted(powers(coefficients::<T>(n0, n1)), T::lift(m));
    let d = x - T::lift(m);
    let mut s = T::lift(0.0);
    let mut ds = T::lift(0.0);
    for (k, &qk) in q.iter().enumerate().rev() {
        s = s * d + qk;
        if k > 0 {
            ds = ds * d + qk * T::lift(k as f64);
        }
    }
    [s, ds / width]
}

/// The Hermite of the coefficients `c` ([`coefficients`]) in powers of `x`, the lengths'
/// rise `c[3] - c[0]` taken whole so a long table's lengths do not cancel.
fn powers<T: Ring>(c: [T; 6]) -> [T; 6] {
    let [c0, c1, c2, c3, c4, c5] = c;
    let k = T::lift;
    let rise = c3 - c0;
    [
        c0,
        c1,
        k(0.5) * c2,
        k(10.0) * rise - k(6.0) * c1 - k(1.5) * c2 - k(4.0) * c4 + k(0.5) * c5,
        k(8.0) * c1 - k(15.0) * rise + k(1.5) * c2 + k(7.0) * c4 - c5,
        k(6.0) * rise - k(3.0) * c1 - k(0.5) * c2 - k(3.0) * c4 + k(0.5) * c5,
    ]
}

/// The polynomial of power coefficients `a` taken about `m`: `q` with
/// `sum a_j x^j = sum q_k (x - m)^k`.
fn shifted<T: Ring>(a: [T; 6], m: T) -> [T; 6] {
    let mut q = a;
    // repeated synthetic division by (x - m)
    for k in 0..6 {
        for j in (k..5).rev() {
            if let Some([lo, hi]) = q.get_mut(j..=j + 1) {
                *lo = *lo + m * *hi;
            }
        }
    }
    q
}

/// The quintic Hermite interpolant of `s` between two nodes, and its first two
/// derivatives, at `t` (the pin's `hermite`).
fn hermite(n0: Node, n1: Node, t: f64) -> [f64; 3] {
    let h = n1.t - n0.t;
    let x = (t - n0.t) / h;
    let (x2, x3) = (x * x, x * x * x);
    let (b, d) = basis(x);
    let dd = [
        -60.0 * x + 180.0 * x2 - 120.0 * x3,
        -36.0 * x + 96.0 * x2 - 60.0 * x3,
        0.5 * (2.0 - 18.0 * x + 36.0 * x2 - 20.0 * x3),
        60.0 * x - 180.0 * x2 + 120.0 * x3,
        -24.0 * x + 84.0 * x2 - 60.0 * x3,
        0.5 * (6.0 * x - 24.0 * x2 + 20.0 * x3),
    ];
    let c = coefficients::<f64>(n0, n1);
    let dot6 = |w: &[f64; 6]| w.iter().zip(c).map(|(w, c)| w * c).sum::<f64>();
    [dot6(&b), dot6(&d) / h, dot6(&dd) / (h * h)]
}

/// Whether the piece `[a, b]` of the parameter is too short to be halved and read inside
/// ([`LEAST_PIECE_ULPS`]).
fn narrow(a: f64, b: f64) -> bool {
    b - a < LEAST_PIECE_ULPS * f64::EPSILON * a.abs().max(b.abs())
}

/// A place the table's pieces run between, `at`, and the curve's knots from `from` to `to` that
/// are that place: the length over all of them is proved within what the table is held to anyway,
/// [`TABLE_FIT`] of the edge's length, and so is the length the table reads there instead, at the
/// speeds beside them (a span that holds a share of the length in hardly any parameter may start
/// at one). An edge cut off at a knot has the knot a rounding off its end, and a piece of the
/// table from the one to the other would have derivatives past any bound: the rounding of its
/// lengths is divided by its width once an order.
///
/// The curve is read nowhere inside ([`Source::beside`]): a piece that starts at `at` has the
/// speed past `to` from its start on, so no piece holds the speeds of two spans.
#[derive(Debug, Clone, Copy)]
struct Joint {
    at: f64,
    from: f64,
    to: f64,
}

impl Joint {
    /// The joint of the knot `t` alone.
    const fn alone(t: f64) -> Self {
        Self {
            at: t,
            from: t,
            to: t,
        }
    }

    /// The joints of the edge over `[t0, t1]`, ascending: one at each of `fixed` (ascending, each
    /// once), with the knots about it that are that place, then one at each knot left between two
    /// of them, with the knots after it that are the same. A knot read and found near a place but
    /// not it stays a joint of its own ([`SamePlace::near`]), so that however many stand on one
    /// point each is read a few times at most. `pay` is called before each reading.
    fn all<E>(
        curve: &Curve,
        [t0, t1]: [f64; 2],
        fixed: &[f64],
        knots: &[f64],
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Vec<Self>, E> {
        // no longer than the edge: two chords of it
        let [p, m, q] = [t0, f64::midpoint(t0, t1), t1].map(|t| curve.point(t));
        let fit = TABLE_FIT * (1.0 + (m - p).length() + (q - m).length());
        let mut out: Vec<Self> = Vec::new();
        // how many knots have their joint
        let mut settled = 0;
        for (i, &at) in fixed.iter().enumerate() {
            // the knots not read yet, nearest first
            let here = knots.partition_point(|&t| t < at);
            let between = knots.get(settled.min(here)..here).unwrap_or(&[]);
            let one = same_place(curve, at, between.iter().rev(), fit, pay)?;
            let from = one.furthest;
            let (left, near) = between.split_at(between.len() - one.near);
            // those further off, each with the ones after it
            let mut left = left;
            while let Some((&first, rest)) = left.split_first() {
                let one = same_place(curve, first, rest.iter(), fit, pay)?;
                out.push(Self {
                    at: first,
                    from: first,
                    to: one.furthest,
                });
                let (near, further) = rest.split_at(one.near);
                out.extend(near.iter().skip(one.same).map(|&t| Self::alone(t)));
                left = further;
            }
            out.extend(
                near.iter()
                    .take(near.len() - one.same)
                    .map(|&t| Self::alone(t)),
            );
            // the knots past it, short of the next
            let past = knots.partition_point(|&t| t <= at);
            let next = fixed.get(i + 1).copied().unwrap_or(at);
            let end = knots.partition_point(|&t| t < next).max(past);
            let after = knots.get(past..end).unwrap_or(&[]);
            let one = same_place(curve, at, after.iter(), fit, pay)?;
            out.push(Self {
                at,
                from,
                to: one.furthest,
            });
            let near = after.iter().take(one.near).skip(one.same);
            out.extend(near.map(|&t| Self::alone(t)));
            settled = past + one.near;
        }
        Ok(out)
    }
}

/// What [`same_place`] finds.
struct SamePlace {
    /// The furthest knot that is the place (the place itself for none), and how many are up to it.
    furthest: f64,
    same: usize,
    /// How many lie within the fit's length of the place, those past `same` having no speed to
    /// read it by.
    near: usize,
}

/// Which of `knots`, nearest first, each once, all on one side of `at`, are the place `at`
/// ([`Joint`]): those up to the last whose length to `at` is at most `fit`, and is so too at the
/// speed on its far side, which is above zero. `pay` is called before each knot is read.
fn same_place<'k, E>(
    curve: &Curve,
    at: f64,
    knots: impl Iterator<Item = &'k f64>,
    fit: f64,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<SamePlace, E> {
    let mut found = SamePlace {
        furthest: at,
        same: 0,
        near: 0,
    };
    let (mut length, mut read) = (Ivl::from(0.0), at);
    for (i, &t) in knots.enumerate() {
        pay()?;
        let over = Ivl::new(t.min(read), t.max(read));
        let [d] = curve.enclose_derivs_continued::<1>(over).d;
        length = length + d.dot(d).sqrt() * (Ivl::from(over.hi) - Ivl::from(over.lo));
        read = t;
        // (a length not enclosed proves nothing)
        if length.hi.partial_cmp(&fit) == Some(Ordering::Greater) || !length.hi.is_finite() {
            break;
        }
        found.near = i + 1;
        let side = if t < at {
            Approach::Below
        } else {
            Approach::Above
        };
        let [d] = curve.jet::<1>(t, side).d;
        let d = d.map(Ivl::from);
        let speed = d.dot(d).sqrt();
        let width = Ivl::from(t.max(at)) - Ivl::from(t.min(at));
        if speed.lo > 0.0 && (speed * width).hi <= fit {
            (found.furthest, found.same) = (t, i + 1);
        }
    }
    Ok(found)
}

/// Whether the curve's speed is proved constant over every piece between the breaks `cuts`, to
/// [`CONSTANT_SPEED`] of it: its enclosures over all of them lie that near together. `pay` is
/// called before each.
fn even<E>(
    curve: &Curve,
    cuts: &[f64],
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<bool, E> {
    let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
    for pair in cuts.windows(2) {
        let [a, b] = *pair else {
            continue;
        };
        pay()?;
        let [d] = curve.enclose_derivs_continued::<1>(Ivl::new(a, b)).d;
        let speed = d.dot(d).sqrt();
        lo = lo.min(speed.lo);
        hi = hi.max(speed.hi);
        // (a speed not enclosed proves nothing)
        if !(speed.lo > 0.0 && speed.hi.is_finite() && hi - lo <= CONSTANT_SPEED * hi) {
            return Ok(false);
        }
    }
    Ok(hi > 0.0)
}

/// The nodes of the run-in up to the edge's first, `first` (its `s` 0, itself left out), their
/// lengths below zero: from the last of `nodes` on which every piece to `first` holds.
fn run_in<E>(
    source: &Source<'_>,
    nodes: &[Node],
    first: Node,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<Vec<Node>, E> {
    let Some((&start, rest)) = nodes.split_first() else {
        return Ok(Vec::new());
    };
    let mut start = start;
    let mut out = vec![start];
    for &next in rest.iter().chain(core::iter::once(&first)) {
        if let Some(more) = held(source, start, next, pay)? {
            if let Some(&end) = more.last() {
                start = end;
            }
            out.extend(more);
        } else {
            // a piece that cannot be refined: the table starts after it
            start = next;
            out = vec![start];
        }
    }
    let whole = start.s;
    for n in &mut out {
        n.s -= whole;
    }
    // (moved, a piece's length is rounded afresh: the table starts after one no longer shown to
    // rise)
    let from = out
        .windows(2)
        .rposition(|w| !matches!(w, [a, b] if rises(*a, *b)))
        .map_or(0, |i| i + 1);
    out.pop();
    Ok(out.split_off(from.min(out.len())))
}

/// The piece from `a` to `b` (`a.s` set) as nodes after `a` that hold it: [`bridged`] where it is
/// [`narrow`], else [`refine`]d.
fn held<E>(
    source: &Source<'_>,
    a: Node,
    b: Node,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<Option<Vec<Node>>, E> {
    if narrow(a.t, b.t) {
        pay()?;
        return Ok(bridged(source, a, b).map(|end| vec![end]));
    }
    refine(source, a, b, MAX_REFINE, pay)
}

/// `b` with its length set, for the [`narrow`] piece from `a` to `b` (`a.s` set): the middle of the
/// speed's enclosure over the whole piece, times its width. `None` where that enclosure leaves the
/// length open by more than [`TABLE_FIT`], or the length is lost in the rounding of `a.s`: the
/// parameter, or the table, has no place to tell what the curve does there.
fn bridged(source: &Source<'_>, a: Node, b: Node) -> Option<Node> {
    let h = b.t - a.t;
    let speed = source.speed_between(a.t, b.t);
    let length = h * (0.5 * speed.lo + 0.5 * speed.hi);
    let tol = TABLE_FIT * (1.0 + a.s.abs() + length);
    if !(speed.lo > 0.0 && (speed.hi - speed.lo) * h <= tol) {
        return None;
    }
    let mut end = b;
    end.s = a.s + length;
    rises(a, end).then_some(end)
}

/// The table's piece from `a` to `b` (`a.s` set): the nodes after `a` up to `b`, their `s`
/// set, the piece halved until on each part the Gauss-Legendre length agrees with its
/// halves' sum, the quintic Hermite meets the length at a quarter, the middle and three
/// quarters, all to [`TABLE_FIT`], and it is proved increasing ([`rises`]; the pin reads its
/// slope at seven points inside); `None` where that takes more than `halvings` halvings or a
/// [`narrow`] piece, or the curve has no speed at a middle (the pin's `refine`: an adaptive subdivision by a
/// stated error, no retry). `pay` is called once a call.
fn refine<E>(
    source: &Source<'_>,
    a: Node,
    b: Node,
    halvings: u32,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<Option<Vec<Node>>, E> {
    pay()?;
    let Some(step) = halves(source, a, b) else {
        return Ok(None);
    };
    let (mut mid, end) = match step {
        Step::Holds(end) => return Ok(Some(vec![end])),
        Step::Halve { mid, end } => (mid, end),
    };
    if halvings == 0 {
        return Ok(None);
    }
    let Some(mut first) = refine(source, a, mid, halvings - 1, pay)? else {
        return Ok(None);
    };
    // (the second half starts where the first half's own lengths end, not at this piece's
    // coarser length)
    if let Some(end_of_first) = first.last() {
        mid.s = end_of_first.s;
    }
    let Some(second) = refine(source, mid, end, halvings - 1, pay)? else {
        return Ok(None);
    };
    first.extend(second);
    Ok(Some(first))
}

/// What [`refine`] reads of one piece.
enum Step {
    /// The piece holds, ending at this node.
    Holds(Node),
    /// It does not: its middle and its end.
    Halve { mid: Node, end: Node },
}

/// [`refine`]'s reading of the piece from `a` to `b`; `None` where the curve has no speed.
fn halves(source: &Source<'_>, a: Node, b: Node) -> Option<Step> {
    if narrow(a.t, b.t) {
        return None;
    }
    let m = 0.5 * (a.t + b.t);
    let whole = source.length(a.t, b.t)?;
    let left = source.length(a.t, m)?;
    let right = source.length(m, b.t)?;
    let mut mid = source.node(m)?;
    mid.s = a.s + left;
    let mut end = b;
    end.s = a.s + left + right;
    let tol = TABLE_FIT * (1.0 + a.s.abs() + whole.abs());
    let [at_mid, _, _] = hermite(a, end, m);
    // the interpolant against the length at a quarter and three quarters too
    let mut quarters = true;
    for (x, from, base) in [(0.25, a.t, a.s), (0.75, m, mid.s)] {
        let q = a.t + (b.t - a.t) * x;
        let part = source.length(from, q)?;
        let [fitted, _, _] = hermite(a, end, q);
        quarters &= (fitted - (base + part)).abs() <= tol;
    }
    let holds = quarters && (whole - left - right).abs() <= tol && (at_mid - mid.s).abs() <= tol;
    Some(if holds && left > 0.0 && right > 0.0 && rises(a, end) {
        Step::Holds(end)
    } else {
        Step::Halve { mid, end }
    })
}

#[cfg(test)]
mod tests;
