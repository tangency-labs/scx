// Written for solidcorex. Apache-2.0.
//! Where along its edge a bead runs and how it ends (row `FB-c`, the pin's `BeadSpan` and
//! `BeadEnd` (#15129, #23931)): spans as fractions of the edge's length, each end square,
//! tapered or rounded; and the leg law over a shaped end's zone ([`Ramp`], the pin's
//! `FootRamp`), by which the legs and the sagitta shrink to the end's point on the edge.

use scx_curve::Curve;
use scx_num::consts::GAUSS_LEGENDRE_5;
use scx_nurbs::Approach;

use crate::error::{BeadError, BeadRefusal};

/// How a bead's span ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BeadEnd {
    /// Cut off square to the edge: the bead's section is the end face.
    #[default]
    Square,
    /// A ramp down to the end's point on the edge, as long as the bead is high (its
    /// section's height from the edge): the legs and the sagitta shrink in proportion.
    Taper,
    /// Rounded: the bead shrinks to the end's point on the edge within its reach (the
    /// section's farthest point from the edge), the legs as a quarter circle's ordinate.
    Round,
}

/// Where along its edge a bead runs: from [`Self::from`] to [`Self::to`], fractions of the
/// edge's length from its start, `0 <= from < to <= 1`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeadSpan {
    from: f64,
    to: f64,
}

impl BeadSpan {
    /// The whole edge.
    pub const WHOLE: Self = Self { from: 0.0, to: 1.0 };

    /// The span from `from` to `to`, checked.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::Span`] for an end not finite, outside `[0, 1]`, or a span of no
    /// length (`from >= to`).
    pub fn new(from: f64, to: f64) -> Result<Self, BeadError> {
        if !(from.is_finite() && to.is_finite() && 0.0 <= from && from < to && to <= 1.0) {
            return Err(BeadError::Refused(BeadRefusal::Span { from, to }));
        }
        Ok(Self { from, to })
    }

    /// Where it starts, a fraction of the edge's length.
    #[must_use]
    pub const fn from(self) -> f64 {
        self.from
    }

    /// Where it stops, a fraction of the edge's length.
    #[must_use]
    pub const fn to(self) -> f64 {
        self.to
    }
}

/// The whole edge's one span.
const WHOLE_SPANS: &[BeadSpan] = &[BeadSpan::WHOLE];

/// Where a bead runs along its edge and how each span ends: its spans in order, none
/// overlapping, and the shapes at each span's start and end.
#[derive(Debug, Clone, PartialEq)]
pub struct BeadRun {
    /// The spans, none for the whole edge (so the whole run allocates nothing).
    spans: Vec<BeadSpan>,
    ends: [BeadEnd; 2],
    /// Whether the joint's start, its end, is joined at a corner: a span reaching it ends
    /// square there, whatever `ends` says (the pin's `FootBlend::with_square_ends`, Q286).
    square: [bool; 2],
}

impl BeadRun {
    /// The whole edge, square at both ends.
    #[must_use]
    pub fn whole() -> Self {
        Self {
            spans: Vec::new(),
            ends: [BeadEnd::Square; 2],
            square: [false; 2],
        }
    }

    /// The spans `spans` (each `(from, to)`, fractions of the edge's length) with the ends
    /// `ends` at each span's start and end, checked: each span valid, in order along the
    /// edge, none overlapping the next. Two that meet end to start are one span (apart,
    /// each would end on the same section).
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::NoSpan`] for none; those of [`BeadSpan::new`];
    /// [`BeadRefusal::SpansOverlap`] for a span starting before the one before it ends.
    pub fn new(spans: &[(f64, f64)], ends: [BeadEnd; 2]) -> Result<Self, BeadError> {
        if spans.is_empty() {
            return Err(BeadError::Refused(BeadRefusal::NoSpan));
        }
        let mut out: Vec<BeadSpan> = Vec::with_capacity(spans.len());
        for (at, &(from, to)) in spans.iter().enumerate() {
            let span = BeadSpan::new(from, to)?;
            if out.last().is_some_and(|last| span.from < last.to) {
                return Err(BeadError::Refused(BeadRefusal::SpansOverlap { at }));
            }
            match out.last_mut() {
                Some(last) if last.to == span.from => last.to = span.to,
                _ => out.push(span),
            }
        }
        if out == WHOLE_SPANS {
            out.clear();
        }
        Ok(Self {
            spans: out,
            ends,
            square: [false; 2],
        })
    }

    /// The spans, in order along the edge (those that met merged).
    #[must_use]
    pub fn spans(&self) -> &[BeadSpan] {
        if self.spans.is_empty() {
            WHOLE_SPANS
        } else {
            &self.spans
        }
    }

    /// The shapes at each span's start and at its end.
    #[must_use]
    pub const fn ends(&self) -> [BeadEnd; 2] {
        self.ends
    }

    /// Whether spans were named (not the whole edge).
    pub(crate) fn named_spans(&self) -> bool {
        !self.spans.is_empty()
    }

    /// The span reaching the joint's start (`at_start`) or its end, if one does: the first
    /// span starting at the start, the last ending at the end (the pin's `ends_reached` and
    /// `corner_beads`' `reaching`). Only those ends can be in a corner.
    pub(crate) fn reaching(&self, at_start: bool) -> Option<BeadSpan> {
        let spans = self.spans();
        if at_start {
            spans.first().copied().filter(|s| s.from <= 0.0)
        } else {
            spans.last().copied().filter(|s| s.to >= 1.0)
        }
    }

    /// This run with the joint's start, its end, joined at a corner where `at` says: the
    /// span reaching it ends square there (the pin's `FootBlend::with_square_ends`, Q286:
    /// the corner is joined square and the shaped ends go on the chain's free ends).
    pub(crate) fn squared_at(&self, at: [bool; 2]) -> Self {
        Self {
            square: at,
            ..self.clone()
        }
    }

    /// Whether the joint's start, its end, is joined square at a corner
    /// ([`Self::squared_at`]).
    pub(crate) const fn square_at(&self) -> [bool; 2] {
        self.square
    }

    /// Whether it is the whole edge, square at both ends: the bead with no span named (an
    /// end joined at a corner is square, [`Self::squared_at`]).
    #[must_use]
    pub fn is_whole(&self) -> bool {
        self.spans.is_empty() && self.square_ended()
    }

    /// Whether every span ends square at both its ends (an end joined at a corner is square,
    /// [`Self::squared_at`]), whatever spans are named.
    pub(crate) fn square_ended(&self) -> bool {
        let [a, b] = self.ends;
        let [sa, sb] = self.square;
        (sa || a == BeadEnd::Square) && (sb || b == BeadEnd::Square)
    }
}

/// A shaped end's zone of the edge, `tip` its point where the bead ends and `full` where its
/// section is whole: the legs and the sagitta at `t` are the whole ones times
/// [`Ramp::share`] (the pin's `FootRamp`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ramp {
    /// Where the section is whole.
    pub full: f64,
    /// Where the bead ends, on the edge.
    pub tip: f64,
    /// Tapered or rounded.
    pub shape: BeadEnd,
}

impl Ramp {
    /// How far from the tip toward `full` the parameter `t` lies, in `[0, 1]`.
    fn x(&self, t: f64) -> f64 {
        let length = self.full - self.tip;
        if length == 0.0 {
            return 1.0;
        }
        ((t - self.tip) / length).clamp(0.0, 1.0)
    }

    /// The share of the whole section's legs at `t`: `x` tapered, `sqrt(x (2 - x))`
    /// rounded (a quarter circle in the arc length, to the reach).
    pub fn share(&self, t: f64) -> f64 {
        let x = self.x(t);
        match self.shape {
            BeadEnd::Square => 1.0,
            BeadEnd::Taper => x,
            BeadEnd::Round => (x * (2.0 - x)).max(0.0).sqrt(),
        }
    }

    /// The edge's parameter at the net's parameter `u`: the same tapered; rounded, the
    /// quarter circle's abscissa at the angle `u` stands for, so the stations crowd the tip
    /// where the section shrinks fastest.
    pub fn station_of(&self, u: f64) -> f64 {
        let length = self.full - self.tip;
        if self.shape != BeadEnd::Round || length == 0.0 {
            return u;
        }
        let s = ((u - self.tip) / length).clamp(0.0, 1.0);
        if s >= 1.0 {
            return self.full;
        }
        if s <= 0.0 {
            return self.tip;
        }
        self.tip + length * (1.0 - scx_num::fmath::cos(0.5 * core::f64::consts::PI * s))
    }

    /// The net's parameters of `n` even steps over the zone, ends included (the edge's
    /// parameter at each is [`Self::station_of`]'s).
    pub fn params(&self, n: usize) -> Vec<f64> {
        let n = n.max(1);
        let [lo, hi] = self.piece();
        (0..=n)
            .map(|i| {
                if i == n {
                    hi
                } else {
                    lo + (hi - lo) * i as f64 / n as f64
                }
            })
            .collect()
    }

    /// The edge's parameter at which the share is `q` (taken in `[0, 1]`): the inverse of
    /// [`Self::share`] (the pin's `FootRamp::at_share`).
    pub fn at_share(&self, q: f64) -> f64 {
        let q = q.clamp(0.0, 1.0);
        let x = match self.shape {
            BeadEnd::Square => 0.0,
            BeadEnd::Taper => q,
            BeadEnd::Round => 1.0 - (1.0 - q * q).max(0.0).sqrt(),
        };
        self.tip + (self.full - self.tip) * x
    }

    /// The zone, low end first.
    pub fn piece(&self) -> [f64; 2] {
        [self.full.min(self.tip), self.full.max(self.tip)]
    }
}

/// The most halvings of a length's pieces.
const LENGTH_ROUNDS: usize = 12;

/// The relative accuracy a length is held to, the pin's `1e-12`.
const LENGTH_ACCURACY: f64 = 1e-12;

/// The length of `curve` over `[a, b]`: five-point Gauss–Legendre on `breaks`' pieces
/// inside it, the pieces halved until two rounds agree to [`LENGTH_ACCURACY`] (sampled: it
/// places a span and a zone, it bounds nothing).
pub(crate) fn length(curve: &Curve, breaks: &[f64], a: f64, b: f64) -> f64 {
    if b <= a {
        return 0.0;
    }
    let mut cuts = vec![a];
    cuts.extend(breaks.iter().copied().filter(|&k| k > a && k < b));
    cuts.push(b);
    let speed = |t: f64| {
        let [d] = curve.jet::<1>(t, Approach::Above).d;
        d.length()
    };
    let rule = |lo: f64, hi: f64, n: usize| -> f64 {
        let h = (hi - lo) / n as f64;
        (0..n)
            .map(|i| {
                let (p, q) = (lo + h * i as f64, lo + h * (i + 1) as f64);
                let (m, r) = (0.5 * (p + q), 0.5 * (q - p));
                GAUSS_LEGENDRE_5
                    .iter()
                    .map(|&(x, w)| w * speed(m + r * x))
                    .sum::<f64>()
                    * r
            })
            .sum()
    };
    cuts.windows(2)
        .map(|w| {
            let &[lo, hi] = w else { return 0.0 };
            let mut n = 1;
            let mut last = rule(lo, hi, n);
            for _ in 0..LENGTH_ROUNDS {
                n *= 2;
                let next = rule(lo, hi, n);
                let done = (next - last).abs() <= LENGTH_ACCURACY * next.abs();
                last = next;
                if done {
                    break;
                }
            }
            last
        })
        .sum()
}

/// The parameter of `curve` past `a` (toward `b`) at the length `d` along it, `total` the
/// length over `[a, b]`: `a` for `d <= 0`, `b` for `d >= total`, else Newton's on the
/// length kept inside its bracket by halving.
pub(crate) fn at_length(curve: &Curve, breaks: &[f64], a: f64, b: f64, d: f64, total: f64) -> f64 {
    if d <= 0.0 {
        return a;
    }
    if d >= total {
        return b;
    }
    let (mut lo, mut hi) = (a, b);
    let mut t = a + (b - a) * d / total;
    for _ in 0..64 {
        let s = length(curve, breaks, a, t) - d;
        if s.abs() <= LENGTH_ACCURACY * total {
            break;
        }
        if s > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
        let [v] = curve.jet::<1>(t, Approach::Above).d;
        let step = t - s / v.length();
        t = if step > lo && step < hi && step.is_finite() {
            step
        } else {
            0.5 * (lo + hi)
        };
    }
    t.clamp(a, b)
}
