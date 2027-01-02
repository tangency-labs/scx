// Written for solidcorex. Apache-2.0.
//! The double curve of a ruled surface (row `PF5490`): where the sheet `S(u, l) = A(u) +
//! l D(u)`, `D = B - A`, meets itself, certified over the whole ordered parameter triangle
//! ([`double_curve`]).
//!
//! # The surface
//!
//! A net of degree 1 in `v` with no interior `v` knot is exactly ruled: with `A = iso(V, v0)`
//! and `B = iso(V, v1)` (rational where the net is), `S(u, v) = A(u) + λ D(u)` with `λ = W1 t
//! / (W0 (1 - t) + W1 t)`, `t` the fraction of `v` along its domain and `W0`, `W1` the rails'
//! denominators: `λ` runs from 0 to 1 with `t`, so a point of the sheet is a point of a ruling
//! between its rails and the fractions below are `λ`. A D59 chord net is such a net
//! (`scx-surface`'s blend net, `Layout::Chord`: two controls of weight 1 per station, and
//! the Hermite fit along `u` keeps the weights 1, as their rate is 0). Every weight must be
//! positive, which bounds each rail's denominator below by its least weight (the basis is a
//! partition of unity), so no quotient below divides by a value that can reach 0.
//!
//! # The line meet, in divided differences (t2 1218w, condition 1)
//!
//! Rulings `u < w` meet where `A(u) + l D(u) = A(w) + m D(w)`. With `δ = w - u`,
//! `a = A[u, w]`, `d = D(u)` and `e = D[u, w]` that is `a + k d + m e = 0` with `l = m - δ k`:
//! no step solves against the two nearly parallel directions `D(u)` and `D(w)` near the
//! diagonal. With `n = d × e` (a nonzero component is the certified minor),
//! `m n = a × d`, `l n = a × d + δ a × e`, `k n = -a × e`, and the remaining equation is
//! `G = det[a, d, e] = 0`. `G` is symmetric in `u` and `w`, and on the diagonal it is the
//! torsal function `det[A', D, D']`.
//!
//! Each divided difference is enclosed three ways and the enclosures intersected: by its
//! quotient where the boxes are apart, by the mean value (`A[u, w]` in the hull of `A'` over
//! `[u, w]`, `A[u, u, w]` in half the hull of `A''`), and inside one knot span by Taylor at
//! `u` (`A'(u) + δ A[u, u, w]`). The last keeps the sign of `G` near the diagonal, where
//! the quotient loses its digits as `δ` shrinks. `G` is also enclosed in its mean-value form
//! about the box's centre, with `G_u` and `G_w` over the box: near the diagonal, where `G`
//! keeps the torsal function's sign, that form excludes 0 where the direct one does not.
//!
//! The pieces are the knot spans of positive length, by knot index. A box owns the pieces it
//! meets in a positive length (a point at a knot owns both): every reading is its owning
//! piece's polynomial (one-sided at a knot), the Taylor term only where one piece holds both
//! stations, read on that piece at both ends and over the hull, and where a box owns a run
//! of pieces every piece's reading is joined and no second divided difference is taken
//! across a break. Two enclosures of one quantity that turn out disjoint fail the whole
//! certificate ([`RuledError::Inconsistent`]); neither is kept.
//!
//! # The cover (condition 2)
//!
//! The triangle `u <= w` is cut into boxes (squares on the diagonal, whose part below it is
//! dropped), from one square over the whole domain, cut at the knots while a box owns a run
//! of pieces (so the work is charged to the budget as it is made, and a run whose sheets
//! are apart goes in one box). A box is empty where the sheets over its two stations have
//! disjoint bounding boxes, where `G` excludes 0 or where a meet's fraction cannot be in
//! `[0, 1]` (`m n_i = (a × d)_i` with `m` in `[0, 1]` needs `(a × d)_i` in the hull of 0 and
//! `n_i`; so for `l`). A box is regular where `G_u` or `G_w` excludes 0 and each edge is
//! either free of zeros or monotone along itself: its zeros are then one arc, a graph, from
//! one edge crossing to another, the crossings read from the signs at the corners (turns
//! switch the parameter by themselves: a box past a turn of `w(u)` is a graph in `u`). An
//! arc whose fractions stay in `[0, 1]` over its box is in range; one whose fractions reach a
//! bound ends there, at a rail meeting the sheet, proved by Krawczyk's test and counted
//! against the in-range and out-of-range crossings of the box. An arc reaching the diagonal
//! ends at a pinch, one reaching the first or last ruling at a station end. The crossings
//! are joined through the points every box puts on each line, so each arc is a chain of
//! boxes from end to end, or a loop. A box that reaches the float floor without one of these
//! is [`Unresolved`] by name, never a guess.
//!
//! # Pinches (condition 3)
//!
//! A diagonal crossing is a candidate. It ends the branch only once the rank loss
//! `A' + l D' + k D = 0` is proved unique in the box with `l` in `[0, 1]`, and the
//! cross-cap test `det[D, D', S_uu + 2 k D'] != 0` (with `S_uu = A'' + l D''`) holds over the
//! proved box: the Jacobian of the rank-loss system has that determinant. The system is
//! linear in `(k, l)`, so Krawczyk's test proves the torsal function's root in `u` alone (a
//! box of fractions has no width where they are constant), and `D x D'` nonzero gives the
//! one `(k, l)` by Cramer.
//!
//! # Triple points (condition 4)
//!
//! The ordered cube of stations `u1 <= u2 <= u3` is cut into boxes (from one cube, at the
//! knots first, as the cover); a box is dropped where
//! one of its three pairs is proved not to meet in range (`G` zero-free, or the fractions
//! out), or where a ruling's fractions from its two pairs are disjoint. The six unknowns
//! `(u1, u2, k, m, u3, k2)` of the pair meets `A[u1, u2] + k D(u1) + m D[u1, u2] = 0` and
//! `A[u2, u3] + k2 D(u2) + l3 D[u2, u3] = 0` (with `l3 = m + (u3 - u2) k2`, so both put
//! their point at fraction `m` on ruling `u2`) are linear in the three fractions. With
//! `D x D[u, w]` nonzero they are eliminated by Cramer, and the system is the three
//! stations' `G(u1, u2) = G(u2, u3) = m(u1, u2) - l(u2, u3) = 0`: the six-unknown Jacobian
//! is regular exactly where this one is, so Krawczyk's test on the stations proves the
//! root and its transversality, and a fraction constant along an arc (a box of no width)
//! never stalls the test. Without the third equation, three pair meets would also hold
//! for rulings in one plane, which meet in pairs at three points. The proved root must
//! have strictly ordered stations and fractions in `[0, 1]`. A box is also dropped where
//! ruling `u1` (or `u3`) cannot meet the other two rulings at different stations (`G_w`,
//! or `G_u`, zero-free between them): about a pinch, `u1 = u2 = u3` solves the system.
//! Each triple point names the three arcs through its pairs: each pair's root box must meet
//! the boxes of exactly one arc and no undecided box, else the point is [`Unresolved`].
//!
//! The test proves isolated, transversal triple points only. Where three sheets cross along
//! a whole line (every ruling through one line `L`, three rulings through each of its
//! points: `A = (u, 0, 0)`, `B = (-u, 1, u^3 - 3u)` puts every meet at `x = 0`, `l = m =
//! 1/2`, and `u^3 - 3u = c` has three roots for each `|c| < 2`), the third equation holds
//! along the whole curve `G(u1, u2) = G(u2, u3) = 0`, the Jacobian is singular there, and
//! no box along it is proved or dropped: the search cuts along the line to the float floor
//! and the [`Budget`] runs out (row `PF5603`). The cover and its arcs are not affected.
//!
//! No step samples, retries or compares against a tolerance: every decision is an interval
//! sign or Krawczyk's inclusion, and the only limit is the float floor and the [`Budget`].

use std::collections::HashMap;
use std::sync::OnceLock;

use scx_algo::krawczyk::{Invert, contraction, k_operator};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::interval::{Ivl, cmax, cmin};
use scx_num::interval_box;
use scx_num::jet::norm;
use scx_nurbs::{Approach, NurbsCurve, NurbsError};

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis};

/// A point or vector of intervals.
type V3 = [Ivl; 3];

/// Why a surface has no double curve here.
#[derive(Debug, Clone, PartialEq)]
pub enum RuledError {
    /// The surface is not of degree 1 in `v` with no interior `v` knot.
    NotRuled {
        /// The degree in `v`.
        degree: usize,
        /// The distinct `v` knots.
        knots: usize,
    },
    /// A weight is not positive, so a rail's denominator is not bounded away from 0.
    Weight {
        /// The least weight.
        least: f64,
    },
    /// A rail could not be read.
    Rail(NurbsSurfaceError),
    /// A rail's knot span could not be found.
    Knots(NurbsError),
    /// Two enclosures of one quantity were disjoint in this box: a failed certificate
    /// (rounding the enclosures did not cover), never a result.
    Inconsistent {
        /// The box.
        at: PairBox,
    },
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

impl std::fmt::Display for RuledError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotRuled { degree, knots } => write!(
                f,
                "not a ruled net: degree {degree} in v with {knots} distinct v knots"
            ),
            Self::Weight { least } => write!(f, "a weight is not positive ({least})"),
            Self::Rail(e) => write!(f, "rail: {e}"),
            Self::Knots(e) => write!(f, "rail knots: {e}"),
            Self::Inconsistent { at } => write!(
                f,
                "two enclosures of one quantity disjoint at u [{}, {}], w [{}, {}]",
                at.u.lo, at.u.hi, at.w.lo, at.w.hi
            ),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for RuledError {}

impl From<Exhausted> for RuledError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for RuledError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// A box of the ordered triangle: stations `u` and `w`, `u <= w`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairBox {
    /// The first ruling's station.
    pub u: Ivl,
    /// The second ruling's station.
    pub w: Ivl,
}

/// One box of an arc: the stations and the enclosures of the two fractions there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcPiece {
    /// The box.
    pub at: PairBox,
    /// The fraction along ruling `u` (`l`).
    pub l: Ivl,
    /// The fraction along ruling `w` (`m`).
    pub m: Ivl,
    /// `k = (m - l) / (w - u)`.
    pub k: Ivl,
}

/// Where an arc ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArcEnd {
    /// At the event of this index.
    Event(usize),
    /// At a crossing no neighbour box continues (an [`Unresolved`] box is there).
    Open,
}

/// A connected piece of the double curve's preimage pairs, both preimages kept.
#[derive(Debug, Clone, PartialEq)]
pub struct Arc {
    /// The boxes in order along the arc.
    pub pieces: Vec<ArcPiece>,
    /// The two ends; `None` for a loop.
    pub ends: Option<[ArcEnd; 2]>,
    /// The triple points on it (indices into [`DoubleCurve::triples`]).
    pub triples: Vec<usize>,
}

/// A fraction bound a rail meet reaches.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bound {
    /// `l` (ruling `u`) at 0 or 1.
    First(u8),
    /// `m` (ruling `w`) at 0 or 1.
    Second(u8),
}

/// A rail meeting the sheet, proved unique in its box: the arc's fraction reaches its bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailMeet {
    /// Which fraction is at which bound.
    pub bound: Bound,
    /// The proved stations.
    pub at: PairBox,
    /// The other fraction there.
    pub fraction: Ivl,
}

impl RailMeet {
    /// Whether this rail hit lies on the finite sheet, from the other fraction's certified
    /// range: `Some(true)` with it inside `[0, 1]`, `Some(false)` with it outside, `None`
    /// where the enclosure holds a bound.
    #[must_use]
    pub fn on_sheet(&self) -> Option<bool> {
        let unit = Ivl::new(0.0, 1.0);
        if within(self.fraction, unit) {
            Some(true)
        } else if disjoint(self.fraction, unit) {
            Some(false)
        } else {
            None
        }
    }
}

/// An end of an arc.
#[derive(Debug, Clone, PartialEq)]
pub enum Event {
    /// A pinch: the rank loss `A' + l D' + k D = 0`, unique in its box, `l` in `[0, 1]`, the
    /// cross-cap determinant away from 0.
    Pinch {
        /// The station.
        u: Ivl,
        /// The fraction.
        l: Ivl,
        /// The kernel's `k`.
        k: Ivl,
        /// `det[D, D', S_uu + 2 k D']` over the proved box.
        cross_cap: Ivl,
    },
    /// The arc reaches the first (`u` at the domain's start) or last (`w` at its end) ruling.
    StationEnd {
        /// The crossing.
        at: PairBox,
    },
    /// The arc leaves `[0, 1]` in a fraction: each bound reached in the box, proved.
    ///
    /// Where both fractions reach a bound in one box (a joint event) the event certifies
    /// incidence at the arc's end, but only one of the rail hits need lie on the finite
    /// sheet: a trim takes the physical exit from [`Event::exit`], never from the order of
    /// `meets` and never by snapping the hits together.
    RailMeets {
        /// The box.
        at: PairBox,
        /// The proved meets.
        meets: Vec<RailMeet>,
    },
}

impl Event {
    /// For [`Event::RailMeets`], the one meet whose other fraction is certified inside
    /// `[0, 1]` while every other meet's is certified outside: the arc's physical exit.
    /// `None` for other events and where that is not certified (an ambiguous event stays
    /// boxed until a trim can certify the contact it needs).
    #[must_use]
    pub fn exit(&self) -> Option<&RailMeet> {
        let Self::RailMeets { meets, .. } = self else {
            return None;
        };
        let mut exit = None;
        for m in meets {
            match m.on_sheet()? {
                true if exit.is_none() => exit = Some(m),
                true => return None,
                false => {}
            }
        }
        exit
    }
}

/// Why a box of the cover could not be decided at the float floor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    /// A ruling of zero length can be in the box.
    DegenerateRuling,
    /// The rulings can be parallel (`D(u) × D[u, w]` holds 0) and apart.
    ParallelRulings,
    /// The rulings can coincide (parallel and the line between them along them).
    CoincidentRulings,
    /// Neither partial of `G` excludes 0, or an edge is neither free of zeros nor monotone.
    NotRegular,
    /// A zero of `G` at a corner or a point between two boxes.
    OnCorner,
    /// A diagonal crossing whose pinch is not proved.
    Pinch,
    /// Fraction bounds reached in the box and not proved.
    Fractions,
    /// A triple-point candidate neither proved nor excluded.
    Triple,
}

/// A box left undecided, by name.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unresolved {
    /// The box (for [`Reason::Triple`], the stations `u1`, `u3`).
    pub at: PairBox,
    /// Why.
    pub reason: Reason,
}

/// A triple point: three rulings `u1 < u2 < u3` through one point, transversal.
#[derive(Debug, Clone, PartialEq)]
pub struct TriplePoint {
    /// The stations.
    pub u: [Ivl; 3],
    /// The fractions along them.
    pub l: [Ivl; 3],
    /// The point.
    pub point: V3,
    /// The determinant of the three unit normals there.
    pub normals: Ivl,
    /// The arcs of the pairs `(u1, u2)`, `(u1, u3)`, `(u2, u3)`; two or three may be one
    /// arc, which then passes the point more than once (the pairs' stations are in `u`).
    pub arcs: [usize; 3],
}

/// The double curve of a ruled sheet over its whole ordered parameter triangle.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DoubleCurve {
    /// The arcs of in-range meets.
    pub arcs: Vec<Arc>,
    /// Their ends.
    pub events: Vec<Event>,
    /// The triple points.
    pub triples: Vec<TriplePoint>,
    /// The boxes left undecided at the float floor; empty where the cover is complete.
    pub unresolved: Vec<Unresolved>,
}

impl DoubleCurve {
    /// Every box of the triangle decided.
    pub fn is_complete(&self) -> bool {
        self.unresolved.is_empty()
    }
}

/// The double curve of `surface`, a net of degree 1 in `v` (module docs).
///
/// Each box of the cover charges one unit of `budget`.
///
/// # Errors
///
/// [`RuledError`]: not a ruled net, a weight not positive, a rail unread, the budget spent,
/// or `stop` set.
pub fn double_curve(
    surface: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<DoubleCurve, RuledError> {
    // a set stop is seen before any setup (t2 1218zz40)
    stop.check()?;
    let rails = Rails::of(surface, budget, stop)?;
    trace(&rails, budget, stop)
}

/// [`double_curve`] on its rails: the cover, then the triple points on its arcs.
fn trace(rails: &Rails, budget: &mut Budget, stop: &Stop) -> Result<DoubleCurve, RuledError> {
    let mut curve = arcs(rails, budget, stop)?;
    triples(rails, &mut curve, budget, stop)?;
    rails.check()?;
    Ok(curve)
}

/// The cover and its stitched arcs (conditions 2 and 3), before the triple points.
fn arcs(rails: &Rails, budget: &mut Budget, stop: &Stop) -> Result<DoubleCurve, RuledError> {
    let mut cover = Cover {
        rails,
        points: HashMap::new(),
        leaves: Vec::new(),
        events: Vec::new(),
        unresolved: Vec::new(),
    };
    // one square over the whole domain, cut at the knots first (a run of pieces whose
    // sheets are apart is dropped whole), so no box is made before the budget pays for it
    let dom = Ivl::new(rails.lo, rails.hi);
    let mut todo = vec![Cell {
        u: dom,
        w: dom,
        diag: true,
        why: Reason::NotRegular,
    }];
    while let Some(cell) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        let split = cover.classify(&cell);
        rails.check()?;
        match split {
            Split::Done(leaf) => cover.leaves.push((cell, Some(leaf))),
            Split::Empty => cover.leaves.push((cell, None)),
            Split::Again(why) => {
                let enc = rails.enclose(cell.u, cell.w);
                // the cut whose new corners all have a sign: a corner within the rounding
                // of `G` of the arc would stay undecided in every box that shares it
                let mut kids = cell.children(why, &enc, rails, 0.5);
                for f in CUTS {
                    let signed = |k: &Vec<Cell>, cover: &mut Cover| {
                        k.iter().all(|c| {
                            c.sides()
                                .iter()
                                .flat_map(|s| c.corners(*s))
                                .all(|p| cover.sign_at(p).is_some())
                        })
                    };
                    match &kids {
                        Some(k) if !signed(k, &mut cover) => {
                            if let Some(next) = cell.children(why, &enc, rails, f)
                                && signed(&next, &mut cover)
                            {
                                kids = Some(next);
                                break;
                            }
                        }
                        _ => break,
                    }
                }
                if let Some(children) = kids {
                    todo.extend(children);
                } else {
                    let reason = cover.floor_reason(&cell, why);
                    cover.unresolved.push(Unresolved {
                        at: cell.at(),
                        reason,
                    });
                    cover.leaves.push((cell, None));
                }
            }
        }
    }
    let curve = cover.stitch();
    rails.check()?;
    Ok(curve)
}

/// One knot span of the rails, by its knot index.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Piece {
    span: usize,
    lo: f64,
    hi: f64,
}

/// A rail point with its first two derivatives.
type Jet3 = [V3; 3];

/// The two rails, `A` and `B`, on one knot vector.
struct Rails {
    a: NurbsCurve<3>,
    b: NurbsCurve<3>,
    pieces: Vec<Piece>,
    /// Each piece's jet over the whole piece, for the boxes over runs of pieces, in a
    /// segment tree (leaf `i` at `n + i`, node `k` the hull of `2k` and `2k + 1`): a run
    /// reads `O(log n)` hulls, so a box's work does not grow with the run (t2 1218zz40).
    whole: Vec<Jet>,
    /// Each piece's Taylor coefficients about its centre where the rails are polynomial
    /// (index parallel to `pieces`).
    polys: Vec<Option<Poly>>,
    lo: f64,
    hi: f64,
    /// The first box where two enclosures of one quantity were disjoint: the certificate
    /// failed there ([`RuledError::Inconsistent`]).
    clash: OnceLock<PairBox>,
    /// The pieces `holder` and `torsal` examined, for the work-count regression.
    #[cfg(test)]
    visits: std::sync::atomic::AtomicU64,
}

/// `A` and `D = B - A` with their first two derivatives at a station, and `B`.
#[derive(Clone, Copy)]
struct Jet {
    a: Jet3,
    d: Jet3,
    b: V3,
}

/// Whether a rail is polynomial on every piece below [`POLY`]: no weights, or all equal
/// (one scan a rail).
fn polynomial(c: &NurbsCurve<3>) -> bool {
    let w = c.weights().unwrap_or(&[]);
    w.first().is_none_or(|&w0| w.iter().all(|&x| x == w0)) && c.degree() < POLY
}

/// The cuts tried after the midpoint when a new corner has no sign (fractions of a box).
const CUTS: [f64; 4] = [0.375, 0.625, 0.4375, 0.5625];

/// The number of Taylor coefficients kept for a polynomial piece (degree below it).
const POLY: usize = 8;

/// A polynomial piece of both rails in Taylor form about `c`.
#[derive(Clone, Copy)]
struct Poly {
    c: f64,
    a: [V3; POLY],
    d: [V3; POLY],
    b: [V3; POLY],
}

impl Poly {
    /// The jet over `t` by Horner's rule in `s = t - c`: each reading's width shrinks with
    /// the box, where the interval basis form's derivatives do not.
    fn jet(&self, t: Ivl) -> Jet {
        let s = t - Ivl::from(self.c);
        let horner = |coef: &[V3; POLY]| -> Jet3 {
            let zero = [Ivl::from(0.0); 3];
            let (mut f0, mut f1, mut f2) = (zero, zero, zero);
            for (k, c) in coef.iter().enumerate().rev() {
                let kf = k as f64;
                f0 = add(scale(s, f0), *c);
                if k >= 1 {
                    f1 = add(scale(s, f1), scale(Ivl::from(kf), *c));
                }
                if k >= 2 {
                    f2 = add(scale(s, f2), scale(Ivl::from(kf * (kf - 1.0)), *c));
                }
            }
            [f0, f1, f2]
        };
        Jet {
            a: horner(&self.a),
            d: horner(&self.d),
            b: horner(&self.b)[0],
        }
    }
}

impl Jet {
    fn hull(self, o: Self) -> Self {
        let h3 = |x: V3, y: V3| -> V3 {
            let [x0, x1, x2] = x;
            let [y0, y1, y2] = y;
            [x0.hull(y0), x1.hull(y1), x2.hull(y2)]
        };
        let j3 = |x: Jet3, y: Jet3| -> Jet3 {
            let [x0, x1, x2] = x;
            let [y0, y1, y2] = y;
            [h3(x0, y0), h3(x1, y1), h3(x2, y2)]
        };
        Self {
            a: j3(self.a, o.a),
            d: j3(self.d, o.d),
            b: h3(self.b, o.b),
        }
    }
}

/// The divided-difference system over a box (module docs).
#[derive(Clone, Copy)]
struct Enc {
    at: PairBox,
    /// The sheets over `u` and over `w` have disjoint bounding boxes: no meet.
    far: bool,
    a: V3,
    a_u: V3,
    a_w: V3,
    d: V3,
    d_u: V3,
    e: V3,
    e_u: V3,
    e_w: V3,
    delta: Ivl,
    g: Ivl,
    g_u: Ivl,
    g_w: Ivl,
}

impl Rails {
    /// The rails and their piece tables. Each piece charges the budget for its two rails'
    /// readings before they are made (`ceil((p + 1)^2 / 16)` units a rail at degree `p`,
    /// scx-num `budget.rs`'s piece enclosure, PF2125) and polls `stop`, so filling the
    /// tables stops within one piece; whether the rails are polynomial is decided once a
    /// rail. The rail extraction, the weight scan and the tree's bottom-up build are linear
    /// passes outside that loop, not polled.
    fn of(surface: &NurbsSurface<3>, budget: &mut Budget, stop: &Stop) -> Result<Self, RuledError> {
        let kv = surface.knot_vector(ParamAxis::V);
        let knots = kv.breakpoints().count();
        if kv.degree() != 1 || knots != 2 {
            return Err(RuledError::NotRuled {
                degree: kv.degree(),
                knots,
            });
        }
        if let Some(w) = surface.weights() {
            let least = w.points().iter().copied().fold(f64::INFINITY, f64::min);
            if least.is_nan() || least <= 0.0 {
                return Err(RuledError::Weight { least });
            }
        }
        let (v0, v1) = kv.ends();
        let a = surface.iso(ParamAxis::V, v0).map_err(RuledError::Rail)?;
        let b = surface.iso(ParamAxis::V, v1).map_err(RuledError::Rail)?;
        let ku = a.knot_vector();
        let p = ku.degree();
        // every span of positive length by its knot index (t2 1218zw): a span one float wide
        // is a piece of its own, which a lookup at its midpoint would round onto a neighbour
        let pieces = ku
            .knots()
            .windows(2)
            .enumerate()
            .skip(p)
            .take(ku.point_count().saturating_sub(p))
            .filter_map(|(span, k)| match *k {
                [lo, hi] if lo < hi => Some(Piece { span, lo, hi }),
                _ => None,
            })
            .collect();
        let (lo, hi) = ku.ends();
        let mut rails = Self {
            a,
            b,
            pieces,
            whole: Vec::new(),
            polys: Vec::new(),
            lo,
            hi,
            clash: OnceLock::new(),
            #[cfg(test)]
            visits: std::sync::atomic::AtomicU64::new(0),
        };
        let unit = (p as u64 + 1).pow(2).div_ceil(16);
        let poly = polynomial(&rails.a) && polynomial(&rails.b);
        let n = rails.pieces.len();
        let mut whole = Vec::with_capacity(n);
        for i in 0..n {
            let Some(&pc) = rails.pieces.get(i) else {
                break;
            };
            stop.check()?;
            budget.charge(2 * unit)?;
            let tp = if poly { rails.poly(pc) } else { None };
            rails.polys.push(tp);
            // read after its Taylor form is in place (`jet_on` uses it)
            whole.push(rails.jet_on(Some(pc), Ivl::new(pc.lo, pc.hi)));
        }
        // the segment tree's inner nodes, bottom up (`n - 1` hulls)
        let mut tree = whole.clone();
        tree.extend(whole);
        for k in (1..n).rev() {
            if let (Some(&l), Some(&r)) = (tree.get(2 * k), tree.get(2 * k + 1))
                && let Some(slot) = tree.get_mut(k)
            {
                *slot = l.hull(r);
            }
        }
        rails.whole = tree;
        Ok(rails)
    }

    /// The hull of the whole-piece jets of pieces `lo..hi` (`lo < hi`), from the segment
    /// tree.
    fn whole_over(&self, lo: usize, hi: usize) -> Option<Jet> {
        let n = self.pieces.len();
        let (mut l, mut r) = (lo + n, hi + n);
        let mut acc: Option<Jet> = None;
        let mut join = |j: Option<&Jet>| {
            if let Some(&j) = j {
                acc = Some(acc.map_or(j, |a| a.hull(j)));
            }
        };
        while l < r {
            if l % 2 == 1 {
                join(self.whole.get(l));
                l += 1;
            }
            if r % 2 == 1 {
                r -= 1;
                join(self.whole.get(r));
            }
            l /= 2;
            r /= 2;
        }
        acc
    }

    /// The piece's Taylor coefficients about its centre, `f^(k)(c) / k!` enclosed from the
    /// piece's derivatives at the point `c`: exact for a polynomial piece (no weights, or
    /// all weights equal, [`polynomial`], decided once a rail) of degree below [`POLY`].
    fn poly(&self, pc: Piece) -> Option<Poly> {
        let poly_rail = |c: &NurbsCurve<3>| -> Option<[V3; POLY]> {
            let mid = Ivl::from(0.5 * (pc.lo + pc.hi));
            let (p, d) = c.jet_on_piece::<Ivl, { POLY - 1 }>(pc.span, mid)?;
            let mut out = [[Ivl::from(0.0); 3]; POLY];
            let mut fact = 1.0;
            for (k, slot) in out.iter_mut().enumerate() {
                if k > 0 {
                    fact *= k as f64;
                }
                let v = if k == 0 { p } else { *d.get(k - 1)? };
                *slot = div(v, Ivl::from(fact));
            }
            Some(out)
        };
        let a = poly_rail(&self.a)?;
        let b = poly_rail(&self.b)?;
        let mut d = a;
        for ((d, a), b) in d.iter_mut().zip(&a).zip(&b) {
            *d = sub(*b, *a);
        }
        Some(Poly {
            c: 0.5 * (pc.lo + pc.hi),
            a,
            d,
            b,
        })
    }

    /// [`RuledError::Inconsistent`] once a clash is recorded.
    fn check(&self) -> Result<(), RuledError> {
        match self.clash.get() {
            Some(&at) => Err(RuledError::Inconsistent { at }),
            None => Ok(()),
        }
    }

    /// The pieces that own `t`: those it meets in a positive length, or for a point the
    /// pieces holding it (both at a knot).
    fn owners(&self, t: Ivl) -> &[Piece] {
        let (i, j) = if t.lo < t.hi {
            (
                self.pieces.partition_point(|p| p.hi <= t.lo),
                self.pieces.partition_point(|p| p.lo < t.hi),
            )
        } else {
            (
                self.pieces.partition_point(|p| p.hi < t.lo),
                self.pieces.partition_point(|p| p.lo <= t.hi),
            )
        };
        self.pieces.get(i..j.max(i)).unwrap_or(&[])
    }

    #[cfg(test)]
    fn visit(&self) {
        self.visits
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }

    #[cfg(not(test))]
    #[allow(clippy::unused_self)]
    const fn visit(&self) {}

    /// The one piece holding all of `t`, if any.
    /// A box of positive width owning several pieces has none: `None` at once, with no
    /// scan of the run (t2 1218zz46); a point at a knot keeps the first piece holding it.
    fn holder(&self, t: Ivl) -> Option<Piece> {
        match self.owners(t) {
            [_, _, ..] if t.lo < t.hi => None,
            ps => ps.iter().copied().find(|p| {
                self.visit();
                p.lo <= t.lo && t.hi <= p.hi
            }),
        }
    }

    /// `t` halved: at the middle knot where it owns several pieces, else at its midpoint;
    /// `None` at the float floor.
    fn halves(&self, t: Ivl) -> Option<[Ivl; 2]> {
        self.halves_at(t, 0.5)
    }

    /// [`Rails::halves`] with a box inside one piece cut at the fraction `f` of its width.
    fn halves_at(&self, t: Ivl, f: f64) -> Option<[Ivl; 2]> {
        let c = match self.owners(t) {
            ps @ [_, _, ..] => ps.get(ps.len() / 2).map_or_else(|| t.mid(), |p| p.lo),
            _ if f == 0.5 => t.mid(),
            _ => t.lo + f * (t.hi - t.lo),
        };
        (t.lo < c && c < t.hi).then(|| [Ivl::new(t.lo, c), Ivl::new(c, t.hi)])
    }

    /// `a` and `b`, two enclosures of one quantity, intersected; where they are disjoint the
    /// certificate has failed at `at` (t2 1218zw): recorded, and `a` returned.
    fn meet(&self, a: Ivl, b: Ivl, at: PairBox) -> Ivl {
        meet_opt(a, b).unwrap_or_else(|| {
            // the first clash is kept
            self.clash.set(at).ok();
            a
        })
    }

    fn meet3(&self, a: V3, b: V3, at: PairBox) -> V3 {
        let [a0, a1, a2] = a;
        let [b0, b1, b2] = b;
        [
            self.meet(a0, b0, at),
            self.meet(a1, b1, at),
            self.meet(a2, b2, at),
        ]
    }

    /// `A`, `D` and their derivatives over `t` on its owning piece; where `t` owns several
    /// (a point at a knot, or a run of pieces) every piece's one-sided reading, joined.
    fn jet(&self, t: Ivl) -> Jet {
        match self.owners(t) {
            [p] => self.jet_on(Some(*p), t),
            ps @ [_, _] if t.lo == t.hi => ps
                .iter()
                .map(|p| self.jet_on(Some(*p), t))
                .reduce(Jet::hull)
                .unwrap_or_else(|| self.jet_on(None, t)),
            [] => self.jet_on(None, t),
            // a run: the end pieces read over their parts of `t`, the pieces between whole
            // (from the segment tree; hulls are exact, so the order of joining is free)
            ps => {
                let first = self.pieces.partition_point(|p| p.hi <= t.lo);
                let (mut lo, mut hi) = (first, first + ps.len());
                let mut acc: Option<Jet> = None;
                if let Some(p) = ps.first()
                    && p.lo < t.lo
                {
                    acc = Some(self.jet_on(Some(*p), Ivl::new(t.lo, cmin(t.hi, p.hi))));
                    lo += 1;
                }
                if let Some(p) = ps.last()
                    && t.hi < p.hi
                    && lo < hi
                {
                    let j = self.jet_on(Some(*p), Ivl::new(cmax(t.lo, p.lo), t.hi));
                    acc = Some(acc.map_or(j, |a| a.hull(j)));
                    hi -= 1;
                }
                if lo < hi
                    && let Some(j) = self.whole_over(lo, hi)
                {
                    acc = Some(acc.map_or(j, |a| a.hull(j)));
                }
                acc.unwrap_or_else(|| self.jet_on(None, t))
            }
        }
    }

    fn jet_on(&self, piece: Option<Piece>, t: Ivl) -> Jet {
        let Some(pc) = piece else {
            let read = |c: &NurbsCurve<3>| -> Jet3 {
                let (p, [d1, d2]) = c.jet_over::<Ivl, 2>(t, Approach::Above);
                [p, d1, d2]
            };
            let (a, b) = (read(&self.a), read(&self.b));
            let [a0, a1, a2] = a;
            let [b0, b1, b2] = b;
            return Jet {
                a,
                d: [sub(b0, a0), sub(b1, a1), sub(b2, a2)],
                b: b0,
            };
        };
        let index = self.pieces.partition_point(|p| p.lo < pc.lo);
        if t.lo < t.hi
            && let Some(Some(poly)) = self.polys.get(index)
        {
            return poly.jet(t);
        }
        if t.lo <= pc.lo && pc.hi <= t.hi {
            // `jet_on_piece` over a whole span reads unbounded on the toilet nets (a basis
            // reading over the span's two ends): its two halves are read and joined
            let c = 0.5 * (pc.lo + pc.hi);
            if pc.lo < c && c < pc.hi {
                return self
                    .jet_on(piece, Ivl::new(t.lo, c))
                    .hull(self.jet_on(piece, Ivl::new(c, t.hi)));
            }
        }
        // the piece's polynomial to order 3 over `t` (the basis form)
        let whole = ([Ivl::whole(); 3], [[Ivl::whole(); 3]; 3]);
        let read = |c: &NurbsCurve<3>, x: Ivl| -> [V3; 4] {
            let (p, [d1, d2, d3]) = c.jet_on_piece::<Ivl, 3>(pc.span, x).unwrap_or(whole);
            [p, d1, d2, d3]
        };
        let dif = |x: [V3; 4], y: [V3; 4]| -> [V3; 4] {
            let [x0, x1, x2, x3] = x;
            let [y0, y1, y2, y3] = y;
            [sub(y0, x0), sub(y1, x1), sub(y2, x2), sub(y3, x3)]
        };
        let (ra, rb) = (read(&self.a, t), read(&self.b, t));
        let rd = dif(ra, rb);
        if t.lo == t.hi {
            let [a0, a1, a2, _] = ra;
            let [d0, d1, d2, _] = rd;
            return Jet {
                a: [a0, a1, a2],
                d: [d0, d1, d2],
                b: rb[0],
            };
        }
        // perf: the centred form about the centre `c` (with `s = t - c`: the value
        // `f(c) + s f'(c) + s^2 / 2 f''(t)`, the first derivative `f'(c) + s f''(t)`, the
        // second `f''(c) + s f'''(t)`) met with the basis form, which alone narrows only
        // slowly as a box shrinks inside a long span
        let at = PairBox { u: t, w: t };
        let mid = Ivl::from(t.mid());
        let (ca, cb) = (read(&self.a, mid), read(&self.b, mid));
        let cd = dif(ca, cb);
        let s = t - mid;
        let half = Ivl::from(0.5) * s * s;
        let centred = |c: [V3; 4], r: [V3; 4]| -> Jet3 {
            let [c0, c1, c2, _] = c;
            let [r0, r1, r2, r3] = r;
            [
                self.meet3(r0, add(add(c0, scale(s, c1)), scale(half, r2)), at),
                self.meet3(r1, add(c1, scale(s, r2)), at),
                self.meet3(r2, add(c2, scale(s, r3)), at),
            ]
        };
        let b = centred(cb, rb);
        Jet {
            a: centred(ca, ra),
            d: centred(cd, rd),
            b: b[0],
        }
    }

    /// The divided-difference system over `u x w` (`u <= w` where they meet), with `G`
    /// also in its mean-value form about the box's centre (`G_u`, `G_w` over the box): on a
    /// box near the diagonal where `G` keeps the torsal function's sign, the direct
    /// enclosure holds 0 and this one does not.
    fn enclose(&self, u: Ivl, w: Ivl) -> Enc {
        let hold = self.holder(u.hull(w));
        let mut e = self.enclose_on(u, w, hold);
        if (u.lo < u.hi || w.lo < w.hi) && !e.far {
            let (uc, wc) = (u.mid(), w.mid());
            let gc = self.enclose_on(Ivl::from(uc), Ivl::from(wc), hold).g;
            let mv = gc + e.g_u * (u - Ivl::from(uc)) + e.g_w * (w - Ivl::from(wc));
            e.g = self.meet(e.g, mv, e.at);
        }
        e
    }

    /// [`Rails::enclose`] without the mean-value form. Where one piece `hold` holds both
    /// stations, every reading is that piece's (t2 1218zw: the Taylor term needs the same
    /// piece at both ends and over the hull); else each station's own owners, and the hull
    /// joins every piece it meets, with no second divided difference across a break.
    fn enclose_on(&self, u: Ivl, w: Ivl, hold: Option<Piece>) -> Enc {
        let at = PairBox { u, w };
        let h = u.hull(w);
        let (ju, jw, jh) = match hold {
            Some(p) => (
                self.jet_on(Some(p), u),
                self.jet_on(Some(p), w),
                self.jet_on(Some(p), h),
            ),
            None => (self.jet(u), self.jet(w), self.jet(h)),
        };
        let smooth = hold.is_some();
        let sep = w.lo > u.hi;
        // `δ = w - u`; on an ordered box straddling the diagonal only its part above it
        let delta = if sep || !(u.lo <= w.lo && u.hi <= w.hi) {
            w - u
        } else {
            Ivl::new(0.0, cmax(0.0, (w - u).hi))
        };
        let divided = |fu: &Jet3, fw: &Jet3, fh: &Jet3| -> (V3, V3, V3) {
            let [_, h1, h2] = *fh;
            let mut x = h1;
            let mut xu = if smooth {
                scale(Ivl::from(0.5), h2)
            } else {
                [Ivl::whole(); 3]
            };
            let mut xw = xu;
            if smooth {
                // Taylor at `u` with the mean-value remainder: `f'(u) + δ/2 f''(ξ)`, sharp
                // where `δ` is small and the quotient loses its digits
                x = self.meet3(x, add(fu[1], scale(w - u, xu)), at);
            }
            if sep {
                x = self.meet3(x, div(sub(fw[0], fu[0]), delta), at);
                xu = self.meet3(xu, div(sub(x, fu[1]), delta), at);
                xw = self.meet3(xw, div(sub(fw[1], x), delta), at);
            }
            (x, xu, xw)
        };
        let (a, a_u, a_w) = divided(&ju.a, &jw.a, &jh.a);
        let (e, e_u, e_w) = divided(&ju.d, &jw.d, &jh.d);
        let [d, d_u, _] = ju.d;
        let g = det(a, d, e);
        let g_u = det(a_u, d, e) + det(a, d_u, e) + det(a, d, e_u);
        let g_w = det(a_w, d, e) + det(a, d, e_w);
        // a meet in range is a point of both sheets, so of both bounding boxes
        let sheet = |j: &Jet| -> V3 {
            let [a0, a1, a2] = j.a[0];
            let [b0, b1, b2] = j.b;
            [a0.hull(b0), a1.hull(b1), a2.hull(b2)]
        };
        let far = sheet(&ju)
            .iter()
            .zip(sheet(&jw))
            .any(|(p, q)| disjoint(*p, q));
        Enc {
            at,
            far,
            a,
            a_u,
            a_w,
            d,
            d_u,
            e,
            e_u,
            e_w,
            delta,
            g,
            g_u,
            g_w,
        }
    }

    /// The torsal function `det[A', D, D']` over `x` on each piece that holds it, joined.
    fn torsal(&self, x: Ivl) -> Ivl {
        let mut out: Option<Ivl> = None;
        // the owners only (a binary search, t2 1218zz46): a point at a knot reads both
        // one-sided pieces, a box over a run none (the joined jet below)
        let ps = match self.owners(x) {
            [_, _, ..] if x.lo < x.hi => &[][..],
            ps => ps,
        };
        for p in ps.iter().filter(|p| {
            self.visit();
            p.lo <= x.lo && x.hi <= p.hi
        }) {
            let j = self.jet_on(Some(*p), x);
            let t = det(j.a[1], j.d[0], j.d[1]);
            out = Some(out.map_or(t, |o| o.hull(t)));
        }
        out.unwrap_or_else(|| {
            let j = self.jet(x);
            det(j.a[1], j.d[0], j.d[1])
        })
    }
}

/// The fractions of a box's meets and whether none can be in `[0, 1]`.
struct Fractions {
    l: Ivl,
    m: Ivl,
    k: Ivl,
    out: bool,
}

impl Enc {
    fn fractions(&self) -> Fractions {
        let n = cross(self.d, self.e);
        let ad = cross(self.a, self.d);
        let ae = cross(self.a, self.e);
        let lnum = add(ad, scale(self.delta, ae));
        let (mut l, mut m, mut k) = (Ivl::whole(), Ivl::whole(), Ivl::whole());
        let mut out = false;
        for (((ni, adi), li), aei) in n.iter().zip(ad).zip(lnum).zip(ae) {
            if excludes_zero(*ni) {
                match (
                    meet_opt(m, adi / *ni),
                    meet_opt(l, li / *ni),
                    meet_opt(k, -aei / *ni),
                ) {
                    (Some(a), Some(b), Some(c)) => (m, l, k) = (a, b, c),
                    // at a meet every component gives the same fractions: components
                    // disjoint over the box prove no point of it a meet
                    _ => out = true,
                }
            }
            // `m n_i` with `m` in [0, 1] is in the hull of 0 and `n_i`
            let reach = Ivl::new(cmin(0.0, ni.lo), cmax(0.0, ni.hi));
            out |= disjoint(adi, reach) || disjoint(li, reach);
        }
        let unit = Ivl::new(0.0, 1.0);
        out |= disjoint(l, unit) || disjoint(m, unit);
        Fractions { l, m, k, out }
    }
}

/// A box of the cover.
#[derive(Debug, Clone, Copy)]
struct Cell {
    u: Ivl,
    w: Ivl,
    /// A square on the diagonal (`u == w`), its part below the diagonal dropped.
    diag: bool,
    /// Why its parent was split.
    why: Reason,
}

/// An edge of a cell, from corner `from` to corner `to`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    Left,
    Right,
    Bottom,
    Top,
    Diagonal,
}

impl Cell {
    fn at(&self) -> PairBox {
        PairBox {
            u: self.u,
            w: self.w,
        }
    }

    fn sides(&self) -> &'static [Side] {
        if self.diag {
            &[Side::Left, Side::Top, Side::Diagonal]
        } else {
            &[Side::Left, Side::Right, Side::Bottom, Side::Top]
        }
    }

    /// The corners of `side`, in order of its own parameter.
    fn corners(&self, side: Side) -> [(f64, f64); 2] {
        let (u, w) = (self.u, self.w);
        match side {
            Side::Left => [(u.lo, w.lo), (u.lo, w.hi)],
            Side::Right => [(u.hi, w.lo), (u.hi, w.hi)],
            Side::Bottom => [(u.lo, w.lo), (u.hi, w.lo)],
            Side::Top => [(u.lo, w.hi), (u.hi, w.hi)],
            Side::Diagonal => [(u.lo, u.lo), (u.hi, u.hi)],
        }
    }

    /// The children of a split, or `None` at the float floor. Off the diagonal a cell
    /// whose arc is a graph over one parameter (`G` monotone in the other) is cut across
    /// that parameter only: cutting along it would lay new sides close to the arc where it
    /// turns, sides whose sign no float evaluation decides.
    fn children(&self, why: Reason, enc: &Enc, rails: &Rails, f: f64) -> Option<Vec<Self>> {
        let halves = |x: Ivl| rails.halves_at(x, f);
        let cell = |u, w, diag| Self { u, w, diag, why };
        if self.diag {
            let [x0, x1] = halves(self.u)?;
            return Some(vec![
                cell(x0, x0, true),
                cell(x1, x1, true),
                cell(x0, x1, false),
            ]);
        }
        let (graph_u, graph_w) = (excludes_zero(enc.g_w), excludes_zero(enc.g_u));
        let wider_u = self.u.hi - self.u.lo >= self.w.hi - self.w.lo;
        let (run_u, run_w) = (
            rails.owners(self.u).len() > 1,
            rails.owners(self.w).len() > 1,
        );
        let (cut_u, cut_w) = match (graph_u, graph_w) {
            // a run of pieces is cut at its knots first
            _ if run_u || run_w => (run_u, run_w),
            // a regular box whose fraction ends or meets are not proved needs its readings
            // narrowed in both stations: cutting across its graph alone leaves the other
            // station's width (a box one float wide in `u` and 0.04 in `w` on the d 8.6
            // toilet net)
            _ if why == Reason::Fractions => (wider_u, !wider_u),
            (true, false) => (true, false),
            (false, true) => (false, true),
            (true, true) => (wider_u, !wider_u),
            (false, false) => (true, true),
        };
        let hu = halves(self.u).filter(|_| cut_u);
        let hw = halves(self.w).filter(|_| cut_w);
        let (hu, hw) = if hu.is_none() && hw.is_none() {
            (halves(self.u), halves(self.w))
        } else {
            (hu, hw)
        };
        match (hu, hw) {
            (Some(us), Some(ws)) => Some(
                us.iter()
                    .flat_map(|&u| ws.iter().map(move |&w| cell(u, w, false)))
                    .collect(),
            ),
            (Some(us), None) => Some(us.iter().map(|&u| cell(u, self.w, false)).collect()),
            (None, Some(ws)) => Some(ws.iter().map(|&w| cell(self.u, w, false)).collect()),
            (None, None) => None,
        }
    }
}

/// Where a cell's arc ends before stitching.
#[derive(Debug, Clone, Copy, PartialEq)]
enum End {
    /// A crossing on the line `u = c` (`vertical`) or `w = c`, between `lo` and `hi` of the
    /// other parameter.
    Cross {
        vertical: bool,
        c: f64,
        lo: f64,
        hi: f64,
    },
    Event(usize),
}

/// A decided cell's arc.
#[derive(Debug, Clone, Copy)]
struct Leaf {
    ends: [End; 2],
    piece: ArcPiece,
}

/// A cell's end before its event is numbered.
#[derive(Debug, Clone)]
enum Pending {
    Cross(End),
    Event(Event),
}

enum Split {
    Done(Leaf),
    Empty,
    Again(Reason),
}

/// The result of Krawczyk's test on a box.
enum Proof<const N: usize> {
    Root([Ivl; N]),
    None,
    Unknown,
    /// A proved root's box and `K` turned disjoint: a failed certificate.
    Clash,
}

/// A node of the arcs' graph: a crossing (line, segment), an event, or an end no
/// neighbour continues.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Node {
    Cross(bool, u64, u64, u64),
    Event(usize),
    Lost(usize),
}

struct Cover<'a> {
    rails: &'a Rails,
    points: HashMap<(u64, u64), Ivl>,
    leaves: Vec<(Cell, Option<Leaf>)>,
    events: Vec<Event>,
    unresolved: Vec<Unresolved>,
}

impl Cover<'_> {
    /// `G` at the point `(u, w)`, `u <= w`; on the diagonal the torsal function, joined over
    /// the pieces either side of a knot.
    fn g_at(&mut self, u: f64, w: f64) -> Ivl {
        let rails = self.rails;
        *self
            .points
            .entry((u.to_bits(), w.to_bits()))
            .or_insert_with(|| {
                if u == w {
                    rails.torsal(Ivl::from(u))
                } else {
                    rails.enclose(Ivl::from(u), Ivl::from(w)).g
                }
            })
    }

    /// The sign of `G` at a point, `None` where its enclosure holds 0.
    fn sign_at(&mut self, (u, w): (f64, f64)) -> Option<bool> {
        let g = self.g_at(u, w);
        excludes_zero(g).then_some(g.lo > 0.0)
    }

    /// `G` over a side: zero-free (`Some(false)`), monotone (`Some(true)`) or neither.
    fn side_kind(&self, cell: &Cell, side: Side, enc: &Enc) -> Option<bool> {
        let along = match side {
            Side::Left | Side::Right => enc.g_w,
            Side::Bottom | Side::Top => enc.g_u,
            Side::Diagonal => enc.g_u + enc.g_w,
        };
        if excludes_zero(along) {
            return Some(true);
        }
        let on = |u: Ivl, w: Ivl, vertical: bool| {
            let e = self.rails.enclose(u, w);
            (e.g, if vertical { e.g_w } else { e.g_u })
        };
        // the side's own enclosure: `G` zero-free on it, or monotone along it (its partial
        // over the side alone, not the box: a box wide across the side has a partial along
        // it that holds 0 however short the side is)
        let (g, own) = match side {
            Side::Left => on(Ivl::from(cell.u.lo), cell.w, true),
            Side::Right => on(Ivl::from(cell.u.hi), cell.w, true),
            Side::Bottom => on(cell.u, Ivl::from(cell.w.lo), false),
            Side::Top => on(cell.u, Ivl::from(cell.w.hi), false),
            Side::Diagonal => (self.rails.torsal(cell.u), Ivl::whole()),
        };
        if excludes_zero(g) {
            Some(false)
        } else {
            excludes_zero(own).then_some(true)
        }
    }

    fn classify(&mut self, cell: &Cell) -> Split {
        let rails = self.rails;
        let enc = rails.enclose(cell.u, cell.w);
        if enc.far || excludes_zero(enc.g) {
            return Split::Empty;
        }
        let fr = enc.fractions();
        if fr.out {
            return Split::Empty;
        }
        // a cell over a run of pieces is cut at its knots before it is read as one arc
        let run = |t: Ivl| rails.owners(t).len() > 1;
        if run(cell.u) || run(cell.w) || (!excludes_zero(enc.g_u) && !excludes_zero(enc.g_w)) {
            return Split::Again(Reason::NotRegular);
        }
        let mut crossings = Vec::new();
        for &side in cell.sides() {
            match self.side_kind(cell, side, &enc) {
                None => return Split::Again(Reason::NotRegular),
                Some(false) => {}
                Some(true) => {
                    let [c0, c1] = cell.corners(side);
                    let (Some(s0), Some(s1)) = (self.sign_at(c0), self.sign_at(c1)) else {
                        return Split::Again(Reason::OnCorner);
                    };
                    if s0 != s1 {
                        crossings.push(side);
                    }
                }
            }
        }
        let sides = match crossings.as_slice() {
            [] => return Split::Empty,
            [s0, s1] => [*s0, *s1],
            _ => return Split::Again(Reason::NotRegular),
        };
        let unit = Ivl::new(0.0, 1.0);
        let inside = within(fr.l, unit) && within(fr.m, unit);
        // each end: a pinch, a station end or a crossing, and whether the arc is in range there
        let mut ends = [Pending::Cross(End::Event(0)), Pending::Cross(End::Event(0))];
        // in range (`Some(true)`), out (`Some(false)`) or not decided from its side alone
        let mut status = [Some(true); 2];
        for ((side, end), st) in sides.into_iter().zip(&mut ends).zip(&mut status) {
            if side == Side::Diagonal {
                match self.pinch(cell.u) {
                    Some(ev) => *end = Pending::Event(ev),
                    None => return Split::Again(Reason::Pinch),
                }
                continue;
            }
            let [c0, c1] = cell.corners(side);
            let vertical = matches!(side, Side::Left | Side::Right);
            let (c, lo, hi) = if vertical {
                (c0.0, c0.1, c1.1)
            } else {
                (c0.1, c0.0, c1.0)
            };
            let at = if vertical {
                PairBox {
                    u: Ivl::from(c),
                    w: Ivl::new(lo, hi),
                }
            } else {
                PairBox {
                    u: Ivl::new(lo, hi),
                    w: Ivl::from(c),
                }
            };
            let ef = rails.enclose(at.u, at.w).fractions();
            *st = if within(ef.l, unit) && within(ef.m, unit) {
                Some(true)
            } else if ef.out {
                Some(false)
            } else if inside {
                Some(true)
            } else {
                None
            };
            let station =
                (side == Side::Left && c == rails.lo) || (side == Side::Top && c == rails.hi);
            *end = if station {
                Pending::Event(Event::StationEnd { at })
            } else {
                Pending::Cross(End::Cross {
                    vertical,
                    c,
                    lo,
                    hi,
                })
            };
        }
        let (meets, status) = if inside {
            (None, status.map(|s| s.unwrap_or(true)))
        } else {
            match self.rail_meets(cell, &fr, status) {
                Ok(e) => e,
                Err(why) => return Split::Again(why),
            }
        };
        let piece = ArcPiece {
            at: cell.at(),
            l: fr.l,
            m: fr.m,
            k: fr.k,
        };
        let mut out = [End::Event(0); 2];
        let mut meets = meets;
        for ((o, end), st) in out.iter_mut().zip(ends).zip(status) {
            let ev = match (st, end) {
                (true, Pending::Cross(c)) => {
                    *o = c;
                    continue;
                }
                (true, Pending::Event(e)) => e,
                (false, _) => match meets.take() {
                    Some(m) => m,
                    None => return Split::Again(Reason::Fractions),
                },
            };
            self.events.push(ev);
            *o = End::Event(self.events.len() - 1);
        }
        Split::Done(Leaf { ends: out, piece })
    }

    /// The pinch in the diagonal square over `x` (module docs), or `None` unproved.
    fn pinch(&self, x: Ivl) -> Option<Event> {
        let rails = self.rails;
        // `A' + l D' + k D = 0` is linear in `(k, l)`: it has a solution exactly where the
        // torsal function `det[A', D, D']` is 0 and, with `D x D'` nonzero, just one. So the
        // root is proved in `u` alone and the fractions follow by Cramer.
        let f = |x: &[Ivl; 1]| -> [Ivl; 1] {
            let j = rails.jet(x[0]);
            [det(j.a[1], j.d[0], j.d[1])]
        };
        let jac = |x: &[Ivl; 1]| -> [[Ivl; 1]; 1] {
            let j = rails.jet(x[0]);
            [[det(j.a[2], j.d[0], j.d[1]) + det(j.a[1], j.d[0], j.d[2])]]
        };
        let at = PairBox { u: x, w: x };
        let u = match krawczyk(&[x], f, jac) {
            Proof::Root([u]) => u,
            Proof::Clash => {
                rails.meet(Ivl::from(0.0), Ivl::from(1.0), at);
                return None;
            }
            Proof::None | Proof::Unknown => return None,
        };
        let j = rails.jet(u);
        let [_, a1, _] = j.a;
        let [d0, d1, _] = j.d;
        let n = cross(d0, d1);
        let ad = cross(a1, d0);
        let ad1 = cross(a1, d1);
        let (mut l, mut k) = (Ivl::whole(), Ivl::whole());
        for ((ni, adi), bi) in n.iter().zip(ad).zip(ad1) {
            if excludes_zero(*ni) {
                l = rails.meet(l, adi / *ni, at);
                k = rails.meet(k, -bi / *ni, at);
            }
        }
        if !(l.is_finite() && k.is_finite() && within(l, Ivl::new(0.0, 1.0))) {
            return None;
        }
        let suu = add(j.a[2], scale(l, j.d[2]));
        let cross_cap = det(j.d[0], j.d[1], add(suu, scale(Ivl::from(2.0) * k, j.d[1])));
        excludes_zero(cross_cap).then_some(Event::Pinch { u, l, k, cross_cap })
    }

    /// The rail meets of an arc whose fractions reach a bound in `cell` (module docs):
    /// `Ok(Some)` with every reached bound proved, one crossing in range and one out;
    /// `Ok(None)` where every reached bound is proved absent and both crossings are in range.
    ///
    /// An end whose side alone leaves its range undecided (both rail meets of a rail's
    /// near self-crossing within the rounding of its side) is decided by the meets proved in
    /// the box: the box's zeros are one arc between its two crossings, and each meet is
    /// unique and transversal there (Krawczyk), so a fraction crosses its bounds once at
    /// each of its meets, and from an end in range the other end is in range iff each
    /// fraction has an even number of meets. Where both ends are decided they must agree
    /// with that count.
    fn rail_meets(
        &self,
        cell: &Cell,
        fr: &Fractions,
        status: [Option<bool>; 2],
    ) -> Result<(Option<Event>, [bool; 2]), Reason> {
        let rails = self.rails;
        if !(fr.l.is_finite() && fr.m.is_finite()) || cell.w.lo <= cell.u.hi {
            return Err(Reason::Fractions);
        }
        let mut meets = Vec::new();
        for bound in [
            Bound::First(0),
            Bound::First(1),
            Bound::Second(0),
            Bound::Second(1),
        ] {
            let (f, c) = match bound {
                Bound::First(c) => (fr.l, f64::from(c)),
                Bound::Second(c) => (fr.m, f64::from(c)),
            };
            if !(f.lo <= c && c <= f.hi) {
                continue;
            }
            // the rail point at the bound on the other ruling: unknowns (u, w, other)
            let second = matches!(bound, Bound::Second(_));
            let other = if second { fr.l } else { fr.m };
            let cc = Ivl::from(c);
            let f = |x: &[Ivl; 3]| -> [Ivl; 3] {
                let [u, w, t] = *x;
                let (ju, jw) = (rails.jet(u), rails.jet(w));
                if second {
                    sub(
                        add(ju.a[0], scale(t, ju.d[0])),
                        add(jw.a[0], scale(cc, jw.d[0])),
                    )
                } else {
                    sub(
                        add(jw.a[0], scale(t, jw.d[0])),
                        add(ju.a[0], scale(cc, ju.d[0])),
                    )
                }
            };
            let jac = |x: &[Ivl; 3]| -> [[Ivl; 3]; 3] {
                let [u, w, t] = *x;
                let (ju, jw) = (rails.jet(u), rails.jet(w));
                if second {
                    rows([
                        add(ju.a[1], scale(t, ju.d[1])),
                        neg(add(jw.a[1], scale(cc, jw.d[1]))),
                        ju.d[0],
                    ])
                } else {
                    rows([
                        neg(add(ju.a[1], scale(cc, ju.d[1]))),
                        add(jw.a[1], scale(t, jw.d[1])),
                        jw.d[0],
                    ])
                }
            };
            match krawczyk(&[cell.u, cell.w, other], f, jac) {
                Proof::Root([u, w, t]) => meets.push(RailMeet {
                    bound,
                    at: PairBox { u, w },
                    fraction: t,
                }),
                Proof::None => {}
                Proof::Clash => {
                    rails.meet(Ivl::from(0.0), Ivl::from(1.0), cell.at());
                    return Err(Reason::Fractions);
                }
                Proof::Unknown => return Err(Reason::Fractions),
            }
        }
        // the parity below counts interior transverse roots only: a root on a side of the
        // cell is not a toggle of the cell's arc, so prove both stations strictly inside it
        // here rather than lean on how `krawczyk` encloses its contraction
        let strict = |a: Ivl, b: Ivl| b.lo < a.lo && a.hi < b.hi;
        if !meets
            .iter()
            .all(|m| strict(m.at.u, cell.u) && strict(m.at.w, cell.w))
        {
            return Err(Reason::Fractions);
        }
        let odd = |first: bool| {
            meets
                .iter()
                .filter(|m| matches!(m.bound, Bound::First(_)) == first)
                .count()
                % 2
                == 1
        };
        let across = !(odd(true) || odd(false));
        let status = match status {
            [Some(a), Some(b)] if (a && b == across) || (b && a == across) => [a, b],
            [Some(true), None] => [true, across],
            [None, Some(true)] => [across, true],
            _ => return Err(Reason::Fractions),
        };
        match (meets.is_empty(), status) {
            (true, [true, true]) => Ok((None, status)),
            (false, [true, false] | [false, true]) => Ok((
                Some(Event::RailMeets {
                    at: cell.at(),
                    meets,
                }),
                status,
            )),
            _ => Err(Reason::Fractions),
        }
    }

    /// The name of a cell left at the float floor: a degenerate configuration where the
    /// enclosures admit it, else why it was split.
    fn floor_reason(&self, cell: &Cell, why: Reason) -> Reason {
        let enc = self.rails.enclose(cell.u, cell.w);
        let jw = self.rails.jet(cell.w);
        let zero = |v: V3| v.iter().all(|x| !excludes_zero(*x));
        if zero(enc.d) || zero(jw.d[0]) {
            Reason::DegenerateRuling
        } else if zero(cross(enc.d, enc.e)) {
            if zero(cross(enc.a, enc.d)) {
                Reason::CoincidentRulings
            } else {
                Reason::ParallelRulings
            }
        } else if why == Reason::NotRegular {
            cell.why
        } else {
            why
        }
    }

    /// The arcs: crossings matched through the points every leaf puts on each line.
    fn stitch(mut self) -> DoubleCurve {
        let mut lines: HashMap<(bool, u64), Vec<f64>> = HashMap::new();
        for (_, leaf) in &self.leaves {
            for end in leaf.iter().flat_map(|l| l.ends) {
                if let End::Cross { vertical, c, .. } = end {
                    lines.entry((vertical, c.to_bits())).or_default();
                }
            }
        }
        for (cell, _) in &self.leaves {
            let mut corners = vec![(cell.u.lo, cell.w.lo), (cell.u.lo, cell.w.hi)];
            corners.push((cell.u.hi, cell.w.hi));
            if !cell.diag {
                corners.push((cell.u.hi, cell.w.lo));
            }
            for (u, w) in corners {
                if let Some(v) = lines.get_mut(&(true, u.to_bits())) {
                    v.push(w);
                }
                if let Some(v) = lines.get_mut(&(false, w.to_bits())) {
                    v.push(u);
                }
            }
        }
        for v in lines.values_mut() {
            v.sort_by(f64::total_cmp);
            v.dedup();
        }
        let mut pieces: Vec<([Node; 2], ArcPiece)> = Vec::new();
        let mut lost = 0;
        let leaves = std::mem::take(&mut self.leaves);
        for (cell, leaf) in leaves {
            let Some(leaf) = leaf else { continue };
            let mut nodes = [Node::Lost(0); 2];
            for (node, end) in nodes.iter_mut().zip(leaf.ends) {
                *node = match end {
                    End::Event(i) => Node::Event(i),
                    End::Cross {
                        vertical,
                        c,
                        lo,
                        hi,
                    } => {
                        // the line's sorted points in [lo, hi], by binary search (a long
                        // line is not scanned once a leaf)
                        let pts: Vec<f64> =
                            lines
                                .get(&(vertical, c.to_bits()))
                                .map_or_else(Vec::new, |v| {
                                    let i = v.partition_point(|&t| t < lo);
                                    let j = v.partition_point(|&t| t <= hi);
                                    v.get(i..j.max(i)).map_or_else(Vec::new, <[f64]>::to_vec)
                                });
                        let mut signs = Vec::with_capacity(pts.len());
                        for &t in &pts {
                            let p = if vertical { (c, t) } else { (t, c) };
                            signs.push(self.sign_at(p));
                        }
                        let seg =
                            pts.windows(2)
                                .zip(signs.windows(2))
                                .find_map(|(p, s)| match (p, s) {
                                    ([a, b], [Some(x), Some(y)]) if x != y => Some((*a, *b)),
                                    _ => None,
                                });
                        if let (Some((a, b)), true) = (seg, signs.iter().all(Option::is_some)) {
                            Node::Cross(vertical, c.to_bits(), a.to_bits(), b.to_bits())
                        } else {
                            self.unresolved.push(Unresolved {
                                at: cell.at(),
                                reason: Reason::OnCorner,
                            });
                            lost += 1;
                            Node::Lost(lost)
                        }
                    }
                };
            }
            pieces.push((nodes, leaf.piece));
        }
        let mut at: HashMap<Node, Vec<usize>> = HashMap::new();
        for (i, (nodes, _)) in pieces.iter().enumerate() {
            for n in nodes {
                at.entry(*n).or_default().push(i);
            }
        }
        let mut used = vec![false; pieces.len()];
        let mut arcs = Vec::new();
        let end_of = |n: Node, at: &HashMap<Node, Vec<usize>>| match n {
            Node::Event(i) => Some(ArcEnd::Event(i)),
            _ if at.get(&n).is_some_and(|v| v.len() == 1) => Some(ArcEnd::Open),
            _ => None,
        };
        // paths from each terminal, then the loops
        let order: Vec<usize> = (0..pieces.len())
            .filter(|&i| {
                pieces
                    .get(i)
                    .is_some_and(|(ns, _)| ns.iter().any(|n| end_of(*n, &at).is_some()))
            })
            .chain(0..pieces.len())
            .collect();
        for start in order {
            if used.get(start).copied().unwrap_or(true) {
                continue;
            }
            let Some((nodes, _)) = pieces.get(start) else {
                continue;
            };
            let [n0, n1] = *nodes;
            let (first, mut next) = if end_of(n0, &at).is_some() {
                (n0, n1)
            } else {
                (n1, n0)
            };
            let mut chain = vec![start];
            if let Some(u) = used.get_mut(start) {
                *u = true;
            }
            let mut last = start;
            loop {
                let more = at.get(&next).and_then(|v| {
                    v.iter()
                        .copied()
                        .find(|&j| j != last && !used.get(j).copied().unwrap_or(true))
                });
                let Some(j) = more else { break };
                if let Some(u) = used.get_mut(j) {
                    *u = true;
                }
                chain.push(j);
                last = j;
                let Some(([m0, m1], _)) = pieces.get(j) else {
                    break;
                };
                next = if *m0 == next { *m1 } else { *m0 };
            }
            let closed = next == first && end_of(first, &at).is_none();
            let ends = if closed {
                None
            } else {
                Some([
                    end_of(first, &at).unwrap_or(ArcEnd::Open),
                    end_of(next, &at).unwrap_or(ArcEnd::Open),
                ])
            };
            arcs.push(Arc {
                pieces: chain
                    .iter()
                    .filter_map(|&i| pieces.get(i).map(|p| p.1))
                    .collect(),
                ends,
                triples: Vec::new(),
            });
        }
        DoubleCurve {
            arcs,
            events: self.events,
            triples: Vec::new(),
            unresolved: self.unresolved,
        }
    }
}
/// The triple points: the ordered station cube, cut until each box is dropped (a pair
/// proved not to meet in range, or no triple possible) or Krawczyk's test decides it
/// (module docs).
fn triples(
    rails: &Rails,
    curve: &mut DoubleCurve,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), RuledError> {
    // one cube over the whole domain, cut at the knots first: no box is made before the
    // budget pays for it (t2 1218zw)
    let dom = Ivl::new(rails.lo, rails.hi);
    let mut todo = vec![[dom; 3]];
    let mut proved: Vec<([Ivl; 3], [Ivl; 3])> = Vec::new();
    while let Some(x) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        rails.check()?;
        let [u1, u2, u3] = x;
        if !(u1.lo < u2.hi && u2.lo < u3.hi) {
            continue;
        }
        let (e12, e23, e13) = (
            rails.enclose(u1, u2),
            rails.enclose(u2, u3),
            rails.enclose(u1, u3),
        );
        let (f12, f23, f13) = (e12.fractions(), e23.fractions(), e13.fractions());
        let apart = [(&e12, &f12), (&e23, &f23), (&e13, &f13)]
            .iter()
            .any(|(e, f)| e.far || excludes_zero(e.g) || f.out);
        // the three meets are one point: the same fraction along each ruling from both of
        // its pairs (rulings in one plane meet in pairs at three points)
        let split = disjoint(f12.l, f13.l) || disjoint(f12.m, f23.l) || disjoint(f13.m, f23.m);
        if apart || split || !triple_possible(rails, &x) {
            continue;
        }
        if proved.iter().any(|(b, _)| interval_box::within(&x, b)) {
            continue;
        }
        let floor = |curve: &mut DoubleCurve| {
            curve.unresolved.push(Unresolved {
                at: PairBox { u: u1, w: u3 },
                reason: Reason::Triple,
            });
        };
        // a box over a run of pieces is cut at its knots before Krawczyk's test
        let proof = if x.iter().any(|t| rails.owners(*t).len() > 1) {
            Proof::Unknown
        } else {
            triple_proof(rails, &x)
        };
        match proof {
            Proof::Root(r) => {
                // a root is unique in its box: one inside an earlier box, or an earlier one
                // inside this box, is that root
                let known =
                    |(b, q): &(_, _)| interval_box::within(&r, b) || interval_box::within(q, &x);
                if proved.iter().any(known) {
                    continue;
                }
                match triple_at(rails, curve, &r) {
                    Triple::Point(t) => {
                        proved.push((x, r));
                        let id = curve.triples.len();
                        for a in t.arcs {
                            if let Some(arc) = curve.arcs.get_mut(a)
                                && !arc.triples.contains(&id)
                            {
                                arc.triples.push(id);
                            }
                        }
                        curve.triples.push(t);
                    }
                    Triple::Out => proved.push((x, r)),
                    Triple::Unknown => floor(curve),
                }
            }
            Proof::None => {}
            Proof::Clash => {
                rails.meet(Ivl::from(0.0), Ivl::from(1.0), PairBox { u: u1, w: u3 });
            }
            Proof::Unknown => match split3(rails, &x) {
                Some([a, b]) => {
                    todo.push(a);
                    todo.push(b);
                }
                None => floor(curve),
            },
        }
    }
    Ok(())
}

/// Whether the box `(u1, u2, u3)` can hold a triple point: its stations can be ordered, and
/// neither ruling `u1` nor ruling `u3` is met only once. Two meets on ruling `u1` need `G`
/// to vanish twice along `u = u1`, which it cannot where `G_w` is zero-free between them;
/// likewise on `u3` with `G_u`. This drops the boxes about a pinch, where `u1 = u2 = u3`
/// solves the system.
fn triple_possible(rails: &Rails, x: &[Ivl; 3]) -> bool {
    let [u1, u2, u3] = *x;
    u1.lo < u2.hi
        && u2.lo < u3.hi
        && !excludes_zero(rails.enclose(u1, u2.hull(u3)).g_w)
        && !excludes_zero(rails.enclose(u1.hull(u2), u3).g_u)
}

/// What a proved root box of the triple system is.
enum Triple {
    /// Ordered stations, fractions in `[0, 1]` and an arc through each pair.
    Point(TriplePoint),
    /// Fractions proved out of range.
    Out,
    /// Neither decided.
    Unknown,
}

/// The triple point of a proved root box (see [`Triple`]).
fn triple_at(rails: &Rails, curve: &DoubleCurve, r: &[Ivl; 3]) -> Triple {
    let [u1, u2, u3] = *r;
    let (j1, j2, j3) = (rails.jet(u1), rails.jet(u2), rails.jet(u3));
    if !(u1.hi < u2.lo && u2.hi < u3.lo) {
        return Triple::Unknown;
    }
    let (f12, f13) = (
        rails.enclose(u1, u2).fractions(),
        rails.enclose(u1, u3).fractions(),
    );
    let l = [
        rails.meet(f12.l, f13.l, PairBox { u: u1, w: u3 }),
        f12.m,
        f13.m,
    ];
    let range = Ivl::new(0.0, 1.0);
    if l.iter().any(|t| disjoint(*t, range)) {
        return Triple::Out;
    }
    if !l.iter().all(|t| t.is_finite() && within(*t, range)) {
        return Triple::Unknown;
    }
    // each pair's root must meet one arc's boxes and no undecided box (t2 1218zw): the true
    // pair is on the double curve, in a decided box of one arc or in an undecided box
    let arc_at = |u: Ivl, w: Ivl| {
        let hits =
            |b: &PairBox| b.u.lo <= u.hi && u.lo <= b.u.hi && b.w.lo <= w.hi && w.lo <= b.w.hi;
        if curve
            .unresolved
            .iter()
            .any(|x| x.reason != Reason::Triple && hits(&x.at))
        {
            return None;
        }
        let mut on = curve
            .arcs
            .iter()
            .enumerate()
            .filter(|(_, a)| a.pieces.iter().any(|p| hits(&p.at)))
            .map(|(i, _)| i);
        let first = on.next()?;
        on.next().is_none().then_some(first)
    };
    let (Some(a12), Some(a13), Some(a23)) = (arc_at(u1, u2), arc_at(u1, u3), arc_at(u2, u3)) else {
        return Triple::Unknown;
    };
    let arcs = [a12, a13, a23];
    let [l1, l2, l3] = l;
    let point = add(j3.a[0], scale(l3, j3.d[0]));
    let normal = |j: &Jet, l: Ivl| {
        let n = cross(add(j.a[1], scale(l, j.d[1])), j.d[0]);
        div(n, norm(n))
    };
    let normals = det(normal(&j1, l1), normal(&j2, l2), normal(&j3, l3));
    Triple::Point(TriplePoint {
        u: [u1, u2, u3],
        l,
        point,
        normals,
        arcs,
    })
}

/// Krawczyk's test for a triple point over `x = (u1, u2, u3)` (module docs): rulings `u1`
/// and `u2` meet, `u2` and `u3` meet, and at one point of ruling `u2`,
/// `G(u1, u2) = G(u2, u3) = m(u1, u2) - l(u2, u3) = 0`. `None` from the fraction's
/// component `i` where no component of `D x D[u, w]` is zero-free over the box.
fn triple_proof(rails: &Rails, x: &[Ivl; 3]) -> Proof<3> {
    let [u1, u2, u3] = *x;
    let pick = |e: &Enc| {
        let n = cross(e.d, e.e);
        (0..3)
            .filter(|&i| n.get(i).is_some_and(|t| excludes_zero(*t)))
            .max_by(|&i, &j| mig(n.get(i)).total_cmp(&mig(n.get(j))))
    };
    let (Some(i), Some(j)) = (pick(&rails.enclose(u1, u2)), pick(&rails.enclose(u2, u3))) else {
        return Proof::Unknown;
    };
    let f = |x: &[Ivl; 3]| -> [Ivl; 3] {
        let [u1, u2, u3] = *x;
        let (e12, e23) = (rails.enclose(u1, u2), rails.enclose(u2, u3));
        let (m, _, _) = second(&e12, i);
        let (l, _, _) = first(&e23, u3 - u2, j);
        [e12.g, e23.g, m - l]
    };
    let jac = |x: &[Ivl; 3]| -> [[Ivl; 3]; 3] {
        let [u1, u2, u3] = *x;
        let (e12, e23) = (rails.enclose(u1, u2), rails.enclose(u2, u3));
        let (_, m_u, m_w) = second(&e12, i);
        let (_, l_u, l_w) = first(&e23, u3 - u2, j);
        let z = Ivl::from(0.0);
        [
            [e12.g_u, e12.g_w, z],
            [z, e23.g_u, e23.g_w],
            [m_u, m_w - l_u, -l_w],
        ]
    };
    krawczyk(x, f, jac)
}

/// The fraction `m` on ruling `w` of a pair's meet, from component `i` of
/// `m (D x D[u, w]) = A[u, w] x D`, with its partials in `u` and `w`.
fn second(e: &Enc, i: usize) -> (Ivl, Ivl, Ivl) {
    let n = cross(e.d, e.e);
    let n_u = add(cross(e.d_u, e.e), cross(e.d, e.e_u));
    let n_w = cross(e.d, e.e_w);
    let p = cross(e.a, e.d);
    let p_u = add(cross(e.a_u, e.d), cross(e.a, e.d_u));
    let p_w = cross(e.a_w, e.d);
    quotient(i, p, p_u, p_w, n, n_u, n_w)
}

/// The fraction `l = m - δ k` on ruling `u` of a pair's meet, `δ = w - u`, from component
/// `i` of `l (D x D[u, w]) = A[u, w] x D + δ A[u, w] x D[u, w]`, with its partials.
fn first(e: &Enc, delta: Ivl, i: usize) -> (Ivl, Ivl, Ivl) {
    let n = cross(e.d, e.e);
    let n_u = add(cross(e.d_u, e.e), cross(e.d, e.e_u));
    let n_w = cross(e.d, e.e_w);
    let ae = cross(e.a, e.e);
    let p = add(cross(e.a, e.d), scale(delta, ae));
    let ae_u = add(cross(e.a_u, e.e), cross(e.a, e.e_u));
    let ae_w = add(cross(e.a_w, e.e), cross(e.a, e.e_w));
    let p_u = add(
        add(cross(e.a_u, e.d), cross(e.a, e.d_u)),
        sub(scale(delta, ae_u), ae),
    );
    let p_w = add(add(cross(e.a_w, e.d), ae), scale(delta, ae_w));
    quotient(i, p, p_u, p_w, n, n_u, n_w)
}

/// Component `i` of `p / n` with its partials.
fn quotient(i: usize, p: V3, p_u: V3, p_w: V3, n: V3, n_u: V3, n_w: V3) -> (Ivl, Ivl, Ivl) {
    let at = |v: V3| v.get(i).copied().unwrap_or_else(Ivl::whole);
    let (p, n) = (at(p), at(n));
    let n2 = n * n;
    (
        p / n,
        (at(p_u) * n - p * at(n_u)) / n2,
        (at(p_w) * n - p * at(n_w)) / n2,
    )
}

/// The least magnitude over an interval, 0 where it holds 0.
fn mig(t: Option<&Ivl>) -> f64 {
    t.map_or(0.0, |t| {
        if excludes_zero(*t) {
            t.lo.abs().min(t.hi.abs())
        } else {
            0.0
        }
    })
}

/// Krawczyk's test on the box `x` for `f` (at a point box) with partials `jac` (rows) over
/// a box: a root unique in `x` (`K` strictly inside, or inside with a contraction below 1),
/// none (`K` misses `x`), or neither.
fn krawczyk<const N: usize>(
    x: &[Ivl; N],
    f: impl Fn(&[Ivl; N]) -> [Ivl; N],
    jac: impl Fn(&[Ivl; N]) -> [[Ivl; N]; N],
) -> Proof<N>
where
    [[f64; N]; N]: Invert,
{
    let Some((k, q)) = k_box(x, &f, &jac) else {
        return Proof::Unknown;
    };
    if k.iter().zip(x).any(|(k, x)| disjoint(*k, *x)) {
        return Proof::None;
    }
    if !k.iter().all(|t| t.is_finite()) {
        return Proof::Unknown;
    }
    let strict = k.iter().zip(x).all(|(k, x)| k.lo > x.lo && k.hi < x.hi);
    let held = interval_box::within(&k, x);
    if !(strict || (held && q < 1.0)) {
        return Proof::Unknown;
    }
    // the root is unique in `x` and inside every `K`: narrow until `K` stops narrowing
    let mut r = *x;
    for (r, k) in r.iter_mut().zip(k) {
        let Some(m) = meet_opt(k, *r) else {
            return Proof::Clash;
        };
        *r = m;
    }
    while let Some((k, _)) = k_box(&r, &f, &jac) {
        let mut next = r;
        for (n, k) in next.iter_mut().zip(k) {
            let Some(m) = meet_opt(*n, k) else {
                return Proof::Clash;
            };
            *n = m;
        }
        if next == r {
            break;
        }
        r = next;
    }
    Proof::Root(r)
}

/// Krawczyk's operator `K` over `x` and the contraction bound of `I - Y J(x)`, `None` where
/// the midpoint Jacobian is singular.
fn k_box<const N: usize>(
    x: &[Ivl; N],
    f: &impl Fn(&[Ivl; N]) -> [Ivl; N],
    jac: &impl Fn(&[Ivl; N]) -> [[Ivl; N]; N],
) -> Option<([Ivl; N], f64)>
where
    [[f64; N]; N]: Invert,
{
    if !x.iter().all(|t| t.is_finite()) {
        return None;
    }
    let mid = x.map(Ivl::mid);
    let j = jac(x);
    let mut cols = [[0.0; N]; N];
    for (i, row) in j.iter().enumerate() {
        for (jj, v) in row.iter().enumerate() {
            if let Some(slot) = cols.get_mut(jj).and_then(|c| c.get_mut(i)) {
                *slot = v.mid();
            }
        }
    }
    let y = cols.inverse_of_columns()?;
    let g = f(&mid.map(Ivl::from));
    let (c, q) = contraction(&y, &j);
    Some((k_operator(&mid, &y, &g, &c, x), q))
}

/// `x` halved across its widest station that can be halved ([`Rails::halves`]), `None` at
/// the float floor.
fn split3(rails: &Rails, x: &[Ivl; 3]) -> Option<[[Ivl; 3]; 2]> {
    let (i, [lo, hi]) = x
        .iter()
        .enumerate()
        .filter_map(|(i, t)| rails.halves(*t).map(|h| (i, h, t.hi - t.lo)))
        .max_by(|a, b| a.2.total_cmp(&b.2))
        .map(|(i, h, _)| (i, h))?;
    let (mut a, mut b) = (*x, *x);
    *a.get_mut(i)? = lo;
    *b.get_mut(i)? = hi;
    Some([a, b])
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

fn disjoint(a: Ivl, b: Ivl) -> bool {
    a.lo > b.hi || b.lo > a.hi
}

fn within(a: Ivl, b: Ivl) -> bool {
    b.lo <= a.lo && a.hi <= b.hi
}

/// Both enclosures of one value intersected, `None` where they are disjoint (never for two
/// true enclosures).
fn meet_opt(a: Ivl, b: Ivl) -> Option<Ivl> {
    let (lo, hi) = (cmax(a.lo, b.lo), cmin(a.hi, b.hi));
    (lo <= hi).then(|| Ivl::new(lo, hi))
}

fn add(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 + b0, a1 + b1, a2 + b2]
}

fn sub(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 - b0, a1 - b1, a2 - b2]
}

fn neg(a: V3) -> V3 {
    a.map(|x| -x)
}

fn scale(s: Ivl, a: V3) -> V3 {
    a.map(|x| s * x)
}

fn div(a: V3, s: Ivl) -> V3 {
    a.map(|x| x / s)
}

fn cross(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

fn dot(a: V3, b: V3) -> Ivl {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0 * b0 + a1 * b1 + a2 * b2
}

fn det(a: V3, b: V3, c: V3) -> Ivl {
    dot(a, cross(b, c))
}

/// Columns to rows.
fn rows(c: [V3; 3]) -> [[Ivl; 3]; 3] {
    let [[a0, a1, a2], [b0, b1, b2], [c0, c1, c2]] = c;
    [[a0, b0, c0], [a1, b1, c1], [a2, b2, c2]]
}

#[cfg(test)]
#[path = "ruled_tests.rs"]
mod tests;
