// Written for solidcorex. Apache-2.0.
//! Radial order along the whole edge (research 74 §3.3, task `CF2c`).
//!
//! `Draft::finish` reads the order of an edge's fins at one parameter (the middle, then a
//! quarter either side while undecided), and the pin reads it at `0.456` of every edge
//! (74 §3.4). Both pass a body whose faces leave an edge in the right order at the middle
//! and swap past each other further along. This pass certifies the order over the whole
//! interval.
//!
//! **The leaving directions.** At a parameter `s` each fin's face leaves the edge in
//! `p = sense (N x T)`, with `N = S_u x S_v` the face's normal at its use's pcurve and `T`
//! the curve's derivative. Consecutive fins in the edge's order (every pair round the edge
//! when it has three or more fins, the one pair when it has two) part by the angle `theta`
//! from `p_a` to `p_b` counter-clockwise about `T`, with `S = (p_a x p_b) . T` its sine and
//! `C = p_a . p_b` its cosine, each times `|p_a| |p_b| |T|`.
//!
//! **The certificate.** Over a piece `[a, b]` of the interval the pass encloses `T`
//! ([`Curve::enclose_jet_over`]), each use's uv ([`Curve2::enclose_over`]) and the normal
//! over that box ([`Surface::normal_over`]), and so `S` and `C`. A pair keeps its order over
//! the piece when its angle stays out of `[-w, w]` (mod a turn), `w` the pair's spread:
//! `C < 0` (the angle is past a quarter turn either way), or `S > m`, or `S < -m`, with
//! `m = w |p_a| |p_b| |T|` (`sin w <= w`). A piece that does not pass is halved. With every
//! pair's angle continuous and never crossing zero, the gaps keep the sum they have at the
//! middle, so the fins turn once about the edge everywhere and each sector keeps its side.
//!
//! **The spread** `w` of a pair is the sum of its fins': `2 k rho + TIED / 2`, with `k`
//! the surface's largest curvature at the middle and `rho` the edge's reach (a lift within
//! `rho` of the edge turns its normal by about `k rho`; finish's radial check spreads by
//! `k rho` and rounding). The curvature is read at the middle, as finish reads it: a
//! surface whose curvature grows along the edge is bounded there only.
//!
//! **A swap is proved, not guessed.** A failing piece over which `C > 0` (the angle within
//! a quarter turn of zero) and whose ends have `S` past `m` with opposite signs has the
//! pair's angle cross zero inside it: the faces pass through each other there. The bracket
//! is then narrowed by halving between the two signs.
//!
//! **Two fins** have one order however their angle moves: they swap only where it passes
//! zero. So a two-fin pair over a piece where its angle is inside its spread is kept when
//! `S` is certified nonzero there with its sign at the middle (PF2846, `Edgewise::parted`);
//! how near the faces come is the contact classifier's, as for a pair tied at the middle.
//!
//! **The centred form** (PF2785). A piece whose boxes do not show a pair is read again by
//! the mean value theorem, `S(c) + dS/ds [a - c, b - c]` (`c` its middle, the slope as the
//! tie stretches enclose it), before it is halved ([`Edgewise::centred`]). The boxes' width
//! grows with how fast the leavings turn about the edge, which cancels in `S`; the centred
//! form's with how fast `S` changes. Two faces leaving a weld's circle a thousandth of a
//! radian apart, their leavings turning a whole turn round it, needed more than
//! [`MAX_PIECES`] boxes and take 50 to 1,400 pieces this way (240 random frames, PF2785).
//!
//! **Excused and undecided.** A piece at an end of the interval that cannot be halved
//! further, where some fin's normal box at the end holds the zero vector (a cone's apex, a
//! sphere's pole: the surface is degenerate there and the order is the limit's), is
//! excused. Any other piece that cannot be halved is [`Why::Precision`]; a share of the
//! budget or [`MAX_PIECES`] spent is [`Why::Exhausted`]; a use without a pcurve or a curve
//! with no tangent at the middle is [`Why::Enclosure`].
//!
//! **Kinks.** A NURBS curve is only `C^0` across a knot of multiplicity at least its degree:
//! its derivative jumps there, so a piece holding such a knot encloses both sides' `T` and
//! never narrows, however small (FIX-main, 11-30: a cubic edge with a short middle span was
//! [`Why::Precision`] at its knot). The interval is cut at those knots first and each run
//! certified alone (a piece ending at a knot reads its own span's derivative). At a cut the
//! angle may jump without passing zero inside a run; a jump between two one-sided angles
//! both within a quarter turn of zero (`C > 0`) and with opposite certified signs is the
//! faces passing through each other at the kink, a proved swap there, as inside a piece.
//!
//! **A stationary piece** (the curve's derivative box no longer than [`SMALL`] of the edge's
//! mean speed, its chord over its interval) is excused as a degenerate normal is: the edge
//! does not move over it, so its leaving directions `N x T` order nothing there (an empty
//! span, all its control points one point, is such a piece).
//!
//! **A piece whose normal cannot be enclosed** is halved too (CF2h): an exact pcurve on a
//! chart has no finite uv box where the piece's 3-D box holds the chart's axis, as a whole
//! turn of a circle on a cylinder does, and the halves (or their halves) do not. The halving
//! on such a failure goes at most [`MAX_MISSES`] levels deep along any one line of pieces,
//! so a normal that is never enclosable (a curve through the surface's pole, say) is still
//! [`Why::Enclosure`] after about `2 * MAX_MISSES` more enclosures, not a search to the floor.
//! Two fins whose faces leave in one direction at the middle (within their spread) are
//! [`Why::Tangent`] when the edge has three or more fins; a two-fin edge folded that way is
//! the contact classifier's (`CF3`, [`Undecided::FacesTangent`]), not this pass's.

use core::cell::OnceCell;
use core::f64::consts::TAU;

use scx_brep::{Brep, Edge, EdgeShape, Fin, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, one_period};

use crate::TIED;
use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, reach_mm};

#[cfg(test)]
mod kinked;
mod sections;

/// The most pieces one edge's certificate is cut into; past it the edge is
/// [`Why::Exhausted`].
pub(crate) const MAX_PIECES: usize = 4096;

/// The narrowest piece, relative to the interval: past it a piece is not halved.
const FLOOR: f64 = 1.0 / (1u64 << 40) as f64;

/// How small, relative to the normal at the middle, a fin's normal over a piece may be
/// and still count as degenerate there (a pole or apex the edge passes or stops beside).
const SMALL: f64 = 1.0 / (1u64 << 16) as f64;

/// The most halvings, along one line of pieces, made because a piece's normal could not be
/// enclosed (its interval is then `1 / 2^MAX_MISSES` of its run's: the stretch between two
/// kinks or bends, [`bends`]); past it the edge is [`Why::Enclosure`].
const MAX_MISSES: u8 = 6;

/// The most a run's tangent turns, by its certified bound ([`bends`]): half a turn, what an
/// edge of a screw's half-turn face turned when the halvings were set (`PF1727`).
const RUN_TURN: f64 = core::f64::consts::PI;

/// The most halvings of the run from an end tried for a tied pair's stretch
/// ([`Edgewise::tie_stretch`]), as [`FLOOR`] bounds a piece.
const TIE_HALVINGS: usize = 40;

/// The most halvings a proved swap's bracket is narrowed by.
pub(crate) const NARROW: usize = 48;

/// One fin's geometry along the edge.
struct Leg<'a> {
    fin: Fin,
    surface: &'a Surface,
    pc: &'a Curve2,
    sense: Ivl,
    /// The fin's spread (see the module doc).
    spread: f64,
    /// Whether the use runs along a stalled side of its surface, whose normal is read as
    /// the limit across it ([`leg_normal`]).
    stalled: bool,
    /// The lower bound of the normal's length at the middle, found when first asked.
    middle: OnceCell<f64>,
}

/// An edge set up for the certificate: its curve, interval, fins and their middle angles.
pub(crate) struct Edgewise<'a> {
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    legs: Vec<Leg<'a>>,
    /// The consecutive pairs, each with its angle at the middle and its spread.
    pairs: Vec<Pair>,
    /// The curve's `C^0` knots strictly inside the interval, in order (see the module doc).
    kinks: Vec<f64>,
    /// Where the runs between kinks are cut so each turns at most [`RUN_TURN`] ([`bends`]).
    bends: Vec<f64>,
    /// The edge's mean speed, its chord over its interval (`0` for a closed edge).
    speed: f64,
    /// The edge's reach (see the module doc).
    reach: f64,
}

/// Two consecutive fins and how they part at the middle.
#[derive(Clone, Copy)]
pub(crate) struct Pair {
    a: usize,
    b: usize,
    /// The angle from `a`'s leaving direction to `b`'s at the middle, in `(-pi, pi]`.
    pub(crate) theta: f64,
    /// The pair's spread.
    pub(crate) spread: f64,
}

impl Pair {
    /// Whether the faces leave in one direction at the middle, within the spread.
    pub(crate) fn tied(self) -> bool {
        self.theta.abs() <= self.spread
    }
}

/// What the certificate says of an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Verdict {
    /// Every pair asked keeps its order over the whole interval (excused ends aside).
    Kept,
    /// The pair's angle crosses zero inside `at`.
    Swapped {
        /// The pair's fins.
        fins: [Fin; 2],
        /// The bracket on the parameter.
        at: Ivl,
    },
    /// Not decided over `at`.
    Open {
        /// The piece left.
        at: Ivl,
        /// Why.
        why: Why,
    },
}

impl<'a> Edgewise<'a> {
    /// Sets up `edge` (a curve edge with at least two fins); `zone` is the body's
    /// resolution. `None` when a use has no pcurve or the middle has no tangent or normal.
    pub(crate) fn new(edge: Edge<'a>, zone: f64) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (lo, hi) = (interval.min(), interval.max());
        let s = 0.5 * (lo + hi);
        let tan = curve.tangent_dir(s, Approach::Above)?.as_vec();
        let rho = reach_mm(edge.accuracy(), zone);
        let mut legs = Vec::with_capacity(edge.fins().len());
        let mut dirs = Vec::with_capacity(edge.fins().len());
        for (fin, u) in edge.fins().zip(edge.uses()) {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return None;
            };
            let surface = u.face().surface();
            let uv = pc.point(s);
            let sense = u.sense().sign();
            // A use along a stalled side (PF3223, `scx_surface::Stall`): its exact limit
            // normal, read over pieces as `sigma (S_uu x S_v)` ([`leg_normal`]). Its
            // curvature is unbounded at the side, so its spread is the turn of its normal
            // within the reach ([`Surface::stalled_turn`]).
            let (n, stalled) = match surface.normal(uv, [Approach::Above; 2]) {
                Some(n) => (n, false),
                None => (surface.stalled_normal(uv)?, true),
            };
            let d = (n.as_vec().cross(tan) * sense).normalized()?.as_vec();
            let spread = if stalled {
                surface.stalled_turn(uv, rho)? + 0.5 * TIED
            } else {
                let k = surface
                    .normal_curvature(uv, [Approach::Above; 2], d)?
                    .largest;
                2.0 * k * rho + 0.5 * TIED
            };
            dirs.push(d);
            legs.push(Leg {
                fin,
                surface,
                pc,
                sense: Ivl::from(sense),
                spread,
                stalled,
                middle: OnceCell::new(),
            });
        }
        let n = legs.len();
        let count = if n == 2 { 1 } else { n };
        let mut pairs = Vec::with_capacity(count);
        for a in 0..count {
            let b = (a + 1) % n;
            let (da, db) = (*dirs.get(a)?, *dirs.get(b)?);
            pairs.push(Pair {
                a,
                b,
                theta: fmath::atan2(da.cross(db).dot(tan), da.dot(db)),
                spread: legs.get(a)?.spread + legs.get(b)?.spread,
            });
        }
        let kinks = kinks(curve, lo, hi);
        let bends = bends(curve, lo, hi);
        let speed = (curve.point(hi) - curve.point(lo)).length() / (hi - lo);
        Some(Self {
            curve,
            lo,
            hi,
            legs,
            pairs,
            kinks,
            bends,
            speed,
            reach: rho,
        })
    }

    /// The consecutive pairs with their middle angles.
    pub(crate) fn pairs(&self) -> &[Pair] {
        &self.pairs
    }

    /// The whole interval.
    pub(crate) fn interval(&self) -> Ivl {
        Ivl::new(self.lo, self.hi)
    }

    /// The certificate over the whole interval for the pairs `ask` (indices into
    /// [`Edgewise::pairs`]), one unit of `budget` per fin enclosure; pieces in order from
    /// the start, so the answer is the same on every run.
    pub(crate) fn certify(&self, ask: &[usize], budget: &mut Budget) -> Verdict {
        if ask.is_empty() {
            return Verdict::Kept;
        }
        let ask: Vec<usize> = ask.iter().copied().filter(|&k| !self.opposed(k)).collect();
        if ask.is_empty() {
            return Verdict::Kept;
        }
        let floor = (self.hi - self.lo) * FLOOR;
        // Pieces still to prove, the last first: halves are pushed right then left.
        // Each piece carries how many of its ancestors were halved for an enclosure that failed.
        // The runs between kinks go in from the last; between two runs, the kink itself as
        // an empty piece `(k, k)`, whose one-sided angles are compared there.
        let mut stack: Vec<(f64, f64, Vec<usize>, u8)> = Vec::new();
        // A bend only cuts a run in two: no empty piece there, the curve being smooth.
        let mut ends: Vec<(f64, bool)> =
            Vec::with_capacity(self.kinks.len() + self.bends.len() + 2);
        ends.push((self.lo, false));
        ends.extend(self.kinks.iter().map(|&k| (k, true)));
        ends.extend(
            self.bends
                .iter()
                .filter(|b| !self.kinks.contains(b))
                .map(|&b| (b, false)),
        );
        ends.push((self.hi, false));
        ends.sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in ends.windows(2).rev() {
            let [(a, kink), (b, _)] = *w else { continue };
            stack.push((a, b, ask.clone(), 0));
            if kink {
                stack.push((a, a, ask.clone(), 0));
            }
        }
        let mut pieces = 0usize;
        // Per pair, the stretches from each end that its first-order term proves (see
        // [`Edgewise::tie_stretch`]), found when the pair first fails a piece.
        let mut ties: Vec<Option<[f64; 2]>> = vec![None; self.pairs.len()];
        while let Some((a, b, todo, misses)) = stack.pop() {
            if a == b {
                if let Some(v) = self.kink(a, &todo, budget) {
                    return v;
                }
                continue;
            }
            pieces += 1;
            if pieces > MAX_PIECES {
                return open(a, b, Why::Exhausted);
            }
            let at = match self.enclose(a, b, &todo, budget) {
                Ok(at) => at,
                Err(Miss::Budget) => return open(a, b, Why::Exhausted),
                Err(Miss::Enclosure) => {
                    let mid = 0.5 * (a + b);
                    if misses < MAX_MISSES && a < mid && mid < b && b - a > floor {
                        stack.push((mid, b, todo.clone(), misses + 1));
                        stack.push((a, mid, todo, misses + 1));
                        continue;
                    }
                    return open(a, b, Why::Enclosure);
                }
            };
            let mut left = Vec::new();
            for &k in &todo {
                let Some(&p) = self.pairs.get(k) else {
                    continue;
                };
                match at.test(p) {
                    Test::Clear => {}
                    Test::Near { cos_positive } => {
                        if self.parted(p, &at)
                            || self.within_tie(k, a, b, &mut ties, budget)
                            || self.centred(k, &at, a, b, budget)
                        {
                            continue;
                        }
                        if cos_positive && let Some(v) = self.swap(p, a, b, budget) {
                            return v;
                        }
                        left.push(k);
                    }
                }
            }
            if left.is_empty() {
                continue;
            }
            let mid = 0.5 * (a + b);
            let halves = a < mid && mid < b && b - a > floor;
            if self.excused(&at, &left, !halves) {
                continue;
            }
            if halves {
                stack.push((mid, b, left.clone(), misses));
                stack.push((a, mid, left, misses));
                continue;
            }
            return open(a, b, Why::Precision);
        }
        Verdict::Kept
    }

    /// **A two-fin pair within its spread** over a piece (PF2846): kept when its sine is
    /// certified nonzero over the piece with the sign it has at the middle. Two fins have one
    /// order however their angle moves, so they can only swap by the angle passing zero, `S =
    /// 0`; a sine bounded away from zero keeps it from doing so over the piece. How close the
    /// faces come there (within the spread, a near-tangency along the edge) is the contact
    /// classifier's and the crossing search's, as a two-fin pair tied at the middle is (74
    /// §66.2, decisions 1 and 2): this pass reports on a two-fin edge only a proved sign
    /// change. An oblique sweep near its fold limit leaves its cap at about a thousandth of a
    /// radian where its wall is about to fold, under the wall's spread `2 k rho` (its
    /// curvature there is large) though the angle never nears zero.
    fn parted(&self, p: Pair, at: &Leaves) -> bool {
        let (true, Some(&pa), Some(&pb)) = (self.legs.len() == 2, at.p.get(p.a), at.p.get(p.b))
        else {
            return false;
        };
        let (sine, _, _) = at.parts(pa, pb, p.spread);
        if p.theta > 0.0 {
            sine.lo > 0.0
        } else {
            sine.hi < 0.0
        }
    }

    /// **The centred form** (PF2785): pair `k` over `[a, b]`, whose box `at` did not show it,
    /// read by the mean value theorem, `S([a, b])` within `S(c) + dS/ds([a, b]) [a - c, b - c]`
    /// with `c` the middle, `S(c)` enclosed at that one parameter and `dS/ds` over the piece
    /// ([`Edgewise::slope`]). The box form's width grows with the piece times how fast the
    /// leavings turn (their common turn about the edge cancels in `S` but not in its box);
    /// this one's with the piece times how fast `S` itself changes, and with the square of the
    /// piece. So two faces leaving a curved edge a small angle apart all along it (a weld's
    /// crevice, about a thousandth of a radian, its leavings turning a whole turn round the
    /// weld's circle) are shown in hundreds of pieces where boxes need more than [`MAX_PIECES`]. Kept when the
    /// enclosed `S` clears the piece's margin `m` ([`Leaves::parts`] over `at`, an upper bound
    /// of the margin at every parameter of the piece), or, for two fins, is certified nonzero
    /// with its sign at the middle ([`Edgewise::parted`]'s reading). A sound enclosure, no
    /// tolerance chosen; four units of `budget` (the middle's two enclosures and the slope).
    ///
    /// The mean value form needs `S` continuous over the piece. `T` is (the runs are cut at
    /// the curve's kinks, [`kinks`]) and so are the pcurves, so `S` is wherever each leg's
    /// `N = S_u x S_v` is continuous over its use's uv box ([`smooth_normal`]). Across a
    /// knot line where a NURBS face is only `C^0` (a full-multiplicity knot, the face perhaps
    /// still `G^1`) `N` jumps in length and `S` with it (weld-review-5 F1: 24 of 252 pieces of
    /// a 90° edge missed `S` across one), and the slope's hull holds the two sides'
    /// derivatives but not the jump; such a piece is declined here and left to the box form,
    /// which holds both sides, and to halving.
    // perf: four more enclosures on each piece the boxes do not show, also where the centred
    // form does not show it either; rig checks of booleans/4879 and 23062 took 32.6 s -> 40.5 s
    // and 32.4 s -> 38.7 s (1140: 88 s, unchanged). Slow-down declared with PF2785's weld fix.
    fn centred(&self, k: usize, at: &Leaves, a: f64, b: f64, budget: &mut Budget) -> bool {
        let Some(&p) = self.pairs.get(k) else {
            return false;
        };
        let (Some(&pa), Some(&pb)) = (at.p.get(p.a), at.p.get(p.b)) else {
            return false;
        };
        let smooth = |i: usize| self.legs.get(i).is_some_and(|leg| smooth_normal(leg, a, b));
        if !(smooth(p.a) && smooth(p.b)) {
            return false;
        }
        let (_, _, m) = at.parts(pa, pb, p.spread);
        let c = 0.5 * (a + b);
        let Ok(mid) = self.enclose(c, c, &[k], budget) else {
            return false;
        };
        let (Some(&qa), Some(&qb)) = (mid.p.get(p.a), mid.p.get(p.b)) else {
            return false;
        };
        let (s0, _, _) = mid.parts(qa, qb, p.spread);
        let Some((slope, _)) = self.slope(p, a, b, budget) else {
            return false;
        };
        let sine = s0 + slope * (Ivl::new(a, b) - Ivl::from(c));
        if !sine.is_finite() {
            return false;
        }
        if self.legs.len() == 2 && p.theta > 0.0 {
            sine.lo > 0.0
        } else if self.legs.len() == 2 {
            sine.hi < 0.0
        } else {
            sine.lo > m || sine.hi < -m
        }
    }

    /// Whether `[a, b]` lies in a stretch from an end of the edge where pair `k` is proved
    /// by its first-order term ([`Edgewise::tie_stretch`]); the stretches are found on the
    /// pair's first failing piece and kept in `ties`.
    fn within_tie(
        &self,
        k: usize,
        a: f64,
        b: f64,
        ties: &mut [Option<[f64; 2]>],
        budget: &mut Budget,
    ) -> bool {
        let Some(slot) = ties.get_mut(k) else {
            return false;
        };
        let [lo, hi] = *slot.get_or_insert_with(|| {
            [
                self.tie_stretch(k, true, budget).unwrap_or(self.lo),
                self.tie_stretch(k, false, budget).unwrap_or(self.hi),
            ]
        });
        b <= lo || a >= hi
    }

    /// **A pair tied at an end** (the faces tangent at the edge's vertex, so the pair's
    /// angle goes to zero there and no piece at that end clears the spread, PF2437): the
    /// stretch from the end `e` (`lo` with `at_lo`, else `hi`) to an `x` over which its order
    /// is proved by the first-order term, `x` returned; `None` where the pair is not tied at
    /// `e` or nothing is proved.
    ///
    /// The pair is tied at `e` when `S(e)` lies within the margin and `C(e) > 0`. Then `x`
    /// is tried at `e` plus half, a quarter, ... of the run from `e` (to the first kink or
    /// bend), at most [`TIE_HALVINGS`] times, and taken where
    /// - `S(x)` clears the margin, with sign `sigma` (nearer `x` are not tried once it does
    ///   not: over a stretch proved monotone `|S|` only shrinks toward `e`), and
    /// - `dS/ds` over `[e, x]`, enclosed from the curve's second derivative, the pcurves'
    ///   first and the surfaces' second partials ([`Edgewise::slope`]), has the sign of
    ///   `sigma` away from `e`, so `S` is monotone there and `|S|` grows from `e` to `x`;
    /// - where `S` may still vanish, within `|S(e)| / min |dS/ds|` of `e` in the parameter,
    ///   lies within the edge's reach of the vertex (that length times `max |T|`): the
    ///   tangency itself, where the order is the vertex's, as at a pole.
    ///
    /// So the angle keeps its sign over `(e, x]` save at the vertex. Inside the stretch the
    /// spread's margin is not asked: the spread bounds a tie that persists along the edge,
    /// and here the certified first-order term shows the faces part from the vertex. No
    /// tolerance is chosen; each try is decided from enclosures alone, not a retry after a
    /// refusal (the stretch is a finer certificate for the pieces the margin cannot reach).
    fn tie_stretch(&self, k: usize, at_lo: bool, budget: &mut Budget) -> Option<f64> {
        let p = *self.pairs.get(k)?;
        let (e, side, dir) = if at_lo {
            (self.lo, Approach::Above, 1.0)
        } else {
            (self.hi, Approach::Below, -1.0)
        };
        let at = self.enclose_at(e, side, &[k], budget).ok()?;
        let (pa, pb) = (*at.p.get(p.a)?, *at.p.get(p.b)?);
        let (s0, c0, m0) = at.parts(pa, pb, p.spread);
        if !(c0.lo > 0.0 && s0.lo <= m0 && s0.hi >= -m0) {
            return None;
        }
        // The run from `e`: to the nearest kink or bend, else the other end.
        let cuts = self.kinks.iter().chain(&self.bends).copied();
        let far = if at_lo {
            cuts.filter(|&c| c > e).fold(self.hi, f64::min)
        } else {
            cuts.filter(|&c| c < e).fold(self.lo, f64::max)
        };
        let gap = s0.lo.abs().max(s0.hi.abs());
        let mut len = far - e;
        for _ in 0..TIE_HALVINGS {
            len *= 0.5;
            let x = e + len;
            if x == e {
                return None;
            }
            let at_x = self.enclose(x, x, &[k], budget).ok()?;
            let (px, qx) = (*at_x.p.get(p.a)?, *at_x.p.get(p.b)?);
            let (sx, _, mx) = at_x.parts(px, qx, p.spread);
            let sigma = if sx.lo > mx {
                1.0
            } else if sx.hi < -mx {
                -1.0
            } else {
                return None;
            };
            let (a, b) = if at_lo { (e, x) } else { (x, e) };
            let Some((slope, speed)) = self.slope(p, a, b, budget) else {
                continue;
            };
            // `dS/ds` signed away from `e`, with `S`'s sign at `x`.
            let away = slope * Ivl::from(dir * sigma);
            if away.lo > 0.0 && gap / away.lo * speed <= self.reach {
                return Some(x);
            }
        }
        None
    }

    /// `dS/ds` of pair `p` over `[a, b]` and the upper bound of `|T|` there: with
    /// `p_i = sense_i N_i x T`, `N_i = S_u x S_v` at the use's uv, `dS/ds = ((p_a' x p_b +
    /// p_a x p_b') . T + (p_a x p_b) . T'`, `p_i' = sense_i (N_i' x T + N_i x T')`,
    /// `N_i' = (S_uu u' + S_uv v') x S_v + S_u x (S_uv u' + S_vv v')`. Each factor is
    /// enclosed over the piece (the curve's jet to order 2, each pcurve's to order 1, each
    /// surface's to order 2 over the pcurve's box, [`Surface::swept_jet_over`]); `None`
    /// where one cannot be, two units of `budget` per call.
    fn slope(&self, p: Pair, a: f64, b: f64, budget: &mut Budget) -> Option<(Ivl, f64)> {
        budget.charge(2).ok()?;
        let s = Ivl::new(a, b);
        let jet = self.curve.jet_over::<Ivl, 2>(s, Approach::Above);
        let [t, dt] = jet.d;
        let leave = |i: usize| -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
            let leg = self.legs.get(i)?;
            let pj = leg.pc.jet_over::<Ivl, 1>(s, Approach::Above);
            let (uv, [duv]) = (pj.point, pj.d);
            let bx = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
            let j = leg.surface.swept_jet_over(one_period(leg.surface, bx))?;
            let n = j.su.cross(j.sv);
            let dn = (j.suu * duv.x + j.suv * duv.y).cross(j.sv)
                + j.su.cross(j.suv * duv.x + j.svv * duv.y);
            Some((
                n.cross(t) * leg.sense,
                (dn.cross(t) + n.cross(dt)) * leg.sense,
            ))
        };
        let (pa, da) = leave(p.a)?;
        let (pb, db) = leave(p.b)?;
        let slope = (da.cross(pb) + pa.cross(db)).dot(t) + pa.cross(pb).dot(dt);
        let speed = length_hi(t);
        (slope.is_finite() && speed.is_finite()).then_some((slope, speed))
    }

    /// The verdict at kink `k` between two certified runs: [`Verdict::Swapped`] for a pair of
    /// `todo` whose one-sided angles there are both within a quarter turn of zero with
    /// opposite certified signs (see the module doc); `None` otherwise, or when a side's
    /// leavings cannot be enclosed (each run already holds its side at `k`).
    fn kink(&self, k: f64, todo: &[usize], budget: &mut Budget) -> Option<Verdict> {
        let below = self.enclose_at(k, Approach::Below, todo, budget).ok()?;
        let above = self.enclose_at(k, Approach::Above, todo, budget).ok()?;
        for &i in todo {
            let p = *self.pairs.get(i)?;
            let sign = |at: &Leaves| -> Option<bool> {
                let (pa, pb) = (*at.p.get(p.a)?, *at.p.get(p.b)?);
                let (sine, cosine, m) = at.parts(pa, pb, p.spread);
                if cosine.lo <= 0.0 {
                    return None;
                }
                if sine.lo > m {
                    Some(true)
                } else if sine.hi < -m {
                    Some(false)
                } else {
                    None
                }
            };
            if let (Some(x), Some(y)) = (sign(&below), sign(&above))
                && x != y
            {
                let fins = [self.legs.get(p.a)?.fin, self.legs.get(p.b)?.fin];
                return Some(Verdict::Swapped {
                    fins,
                    at: Ivl::from(k),
                });
            }
        }
        None
    }

    /// `T` and each fin's leaving over `[a, b]` for the pairs `todo`.
    fn enclose(&self, a: f64, b: f64, todo: &[usize], budget: &mut Budget) -> Result<Leaves, Miss> {
        let t = self.curve.enclose_jet_over(a, b).d[0];
        self.leaves(a, b, t, todo, budget)
    }

    /// [`Edgewise::enclose`] at the one parameter `s`, `T` the limit from `side`.
    fn enclose_at(
        &self,
        s: f64,
        side: Approach,
        todo: &[usize],
        budget: &mut Budget,
    ) -> Result<Leaves, Miss> {
        let t = self.curve.jet_over::<Ivl, 1>(Ivl::from(s), side).d[0];
        self.leaves(s, s, t, todo, budget)
    }

    /// Each fin's leaving over `[a, b]` for the pairs `todo`, with `T` enclosed as `t`.
    fn leaves(
        &self,
        a: f64,
        b: f64,
        t: Vec3<Ivl>,
        todo: &[usize],
        budget: &mut Budget,
    ) -> Result<Leaves, Miss> {
        let mut need = vec![false; self.legs.len()];
        for p in todo.iter().filter_map(|&k| self.pairs.get(k)) {
            for i in [p.a, p.b] {
                if let Some(x) = need.get_mut(i) {
                    *x = true;
                }
            }
        }
        let used = need.iter().filter(|&&x| x).count() as u64;
        budget.charge(used).map_err(|_| Miss::Budget)?;
        let zero = Ivl::from(0.0);
        let mut p = vec![Vec3::new(zero, zero, zero); self.legs.len()];
        let mut normals = vec![None; self.legs.len()];
        for (((leg, &want), slot), normal) in self
            .legs
            .iter()
            .zip(&need)
            .zip(p.iter_mut())
            .zip(normals.iter_mut())
        {
            if !want {
                continue;
            }
            let n = leg_normal(leg, a, b).ok_or(Miss::Enclosure)?;
            *slot = n.cross(t) * leg.sense;
            *normal = Some(n);
        }
        Ok(Leaves { t, p, normals })
    }

    /// Tries to prove `p`'s angle crosses zero inside `[a, b]` (over which `C > 0`): `S` past
    /// its margin with opposite signs at the two ends; the bracket is narrowed by halving.
    fn swap(&self, p: Pair, a: f64, b: f64, budget: &mut Budget) -> Option<Verdict> {
        let sa = self.side(p, a, budget)?;
        let sb = self.side(p, b, budget)?;
        if sa == sb {
            return None;
        }
        let (mut lo, mut hi) = (a, b);
        for _ in 0..NARROW {
            let mid = 0.5 * (lo + hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            match self.side(p, mid, budget) {
                Some(x) if x == sa => lo = mid,
                Some(_) => hi = mid,
                None => break,
            }
        }
        let fins = [self.legs.get(p.a)?.fin, self.legs.get(p.b)?.fin];
        Some(Verdict::Swapped {
            fins,
            at: Ivl::new(lo, hi),
        })
    }

    /// The sign of `p`'s `S` at `s` where it is past the margin; `None` where it is not, a
    /// normal cannot be enclosed or the budget runs out.
    fn side(&self, p: Pair, s: f64, budget: &mut Budget) -> Option<bool> {
        let k = self.pairs.iter().position(|q| q.a == p.a && q.b == p.b)?;
        let at = self.enclose(s, s, &[k], budget).ok()?;
        let (pa, pb) = (*at.p.get(p.a)?, *at.p.get(p.b)?);
        let (sine, _, m) = at.parts(pa, pb, p.spread);
        if sine.lo > m {
            Some(true)
        } else if sine.hi < -m {
            Some(false)
        } else {
            None
        }
    }

    /// Whether a piece whose test failed is excused: a fin of one of the pairs `left` has a
    /// degenerate normal over the piece, its box no longer than [`SMALL`] of the normal at
    /// the middle, or (only for a piece that cannot be halved, `floor`) holding zero. The
    /// piece then lies within about [`SMALL`] of the edge's scale from a pole or apex of
    /// that face's parameterization, where the normal orders nothing; the pieces either
    /// side still carry the certificate. A wide piece's box may hold zero by
    /// overestimation alone, so above the floor only the length counts.
    /// A piece over which the curve is stationary is excused too (see the module doc).
    fn excused(&self, at: &Leaves, left: &[usize], floor: bool) -> bool {
        if length_hi(at.t) <= SMALL * self.speed {
            return true;
        }
        let mid = 0.5 * (self.lo + self.hi);
        left.iter()
            .filter_map(|&k| self.pairs.get(k))
            .flat_map(|p| [p.a, p.b])
            .any(|i| {
                let (Some(leg), Some(Some(n))) = (self.legs.get(i), at.normals.get(i)) else {
                    return false;
                };
                if floor && holds_zero(*n) {
                    return true;
                }
                let m = *leg
                    .middle
                    .get_or_init(|| leg_normal(leg, mid, mid).map_or(0.0, length_lo));
                length_hi(*n) <= SMALL * m
            })
    }

    /// Whether pair `k` keeps its order along the whole edge in closed form: both fins lie
    /// on one analytic surface that meets itself nowhere (a seam, or a face split along
    /// the edge) and run opposite ways. Both uvs then name the same point up to a period,
    /// so the normals agree and the leaving directions are exact opposites everywhere
    /// (`C = -|p|^2`, angle pi), save where the normal vanishes (a pole or apex), which
    /// orders nothing.
    fn opposed(&self, k: usize) -> bool {
        let Some(p) = self.pairs.get(k) else {
            return false;
        };
        let (Some(a), Some(b)) = (self.legs.get(p.a), self.legs.get(p.b)) else {
            return false;
        };
        let simple = match a.surface {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => {
                true
            }
            Surface::Torus(t) => t.minor().mm() <= t.major().mm(),
            _ => false,
        };
        simple && a.surface == b.surface && a.sense.lo * b.sense.lo < 0.0
    }
}

/// The knots strictly inside `(lo, hi)` across which `curve` is only `C^0` (a NURBS curve's
/// knots of multiplicity at least its degree), in order; none for the analytic kinds.
fn kinks(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let p = n.degree();
    let mut out: Vec<f64> = Vec::new();
    let knots = n.knots();
    let mut run = (f64::NAN, 0usize);
    for (i, &k) in knots.iter().enumerate() {
        run = if k == run.0 { (k, run.1 + 1) } else { (k, 1) };
        // The run's last copy is `i`; `i + 1 - run` its first.
        if run.1 == p.max(1) && lo < k && k < hi && jumps(n, k, (i + 1).saturating_sub(run.1)) {
            out.push(k);
        }
    }
    out
}

/// Where `curve`'s runs over `(lo, hi)` are cut so that each turns at most [`RUN_TURN`]
/// (`PF1727`), by a bound on the turning of its tangent: the halvings an enclosure may make
/// ([`MAX_MISSES`]) are then counted from a run that turns half a turn at most, however
/// many turns the edge makes (a thread's helix, one edge round all its turns, `PF1713`).
///
/// - **A circle** turns by its parameter, an angle: a cut every [`RUN_TURN`] of it.
/// - **A spline** with positive weights turns no more over a stretch than the control
///   polygon of the stretch does: a rational B-spline is variation diminishing, so a height
///   along any direction has no more extrema on the curve than on its polygon, and the
///   total turning of a curve is the mean count of those extrema times `pi` (Fary); knot
///   insertion cuts corners, so the stretch's own polygon turns no more than the original
///   legs over it. A cut goes at the first knot at which the turning of the legs since the
///   last cut (the corners from the first control point of the last cut's span to the last
///   of the knot's) passes [`RUN_TURN`]; one span that turns further alone is one run.
///   For a helix (a screw's path row, rational quadratic arcs) that is about half a turn.
/// - **Other curves** (lines; ellipses, parabolas and hyperbolas, each under a turn) are not
///   cut, as before.
///
/// The cuts only seed the certificate's pieces: every piece is still proved on its own, so a
/// loose bound costs pieces, never soundness.
fn bends(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    match curve {
        Curve::Circle(_) => {
            let n = ((hi - lo) / RUN_TURN).ceil();
            if !(n.is_finite() && n > 1.0) {
                return Vec::new();
            }
            (1..n as usize)
                .map(|k| lo + k as f64 * RUN_TURN)
                .filter(|&t| t < hi)
                .collect()
        }
        Curve::Nurbs(n) => spline_bends(n, lo, hi),
        _ => Vec::new(),
    }
}

/// [`bends`] for a spline.
fn spline_bends(n: &scx_nurbs::NurbsCurve<3>, lo: f64, hi: f64) -> Vec<f64> {
    if n.weights()
        .is_some_and(|w| w.iter().any(|&w| w <= 0.0 || w.is_nan()))
    {
        return Vec::new();
    }
    let pts = n.points();
    let p = n.degree();
    // The turn at each control point: between the last non-zero leg before it and the
    // first after it (zero where there is none).
    let leg = |i: usize| -> Option<Vec3> {
        let (a, b) = (pts.get(i)?, pts.get(i + 1)?);
        let d = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        (d.length() > 0.0).then_some(d)
    };
    let mut turn = vec![0.0; pts.len()];
    let mut before: Option<Vec3> = None;
    for i in 0..pts.len().saturating_sub(1) {
        if let Some(d) = leg(i) {
            if let (Some(b), Some(t)) = (before, turn.get_mut(i)) {
                *t = fmath::atan2(b.cross(d).length(), b.dot(d));
            }
            before = Some(d);
        }
    }
    // The running sum of turns through control point `i`.
    let mut upto = Vec::with_capacity(turn.len());
    let mut sum = 0.0;
    for t in &turn {
        sum += t;
        upto.push(sum);
    }
    let through = |i: usize| upto.get(i.min(upto.len().saturating_sub(1))).copied();
    let knots = n.knots();
    let mut out = Vec::new();
    // The first control point the current run's first span depends on.
    let mut from: Option<usize> = None;
    for (j, w) in knots.windows(2).enumerate() {
        let [a, b] = *w else { continue };
        // Span `j` is `[a, b]`, on control points `j - p ..= j`.
        if b <= a || b <= lo || a >= hi {
            continue;
        }
        let first = j.saturating_sub(p);
        let start = *from.get_or_insert(first);
        let (Some(end), Some(base)) = (through(j), start.checked_sub(1).map_or(Some(0.0), through))
        else {
            return out;
        };
        if end - base > RUN_TURN && a > lo && start < first {
            out.push(a);
            from = Some(first);
        }
    }
    out
}

/// Whether the derivative of `n` jumps at knot `k`, whose run of copies starts at index
/// `first` of the knots: its one-sided values differ by more than [`TIED`] of the larger, or
/// either cannot be read. A traced edge stores its Hermite pieces as Bezier spans, every
/// inner knot at full multiplicity with the derivative continuous across it (research 74
/// §89: 22,000 such knots on one edge, each a run of its own, spent [`MAX_PIECES`] a quarter
/// of the way along). Leaving such a knot uncut is sound either way: a piece over it
/// encloses both sides' derivatives.
///
/// **The derivatives from the control legs** (research 74, `MR1v`). Where `k` has
/// multiplicity exactly the degree `p`, the curve passes through the one control point
/// `P_j` there (`j = first - 1`), and its one-sided derivatives are its legs (the first
/// derivative's control points, Piegl-Tiller (3.4), with the quotient rule at `w = w_j`):
///
/// `C'(k-) = p w_{j-1} (P_j - P_{j-1}) / (w_j (U_{j+p} - U_j))`,
/// `C'(k+) = p w_{j+1} (P_{j+1} - P_j) / (w_j (U_{j+p+1} - U_{j+1}))`.
///
/// Only differences of neighbouring points enter, so the rounding is relative to the legs
/// and the answer does not depend on where the curve sits. Evaluating the jet instead sums
/// `w P` about the origin: a body taken 1e6 out reads a smooth knot's derivative with a
/// relative error near 1e-7, past [`TIED`], and the fillets' far rails had 7,411 false
/// kinks on two edges (74 §105). Any other run (a degree-0 curve, a run past the degree,
/// legs off the ends) reads the jet as before.
fn jumps(n: &scx_nurbs::NurbsCurve<3>, k: f64, first: usize) -> bool {
    let legs = legs(n, k, first).or_else(|| {
        let (Ok((_, [below])), Ok((_, [above]))) = (
            n.jet::<1>(k, Approach::Below),
            n.jet::<1>(k, Approach::Above),
        ) else {
            return None;
        };
        Some((below, above))
    });
    let Some((below, above)) = legs else {
        return true;
    };
    let (mut gap, mut size) = (0.0f64, 0.0f64);
    for (x, y) in below.iter().zip(&above) {
        gap = gap.max((x - y).abs());
        size = size.max(x.abs()).max(y.abs());
    }
    // A NaN fails the comparison and reads as a jump.
    let tied = gap <= TIED * size;
    !tied
}

/// The one-sided derivatives at `k` from the control legs (see [`jumps`]), or `None`
/// where the run starting at `first` is not exactly `p` long, `p` is 0, or a leg would
/// reach off the control points.
fn legs(n: &scx_nurbs::NurbsCurve<3>, k: f64, first: usize) -> Option<([f64; 3], [f64; 3])> {
    let p = n.degree();
    let u = n.knots();
    let pts = n.points();
    let j = first.checked_sub(1)?;
    if p == 0 || u.get(j + p) != Some(&k) || u.get(j + p + 1).is_none_or(|&x| x == k) {
        return None;
    }
    let (Some(a), Some(b), Some(c)) = (pts.get(j.checked_sub(1)?), pts.get(j), pts.get(j + 1))
    else {
        return None;
    };
    let w = |i: usize| n.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let (wa, wb, wc) = (w(j - 1)?, w(j)?, w(j + 1)?);
    let d0 = k - *u.get(j)?;
    let d1 = *u.get(j + p + 1)? - k;
    let pf = p as f64;
    let (fa, fc) = (pf * wa / (wb * d0), pf * wc / (wb * d1));
    let [ax, ay, az] = *a;
    let [bx, by, bz] = *b;
    let [cx, cy, cz] = *c;
    Some((
        [fa * (bx - ax), fa * (by - ay), fa * (bz - az)],
        [fc * (cx - bx), fc * (cy - by), fc * (cz - bz)],
    ))
}

/// [`Verdict::Open`] over `[a, b]`.
const fn open(a: f64, b: f64, why: Why) -> Verdict {
    Verdict::Open {
        at: Ivl::new(a, b),
        why,
    }
}

/// The normal box of `leg`'s face over its use's uv over `[a, b]`, the box cut to the
/// surface's domain ([`one_period`]): an enclosure of a pcurve ending on the domain's edge
/// may poke past it by its rounding, where a bounded surface has no normal.
fn leg_normal(leg: &Leg<'_>, a: f64, b: f64) -> Option<Vec3<Ivl>> {
    let uv = leg.pc.enclose_over(a, b);
    let bx = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
    let bx = one_period(leg.surface, bx);
    if leg.stalled {
        return leg.surface.stalled_normal_over(bx);
    }
    leg.surface.normal_over(bx)
}

/// Whether `leg`'s face normal `N = S_u x S_v` is continuous over its use's uv box over
/// `[a, b]` ([`Edgewise::centred`]): an analytic kind's partials are smooth everywhere (a
/// periodic seam included; a pole gives `N = 0`, which fails closed); a NURBS face's are
/// where the box crosses no inner knot line of multiplicity at least the degree in its
/// direction and no place one period meets the next (a closed net need not cross its seam smoothly),
/// [`NurbsSurface::knot_lines`](scx_nurbs_surface::NurbsSurface::knot_lines). Such a knot
/// line counts whether or not the partials jump there: declining costs pieces, never
/// soundness. A procedural face (its definition's profile may have such knots) and a box
/// that is not finite are not shown smooth.
fn smooth_normal(leg: &Leg<'_>, a: f64, b: f64) -> bool {
    match leg.surface {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => true,
        Surface::Nurbs(n) => {
            let uv = leg.pc.enclose_over(a, b);
            [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)]
                .into_iter()
                .all(|(axis, r)| {
                    let (lo, hi) = n.knot_vector(axis).ends();
                    let (p, seam) = (n.degree(axis), n.period(axis).is_some());
                    // A bounded direction's ends are no crossing: the box past one is its
                    // rounding, cut off where the normal is read ([`leg_normal`]).
                    r.lo.is_finite()
                        && r.hi.is_finite()
                        && n.knot_lines(axis, r.lo, r.hi).all(|l| {
                            if l.own == lo || l.own == hi {
                                !seam
                            } else {
                                l.times < p
                            }
                        })
                })
        }
        // A procedural face, and any kind to come.
        _ => false,
    }
}

/// Whether every component's interval holds zero.
fn holds_zero(n: Vec3<Ivl>) -> bool {
    [n.x, n.y, n.z].iter().all(|c| c.lo <= 0.0 && 0.0 <= c.hi)
}

/// The lower bound of a vector's length.
fn length_lo(v: Vec3<Ivl>) -> f64 {
    let low = |c: Ivl| {
        if c.lo > 0.0 {
            c.lo
        } else if c.hi < 0.0 {
            -c.hi
        } else {
            0.0
        }
    };
    let (x, y, z) = (low(v.x), low(v.y), low(v.z));
    (x * x + y * y + z * z).sqrt()
}

/// The upper bound of a vector's length.
fn length_hi(v: Vec3<Ivl>) -> f64 {
    (v.x * v.x + v.y * v.y + v.z * v.z).sqrt().hi
}

/// Why a piece's leavings were not enclosed.
enum Miss {
    /// The budget ran out.
    Budget,
    /// A normal could not be enclosed.
    Enclosure,
}

/// The tangent and each fin's leaving over a piece (zero for fins not asked).
struct Leaves {
    t: Vec3<Ivl>,
    p: Vec<Vec3<Ivl>>,
    /// Each enclosed fin's normal box over the piece.
    normals: Vec<Option<Vec3<Ivl>>>,
}

/// How a pair stands over a piece.
enum Test {
    /// Its angle stays out of `[-w, w]`.
    Clear,
    /// Not shown; `cos_positive` when `C > 0` over the piece (the angle is within a quarter
    /// turn of zero, so a sign change of `S` is a crossing of zero).
    Near { cos_positive: bool },
}

impl Leaves {
    /// `S`, `C` and the margin `m` of the leavings `pa`, `pb` with spread `w`.
    fn parts(&self, pa: Vec3<Ivl>, pb: Vec3<Ivl>, w: f64) -> (Ivl, Ivl, f64) {
        let sine = pa.cross(pb).dot(self.t);
        let cosine = pa.dot(pb);
        let m = (Ivl::from(w)
            * Ivl::from(length_hi(pa))
            * Ivl::from(length_hi(pb))
            * Ivl::from(length_hi(self.t)))
        .hi;
        (sine, cosine, m)
    }

    fn test(&self, p: Pair) -> Test {
        let (Some(&pa), Some(&pb)) = (self.p.get(p.a), self.p.get(p.b)) else {
            return Test::Near {
                cos_positive: false,
            };
        };
        let (sine, cosine, m) = self.parts(pa, pb, p.spread);
        if !(sine.is_finite() && cosine.is_finite() && m.is_finite()) {
            return Test::Near {
                cos_positive: false,
            };
        }
        if cosine.hi < 0.0 || sine.lo > m || sine.hi < -m {
            Test::Clear
        } else {
            Test::Near {
                cos_positive: cosine.lo > 0.0,
            }
        }
    }
}

/// The radial order of every curve edge of `body` with two fins or more, the edges sharing
/// what is left of `budget` as the gaps do (74 R6).
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let zone = body.resolution().zone().mm();
    let contact = body.resolution().contact();
    let mut out = Found::default();
    let edges: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| e.fins().len() >= 2 && matches!(e.shape(), EdgeShape::Curve { .. }))
        .collect();
    let n = edges.len();
    for (i, edge) in edges.into_iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        one(edge, zone, contact, &mut sub, &mut out);
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(out)
}

/// Whether the angles of an edge's consecutive pairs, none tied, turn once about it
/// (always so with one pair, the two gaps of a two-fin edge).
fn turns_once(thetas: &[f64]) -> bool {
    if thetas.len() < 2 {
        return true;
    }
    let turn: f64 = thetas
        .iter()
        .map(|&t| if t > 0.0 { t } else { t + TAU })
        .sum();
    (0.5 * TAU..1.5 * TAU).contains(&turn)
}

/// One edge's order into `out`; `contact` is the body's contact tolerance, which a tie is
/// read past ([`sections`]).
fn one(edge: Edge<'_>, zone: f64, contact: Length, budget: &mut Budget, out: &mut Found) {
    let id = edge.id();
    let Some(w) = Edgewise::new(edge, zone) else {
        let at = match edge.shape() {
            EdgeShape::Curve { interval, .. } => Ivl::new(interval.min(), interval.max()),
            EdgeShape::Collapsed => Ivl::from(0.0),
        };
        out.undecided.push(Undecided::RadialOrder {
            edge: id,
            at,
            why: Why::Enclosure,
        });
        return;
    };
    let two = w.pairs().len() == 1;
    let thetas: Vec<f64> = if w.pairs().iter().any(|p| p.tied()) {
        // A two-fin fold is the contact classifier's; a tie among more fins is read past
        // the tangent faces' band where their sections allow, else not decided.
        if two {
            return;
        }
        let Some(read) = sections::tie_angles(&w, edge, zone, contact) else {
            out.undecided.push(Undecided::RadialOrder {
                edge: id,
                at: w.interval(),
                why: Why::Tangent,
            });
            return;
        };
        read
    } else {
        w.pairs().iter().map(|p| p.theta).collect()
    };
    if !turns_once(&thetas) {
        let s = 0.5 * (w.lo + w.hi);
        out.list.push(Finding::RadialOrder {
            edge: id,
            fins: None,
            at: Ivl::from(s),
        });
        return;
    }
    // A tied pair's order, read past the band, holds along the whole line edge: its faces'
    // sections are the same at every point of it. The others are certified.
    let ask: Vec<usize> = (0..w.pairs().len())
        .filter(|&k| w.pairs().get(k).is_some_and(|p| !p.tied()))
        .collect();
    match w.certify(&ask, budget) {
        Verdict::Kept => {}
        Verdict::Swapped { fins, at } => out.list.push(Finding::RadialOrder {
            edge: id,
            fins: Some(fins),
            at,
        }),
        Verdict::Open { at, why } => {
            out.undecided
                .push(Undecided::RadialOrder { edge: id, at, why });
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use scx_brep::Document;
    use scx_num::budget::Budget;
    use scx_num::interval::Ivl;
    use scx_testkit::bodies::{Kind, generate};

    use super::kinked::{self, Cfg};
    use super::{Edgewise, bends, kinks, smooth_normal};

    /// `S` of pair `k` at the one parameter `s`.
    fn sine_at(w: &Edgewise<'_>, k: usize, s: f64) -> Ivl {
        let p = w.pairs[k];
        let at = w
            .enclose(s, s, &[k], &mut Budget::unlimited())
            .ok()
            .unwrap();
        at.parts(at.p[p.a], at.p[p.b], p.spread).0
    }

    /// PF2437: the first-order term `dS/ds` ([`Edgewise::slope`]) over a piece holds the
    /// difference quotient of `S` between the piece's ends (the mean value theorem), on
    /// every pair of every curve edge of a cylinder, a sphere and a torus body, so its sign
    /// is a sound reading of which way the pair's angle moves.
    #[test]
    fn a_pairs_slope_holds_its_difference_quotient() {
        let mut asked = 0;
        for kind in [Kind::Cylinder, Kind::Sphere, Kind::Torus] {
            let body = generate(kind, 1, 2)
                .unwrap()
                .draft
                .finish(&Document::default())
                .map_err(|u| u.cause)
                .unwrap()
                .0;
            let zone = body.resolution().zone().mm();
            for edge in body.edges().filter(|e| e.fins().len() >= 2) {
                let Some(w) = Edgewise::new(edge, zone) else {
                    continue;
                };
                for k in 0..w.pairs.len() {
                    for f in [0.1, 0.37, 0.8] {
                        let a = w.lo + f * (w.hi - w.lo);
                        let b = a + 1e-3 * (w.hi - w.lo);
                        let Some((slope, _)) = w.slope(w.pairs[k], a, b, &mut Budget::unlimited())
                        else {
                            continue;
                        };
                        let q = (sine_at(&w, k, b) - sine_at(&w, k, a)) / Ivl::from(b - a);
                        assert!(
                            q.lo <= slope.hi && slope.lo <= q.hi,
                            "{kind:?} {:?} pair {k}: quotient {q:?} slope {slope:?}",
                            edge.id()
                        );
                        asked += 1;
                    }
                }
            }
        }
        assert!(asked > 20, "{asked}");
    }

    fn cubic(knots: Vec<f64>) -> Curve {
        let n = knots.len() - 4;
        let pts = (0..n).map(|i| [i as f64, 0.0, 0.0]).collect();
        through(knots, pts)
    }

    fn through(knots: Vec<f64>, pts: Vec<[f64; 3]>) -> Curve {
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap(),
        ))
    }

    /// A cubic is `C^0` across a knot of multiplicity 3 and `C^1` or smoother across one of
    /// 2 or 1: only the first can be kinks, only those strictly inside the interval, and
    /// only where the derivative does jump (the left and right control legs differ).
    #[test]
    fn kinks_are_the_knots_where_the_derivative_jumps() {
        let c = cubic(vec![
            0., 0., 0., 0., 0.5, 1., 1., 1., 2., 2., 2.5, 3., 3., 3., 3.,
        ]);
        assert_eq!(kinks(&c, 0.0, 3.0), vec![1.0]);
        assert_eq!(kinks(&c, 1.0, 3.0), Vec::<f64>::new());
        let knots = vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.];
        // Bezier spans with a corner at each inner knot: legs (1, 0) in, (0, 1) out at 1,
        // (0, 1) in, (2, 1) out at 2.
        let corners = through(
            knots.clone(),
            [
                [0., 0.],
                [1., 0.],
                [2., 0.],
                [3., 0.],
                [3., 1.],
                [3., 2.],
                [3., 3.],
                [5., 4.],
                [7., 5.],
                [9., 6.],
            ]
            .map(|[x, y]| [x, y, 0.0])
            .to_vec(),
        );
        assert_eq!(kinks(&corners, 0.0, 3.0), vec![1.0, 2.0]);
        assert_eq!(kinks(&corners, 0.0, 1.5), vec![1.0]);
        // The same knots on points evenly spaced along a line: every leg is (1, 0), the
        // derivative is continuous, and no knot is a kink (a traced edge's Bezier spans).
        assert_eq!(kinks(&cubic(knots), 0.0, 3.0), Vec::<f64>::new());
    }

    /// Rational Bezier spans of a parabola's Hermite pieces, `n` spans `h` long (`h` a
    /// power of two), the whole moved by `o`. Each junction `J` is placed first (rounded to
    /// its place) and its two inner neighbours at `J -+ (h / 2) T`, `T = (1, t / 4, 0)`,
    /// which is exact; with the inner weights both 0.9, the legs into and out of `J` are
    /// equal, so the curve is exactly `C^1` at its knots wherever it sits, as a traced
    /// blend rail is.
    fn hermite(n: usize, h: f64, o: [f64; 3]) -> Curve {
        let mut knots = vec![0.0; 4];
        for m in 1..n {
            knots.extend([m as f64; 3]);
        }
        knots.extend([n as f64; 4]);
        let junction = |m: usize| {
            let t = m as f64 * h;
            let j = [t + o[0], 0.125 * t * t + o[1], o[2]];
            let l = [0.5 * h, 0.125 * h * t, 0.0];
            (j, l)
        };
        let mut pts = Vec::new();
        let mut weights = Vec::new();
        for m in 0..n {
            let (j0, l0) = junction(m);
            let (j1, l1) = junction(m + 1);
            if m == 0 {
                pts.push(j0);
                weights.push(1.0);
            }
            pts.push([j0[0] + l0[0], j0[1] + l0[1], j0[2]]);
            pts.push([j1[0] - l1[0], j1[1] - l1[1], j1[2]]);
            pts.push(j1);
            weights.extend([0.9, 0.9, 1.0]);
        }
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, Some(weights)).unwrap(),
        ))
    }

    /// `MR1v`: a smooth knot is smooth wherever the curve sits. In place and a million out
    /// the Hermite junctions are no kinks (the jet, its weighted points summed about the
    /// origin, read the far ones as jumps), and the legs' derivatives are the jet's in place.
    #[test]
    fn smooth_knots_stay_smooth_far_out() {
        let n = 40;
        let near = hermite(n, 1.0 / 64.0, [0.0; 3]);
        let far = hermite(n, 1.0 / 64.0, [1.0e6 / 3.0, -1.0e6, 1.0e6 + 0.1]);
        let top = n as f64;
        assert_eq!(kinks(&near, 0.0, top), Vec::<f64>::new());
        assert_eq!(kinks(&far, 0.0, top), Vec::<f64>::new());
        let Curve::Nurbs(c) = &near else {
            unreachable!()
        };
        for m in 1..n {
            let k = m as f64;
            let (below, above) = super::legs(c, k, 3 * m + 1).unwrap();
            let (_, [jb]) = c.jet::<1>(k, scx_nurbs::Approach::Below).unwrap();
            let (_, [ja]) = c.jet::<1>(k, scx_nurbs::Approach::Above).unwrap();
            for i in 0..3 {
                assert!((below[i] - jb[i]).abs() <= 1e-12, "{m} {below:?} {jb:?}");
                assert!((above[i] - ja[i]).abs() <= 1e-12, "{m} {above:?} {ja:?}");
            }
        }
        // A corner far out is still a kink: bend the legs out of one junction.
        let Curve::Nurbs(f) = &far else {
            unreachable!()
        };
        let mut pts = f.points().to_vec();
        pts[3 * 7 + 1][2] += 0.001;
        let bent = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(3, f.knots().to_vec()).unwrap(),
                pts,
                f.weights().map(<[f64]>::to_vec),
            )
            .unwrap(),
        ));
        assert_eq!(kinks(&bent, 0.0, top), vec![7.0]);
    }

    /// A spline's runs are cut where its control polygon has turned past half a turn
    /// (`PF1727`): the unit circle as four rational quarter arcs turns a quarter at each
    /// square corner, so it is cut once, half way; twice round (a helix's path row is the
    /// same arcs, lifted) it is cut every half turn; a line is not cut.
    #[test]
    fn bends_cut_a_spline_every_half_turn_of_its_polygon() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let circle = |turns: usize| {
            let corners = [
                [1., 0.],
                [1., 1.],
                [0., 1.],
                [-1., 1.],
                [-1., 0.],
                [-1., -1.],
                [0., -1.],
                [1., -1.],
            ];
            let mut pts = Vec::new();
            let mut weights = Vec::new();
            let mut knots = vec![0.0; 3];
            for q in 0..4 * turns {
                let [a, b] = [corners[(2 * q) % 8], corners[(2 * q + 1) % 8]];
                pts.push([a[0], a[1], q as f64]);
                pts.push([b[0], b[1], q as f64 + 0.5]);
                weights.extend([1.0, w]);
                if q > 0 {
                    knots.extend([q as f64; 2]);
                }
            }
            pts.push([1.0, 0.0, (4 * turns) as f64]);
            weights.push(1.0);
            knots.extend([(4 * turns) as f64; 3]);
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(weights)).unwrap(),
            ))
        };
        assert_eq!(bends(&circle(1), 0.0, 4.0), vec![2.0]);
        assert_eq!(bends(&circle(3), 0.0, 12.0), vec![2.0, 4.0, 6.0, 8.0, 10.0]);
        assert_eq!(bends(&circle(3), 1.0, 5.0), vec![3.0]);
        let line = through(
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            (0..4).map(|i| [f64::from(i), 0.0, 0.0]).collect(),
        );
        assert!(bends(&line, 0.0, 1.0).is_empty());
    }

    /// weld-review-5 F1: the centred form ([`Edgewise::centred`]) reads `S` by the mean value
    /// theorem, so it holds `S` only where `S` is continuous over the piece. On a block edge
    /// whose bumped faces cross along it ([`kinked`]), one face reparameterised along the edge
    /// with a knot of full multiplicity (`G^1`, its partial along the edge jumping, so its
    /// normal's length and `S` jump there; 24 of 252 pieces of a flat 90° edge missed `S`
    /// before the fix), every dyadic piece the form is asked on ([`smooth_normal`] for both
    /// fins) holds `S` at 63 points inside it, and the pieces across the knot line are
    /// declined. Without the knot nothing is declined.
    #[test]
    fn the_centred_form_is_asked_only_where_it_holds_s() {
        let b = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
        let edges: Vec<_> = b
            .edges()
            .filter(|e| {
                matches!(e.shape(), scx_brep::EdgeShape::Curve { .. }) && e.fins().len() == 2
            })
            .map(scx_brep::Edge::id)
            .take(4)
            .collect();
        let configs = [
            (0.0, None),
            (0.0, Some((0.1, 0.5))),
            (110.0, None),
            (110.0, Some((0.1, 0.5))),
            (110.0, Some((0.3, 0.7))),
            (110.0, Some((0.5, 0.02))),
        ];
        for (k, kink) in configs {
            let (mut asked, mut declined) = (0, 0);
            for &edge in &edges {
                let body = kinked::swapped(&b, edge, Cfg { k, a: 0.6, kink });
                let e = body.edge(edge).unwrap();
                let w = Edgewise::new(e, body.resolution().zone().mm()).unwrap();
                for (kk, p) in w.pairs.iter().enumerate() {
                    for depth in 0..6 {
                        let n = 1u32 << depth;
                        for i in 0..n {
                            let at = |j: u32| w.lo + (w.hi - w.lo) * f64::from(j) / f64::from(n);
                            let (a, bb) = (at(i), at(i + 1));
                            if !(smooth_normal(&w.legs[p.a], a, bb)
                                && smooth_normal(&w.legs[p.b], a, bb))
                            {
                                declined += 1;
                                continue;
                            }
                            let c = 0.5 * (a + bb);
                            let s0 = sine_at(&w, kk, c);
                            let (slope, _) = w.slope(*p, a, bb, &mut Budget::unlimited()).unwrap();
                            let bound = s0 + slope * (Ivl::new(a, bb) - Ivl::from(c));
                            asked += 1;
                            // Inside the piece: an end on the knot line reads the side past it.
                            for j in 1..64 {
                                let x = a + (bb - a) * f64::from(j) / 64.0;
                                let sx = sine_at(&w, kk, x);
                                assert!(
                                    sx.hi >= bound.lo && sx.lo <= bound.hi,
                                    "K {k} kink {kink:?} edge {edge:?} [{a}, {bb}] x {x}: \
                                     S {sx:?} outside {bound:?}"
                                );
                            }
                        }
                    }
                }
            }
            assert!(asked > 200, "K {k} kink {kink:?}: {asked} asked");
            if kink.is_some() {
                assert!(declined > 0, "K {k} kink {kink:?}: none declined");
            } else {
                assert_eq!(declined, 0, "K {k}");
            }
        }
    }
}
