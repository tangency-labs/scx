// Written for solidcorex. Apache-2.0.
//! The nearest and the farthest points of two curves (row `PT410`): the one answer of the
//! pin's `Curve::global_curve_solve` for `Minimize`, `Maximize`, `ProjectedMinimize` and
//! `ProjectedMaximize` with `SolutionRequested::Single`.
//!
//! The pin runs its global solver over the two curves' caches: boxes culled against the best
//! answer so far (`CcGlobalSolver::may_contain_answers`), a Newton solve in each pair of leaves
//! (`curve_solve_newton`, `local_curve_solve`), the answers filtered and the best kept. Here
//! the same branch and bound runs over pairs of parameter ranges, one of each curve, with every
//! bound proved: each curve's points over its range are enclosed, so the
//! distances over a pair of ranges lie in an interval. A pair whose interval cannot beat the
//! best answer by more than the tolerance is dropped, and the pair with the most promising
//! bound is halved next, on the curve whose points spread wider. The search ends when no pair
//! left can beat the best answer by more than the tolerance: the answer is then within the
//! tolerance of the true extreme. No Newton step is needed: the best point evaluated is the
//! answer.
//!
//! | pin | here |
//! |---|---|
//! | `Minimize`, `Maximize` with `Single` | [`Curve::pair_extreme`] with [`PairGoal::Nearest`], [`PairGoal::Farthest`] and [`Seen::Whole`] |
//! | `ProjectedMinimize`, `ProjectedMaximize` along `opt_vectors[0]` (`n × d × n`, so scaled by `|n|²`) | [`Seen::Along`]: the same measure |
//! | the caches' boxes and `may_contain_answers` | the enclosures of the two curves over each pair of ranges |
//! | the Newton solve in each pair of leaves, its filter and `projected_minimum_stationary` | the best point evaluated, proved within the tolerance of the extreme |
//! | a projected `Single` maximum's feasible witnesses and corner bounds | the ranges' corners are the first points evaluated; every bound is proved |
//! | `dist_tol` | the tolerance the answer is proved within |
//! | `Normalize`, `AtDistance`, the projected and directed operations with `All` (`FindCcNormalEnfo`'s equations, its Newton solve and the pin's line test) | [`Curve::pair_zeros`] with [`PairEquations`]: every answer, each proved unique in its pair of ranges by the Krawczyk test, or a pair spreading under the tolerance |
//! | `ProjectedTangency`'s squared crosses `|f′ × v|²`, `|g′ × v|²` (each answer a double zero) and its `ProjectedGapShort` refusal | [`PairEquations::Tangent`]: the signed crosses, so an answer is a simple zero the Krawczyk test can prove; a crossing seen along the view is an answer |
//! | `SignedPivotMinimize`'s second equation, `r_f cos α_f = ±r_g cos α_g` with the sign from the tangents' sides | [`PairEquations::Pivot`]: the tangents' angles to the radii equal modulo a half turn (`σ_A κ_B = σ_B κ_A`), the stationary pairs of the angle turned; the pin's also holds at mirrored angles |
//! | a line of answers (the pin's `RangeOfValues`) | a stretch, [`PairZero::to`] |
//! | `ProjectedIntersect`, `PerspectiveIntersect`, `RotatedProjectedIntersect` (`CciGlobalSolver` on the projected curves: the box culls, a segment pair's closed form, the chord tests, `SimpleCoincidenceChecker` and Newton from guesses) | [`PairEquations::Crossing`], [`PairEquations::Sighted`], [`PairEquations::Turned`]: two equations whose zeros are the pairs that meet in the picture, an overlap a stretch |
//! | `Signed3dDirectedMinimize`, `SignedPivotMinimize`, `SignedAngleMinimize` (the least signed offset along a direction, the least signed angle about a pivot, the least bearing) | [`Curve::pair_least`] with [`PairLeast`] |
//! | errors of the solve ignored | the range, tolerance, budget and stop as typed causes |

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, VecDeque};

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, cmax, cmin};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::Curve;
use crate::property::{PropertyError, charge, charge_units, pieces, tolerance};

mod diff;
mod extremes;
mod fold;
mod least;
mod ray;
mod stretch;

use stretch::Stretch;

pub use extremes::PairExtreme;
pub use least::{PairLeast, PairValue};
pub use ray::RayNearest;

type Result<T> = core::result::Result<T, PropertyError>;

/// Which extreme of the distance between two curves [`Curve::pair_extreme`] finds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PairGoal {
    /// The least distance (the pin's `Minimize`).
    Nearest,
    /// The greatest distance (the pin's `Maximize`).
    Farthest,
}

/// How the distance between two points is seen.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Seen {
    /// In space.
    Whole,
    /// Along a view `n`: the length of `n × d × n` for the gap `d`, which is the distance
    /// between the points' shadows on a plane across the view scaled by `|n|²`, as the pin's
    /// projected operations measure it (a unit view gives the distance itself; a nought one
    /// gives 0).
    Along(Vec3),
}

/// The pair of points [`Curve::pair_extreme`] answers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairAnswer {
    /// The parameters: the curve asked's, then the other's.
    pub at: [f64; 2],
    /// The points at them.
    pub points: [Point3; 2],
    /// The distance between them, as seen.
    pub distance: f64,
}

impl Curve {
    /// The points of this curve over `over` and of `other` over `other_over` that are nearest
    /// or farthest apart (`goal`), the distance seen as `seen` (module docs): the answer's
    /// distance is within `tol` of the extreme, proved. Where several pairs are as near (or
    /// as far) within `tol`, the first one found is given.
    ///
    /// # Errors
    ///
    /// [`PropertyError::Range`] for a range that is not a finite range of its curve,
    /// [`PropertyError::Breaks`] for one that crosses more breaks than a search takes,
    /// [`PropertyError::Tolerance`] for a `tol` that is not positive and finite or under what
    /// floating point can tell apart there, [`PropertyError::Exhausted`] and
    /// [`PropertyError::Stopped`] (one unit of `budget` for each pair of ranges halved).
    #[allow(clippy::too_many_arguments)]
    pub fn pair_extreme(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        goal: PairGoal,
        seen: Seen,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<PairAnswer> {
        let tol = tolerance(tol)?;
        let search = Pair {
            curves: [self, other],
            goal,
            seen,
        };
        let cuts = [pieces(self, over)?, pieces(other, other_over)?];
        let mut best: Option<Best> = None;
        // the corners of the two ranges first: an extreme is often at an end
        for s in [over.min(), over.max()] {
            for t in [other_over.min(), other_over.max()] {
                search.consider([s, t], &mut best);
            }
        }
        let mut heap = BinaryHeap::new();
        for a in cuts[0].windows(2) {
            for b in cuts[1].windows(2) {
                if let ([a0, a1], [b0, b1]) = (a, b) {
                    let cell = search.cell([[*a0, *a1], [*b0, *b1]]);
                    search.consider(cell.mid(), &mut best);
                    heap.push(cell);
                }
            }
        }
        while let Some(cell) = heap.pop() {
            let Some(found) = best else {
                // the corners are always evaluated
                return Err(PropertyError::Tolerance { tol });
            };
            if search.gain(&cell, found.value) <= tol {
                break;
            }
            charge(budget, stop)?;
            let Some(halves) = cell.halves() else {
                // two ranges too short to halve whose bound is wider than the tolerance
                return Err(PropertyError::Tolerance { tol });
            };
            for half in halves {
                let child = search.cell(half);
                search.consider(child.mid(), &mut best);
                if let Some(b) = best
                    && search.gain(&child, b.value) > tol
                {
                    heap.push(child);
                }
            }
        }
        let found = best.ok_or(PropertyError::Tolerance { tol })?;
        let points = [self.point(found.at[0]), other.point(found.at[1])];
        Ok(PairAnswer {
            at: found.at,
            points,
            distance: search.float_distance(points[0], points[1]),
        })
    }
}

/// The best pair so far, with its distance's proved bound on the goal's side: the upper
/// bound for the nearest, the lower for the farthest.
#[derive(Clone, Copy, Debug)]
struct Best {
    at: [f64; 2],
    value: f64,
}

struct Pair<'a> {
    curves: [&'a Curve; 2],
    goal: PairGoal,
    seen: Seen,
}

/// A pair of ranges, one of each curve, each inside one piece of its curve, with the
/// distances over it enclosed and the key the search orders them by.
#[derive(Clone, Copy, Debug)]
struct Cell {
    ranges: [[f64; 2]; 2],
    /// How wide each curve's points spread over its range.
    spread: [f64; 2],
    bound: Ivl,
    /// The bound on the goal's side, larger first: `-lo` for the nearest, `hi` for the
    /// farthest.
    key: f64,
}

impl Cell {
    fn mid(&self) -> [f64; 2] {
        self.ranges.map(|[a, b]| a + (b - a) / 2.0)
    }

    /// The two halves of the curve whose points spread wider (the other when that range
    /// cannot be halved); `None` when neither can.
    fn halves(&self) -> Option<[[[f64; 2]; 2]; 2]> {
        halves(self.ranges, self.spread)
    }
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Cell {}

impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key.total_cmp(&other.key)
    }
}

impl Pair<'_> {
    /// The pair of ranges `ranges` with its distances enclosed.
    fn cell(&self, ranges: [[f64; 2]; 2]) -> Cell {
        let [[a0, a1], [b0, b1]] = ranges;
        let (ia, ib) = (Ivl::new(a0, a1), Ivl::new(b0, b1));
        let ja = self.curves[0].enclose_derivs_over::<2>(ia);
        let jb = self.curves[1].enclose_derivs_over::<2>(ib);
        let w = self.seen(sub(pt(ja.point), pt(jb.point)));
        let natural = sum_sq(w);
        // `f = |W|²` about the middle, to second order: `f(m) + ∇f(m)·Δ + ΔᵀH(box)Δ / 2`.
        // Near an extreme inside the ranges the gradient vanishes, so the bound closes as the
        // square of the ranges' widths, where the box of the points alone closes as their
        // width.
        let (sm, tm) = (a0 + (a1 - a0) / 2.0, b0 + (b1 - b0) / 2.0);
        let ca = self.curves[0].jet_over::<Ivl, 1>(Ivl::from(sm), Approach::Above);
        let cb = self.curves[1].jet_over::<Ivl, 1>(Ivl::from(tm), Approach::Above);
        let wm = self.seen(sub(pt(ca.point), pt(cb.point)));
        let (am1, bm1) = (self.seen(vc(ca.d[0])), self.seen(vc(cb.d[0])));
        let (a1d, a2d) = (self.seen(vc(ja.d[0])), self.seen(vc(ja.d[1])));
        let (b1d, b2d) = (self.seen(vc(jb.d[0])), self.seen(vc(jb.d[1])));
        // ∂f/∂s = 2 W·A', ∂f/∂t = -2 W·B'
        let gs = dot(wm, am1).times_point(2.0);
        let gt = dot(wm, bm1).times_point(-2.0);
        // f_ss / 2 = A'·A' + W·A'', f_tt / 2 = B'·B' - W·B'', f_st / 2 = -A'·B'
        let hss = sum_sq(a1d).add_ulp(dot(w, a2d));
        let htt = sum_sq(b1d).sub_ulp(dot(w, b2d));
        let hst = dot(a1d, b1d).times_point(-1.0);
        let ds = ia.sub_ulp(Ivl::from(sm));
        let dt = ib.sub_ulp(Ivl::from(tm));
        let taylor = sum_sq(wm)
            .add_ulp(gs.mul_ulp(ds))
            .add_ulp(gt.mul_ulp(dt))
            .add_ulp(hss.mul_ulp(square(ds)))
            .add_ulp(hst.mul_ulp(ds.mul_ulp(dt)).times_point(2.0))
            .add_ulp(htt.mul_ulp(square(dt)));
        let f = meet(natural, taylor);
        let root = Ivl::new(cmax(f.lo, 0.0), f.hi).sqrt();
        let bound = Ivl::outward_ulp(root.lo, root.hi);
        let key = match self.goal {
            PairGoal::Nearest => -bound.lo,
            PairGoal::Farthest => bound.hi,
        };
        Cell {
            ranges,
            spread: [spread(ja.point), spread(jb.point)],
            bound,
            key: if key.is_nan() { f64::INFINITY } else { key },
        }
    }

    /// How much a pair with `cell`'s bound could beat `best` by.
    fn gain(&self, cell: &Cell, best: f64) -> f64 {
        let g = match self.goal {
            PairGoal::Nearest => best - cell.bound.lo,
            PairGoal::Farthest => cell.bound.hi - best,
        };
        if g.is_nan() { f64::INFINITY } else { g }
    }

    /// Evaluates the pair at `at` and keeps it when it is better than `best`.
    fn consider(&self, at: [f64; 2], best: &mut Option<Best>) {
        let p = self.curves[0].point_over(Ivl::from(at[0]));
        let q = self.curves[1].point_over(Ivl::from(at[1]));
        let f = sum_sq(self.seen(sub(pt(p), pt(q))));
        let root = Ivl::new(cmax(f.lo, 0.0), f.hi).sqrt();
        let d = Ivl::outward_ulp(root.lo, root.hi);
        let value = match self.goal {
            PairGoal::Nearest => d.hi,
            PairGoal::Farthest => d.lo,
        };
        if value.is_nan() {
            return;
        }
        let better = match (*best, self.goal) {
            (None, _) => true,
            (Some(b), PairGoal::Nearest) => value < b.value,
            (Some(b), PairGoal::Farthest) => value > b.value,
        };
        if better {
            *best = Some(Best { at, value });
        }
    }

    /// The difference `d` of two points (or a derivative) as seen ([`Seen`]).
    fn seen(&self, d: [Ivl; 3]) -> [Ivl; 3] {
        match self.seen {
            Seen::Whole => d,
            Seen::Along(view) => {
                let n = ivl3(view);
                let (nn, along) = (dot(n, n), dot(d, n));
                [
                    d[0].mul_ulp(nn).sub_ulp(along.mul_ulp(n[0])),
                    d[1].mul_ulp(nn).sub_ulp(along.mul_ulp(n[1])),
                    d[2].mul_ulp(nn).sub_ulp(along.mul_ulp(n[2])),
                ]
            }
        }
    }

    /// The distance between `p` and `q`, as seen, in floating point.
    fn float_distance(&self, p: Point3, q: Point3) -> f64 {
        let d = p - q;
        match self.seen {
            Seen::Whole => d.length(),
            Seen::Along(n) => (d * n.dot(n) - n * d.dot(n)).length(),
        }
    }
}

fn pt(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

fn vc(v: Vec3<Ivl>) -> [Ivl; 3] {
    [v.x, v.y, v.z]
}

fn sub(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0].sub_ulp(b[0]), a[1].sub_ulp(b[1]), a[2].sub_ulp(b[2])]
}

/// `a × b`, enclosed.
fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [
        a[1].mul_ulp(b[2]).sub_ulp(a[2].mul_ulp(b[1])),
        a[2].mul_ulp(b[0]).sub_ulp(a[0].mul_ulp(b[2])),
        a[0].mul_ulp(b[1]).sub_ulp(a[1].mul_ulp(b[0])),
    ]
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0].mul_ulp(b[0])
        .add_ulp(a[1].mul_ulp(b[1]))
        .add_ulp(a[2].mul_ulp(b[2]))
}

/// `|a|²` enclosed, never below zero.
fn sum_sq(a: [Ivl; 3]) -> Ivl {
    square(a[0]).add_ulp(square(a[1])).add_ulp(square(a[2]))
}

/// The common part of two enclosures of one value; the first where they miss each other
/// (which only a NaN can make).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (cmax(a.lo, b.lo), cmin(a.hi, b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

/// The widest side of an enclosure.
fn spread(p: Point3<Ivl>) -> f64 {
    let w = Vec3::new(p.x.hi - p.x.lo, p.y.hi - p.y.lo, p.z.hi - p.z.lo);
    cmax(cmax(w.x, w.y), w.z)
}

/// How far apart two points of an enclosure can be, bounded: its diagonal.
fn diameter(p: Point3<Ivl>) -> f64 {
    let side = |x: Ivl| Ivl::from(x.hi).sub_ulp(Ivl::from(x.lo));
    let r = sum_sq([side(p.x), side(p.y), side(p.z)]).sqrt();
    Ivl::outward_ulp(r.lo, r.hi).hi
}

/// `x²` enclosed, never below zero.
fn square(x: Ivl) -> Ivl {
    let m = Ivl::new(x.mig(), x.mag());
    m.mul_ulp(m)
}

// ---- pair zeros ---------------------------------------------------------------------------

/// The two equations [`Curve::pair_zeros`] solves in the parameters `(s, t)` of the two
/// curves, `W = A(s) − B(t)` the gap (the pin's `FindCcNormalEnfo` equation sets).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PairEquations {
    /// The common normals: `W·A′ = W·B′ = 0` (the pin's `Normalize`, and the stationary
    /// pairs of `Minimize` and `Maximize`). Seen along a view, the gap's shadow is square to
    /// both shadows (`ProjectedMinimize`, `ProjectedMaximize`). A crossing (`W = 0`) is one.
    Normal(Seen),
    /// The points of this curve at `distance` from their foot on the other: `W·B′ = 0`,
    /// `|W|² = distance²` (the pin's `AtDistance`).
    AtDistance(f64),
    /// The pairs whose tangents are parallel seen along `normal` and whose gap lies in the
    /// plane of `along` and `normal`: `(A′ × N)·B′ = 0`, `W·(along × N) = 0` (the pin's
    /// `DirectedMinimize`, `DirectedMaximize` and `SignedDirectedMinimize`).
    Directed {
        /// The view the tangents are compared along (`opt_vectors[0]`).
        normal: Vec3,
        /// The direction the gap is measured along (`opt_vectors[1]`).
        along: Vec3,
    },
    /// The pairs joined by a line tangent to both curves seen along `view`: each tangent is
    /// parallel to the gap seen along the view, `(A′ × N)·W = (B′ × N)·W = 0` (the pin's
    /// `ProjectedTangency`). A crossing seen along the view (the gap's shadow nought, where
    /// the pin refuses with `ProjectedGapShort`) is one.
    Tangent {
        /// The view (`opt_vectors[0]`).
        view: Vec3,
    },
    /// The pairs where turning about `pivot` (an axis along `view`) brings one curve to
    /// touch the other: as far from the axis, `|N × (A − P)|² = |N × (B − P)|²`, with the
    /// two tangents at the same angle to the radii, `σ_A κ_B − σ_B κ_A = 0` where
    /// `σ = ((X − P) × X′)·N` and `κ = (N × (X − P))·(N × X′)` (the pin's
    /// `SignedPivotMinimize`: the stationary pairs of the angle turned). A point on the
    /// axis is one with any point of the other curve on it.
    Pivot {
        /// The axis direction (`opt_vectors[0]`).
        view: Vec3,
        /// A point of the axis (`opt_vectors[1]`).
        pivot: Point3,
    },
    /// The pairs that meet seen along `view`: the gap along the view, `W·U = W·V = 0` for
    /// `U`, `V` square to it ([`square_pair`]) (the pin's `ProjectedIntersect`). A line of
    /// answers is a stretch (the curves overlap in the view).
    Crossing {
        /// The view (`opt_vectors[0]`).
        view: Vec3,
    },
    /// The pairs on one line through `eye`: `(A − E) × (B − E)` along `normal`, its parts along
    /// `U` and `V` square to `normal` nought (the pin's `PerspectiveIntersect`, the curves seen
    /// from the eye on a plane square to `normal`). Pairs on the plane through the eye parallel
    /// to the picture whose rays part meet only at infinity and are left out.
    Sighted {
        /// The eye (`opt_vectors[2]`).
        eye: Point3,
        /// The view plane's normal (`opt_vectors[1]`).
        normal: Vec3,
    },
    /// The pairs that one turn about the axis through `point` along `axis` brings together:
    /// as far along the axis, `W·N = 0`, and as far from it, `|N × (A − P)|² = |N × (B − P)|²`
    /// (the pin's `RotatedProjectedIntersect`, whose plane's x axis only places the picture).
    Turned {
        /// A point of the axis (`opt_vectors[0]`).
        point: Point3,
        /// The axis (`opt_vectors[1]`).
        axis: Vec3,
    },
}

/// Two vectors square to `n` and to each other: `U = n × e`, `e` the axis along which `n` is
/// least (its components moved, so exact), and `V = n × U`.
fn square_pair(n: Vec3) -> (Vec3, Vec3) {
    let (x, y, z) = (n.x.abs(), n.y.abs(), n.z.abs());
    let e = if x <= y && x <= z {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= z {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let u = n.cross(e);
    (u, n.cross(u))
}

/// One answer of [`Curve::pair_zeros`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairZero {
    /// The parameters: the curve asked's, then the other's.
    pub at: [f64; 2],
    /// The ranges the answer is known within: one of each curve.
    pub within: [Extent1d; 2],
    /// For one answer, whether exactly one is proved within `within` (`at` then polished to
    /// it); otherwise one is not ruled out there, and each curve's points over its range
    /// spread less than the tolerance. For a stretch, whether it is proved (see `to`);
    /// [`Curve::pair_crossings`] says what it proves of one.
    pub proved: bool,
    /// For a stretch of answers, its other end (`at` is its first): a curve of parameters
    /// from `at` to `to`, one curve's parameter running over its range and the other's a
    /// function of it, on which the first equation holds and the second is within the
    /// tolerance (as [`Curve::pair_zeros`] scales it). Its ends are known within the
    /// tolerance. `None` for one answer.
    pub to: Option<[f64; 2]>,
    /// For a stretch of [`Curve::pair_crossings`], the range of each curve proved to lie on it,
    /// where one is: no farther than the near side of either end's enclosure, and without the
    /// undecided places its ends are taken to. `None` for every other answer.
    pub sure: [Option<Extent1d>; 2],
}

impl Curve {
    /// The pairs of points of this curve over `over` and `other` over `other_over` where
    /// both `equations` hold (the pin's `global_curve_solve` for those operations, every
    /// answer). Pairs of ranges are halved until each is ruled out (an enclosure of either
    /// equation misses 0), holds exactly one answer (the Krawczyk test of the two
    /// equations), or spreads less than `tol` on both curves. A small pair the test cannot
    /// settle is tested once more widened to three times about its middle (within its pieces
    /// on a NURBS curve, whose breaks can be corners; within the range on an analytic
    /// curve), since an answer on its edge is strictly inside no pair. Touching small pairs
    /// left are given as one unproved answer. In order of the first parameter, then the
    /// second.
    ///
    /// Two curves with a line of answers (concentric circles in one plane for the common
    /// normals, parallel stretches) are answered as stretches ([`PairZero::to`]): a pair the
    /// test cannot settle is tested as a stretch first, unless the answers there are proved
    /// isolated (curves crossing at a small angle, or touching: `stretch` module docs).
    /// Answers filling a whole area (both equations zero everywhere there) have no stretch:
    /// the search then runs out of its budget.
    ///
    /// # Errors
    ///
    /// As [`Curve::pair_extreme`]; [`PropertyError::Tolerance`] also for a distance that is
    /// not finite and not negative, and [`PropertyError::Parallel`] for a view or direction
    /// that is nought or not finite, or a direction along the view.
    /// [`PropertyError::Horizon`] for [`PairEquations::Sighted`] where an answer's points may
    /// both lie on the plane through the eye parallel to the picture and the search cannot
    /// tell whether their rays part there (a meeting at infinity, left out) or not.
    pub fn pair_zeros(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        equations: PairEquations,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PairZero>> {
        let tol = tolerance(tol)?;
        let sys = Sys::new([self, other], equations)?;
        let zeros = zero_search(&sys, [over, other_over], tol, &|_| true, None, budget, stop)?;
        match equations {
            PairEquations::Sighted { eye, normal } => {
                let mut kept = Vec::with_capacity(zeros.len());
                for z in zeros {
                    if self.seen_from(other, z, eye, normal)? {
                        kept.push(z);
                    }
                }
                Ok(kept)
            }
            _ => Ok(zeros),
        }
    }

    /// The pairs that meet seen along `view`, as [`Curve::pair_zeros`] finds them for
    /// [`PairEquations::Crossing`], for a `tol` that may be far wider than the crossings are
    /// apart: where the two curves run nearly along each other and part one way (the gap
    /// between them bending one way, or growing one way) the crossings are read off the gap
    /// (module `fold`), not searched for in pieces of `tol`. There every crossing is proved,
    /// however near the next, and a touch is one unproved place as long as the rounding leaves
    /// it, found in a few steps. A place left wider than that is one where the gap is not known
    /// to bend one way: any number of crossings may lie in it.
    ///
    /// What neither settles at `tol` (a piece as small as that, or two curves within it of each
    /// other over a length) is searched on down to `exact`, the rounding, the widest pieces
    /// first, for at most 2048 halvings in all: a crossing there is proved once the pieces are
    /// small enough. What is left after them is answered as at `tol`, an unproved place or a
    /// stretch. Every crossing proved is answered, whatever stretch runs beside it or over it.
    ///
    /// A stretch is `proved` where the two are one curve as far as the rounding tells: within
    /// `exact` of each other all along it, from an end of either (an end of a piece, on a NURBS
    /// curve) to another. Two pieces of analytic curves one over a length are one until either
    /// ends, so a run that ends elsewhere is a contact of high order. That one, and one left at
    /// `tol`, is not `proved`: any number of crossings may lie in it.
    ///
    /// Each end of a stretch is a point of the place it is known in: one proved to hold the end,
    /// no two points of either curve over it farther apart than `tol`, or an undecided place taken
    /// as the end. How far the two curves are from each other there is known only as seen along
    /// `view`, not along it. What needs a curve to be on the stretch reads [`PairZero::sure`]; what
    /// needs all the stretch may be reads `within`, proved to hold the whole of it with every
    /// undecided place taken as part of it, which may reach past its ends.
    ///
    /// Two crossings whose ranges meet are given as one only where the two curves are proved to
    /// cross no more than once over both; else both are given, and may be one.
    ///
    /// # Errors
    ///
    /// As [`Curve::pair_zeros`].
    #[allow(clippy::too_many_arguments)]
    pub fn pair_crossings(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        view: Vec3,
        [tol, exact]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PairZero>> {
        let (tol, exact) = (tolerance(tol)?, tolerance(exact)?);
        let sys = Sys::new([self, other], PairEquations::Crossing { view })?;
        zero_search(
            &sys,
            [over, other_over],
            tol,
            &|_| true,
            Some(Folds { view, exact }),
            budget,
            stop,
        )
    }

    /// Whether a zero of [`PairEquations::Sighted`] is a meeting in the picture. Its
    /// equations say that `X = (A − E) × (B − E)` lies along the normal. Where either point's
    /// offset from the eye has a part along the normal, `X`, square to that offset, is then
    /// nought: the two points are on one ray, a meeting. Where neither has, both lie on the
    /// plane through the eye parallel to the picture, which they never reach: where `X` is
    /// not nought there, the rays part, a meeting at infinity, which is no meeting. Both are
    /// decided over the zero's ranges, enclosed.
    ///
    /// # Errors
    ///
    /// [`PropertyError::Horizon`] where the enclosures decide neither.
    fn seen_from(&self, other: &Self, z: PairZero, eye: Point3, normal: Vec3) -> Result<bool> {
        let over = |c: &Self, e: Extent1d| {
            let p = if e.length() > 0.0 {
                c.enclose_over(e.min(), e.max())
            } else {
                c.point_over(Ivl::from(e.min()))
            };
            sub(pt(p), pt(eye.map(Ivl::from)))
        };
        let [a, b] = [over(self, z.within[0]), over(other, z.within[1])];
        let n = ivl3(normal);
        let off_zero = |v: Ivl| v.lo > 0.0 || v.hi < 0.0;
        if off_zero(dot(a, n)) || off_zero(dot(b, n)) {
            return Ok(true);
        }
        if cross(a, b).into_iter().any(off_zero) {
            return Ok(false);
        }
        Err(PropertyError::Horizon)
    }
}

/// How many halvings below the tolerance [`Curve::pair_crossings`] makes: a crossing of two nets
/// at a small angle takes some tens to some hundreds.
const LOOKS: usize = 2048;

/// How crossings are read off the gap of two curves running along each other ([`fold`]).
#[derive(Clone, Copy)]
struct Folds {
    /// The view they are seen along.
    view: Vec3,
    /// The tolerance what is left undecided is searched on to.
    exact: f64,
}

/// The search of [`Curve::pair_zeros`], skipping the pairs of ranges `keep` refuses. For
/// crossings read by `folds`, an undecided pair is first read as two graphs ([`fold`]).
fn zero_search(
    sys: &Sys<'_>,
    overs: [Extent1d; 2],
    tol: f64,
    keep: &dyn Fn([[f64; 2]; 2]) -> bool,
    folds: Option<Folds>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<PairZero>> {
    let [this, other] = sys.curves;
    let [over, other_over] = overs;
    let cuts = [pieces(this, over)?, pieces(other, other_over)?];
    let mut stack = Vec::new();
    for a in cuts[0].windows(2).rev() {
        for b in cuts[1].windows(2).rev() {
            if let ([a0, a1], [b0, b1]) = (a, b) {
                let ranges = [[*a0, *a1], [*b0, *b1]];
                let limits = [
                    limit(this, over, ranges[0]),
                    limit(other, other_over, ranges[1]),
                ];
                stack.push((ranges, limits, false));
            }
        }
    }
    let mut proved: Vec<PairZero> = Vec::new();
    let mut near: Vec<[[f64; 2]; 2]> = Vec::new();
    let mut pieces = Vec::new();
    let mut looks = LOOKS;
    // the ends of a stretch of crossings are enclosed, to the tolerance asked
    let ends = folds.map(|_| tol);
    // the pairs undecided at the tolerance, searched on below it first come first served, so
    // the widest first and none at the cost of the rest
    let mut later = VecDeque::new();
    // each pair carries whether its answers are already proved isolated (no stretch in it,
    // nor in its parts), so the stretch test is not run again on its parts
    loop {
        let (next, below) = match stack.pop() {
            Some(next) => (next, None),
            None => match later.pop_front() {
                Some(next) => (next, folds.map(|f| f.exact)),
                None => break,
            },
        };
        let (ranges, limits, isolated) = next;
        if !keep(ranges) {
            continue;
        }
        // whether what stays undecided here is searched on
        let more = folds.is_some() && looks > 0;
        let tol = below.filter(|_| more).unwrap_or(tol);
        // whether a stretch found here is one to the tolerance asked
        let exact = folds.is_none() || (more && below.is_some());
        let test = normal_test(sys, ranges, limits, tol);
        // widened as a small pair is, so that a crossing on the pair's edge is inside; what
        // lies in the widening alone is its neighbour's to find
        if let (Some(Folds { view, .. }), Normal::Small | Normal::Split(_)) = (folds, &test)
            && let Some(found) = fold::crossings(sys.curves, view, widened(ranges, limits))
        {
            charge(budget, stop)?;
            for z in found {
                let [a, b] = z.within.map(|e| [e.min(), e.max()]);
                let [[a0, a1], [b0, b1]] = ranges;
                if a[0] > a1 || a[1] < a0 || b[0] > b1 || b[1] < b0 {
                    continue;
                }
                if z.proved {
                    proved.push(z);
                } else {
                    near.push([a, b]);
                }
            }
            continue;
        }
        match test {
            Normal::None => {}
            Normal::One(at, within, tested) => {
                // an answer found before inside the ranges tested is this one: they hold
                // only one
                let inside = |c: &PairZero| {
                    let [[a0, a1], [b0, b1]] = tested;
                    a0 <= c.within[0].min()
                        && c.within[0].max() <= a1
                        && b0 <= c.within[1].min()
                        && c.within[1].max() <= b1
                };
                if !proved.iter().any(inside)
                    && let Some(within) = extents(within)
                {
                    proved.push(PairZero {
                        at,
                        within,
                        proved: true,
                        to: None,
                        sure: [None; 2],
                    });
                }
            }
            Normal::Small if more && below.is_none() => {
                later.push_back((ranges, limits, isolated));
            }
            Normal::Small if isolated => near.push(ranges),
            Normal::Small => match stretch::stretch(sys, ranges, limits, tol, ends) {
                Stretch::Line(piece) => pieces.push(piece.left_at(exact)),
                Stretch::Isolated | Stretch::Open => near.push(ranges),
            },
            // the halvings below the tolerance are spent: answered as at the tolerance
            Normal::Split(_) if below.is_some() && !more => {
                match stretch::stretch(sys, ranges, limits, tol, ends) {
                    Stretch::Line(piece) if !isolated => pieces.push(piece.left_at(exact)),
                    _ => near.push(ranges),
                }
            }
            Normal::Split(spread) => {
                let isolated = isolated
                    || match stretch::stretch(sys, ranges, limits, tol, ends) {
                        Stretch::Line(_) if more && below.is_none() => {
                            later.push_back((ranges, limits, false));
                            continue;
                        }
                        Stretch::Line(piece) => {
                            pieces.push(piece.left_at(exact));
                            continue;
                        }
                        Stretch::Isolated => true,
                        Stretch::Open => false,
                    };
                charge(budget, stop)?;
                match halves(ranges, spread) {
                    Some([lo, hi]) if below.is_some() => {
                        looks -= 1;
                        later.push_back((lo, limits, isolated));
                        later.push_back((hi, limits, isolated));
                    }
                    Some([lo, hi]) => {
                        stack.push((hi, limits, isolated));
                        stack.push((lo, limits, isolated));
                    }
                    None => near.push(ranges),
                }
            }
        }
    }
    let near = joined(&near, budget, stop)?;
    if folds.is_none() {
        let mut out = proved;
        out.extend(stretch::settle(pieces, near, None, budget, stop)?);
        return Ok(ordered(out));
    }
    // a crossing on the edge of two pairs is found from both
    let mut out: Vec<PairZero> = Vec::with_capacity(proved.len());
    for z in proved {
        if !out.iter().any(|o| fold::overlap(o, &z) && sys.once(o, &z)) {
            out.push(z);
        }
    }
    let spread = |c: &Curve, over: Extent1d| spread(c.point_over(Ivl::new(over.min(), over.max())));
    let long = |z: &PairZero| {
        let [s, t] = z.within;
        spread(this, s) > tol || spread(other, t) > tol
    };
    // a gap between two pieces of one stretch no longer than the rounding is none
    let shut = |curve: usize, [lo, hi]: [f64; 2]| {
        let c = if curve == 0 { this } else { other };
        folds.is_some_and(|f| diameter(c.point_over(Ivl::new(lo, hi))) <= f.exact)
    };
    let places = stretch::Places {
        long: &long,
        shut: &shut,
    };
    // the ends of the pieces of either curve that are one analytic curve each
    let ends = [(this, over), (other, other_over)]
        .into_iter()
        .zip(&cuts)
        .map(|((c, over), cuts)| match c {
            Curve::Nurbs(_) => cuts.clone(),
            _ => vec![over.min(), over.max()],
        })
        .collect::<Vec<_>>();
    let at_end = |x: [f64; 2]| {
        sys.curves.iter().zip(x).zip(&ends).any(|((c, u), ends)| {
            let p = c.point(u);
            ends.iter().any(|&e| c.point(e).distance(p) <= tol)
        })
    };
    for mut z in stretch::settle(pieces, near, Some(places), budget, stop)? {
        if let Some(to) = z.to {
            z.proved = z.proved && at_end(z.at) && at_end(to);
        }
        out.push(z);
    }
    Ok(ordered(out))
}

/// Answers in order of the first parameter, then the second.
fn ordered(mut out: Vec<PairZero>) -> Vec<PairZero> {
    out.sort_by(|p, q| {
        p.at[0]
            .total_cmp(&q.at[0])
            .then(p.at[1].total_cmp(&q.at[1]))
    });
    out
}

/// The range a small pair may be widened within: its piece on a NURBS curve, whose breaks
/// can be corners, and the whole range on an analytic one, whose breaks are only cuts.
fn limit(c: &Curve, over: Extent1d, piece: [f64; 2]) -> [f64; 2] {
    match c {
        Curve::Nurbs(_) => piece,
        _ => [over.min(), over.max()],
    }
}

/// What [`normal_test`] says of a pair of ranges.
enum Normal {
    /// No common normal there.
    None,
    /// Exactly one within the first ranges, polished to these parameters; the only one in
    /// the second ranges, the ones tested.
    One([f64; 2], [[f64; 2]; 2], [[f64; 2]; 2]),
    /// Not ruled out, and both curves' points spread less than the tolerance.
    Small,
    /// Undecided: halve it; how wide each curve's points spread.
    Split([f64; 2]),
}

fn ivl3(v: Vec3) -> [Ivl; 3] {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

/// The two curves and the equations of a [`Curve::pair_zeros`].
struct Sys<'a> {
    curves: [&'a Curve; 2],
    equations: PairEquations,
}

impl<'a> Sys<'a> {
    fn new(curves: [&'a Curve; 2], equations: PairEquations) -> Result<Self> {
        let usable = |v: Vec3| v.is_finite() && v.length_squared() > 0.0;
        match equations {
            PairEquations::Normal(Seen::Along(v)) if !usable(v) => {
                return Err(PropertyError::Parallel);
            }
            PairEquations::AtDistance(d) if !(d.is_finite() && d >= 0.0) => {
                return Err(PropertyError::Tolerance { tol: d });
            }
            PairEquations::Directed { normal, along }
                if !(usable(normal) && usable(along) && usable(along.cross(normal))) =>
            {
                return Err(PropertyError::Parallel);
            }
            PairEquations::Tangent { view } if !usable(view) => {
                return Err(PropertyError::Parallel);
            }
            PairEquations::Pivot { view, pivot } if !(usable(view) && pivot.is_finite()) => {
                return Err(PropertyError::Parallel);
            }
            PairEquations::Crossing { view } if !usable(view) => {
                return Err(PropertyError::Parallel);
            }
            PairEquations::Sighted { eye, normal } if !(usable(normal) && eye.is_finite()) => {
                return Err(PropertyError::Parallel);
            }
            PairEquations::Turned { point, axis } if !(usable(axis) && point.is_finite()) => {
                return Err(PropertyError::Parallel);
            }
            _ => {}
        }
        Ok(Self { curves, equations })
    }

    /// The equations and their Jacobian `[[∂g₀/∂s, ∂g₀/∂t], [∂g₁/∂s, ∂g₁/∂t]]`, from jets
    /// of the two curves.
    fn equations(
        &self,
        a: &scx_num::jet::CurveJet<2, Ivl>,
        b: &scx_num::jet::CurveJet<2, Ivl>,
    ) -> ([Ivl; 2], [[Ivl; 2]; 2]) {
        let [e0, e1] =
            diff::equations::<diff::Dual>(self.equations, &diff::derivs2(a), &diff::derivs2(b));
        ([e0.v, e1.v], [[e0.s, e0.t], [e1.s, e1.t]])
    }

    /// Whether the ranges of `a` and `b` together are proved to hold no more than one answer:
    /// two there would be parted by a direction a matrix within the Jacobian's rows over them
    /// takes to nought, and none of those is singular.
    fn once(&self, a: &PairZero, b: &PairZero) -> bool {
        let [ja, jb] = [0, 1].map(|i| {
            let (p, q) = (a.within.get(i)?, b.within.get(i)?);
            let over = Ivl::new(p.min().min(q.min()), p.max().max(q.max()));
            Some(self.curves.get(i)?.enclose_derivs_over::<2>(over))
        });
        let (Some(ja), Some(jb)) = (ja, jb) else {
            return false;
        };
        let (_, [[j00, j01], [j10, j11]]) = self.equations(&ja, &jb);
        !holds_zero(j00.mul_ulp(j11).sub_ulp(j01.mul_ulp(j10)))
    }
}

/// What the Krawczyk test says of a pair of ranges.
enum Kraw {
    /// No common normal there.
    None,
    /// Exactly one, polished to these parameters, within these ranges.
    One([f64; 2], [[f64; 2]; 2]),
    /// Undecided; how wide each curve's points spread.
    Open([f64; 2]),
}

/// The Krawczyk image of a pair of ranges.
enum Image {
    /// No zero there.
    Out,
    /// The image `K`: every zero in the ranges is in it.
    K([Ivl; 2]),
    /// The Jacobian at the middle is singular.
    Open,
}

/// Tests a pair of ranges: `limits` are the ranges a small undecided pair may be widened
/// within ([`limit`]).
fn normal_test(sys: &Sys<'_>, ranges: [[f64; 2]; 2], limits: [[f64; 2]; 2], tol: f64) -> Normal {
    match krawczyk(sys, ranges) {
        Kraw::None => Normal::None,
        Kraw::One(at, within) => Normal::One(at, within, ranges),
        Kraw::Open(spread) if spread[0] <= tol && spread[1] <= tol => {
            // a common normal on the edge of a pair (a break of a piece, or a halving
            // line) is never strictly inside one: try the pair widened to three times
            // about its middle
            let wide = widened(ranges, limits);
            match krawczyk(sys, wide) {
                Kraw::One(at, within) => Normal::One(at, within, wide),
                _ => Normal::Small,
            }
        }
        Kraw::Open(spread) => Normal::Split(spread),
    }
}

/// `ranges` widened to three times about their middle, within `limits`.
fn widened(ranges: [[f64; 2]; 2], limits: [[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let widen = |[a, b]: [f64; 2], [lo, hi]: [f64; 2]| {
        let w = b - a;
        [(a - w).max(lo), (b + w).min(hi)]
    };
    [widen(ranges[0], limits[0]), widen(ranges[1], limits[1])]
}

fn krawczyk(sys: &Sys<'_>, ranges: [[f64; 2]; 2]) -> Kraw {
    let (k, spread) = image(sys, ranges);
    match k {
        Image::Out => Kraw::None,
        Image::K(k)
            if k.iter()
                .zip(ranges)
                .all(|(ki, [lo, hi])| ki.lo > lo && ki.hi < hi) =>
        {
            // exactly one zero, and it is in K: contract to it, K met with the box each
            // time, as long as the box shrinks (at most as many times as the polish steps)
            let mut b = k.map(|i| [i.lo, i.hi]);
            for _ in 0..POLISH_STEPS {
                let Image::K(k) = image(sys, b).0 else {
                    break;
                };
                let [[a0, a1], [b0, b1]] = b;
                let [k0, k1] = k;
                let next = [
                    [k0.lo.max(a0), k0.hi.min(a1)],
                    [k1.lo.max(b0), k1.hi.min(b1)],
                ];
                if next == b
                    || next.iter().any(|[lo, hi]| {
                        matches!(lo.partial_cmp(hi), None | Some(Ordering::Greater))
                    })
                {
                    break;
                }
                b = next;
            }
            let m = b.map(|[lo, hi]| lo + (hi - lo) / 2.0);
            Kraw::One(polish(sys, m, b), b)
        }
        _ => Kraw::Open(spread),
    }
}

/// The Krawczyk image of `ranges`, and how wide each curve's points spread over them.
fn image(sys: &Sys<'_>, ranges: [[f64; 2]; 2]) -> (Image, [f64; 2]) {
    let [[a0, a1], [b0, b1]] = ranges;
    let x = [Ivl::new(a0, a1), Ivl::new(b0, b1)];
    let ja = sys.curves[0].enclose_derivs_over::<2>(x[0]);
    let jb = sys.curves[1].enclose_derivs_over::<2>(x[1]);
    let (g_box, j_box) = sys.equations(&ja, &jb);
    let m = [a0 + (a1 - a0) / 2.0, b0 + (b1 - b0) / 2.0];
    let ma = sys.curves[0].jet_over::<Ivl, 2>(Ivl::from(m[0]), Approach::Above);
    let mb = sys.curves[1].jet_over::<Ivl, 2>(Ivl::from(m[1]), Approach::Above);
    let (g_mid, j_mid) = sys.equations(&ma, &mb);
    let dx = [x[0].sub_ulp(Ivl::from(m[0])), x[1].sub_ulp(Ivl::from(m[1]))];
    let [dx0, dx1] = dx;
    let [[j00, j01], [j10, j11]] = j_box;
    let [g0, g1] = g_mid;
    // g over the box: its natural enclosure met with the mean-value form
    let g = [
        meet(
            g_box[0],
            g0.add_ulp(j00.mul_ulp(dx0)).add_ulp(j01.mul_ulp(dx1)),
        ),
        meet(
            g_box[1],
            g1.add_ulp(j10.mul_ulp(dx0)).add_ulp(j11.mul_ulp(dx1)),
        ),
    ];
    let spread = [spread(ja.point), spread(jb.point)];
    if g.iter().any(|gi| !holds_zero(*gi)) {
        return (Image::Out, spread);
    }
    // K = m − Y g(m) + (I − Y J(box)) (X − m), Y the inverse of J at the middle
    let [[m00, m01], [m10, m11]] = j_mid.map(|row| row.map(Ivl::mid));
    let det = m00 * m11 - m01 * m10;
    if det.is_finite() && det != 0.0 {
        let [y00, y01, y10, y11] = [m11 / det, -m01 / det, -m10 / det, m00 / det].map(Ivl::from);
        let row = |ya: Ivl, yb: Ivl, mi: f64, unit: [f64; 2]| {
            let yg = ya.mul_ulp(g0).add_ulp(yb.mul_ulp(g1));
            // the row of I − Y J(box)
            let e0 = Ivl::from(unit[0]).sub_ulp(ya.mul_ulp(j00).add_ulp(yb.mul_ulp(j10)));
            let e1 = Ivl::from(unit[1]).sub_ulp(ya.mul_ulp(j01).add_ulp(yb.mul_ulp(j11)));
            Ivl::from(mi)
                .sub_ulp(yg)
                .add_ulp(e0.mul_ulp(dx0))
                .add_ulp(e1.mul_ulp(dx1))
        };
        let k = [
            row(y00, y01, m[0], [1.0, 0.0]),
            row(y10, y11, m[1], [0.0, 1.0]),
        ];
        if k.iter()
            .zip(x)
            .any(|(ki, xi)| ki.lo > xi.hi || ki.hi < xi.lo)
        {
            return (Image::Out, spread);
        }
        return (Image::K(k), spread);
    }
    (Image::Open, spread)
}

/// Newton steps on `g` from `m`, kept inside `ranges`, where exactly one zero is proved.
fn polish(sys: &Sys<'_>, m: [f64; 2], ranges: [[f64; 2]; 2]) -> [f64; 2] {
    let mut at = m;
    // each step at least halves the distance to a simple zero once close; the box is
    // already small, so a few steps reach floating point
    for _ in 0..POLISH_STEPS {
        let ja = sys.curves[0].jet_over::<Ivl, 2>(Ivl::from(at[0]), Approach::Above);
        let jb = sys.curves[1].jet_over::<Ivl, 2>(Ivl::from(at[1]), Approach::Above);
        let (g, j) = sys.equations(&ja, &jb);
        let (g, j) = (g.map(Ivl::mid), j.map(|row| row.map(Ivl::mid)));
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !(det.is_finite() && det != 0.0) {
            break;
        }
        let step = [
            (j[1][1] * g[0] - j[0][1] * g[1]) / det,
            (j[0][0] * g[1] - j[1][0] * g[0]) / det,
        ];
        let next = [
            (at[0] - step[0]).clamp(ranges[0][0], ranges[0][1]),
            (at[1] - step[1]).clamp(ranges[1][0], ranges[1][1]),
        ];
        if next == at || next.iter().any(|v| v.is_nan()) {
            break;
        }
        at = next;
    }
    at
}

/// The Newton steps [`polish`] takes at most (the pin's `curve_solve_newton` allows 20).
const POLISH_STEPS: usize = 20;

/// The halves of `ranges` on the curve whose points spread wider (the other when that range
/// cannot be halved).
fn halves(ranges: [[f64; 2]; 2], spread: [f64; 2]) -> Option<[[[f64; 2]; 2]; 2]> {
    let first = usize::from(spread[1] > spread[0]);
    for which in [first, 1 - first] {
        let [a, b] = *ranges.get(which)?;
        let m = a + (b - a) / 2.0;
        if a < m && m < b {
            let (mut lo, mut hi) = (ranges, ranges);
            *lo.get_mut(which)? = [a, m];
            *hi.get_mut(which)? = [m, b];
            return Some([lo, hi]);
        }
    }
    None
}

fn extents(ranges: [[f64; 2]; 2]) -> Option<[Extent1d; 2]> {
    let [[a0, a1], [b0, b1]] = ranges;
    Some([Extent1d::spanning(a0, a1)?, Extent1d::spanning(b0, b1)?])
}

/// Box comparisons that cost one unit of the budget: each is a few numbers read, against a
/// unit of about 1 us ([`Budget`]).
const COMPARED: usize = 64;

/// Adds one box and its `n` comparisons to those `due`, and charges the whole units of them
/// ([`COMPARED`] a unit), polling the stop. What is left under a unit stays due, so a few boxes
/// cost nothing.
fn compared(due: &mut usize, n: usize, budget: &mut Budget, stop: &Stop) -> Result<()> {
    *due = due.saturating_add(n).saturating_add(1);
    if *due < COMPARED {
        return Ok(());
    }
    let units = u64::try_from(*due / COMPARED).unwrap_or(u64::MAX);
    *due %= COMPARED;
    charge_units(budget, stop, units)
}

/// The groups of `boxes` that `connected` chains together, for boxes that are connected only
/// where they touch: for each box, the lowest box of its group.
///
/// A sweep in order of the first range, so a box is compared only with those whose first ranges
/// reach it. Charged by the comparisons: a search leaves as many boxes as its budget has
/// units, and comparing them all with each other, uncharged, ran for minutes past the
/// budget and the stop (row PF7794).
fn grouped(
    boxes: &[[[f64; 2]; 2]],
    connected: impl Fn(usize, usize) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>> {
    stop.check().map_err(|_| PropertyError::Stopped)?;
    let mut order: Vec<(usize, [f64; 2])> = boxes.iter().map(|&[s, _]| s).enumerate().collect();
    order.sort_by(|p, q| p.1[0].total_cmp(&q.1[0]));
    let mut root: Vec<usize> = (0..boxes.len()).collect();
    let mut active: Vec<(usize, f64)> = Vec::new();
    let mut due = 0;
    for (i, [lo, hi]) in order {
        compared(&mut due, active.len(), budget, stop)?;
        active.retain(|&(_, end)| end >= lo);
        for &(j, _) in &active {
            if connected(i, j) {
                let (p, q) = (lowest(&mut root, i), lowest(&mut root, j));
                if let Some(slot) = root.get_mut(p.max(q)) {
                    *slot = p.min(q);
                }
            }
        }
        active.push((i, hi));
    }
    Ok((0..boxes.len()).map(|i| lowest(&mut root, i)).collect())
}

/// The lowest box of the group of box `i` in `root`, each box naming a lower one of its group
/// or itself; the way there is shortened.
fn lowest(root: &mut [usize], mut i: usize) -> usize {
    while let Some(&r) = root.get(i) {
        if r == i {
            break;
        }
        let up = root.get(r).copied().unwrap_or(r);
        if let Some(slot) = root.get_mut(i) {
            *slot = up;
        }
        i = r;
    }
    i
}

/// The small pairs of ranges joined where they touch, each group one unproved answer at the
/// middle of its hull.
fn joined(near: &[[[f64; 2]; 2]], budget: &mut Budget, stop: &Stop) -> Result<Vec<PairZero>> {
    let touch = |i: usize, j: usize| match (near.get(i), near.get(j)) {
        (Some(p), Some(q)) => p
            .iter()
            .zip(q)
            .all(|([a0, a1], [b0, b1])| a0 <= b1 && b0 <= a1),
        _ => false,
    };
    let roots = grouped(near, touch, budget, stop)?;
    let mut hulls: BTreeMap<usize, [[f64; 2]; 2]> = BTreeMap::new();
    for (r, root) in near.iter().zip(roots) {
        hulls
            .entry(root)
            .and_modify(|h| {
                for ([lo, hi], [a, b]) in h.iter_mut().zip(r) {
                    (*lo, *hi) = (lo.min(*a), hi.max(*b));
                }
            })
            .or_insert(*r);
    }
    Ok(hulls
        .into_values()
        .filter_map(extents)
        .map(|within| PairZero {
            at: [within[0].mid(), within[1].mid()],
            within,
            proved: false,
            to: None,
            sure: [None; 2],
        })
        .collect())
}

fn holds_zero(x: Ivl) -> bool {
    // a NaN end holds everything
    !(x.lo > 0.0 || x.hi < 0.0)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// `n` boxes `1.5 step` wide, one step on from the last along the diagonal, a gap after every
    /// `run`th: chains of `run` boxes, in an order that is not the chains'.
    fn chains(n: u32, run: u32) -> Vec<[[f64; 2]; 2]> {
        (0..n)
            .map(|i| u32::try_from(u64::from(i) * 7919 % u64::from(n)).unwrap())
            .map(|i| {
                let at = f64::from(i + i / run);
                [[at, at + 1.5], [at, at + 1.5]]
            })
            .collect()
    }

    /// Each chain is one answer at the middle of its hull.
    #[test]
    fn touching_small_pairs_are_one_answer() {
        let mut out = joined(&chains(1000, 100), &mut Budget::unlimited(), &Stop::new()).unwrap();
        out.sort_by(|p, q| p.at[0].total_cmp(&q.at[0]));
        assert_eq!(out.len(), 10);
        for (k, z) in (0_u32..).zip(&out) {
            let lo = f64::from(k * 101);
            for e in z.within {
                assert_eq!([e.min(), e.max()], [lo, lo + 100.5]);
            }
            assert_eq!(z.at, [lo + 50.25; 2]);
            assert!(!z.proved && z.to.is_none());
        }
    }

    /// The million small pairs two circles 1e-5 apart leave are joined in time in proportion,
    /// and the joining ends where the budget or the caller does (PF7794: it did neither, for
    /// longer than ten minutes).
    #[test]
    fn joining_small_pairs_is_charged_and_stops() {
        let near = chains(1_000_003, 1_000_003);
        let mut budget = Budget::new(1 << 22);
        assert_eq!(joined(&near, &mut budget, &Stop::new()).unwrap().len(), 1);
        assert!(budget.used() >= 1_000_003 / 64);

        let short = joined(&near, &mut Budget::new(1000), &Stop::new());
        assert!(matches!(short, Err(PropertyError::Exhausted(_))));

        let stop = Stop::new();
        stop.set();
        let stopped = joined(&near, &mut Budget::unlimited(), &stop);
        assert_eq!(stopped.unwrap_err(), PropertyError::Stopped);

        // every box over every other's first range: the comparisons are what is charged
        let piled: Vec<_> = (0..2000)
            .map(|i| [[0.0, 1.0], [f64::from(2 * i); 2]])
            .collect();
        let mut budget = Budget::unlimited();
        assert_eq!(
            joined(&piled, &mut budget, &Stop::new()).unwrap().len(),
            2000
        );
        assert!(budget.used() > 2000 * 2000 / 2 / 64);
    }
}
