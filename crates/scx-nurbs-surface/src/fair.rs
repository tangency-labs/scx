// Written for solidcorex. Apache-2.0.
//! Fairing the control points of a B-spline curve or surface (research 88 PT31, the pin's
//! kernel `fair`): the interior control points move to the least-bending shape while the
//! ends, or the boundary rows, stay exactly where the design put them.
//!
//! **The energy.** The thin-plate energy of the geometry the control points describe, in
//! their own parameters: a curve's `E = ∫‖C''(t)‖² dt`, a surface's
//! `E = ∫∫ ‖S_uu‖² + 2‖S_uv‖² + ‖S_vv‖² du dv`. A plane (a line) has energy zero. It is
//! quadratic in the control points, `E(P) = Pᵀ G P`, `G` the tensor product of the two
//! directions' Gram matrices of basis derivatives (`G_ik = ∫ N_i^(r) N_k^(r) dt`), each
//! integrated span by span with four-point Gauss-Legendre, exact to degree 7 (so to degree 5
//! for the second-derivative terms: the cubic and quintic curves and faces fairing meets). A
//! term that differentiates a direction more often than its degree is zero and dropped: an
//! extruded curve (degree 1 across) pays only for its bending and twist. A curve is a net one
//! column wide whose second direction is one constant basis function, so one implementation
//! serves both.
//!
//! **A step.** Holding the boundary, the exact minimiser over the free points is one Newton
//! step `G_ff d = -(G P)_f`; a fraction `strength` of it is taken, clamped so that no control
//! point leaves the ball of radius `tolerance` about where it started, and halved while it
//! does not lower the energy (40 halvings at most); a run stops when no step lowers it or a
//! step is below `1e-12` of the net's size. `G_ff` does not change as the points move, so it
//! is factorised once (the banded Cholesky of [`scx_num::ordered_solve`], on the matrix divided
//! by its largest diagonal entry) and each step is a product and two triangular solves.
//!
//! **Built in.** The held points are copied bit for bit. The geometry moves at most as far as
//! the farthest control point (the convex hull of a B-spline; with the weights kept a
//! rational one's basis is still non-negative and sums to one), and no point moves past
//! `tolerance`, so the faired curve or surface is within `tolerance` of the input at the same
//! parameters, by that bound. The energy reported after each step never rises.
//!
//! Nothing is fitted or sampled: the result is a valid spline on the input's knots by
//! construction, and the energy is the method's own objective, so no `Owed` is carried
//! (88 PT31 as built).
//!
//! | solidcore at the pin (kernel `fair`) | here |
//! |---|---|
//! | `fair_curve`, `fair_bspline_curve`, `fair_nurbs_curve` | [`fair_points`]; [`fair_curve`] for a NURBS curve, weights kept |
//! | `fair_net`, `fair_bspline_surface`, `fair_nurbs_surface`, `fair_surface` | [`fair_net`]; [`fair_surface`] for a NURBS surface, weights kept |
//! | `FairOptions::{new, checked}`, `keep_edges: bool` | [`FairOptions::new`], [`Hold`] |
//! | `held_face` | [`FairError::AllHeld`] and [`fairness_energy`] for the caller's unmoved report |
//! | `KernelError::Invalid` / `TooLarge` with a reason string | [`FairError`], a typed cause each |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::ordered_solve::{Band, MAX_COORDINATES, SolveError};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// Most steps one run takes ([`FairOptions::iterations`]).
pub const MAX_FAIR_ITERATIONS: usize = 1000;
/// Most control points one run accepts (a 128 x 128 net), as the pin.
pub const MAX_FAIR_POINTS: usize = 1 << 14;
/// Most entries of the banded system (2^21 doubles, 16 MB), as the pin.
pub const MAX_FAIR_BAND: usize = 1 << 21;
const _: () = assert!(
    MAX_FAIR_POINTS <= MAX_COORDINATES,
    "a net fairing accepts has no more unknowns than the solve takes"
);
/// The curve energy as `(order in u, order in v, weight)` terms.
const CURVE_ENERGY: [(usize, usize, f64); 1] = [(2, 0, 1.0)];
/// The thin-plate energy `‖S_uu‖² + 2‖S_uv‖² + ‖S_vv‖²`.
const SURFACE_ENERGY: [(usize, usize, f64); 3] = [(2, 0, 1.0), (1, 1, 2.0), (0, 2, 1.0)];
/// Four-point Gauss-Legendre nodes and weights on `[-1, 1]` (exact to degree 7).
const GAUSS4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_2),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_2),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
];
/// How often a step is halved before the run calls the point converged.
const MAX_HALVINGS: u32 = 40;
/// A step smaller than this fraction of the net's size is rounding, not fairing.
const MIN_STEP: f64 = 1e-12;
/// Steps are clamped this far inside the tolerance, so rounding cannot push a point past it.
const TOLERANCE_SLACK: f64 = 1.0 - 1e-12;

/// Which control points a run holds at each end of each direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hold {
    /// The boundary points (a curve's ends, a net's border rows): the position along the
    /// boundary is kept.
    Boundary,
    /// The boundary and the layer next to it: for clamped knots the derivative across the
    /// boundary is kept too, so the boundary keeps its tangent (the pin's `keep_edges`).
    Tangent,
}

impl Hold {
    /// The layers held at each end.
    #[must_use]
    pub const fn layers(self) -> usize {
        match self {
            Self::Boundary => 1,
            Self::Tangent => 2,
        }
    }
}

/// How a fairing run is asked to behave; built checked by [`FairOptions::new`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FairOptions {
    strength: f64,
    iterations: usize,
    hold: Hold,
    tolerance: f64,
}

impl FairOptions {
    /// Checked options: `strength` the fraction of each exact step taken, in `(0, 1]`;
    /// `iterations` the most steps, `1..=`[`MAX_FAIR_ITERATIONS`]; `hold` the layers kept;
    /// `tolerance` the farthest a control point may move (mm), positive and finite.
    ///
    /// # Errors
    ///
    /// [`FairError::Strength`], [`FairError::Iterations`], [`FairError::Tolerance`].
    pub fn new(strength: f64, iterations: usize, hold: Hold, tolerance: f64) -> Result<Self> {
        if !(strength.is_finite() && strength > 0.0 && strength <= 1.0) {
            return Err(FairError::Strength { strength });
        }
        if iterations == 0 || iterations > MAX_FAIR_ITERATIONS {
            return Err(FairError::Iterations { iterations });
        }
        if !(tolerance.is_finite() && tolerance > 0.0) {
            return Err(FairError::Tolerance { tolerance });
        }
        Ok(Self {
            strength,
            iterations,
            hold,
            tolerance,
        })
    }

    /// The fraction of each step taken.
    #[must_use]
    pub const fn strength(&self) -> f64 {
        self.strength
    }

    /// The most steps.
    #[must_use]
    pub const fn iterations(&self) -> usize {
        self.iterations
    }

    /// The layers held.
    #[must_use]
    pub const fn hold(&self) -> Hold {
        self.hold
    }

    /// The farthest a control point may move (mm).
    #[must_use]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }
}

impl Default for FairOptions {
    /// One full step, the boundary held, at most 1 mm of movement (the pin's default).
    fn default() -> Self {
        Self {
            strength: 1.0,
            iterations: 1,
            hold: Hold::Boundary,
            tolerance: 1.0,
        }
    }
}

/// What a run did. The energy is a sum of squares, so a hair below zero from rounding is
/// reported as zero.
#[derive(Debug, Clone, PartialEq)]
pub struct FairReport {
    /// The fairness energy of the input, in the parameter units of its own knots.
    pub energy_before: f64,
    /// The energy of the result: never more than `energy_before`.
    pub energy_after: f64,
    /// The steps applied (at most the iterations asked).
    pub steps: usize,
    /// The farthest any control point moved (mm); never more than the tolerance.
    pub movement: f64,
    /// The energy after each applied step, the last equal to `energy_after`; it never rises.
    pub energy_trace: Vec<f64>,
}

impl FairReport {
    /// The report of a run that moved nothing, at `energy`.
    #[must_use]
    pub fn unmoved(energy: f64) -> Self {
        Self {
            energy_before: energy,
            energy_after: energy,
            steps: 0,
            movement: 0.0,
            energy_trace: Vec::new(),
        }
    }
}

/// Why a run was not made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FairError {
    /// A strength outside `(0, 1]`.
    Strength {
        /// The strength asked.
        strength: f64,
    },
    /// Zero iterations or more than [`MAX_FAIR_ITERATIONS`].
    Iterations {
        /// The iterations asked.
        iterations: usize,
    },
    /// A tolerance not positive and finite.
    Tolerance {
        /// The tolerance asked.
        tolerance: f64,
    },
    /// The control points do not fit the knots.
    Count {
        /// The points given.
        points: usize,
        /// The points the knots carry.
        expected: usize,
    },
    /// A control point is not finite.
    NotFinite,
    /// More than [`MAX_FAIR_POINTS`] control points.
    TooManyPoints {
        /// The points given.
        points: usize,
    },
    /// The banded system would pass [`MAX_FAIR_BAND`] entries.
    TooLarge {
        /// The free points.
        unknowns: usize,
        /// The band's width.
        band: usize,
    },
    /// A degree too low to bend (a polyline): the energy has no term.
    Flat,
    /// A direction of `points` control points holds every one of them: there is nothing to
    /// move. The caller's unmoved report comes from [`fairness_energy`].
    AllHeld {
        /// The points across that direction.
        points: usize,
        /// The layers held.
        hold: Hold,
    },
    /// Fewer than two free control points.
    TooFewFree {
        /// The free points.
        free: usize,
    },
    /// The system is singular: a free point that does not change the geometry, or an energy
    /// that does not depend on any free point.
    Singular,
    /// The energy or a step is not a finite number.
    EnergyNotFinite,
    /// The faired points were refused as a surface (the caller's surface was valid, so a
    /// fault).
    Surface(NurbsSurfaceError),
    /// The faired points were refused as a curve.
    Curve(NurbsError),
}

impl FairError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooManyPoints { .. } | Self::TooLarge { .. } => ErrorKind::Exhausted,
            Self::Surface(_) | Self::Curve(_) => ErrorKind::Defect,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Strength { .. } => "fair_strength",
            Self::Iterations { .. } => "fair_iterations",
            Self::Tolerance { .. } => "fair_tolerance",
            Self::Count { .. } => "fair_count",
            Self::NotFinite => "fair_not_finite",
            Self::TooManyPoints { .. } => "fair_too_many_points",
            Self::TooLarge { .. } => "fair_too_large",
            Self::Flat => "fair_flat",
            Self::AllHeld { .. } => "fair_all_held",
            Self::TooFewFree { .. } => "fair_too_few_free",
            Self::Singular => "fair_singular",
            Self::EnergyNotFinite => "fair_energy_not_finite",
            Self::Surface(_) => "fair_surface",
            Self::Curve(_) => "fair_curve",
        }
    }
}

impl fmt::Display for FairError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Strength { strength } => {
                write!(
                    f,
                    "a fairing strength of {strength}: it is above 0 and at most 1"
                )
            }
            Self::Iterations { iterations } => write!(
                f,
                "{iterations} fairing iterations: 1 to {MAX_FAIR_ITERATIONS}"
            ),
            Self::Tolerance { tolerance } => write!(
                f,
                "a fairing tolerance of {tolerance}: it is a positive number of mm"
            ),
            Self::Count { points, expected } => write!(
                f,
                "{points} control points where the knots carry {expected}"
            ),
            Self::NotFinite => f.write_str("a control point is not finite"),
            Self::TooManyPoints { points } => write!(
                f,
                "fairing {points} control points: at most {MAX_FAIR_POINTS}"
            ),
            Self::TooLarge { unknowns, band } => write!(
                f,
                "a fairing system of {unknowns} unknowns {band} apart passes {MAX_FAIR_BAND} entries"
            ),
            Self::Flat => f.write_str("a spline of this degree does not bend: nothing to fair"),
            Self::AllHeld { points, hold } => write!(
                f,
                "{points} control points across a direction, {} held at each end: nothing to move",
                hold.layers()
            ),
            Self::TooFewFree { free } => {
                write!(f, "fairing needs two free control points; there are {free}")
            }
            Self::Singular => f.write_str(
                "the fairing equations are singular: a free point does not move the geometry",
            ),
            Self::EnergyNotFinite => f.write_str("the fairness energy is not a finite number"),
            Self::Surface(_) => f.write_str("the faired net was refused as a surface"),
            Self::Curve(_) => f.write_str("the faired points were refused as a curve"),
        }
    }
}

impl std::error::Error for FairError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            Self::Curve(e) => Some(e),
            _ => None,
        }
    }
}

type Result<T> = core::result::Result<T, FairError>;

/// The dot product of two points' coordinate vectors.
fn dot<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The distance between two points.
fn dist<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The banded Gram matrices of one direction for derivative orders 0, 1 and 2: entry
/// `[r][i * (bw + 1) + (k - i)]` is `∫ N_i^(r) N_k^(r) dt`, `i <= k <= i + bw`.
struct Gram {
    count: usize,
    bw: usize,
    g: [Vec<f64>; 3],
}

impl Gram {
    /// The second direction of a curve: one constant basis function over `[0, 1]`, whose
    /// Gram entry is `∫ 1 dt = 1` (so the net's energy is the curve's) and derivatives zero.
    fn single() -> Self {
        Self {
            count: 1,
            bw: 0,
            g: [vec![1.0], vec![0.0], vec![0.0]],
        }
    }

    /// The Gram matrices of `knots`' basis.
    fn new(knots: &KnotVector) -> Result<Self> {
        let p = knots.degree();
        let count = knots.point_count();
        let bw = p;
        let mut g: [Vec<f64>; 3] = core::array::from_fn(|_| vec![0.0; count * (bw + 1)]);
        let kn = knots.knots();
        for s in p..count {
            let (Some(&a), Some(&b)) = (kn.get(s), kn.get(s + 1)) else {
                continue;
            };
            if b <= a {
                continue;
            }
            for &(x, w) in &GAUSS4 {
                let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
                let d = knots
                    .basis_derivs::<3>(t, Approach::Above)
                    .map_err(|_| FairError::EnergyNotFinite)?;
                let first = d.first();
                let weight = 0.5 * (b - a) * w;
                for (r, gg) in g.iter_mut().enumerate() {
                    let Some(row) = d.row(r) else { continue };
                    for (i, vi) in row.iter().enumerate() {
                        for (k, vk) in row.iter().enumerate().skip(i) {
                            if let Some(slot) = gg.get_mut((first + i) * (bw + 1) + (k - i)) {
                                *slot += weight * vi * vk;
                            }
                        }
                    }
                }
            }
        }
        if g.iter().flatten().any(|v| !v.is_finite()) {
            return Err(FairError::EnergyNotFinite);
        }
        Ok(Self { count, bw, g })
    }

    /// `∫ N_i^(r) N_k^(r) dt`, zero outside the band.
    fn at(&self, r: usize, i: usize, k: usize) -> f64 {
        let (row, off) = if i <= k { (i, k - i) } else { (k, i - k) };
        if off > self.bw || row >= self.count {
            return 0.0;
        }
        self.g
            .get(r)
            .and_then(|m| m.get(row * (self.bw + 1) + off))
            .copied()
            .unwrap_or(0.0)
    }
}

/// A net to fair: `rows x cols` points, row-major (row `i` the u index), with its Gram
/// matrices and the energy terms its degrees carry.
struct Problem<'a, const D: usize> {
    rows: usize,
    cols: usize,
    degree: [usize; 2],
    points: &'a [[f64; D]],
    gram: [Gram; 2],
    terms: Vec<(usize, usize, f64)>,
}

impl<'a, const D: usize> Problem<'a, D> {
    /// The problem over `u` (rows) and `v` (columns; `None` for a curve).
    fn new(
        u: &KnotVector,
        v: Option<&KnotVector>,
        points: &'a [[f64; D]],
        terms: &[(usize, usize, f64)],
    ) -> Result<Self> {
        let rows = u.point_count();
        let cols = v.map_or(1, KnotVector::point_count);
        let expected = rows.saturating_mul(cols);
        if points.len() != expected {
            return Err(FairError::Count {
                points: points.len(),
                expected,
            });
        }
        if points.len() > MAX_FAIR_POINTS {
            return Err(FairError::TooManyPoints {
                points: points.len(),
            });
        }
        if points.iter().flatten().any(|x| !x.is_finite()) {
            return Err(FairError::NotFinite);
        }
        let degree = [u.degree(), v.map_or(0, KnotVector::degree)];
        let terms: Vec<_> = terms
            .iter()
            .copied()
            .filter(|&(ru, rv, _)| ru <= degree[0] && rv <= degree[1])
            .collect();
        if terms.is_empty() {
            return Err(FairError::Flat);
        }
        let gram = [
            Gram::new(u)?,
            match v {
                Some(v) => Gram::new(v)?,
                None => Gram::single(),
            },
        ];
        Ok(Self {
            rows,
            cols,
            degree,
            points,
            gram,
            terms,
        })
    }

    /// The energy `Pᵀ G P` of `ctrl` and, in `grad`, `G P`: one banded sweep gives both.
    fn energy_gradient(&self, ctrl: &[[f64; D]], grad: &mut [[f64; D]]) -> f64 {
        let (pu, pv) = (self.degree[0], self.degree[1]);
        let mut energy = 0.0;
        for i in 0..self.rows {
            for j in 0..self.cols {
                let mut acc = [0.0_f64; D];
                for &(ru, rv, w) in &self.terms {
                    for k in i.saturating_sub(pu)..=(i + pu).min(self.rows - 1) {
                        let gu = self.gram[0].at(ru, i, k);
                        if gu == 0.0 {
                            continue;
                        }
                        for l in j.saturating_sub(pv)..=(j + pv).min(self.cols - 1) {
                            let a = w * gu * self.gram[1].at(rv, j, l);
                            if a == 0.0 {
                                continue;
                            }
                            if let Some(p) = ctrl.get(k * self.cols + l) {
                                for (x, c) in acc.iter_mut().zip(p) {
                                    *x += a * c;
                                }
                            }
                        }
                    }
                }
                let at = i * self.cols + j;
                if let Some(c) = ctrl.get(at) {
                    energy += dot(c, &acc);
                }
                if let Some(g) = grad.get_mut(at) {
                    *g = acc;
                }
            }
        }
        energy
    }

    /// The energy of the input, finite and clamped at zero.
    fn energy(&self) -> Result<f64> {
        let mut grad = vec![[0.0; D]; self.points.len()];
        let e = self.energy_gradient(self.points, &mut grad);
        if !e.is_finite() {
            return Err(FairError::EnergyNotFinite);
        }
        Ok(e.max(0.0))
    }

    /// The free points with `hold` layers held at each end of each direction.
    fn free(&self, hold: Hold) -> Result<Free> {
        let keep = hold.layers();
        let span = |count: usize| -> Result<(usize, usize)> {
            if count == 1 {
                return Ok((0, 1));
            }
            if count <= 2 * keep {
                return Err(FairError::AllHeld {
                    points: count,
                    hold,
                });
            }
            Ok((keep, count - keep))
        };
        let (i0, i1) = span(self.rows)?;
        let (j0, j1) = span(self.cols)?;
        let mut points = Vec::with_capacity((i1 - i0) * (j1 - j0));
        let mut slot = vec![None; self.points.len()];
        for i in i0..i1 {
            for j in j0..j1 {
                let at = i * self.cols + j;
                if let Some(s) = slot.get_mut(at) {
                    *s = Some(points.len());
                }
                points.push(at);
            }
        }
        if points.len() < 2 {
            return Err(FairError::TooFewFree { free: points.len() });
        }
        Ok(Free {
            points,
            slot,
            rows: i1 - i0,
            cols: j1 - j0,
        })
    }

    /// The entry of `G` for the points `(i, j)` and `(k, l)` of the net.
    fn entry(&self, [i, j]: [usize; 2], [k, l]: [usize; 2]) -> f64 {
        self.terms.iter().fold(0.0, |sum, &(ru, rv, w)| {
            sum + w * self.gram[0].at(ru, i, k) * self.gram[1].at(rv, j, l)
        })
    }

    /// `G` over the free points divided by its largest diagonal entry, banded and factorised,
    /// and that entry. With columns fastest two unknowns couple within `degree_v` along a row
    /// and `degree_u` rows apart.
    fn system(&self, free: &Free) -> Result<(Band, f64)> {
        let (pu, pv) = (self.degree[0], self.degree[1]);
        let bw = pu.min(free.rows.saturating_sub(1)) * free.cols + pv.min(free.cols - 1);
        let unknowns = free.points.len();
        let too_large = FairError::TooLarge { unknowns, band: bw };
        if (bw + 1)
            .checked_mul(unknowns)
            .is_none_or(|entries| entries > MAX_FAIR_BAND)
        {
            return Err(too_large);
        }
        let place = |at: usize| [at / self.cols, at % self.cols];
        // Scaled so, the squares of the factorisation stay in range.
        let scale = free.points.iter().fold(0.0_f64, |m, &at| {
            m.max(self.entry(place(at), place(at)).abs())
        });
        if !(scale.is_finite() && scale > 0.0) {
            return Err(FairError::Singular);
        }
        let mut band = Band::new(unknowns, bw).map_err(|_| too_large)?;
        for (r, &at) in free.points.iter().enumerate() {
            let [i, j] = place(at);
            for k in i.saturating_sub(pu)..=(i + pu).min(self.rows - 1) {
                for l in j.saturating_sub(pv)..=(j + pv).min(self.cols - 1) {
                    let s = free.slot.get(k * self.cols + l).copied().flatten();
                    if let Some(s) = s.filter(|&s| r <= s) {
                        band.add(r, s, self.entry([i, j], [k, l]) / scale);
                    }
                }
            }
        }
        let factor = band.factor_rows().map_err(|e| match e {
            SolveError::Allocation => too_large,
            _ => FairError::Singular,
        })?;
        Ok((factor, scale))
    }

    /// The run (module notes): the input with the free points moved, the held ones bit for
    /// bit.
    fn fair(&self, opts: &FairOptions) -> Result<(Vec<[f64; D]>, FairReport)> {
        let free = self.free(opts.hold)?;
        let (factor, scale) = self.system(&free)?;
        let input = self.points;
        let mut current = input.to_vec();
        let mut grad = vec![[0.0; D]; input.len()];
        let before = self.energy_gradient(input, &mut grad);
        if !before.is_finite() {
            return Err(FairError::EnergyNotFinite);
        }
        let mut report = FairReport::unmoved(before.max(0.0));
        let size = free.size(input);
        let mut step = vec![[0.0; D]; free.points.len()];
        let mut b = vec![0.0; free.points.len()];
        for _ in 0..opts.iterations {
            let e_now = self.energy_gradient(&current, &mut grad);
            if !e_now.is_finite() {
                break;
            }
            for c in 0..D {
                for (slot, &at) in b.iter_mut().zip(&free.points) {
                    *slot = -grad.get(at).and_then(|g| g.get(c)).copied().unwrap_or(0.0) / scale;
                }
                factor
                    .substitute_in_place(&mut b)
                    .map_err(|_| FairError::EnergyNotFinite)?;
                for (d, v) in step.iter_mut().zip(&b) {
                    if let Some(slot) = d.get_mut(c) {
                        *slot = *v;
                    }
                }
            }
            if step.iter().flatten().all(|&x| x == 0.0) {
                break;
            }
            let mut s = opts
                .strength
                .min(free.limit(input, &current, &step, opts.tolerance));
            if s.is_nan() || s <= 0.0 {
                break;
            }
            let longest = step.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
            if s * longest <= MIN_STEP * size {
                break;
            }
            let mut taken = false;
            for _ in 0..MAX_HALVINGS {
                let candidate = free.apply(&current, &step, s);
                let e = self.energy_gradient(&candidate, &mut grad);
                if e < e_now {
                    current = candidate;
                    report.steps += 1;
                    report.energy_trace.push(e.max(0.0));
                    taken = true;
                    break;
                }
                s *= 0.5;
                if s <= MIN_STEP {
                    break;
                }
            }
            if !taken {
                break;
            }
        }
        report.energy_after = report
            .energy_trace
            .last()
            .copied()
            .unwrap_or(report.energy_before);
        report.movement = free.movement(input, &current);
        Ok((current, report))
    }
}

/// The points a run may move and where each sits in the system.
struct Free {
    /// The flat index of free point `k`.
    points: Vec<usize>,
    /// The free number of each flat index, `None` where held.
    slot: Vec<Option<usize>>,
    rows: usize,
    cols: usize,
}

impl Free {
    /// `current` with `s` times the step added to the free points.
    fn apply<const D: usize>(&self, current: &[[f64; D]], d: &[[f64; D]], s: f64) -> Vec<[f64; D]> {
        let mut out = current.to_vec();
        for (&at, v) in self.points.iter().zip(d) {
            if let Some(p) = out.get_mut(at) {
                for (x, dx) in p.iter_mut().zip(v) {
                    *x += s * dx;
                }
            }
        }
        out
    }

    /// The farthest free point from the first, for telling a step from rounding.
    fn size<const D: usize>(&self, ctrl: &[[f64; D]]) -> f64 {
        let Some(first) = self.points.first().and_then(|&at| ctrl.get(at)) else {
            return 0.0;
        };
        self.points.iter().fold(0.0_f64, |m, &at| {
            ctrl.get(at).map_or(m, |p| m.max(dist(first, p)))
        })
    }

    /// The largest `s <= 1` keeping every free point within `tolerance` of `input`: the
    /// positive root of `‖Δ + s d‖ = tol`, `Δ` the movement so far.
    fn limit<const D: usize>(
        &self,
        input: &[[f64; D]],
        current: &[[f64; D]],
        d: &[[f64; D]],
        tolerance: f64,
    ) -> f64 {
        let mut s = 1.0_f64;
        for (&at, dv) in self.points.iter().zip(d) {
            let (Some(cv), Some(iv)) = (current.get(at), input.get(at)) else {
                continue;
            };
            let a = dot(dv, dv);
            if a <= 0.0 {
                continue;
            }
            let mut delta = [0.0; D];
            for ((x, p), q) in delta.iter_mut().zip(cv).zip(iv) {
                *x = p - q;
            }
            let b = 2.0 * dot(&delta, dv);
            let c = dot(&delta, &delta) - tolerance * tolerance;
            let disc = b * b - 4.0 * a * c;
            let root = if disc >= 0.0 {
                (-b + disc.sqrt()) / (2.0 * a)
            } else {
                0.0
            };
            // `f64::max` drops a NaN, so an overflowing step stops the run.
            s = s.min(root.max(0.0));
        }
        (s * TOLERANCE_SLACK).clamp(0.0, 1.0)
    }

    /// The farthest any free point moved.
    fn movement<const D: usize>(&self, input: &[[f64; D]], current: &[[f64; D]]) -> f64 {
        self.points
            .iter()
            .fold(0.0_f64, |m, &at| match (input.get(at), current.get(at)) {
                (Some(a), Some(b)) => m.max(dist(a, b)),
                _ => m,
            })
    }
}

/// The control points `points` of a B-spline of any dimension on `knots` faired (module
/// notes): the ends held (and with [`Hold::Tangent`] the points next to them), the rest
/// moved to lower `∫‖C''‖² dt`. The pin's `fair_curve`; `D` is 3 for a wire, 2 for a sketch
/// curve.
///
/// # Errors
///
/// [`FairError`]: points that do not fit the knots or are not finite, a degree 1 curve
/// ([`FairError::Flat`]), nothing free, a singular system, the size caps.
pub fn fair_points<const D: usize>(
    knots: &KnotVector,
    points: &[[f64; D]],
    opts: &FairOptions,
) -> Result<(Vec<[f64; D]>, FairReport)> {
    Problem::new(knots, None, points, &CURVE_ENERGY)?.fair(opts)
}

/// The control net `net` (rows along `u`, columns along `v`) faired with the thin-plate
/// energy (module notes), its border layers held. The pin's `fair_net`.
///
/// # Errors
///
/// As [`fair_points`], for each direction.
pub fn fair_net<const D: usize>(
    u: &KnotVector,
    v: &KnotVector,
    net: &Net<[f64; D]>,
    opts: &FairOptions,
) -> Result<(Net<[f64; D]>, FairReport)> {
    if net.nrows() != u.point_count() || net.ncols() != v.point_count() {
        return Err(FairError::Count {
            points: net.points().len(),
            expected: u.point_count().saturating_mul(v.point_count()),
        });
    }
    let (points, report) = Problem::new(u, Some(v), net.points(), &SURFACE_ENERGY)?.fair(opts)?;
    let net = Net::new(net.nrows(), net.ncols(), points).map_err(FairError::Surface)?;
    Ok((net, report))
}

/// `curve` with its control points faired by [`fair_points`]; a rational curve keeps its
/// weights (the convex-hull bound still holds). The pin's `fair_bspline_curve` and
/// `fair_nurbs_curve`.
///
/// # Errors
///
/// As [`fair_points`].
pub fn fair_curve<const D: usize>(
    curve: &NurbsCurve<D>,
    opts: &FairOptions,
) -> Result<(NurbsCurve<D>, FairReport)> {
    let (points, report) = fair_points(curve.knot_vector(), curve.points(), opts)?;
    let out = NurbsCurve::new(
        curve.knot_vector().clone(),
        points,
        curve.weights().map(<[f64]>::to_vec),
    )
    .map_err(FairError::Curve)?;
    Ok((out, report))
}

/// `surface` with its control net faired by [`fair_net`]; a rational surface keeps its
/// weights. The pin's `fair_surface`, `fair_bspline_surface` and `fair_nurbs_surface`.
///
/// # Errors
///
/// As [`fair_net`].
pub fn fair_surface<const D: usize>(
    surface: &NurbsSurface<D>,
    opts: &FairOptions,
) -> Result<(NurbsSurface<D>, FairReport)> {
    let (net, report) = fair_net(
        surface.knot_vector(ParamAxis::U),
        surface.knot_vector(ParamAxis::V),
        surface.points(),
        opts,
    )?;
    let out = surface.with_points(net).map_err(FairError::Surface)?;
    Ok((out, report))
}

/// The thin-plate energy of `surface`'s control net (module notes): the energy a run
/// starts from, for the report of a surface every point of which is held.
///
/// # Errors
///
/// As [`fair_net`], except the causes of the run itself.
pub fn fairness_energy<const D: usize>(surface: &NurbsSurface<D>) -> Result<f64> {
    Problem::new(
        surface.knot_vector(ParamAxis::U),
        Some(surface.knot_vector(ParamAxis::V)),
        surface.points().points(),
        &SURFACE_ENERGY,
    )?
    .energy()
}

/// The bending energy `∫‖C''‖² dt` of a B-spline's control points on `knots`.
///
/// # Errors
///
/// As [`fair_points`], except the causes of the run itself.
pub fn bending_energy<const D: usize>(knots: &KnotVector, points: &[[f64; D]]) -> Result<f64> {
    Problem::new(knots, None, points, &CURVE_ENERGY)?.energy()
}
