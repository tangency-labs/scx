// Written for solidcorex. Apache-2.0.
//! The 2-D solve (research 79 `SK3a`, `SK3b`): construction and elimination (the private
//! `reduce` module, research 79 §35) and then Levenberg-Marquardt over a [`System`]'s residuals
//! with exact [`Grad`](crate::Grad) Jacobians, split into independent components, each
//! solved on a dense or a sparse factorisation chosen by the fill of its normal matrix.
//!
//! - **Preparation.** By default ([`Prepare::Construct`]) classes of equal and offset
//!   coordinates, points placed at the intersection of their loci, and points bound
//!   affinely to others (slides, midpoints, mirror images) leave LM; the unknowns are what
//!   remains, and every variable is an affine function of them. [`Prepare::AsGiven`] makes
//!   every free variable an unknown (`SK3a`'s problem, bit for bit).
//! - **Components.** Union-find joins the unknowns each constraint reads. A component
//!   is a set of constraints and the free variables they share, numbered by its first
//!   constraint; components are solved in that order, columns in variable order, rows in
//!   constraint order. A constraint on fixed variables only is checked, not solved.
//!   [`System::parts`] exposes the independent parts and [`solve_part`] solves one alone;
//!   the parts merge to the whole solve bit for bit (04, SK-arch; research 79 §35.7).
//! - **The step.** `(JᵀJ + μI) h = -Jᵀr` (Levenberg's damping by distance moved: of the
//!   steps that fit the residuals equally well it takes the shortest, so what the
//!   constraints leave free moves least). `μ` starts at `τ trace(JᵀJ)/n` with `τ = 1e-3`
//!   and follows the gain ratio `ρ` of Madsen, Nielsen and Tingleff (2004, §3.2; Nielsen
//!   1999): a step is taken when it lowers `F = ½|r|²`; then `μ ← μ max(⅓, 1 - (2ρ - 1)³)`,
//!   else `μ ← μν`, `ν ← 2ν` (research 79 §33.2).
//! - **The end.** The solve stops when `F` is exactly zero, when `Jᵀr` is exactly zero, or
//!   when a step no longer moves the variables beyond rounding (`|h| <= 2^-50 (|x| + s)`,
//!   `s` the component's size). It then judges the residuals against the caller's
//!   [`Resolution`]: every one within the zone is [`Solved`], otherwise
//!   [`SolveError::Inconsistent`] names the constraints left unmet. A solution at which a
//!   circle's radius is no larger than the zone is degenerate, [`SolveError::Collapsed`]. No
//!   tolerance decides when to stop, only whether what was reached is a solution.
//! - **Budget and Stop.** One unit per trial step (a factorisation and a residual
//!   evaluation), charged before it. Each component runs on its own budget of what the
//!   caller's had left at the start and is then charged to the caller's in component order,
//!   so its work does not depend on the order components are solved in. [`Stop`] is polled
//!   before the solve and at every trial. Running out is [`SolveError::Exhausted`] with the
//!   best values reached; a set stop is [`SolveError::Cancelled`].
//! - **Degeneracy.** A residual that refuses in `f64` at the start is
//!   [`SolveError::Degenerate`]. A trial step at which one refuses is rejected. A residual
//!   whose value exists but whose derivative does not (SK1's derivative-only refusals: a
//!   distance's two points coinciding, a point on a circle's axis) contributes its value and
//!   a zero Jacobian row for that iteration, counted in [`Component::dropped`].
//! - **Objective.** [`Objective::LeastMotion`] refines each part, after LM, to the solution
//!   nearest the start (the private `motion` module, research 79 §39); the default solves
//!   as before.
//! - **Certificate.** At the end each residual is evaluated over
//!   [`Ivl`](scx_num::interval::Ivl) at the returned values. [`Solved::bound`] is the
//!   certified bound on every exact residual when that bound is within the zone; a wider
//!   enclosure is "not proved" (`None`), never a degeneracy (79 §31.6).

use core::fmt;

use scx_base::union_find;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};

use crate::chol::{Dense, Pattern};
use crate::error::{Degenerate, ResidualError};
use crate::motion::{self, Refinement};
use crate::reduce::{self, Reduction, Turns, VarMap};
use crate::system::{Constraint, ConstraintId, MAX_LOCAL, Part, System, Var};

/// The damping's start, a share of the normal matrix's mean diagonal (MNT's `τ` for a start
/// believed near a solution).
const TAU: f64 = 1e-3;
/// A step at most this share of the variables' size (plus the component's) no longer moves
/// them beyond rounding: about 8 units in the last place.
const STEP_FLOOR: f64 = 1.0 / (1u64 << 50) as f64;
/// A component with fewer unknowns than this is solved densely without working out a sparse
/// structure (research 79 §33.4: on rigid lattices the dense solve is as fast at 70 unknowns
/// and 1.6 times slower at 126).
const SPARSE_MIN: usize = 96;
/// The sparse factorisation is chosen when its multiply-adds, times this factor (its
/// indexing overhead), are fewer than the dense one's `n³/6`.
const SPARSE_OVERHEAD: usize = 4;

/// Which factorisation a component's steps used.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Path {
    /// Dense Cholesky of the `n × n` normal matrix.
    Dense,
    /// Sparse Cholesky on a minimum-degree structure.
    Sparse,
}

/// Why a component's iteration ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// Every residual is exactly zero.
    Zero,
    /// The gradient `Jᵀr` is exactly zero, or a step no longer moves the variables beyond
    /// rounding: a stationary point of `F`.
    Stationary,
}

/// What solving one component cost and how it ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Component {
    /// The component's first constraint (its number).
    pub first: ConstraintId,
    /// Its constraints.
    pub constraints: usize,
    /// Its unknowns (free variables).
    pub unknowns: usize,
    /// Its residual rows.
    pub rows: usize,
    /// The factorisation used.
    pub path: Path,
    /// Entries of the factor (`n(n+1)/2` dense).
    pub fill: usize,
    /// Steps taken (accepted).
    pub iterations: u32,
    /// Jacobian evaluations.
    pub jacobians: u32,
    /// Trial steps (factorisations; each but a refused factorisation evaluates the
    /// residuals once).
    pub trials: u32,
    /// Jacobian rows set to zero for an iteration because the derivative did not exist.
    pub dropped: u32,
    /// Why the iteration ended.
    pub end: End,
}

/// A solution.
#[derive(Debug, Clone, PartialEq)]
pub struct Solved {
    /// Every variable's value (fixed ones as given).
    pub values: Vec<f64>,
    /// The largest `|residual|` in `f64` at `values` (mm).
    pub residual: f64,
    /// A certified bound on every exact residual at `values`, when the interval evaluation
    /// proves it within the zone; `None` when it does not (a wide enclosure is not a proof).
    pub bound: Option<Length>,
    /// What construction and elimination did before LM.
    pub construction: Construction,
    /// The components LM solved, in solve order (none when construction and elimination
    /// left no unknown).
    pub components: Vec<Component>,
    /// The parts [`Objective::LeastMotion`] refined, in part order (empty for
    /// [`Objective::Feasible`]).
    pub motion: Vec<Refinement>,
}

/// What a solve asks of the solution it picks among those the constraints allow (research 79
/// `SK3c`, §39).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Objective {
    /// Any solution the solve reaches: construction, elimination and LM, which take small
    /// steps from the start but do not minimise them.
    #[default]
    Feasible,
    /// The solution nearest the start, `min |x - x0|` over the free variables, found by
    /// refining the feasible one (research 79 §39): under-constrained parts move as
    /// little as possible. Costs extra work per part (reported in [`Solved::motion`]).
    LeastMotion,
}

/// How a solve prepares the system before LM (research 79 `SK3b`, §35).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Prepare {
    /// Classes, construction and affine elimination first; LM solves what is left.
    #[default]
    Construct,
    /// Every free variable is an unknown and every constraint on one is solved by LM.
    AsGiven,
}

/// What construction and elimination did before LM.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Construction {
    /// Points placed at the intersection of their loci.
    pub placed: u32,
    /// Constraints met by elimination (equal or offset coordinates, slides, midpoints and
    /// mirror images), which LM does not carry; the verdict still checks them.
    pub eliminated: u32,
    /// The unknowns left to LM.
    pub unknowns: usize,
}

/// What the Jacobian's rank says about the point an inconsistent solve ended at (research 79
/// SK4, [`crate::rank`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Stationarity {
    /// The rank is certified and some rows are dependent: a first-order conflict, a point no
    /// direction improves. Whether it is a conflict of the constraints or a saddle or local
    /// minimum of a feasible system, rank cannot show; [`crate::rank::analyze`] names the
    /// conflicting rows.
    Dependent,
    /// The rank is certified and every row is independent: `Jᵀr = 0` cannot hold with
    /// `r != 0`, so the point is not stationary and the iteration stopped at rounding (an
    /// ill-conditioned step), not at a conflict or a minimum.
    Stalled,
    /// The rank is not a certified count, or the analysis was refused (no derivative, the
    /// budget or the stop).
    Undecided,
}

/// A constraint left unmet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unmet {
    /// The constraint.
    pub constraint: ConstraintId,
    /// Its largest `|residual|` (mm).
    pub residual: f64,
}

/// Why the start values were refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StartError {
    /// The start has the wrong number of values.
    Length {
        /// The system's variables.
        expected: usize,
        /// The values given.
        given: usize,
    },
    /// A start value is not finite.
    NotFinite {
        /// The variable.
        var: Var,
    },
}

/// Why a solve did not give a solution.
#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    /// The start values are not usable.
    Start(StartError),
    /// The reference pose ([`solve_from`]) is not usable.
    Reference(StartError),
    /// A constraint's residual has no value at the start (SK1's typed cause), or a line whose
    /// direction an unmet constraint sets is shorter than the zone where the solve stopped
    /// ([`Degenerate::ShortLine`]).
    Degenerate {
        /// The constraint.
        constraint: ConstraintId,
        /// The cause.
        cause: ResidualError,
    },
    /// The iteration reached a stationary point at which some residuals are outside the
    /// zone: the constraints conflict there, or the start lies in a local minimum's basin
    /// (`stationarity` says what rank can show of which).
    Inconsistent {
        /// The values reached (the least-squares point).
        best: Vec<f64>,
        /// The largest `|residual|` there (mm).
        residual: f64,
        /// The constraints left outside the zone, in constraint order.
        unmet: Vec<Unmet>,
        /// What the Jacobian's rank at `best` says about the stationary point (SK4).
        stationarity: Stationarity,
    },
    /// Every constraint holds, but a circle's radius ended no larger than the zone: a circle
    /// shrunk to a point (or turned inside out) is not a circle, and the constraints it meets
    /// hold only trivially (a tangent to a point). The answer is degenerate and is refused,
    /// naming the constraints that read the radius (research 79 `SK10b`).
    Collapsed {
        /// The values reached.
        best: Vec<f64>,
        /// The radius variable.
        radius: Var,
        /// Its value there (mm).
        value: f64,
        /// The constraints that read it, in constraint order.
        constraints: Vec<ConstraintId>,
    },
    /// The budget ran out.
    Exhausted {
        /// The best values reached: components solved, the current one at its best
        /// iterate, later ones at the start.
        best: Vec<f64>,
        /// The largest `|residual|` at `best` (mm).
        residual: f64,
        /// The budget's limit.
        limit: u64,
    },
    /// The caller's [`Stop`] was set.
    Cancelled,
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Start(StartError::Length { expected, given }) => {
                write!(f, "the start has {given} values for {expected} variables")
            }
            Self::Start(StartError::NotFinite { var }) => {
                write!(
                    f,
                    "the start value of variable {} is not finite",
                    var.index()
                )
            }
            Self::Reference(StartError::Length { expected, given }) => {
                write!(
                    f,
                    "the reference has {given} values for {expected} variables"
                )
            }
            Self::Reference(StartError::NotFinite { var }) => {
                write!(
                    f,
                    "the reference value of variable {} is not finite",
                    var.index()
                )
            }
            Self::Degenerate { constraint, cause } => {
                write!(f, "constraint {}: {cause}", constraint.index())
            }
            Self::Inconsistent {
                residual, unmet, ..
            } => write!(
                f,
                "{} constraints are unmet at a stationary point (largest residual {residual} mm)",
                unmet.len()
            ),
            Self::Collapsed { radius, value, .. } => write!(
                f,
                "the radius variable {} collapsed to {value} mm",
                radius.index()
            ),
            Self::Exhausted { limit, .. } => {
                write!(f, "the work budget of {limit} trial steps ran out")
            }
            Self::Cancelled => f.write_str("the caller stopped the solve"),
        }
    }
}

impl core::error::Error for SolveError {}

/// The values of constraint `c`'s variables in `x`.
pub(crate) fn local(c: &Constraint, x: &[f64]) -> [f64; MAX_LOCAL] {
    c.gather(|v| x.get(v.index()).copied().unwrap_or(f64::NAN), 0.0)
}

/// The largest `|residual|` of constraint `c` at `x`.
pub(crate) fn worst(c: &Constraint, x: &[f64]) -> Result<f64, ResidualError> {
    let rows = c.value(local(c, x))?;
    Ok(rows
        .r
        .iter()
        .take(rows.len)
        .fold(0.0, |m: f64, r| m.max(r.abs())))
}

/// Why [`constraint_residual`] gave no value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ResidualQueryError {
    /// The system has no constraint of this id.
    UnknownConstraint {
        /// The id asked for.
        constraint: ConstraintId,
    },
    /// The values have the wrong length, or a value the constraint reads is not finite.
    Values(StartError),
    /// The constraint's residual has no value there (SK1's typed cause).
    Residual(ResidualError),
}

impl fmt::Display for ResidualQueryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownConstraint { constraint } => {
                write!(f, "the system has no constraint {}", constraint.index())
            }
            Self::Values(StartError::Length { expected, given }) => {
                write!(f, "{given} values for {expected} variables")
            }
            Self::Values(StartError::NotFinite { var }) => {
                write!(f, "the value of variable {} is not finite", var.index())
            }
            Self::Residual(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for ResidualQueryError {}

/// How far the constraint `id` of `system` is from holding at `values` (one per variable,
/// met or not): its largest `|residual|` (mm), 0 where it holds. It reads the constraint as
/// given: a [`Constraint::TangentLineAt`] whose touch point is off the circle shows the
/// touch-point row, not the touch-free distance of [`Constraint::TangentLine`] (the pin's
/// `constraint_residual` takes the larger of the two; a caller wanting that asks both).
///
/// # Errors
/// [`ResidualQueryError::UnknownConstraint`] for an id not in the system;
/// [`ResidualQueryError::Values`] for values of the wrong length or a value the constraint
/// reads that is not finite; [`ResidualQueryError::Residual`] where the residual has no value
/// (a degenerate operand).
pub fn constraint_residual(
    system: &System,
    id: ConstraintId,
    values: &[f64],
) -> Result<f64, ResidualQueryError> {
    let c = system
        .constraints()
        .get(id.index())
        .ok_or(ResidualQueryError::UnknownConstraint { constraint: id })?;
    if values.len() != system.len_vars() {
        return Err(ResidualQueryError::Values(StartError::Length {
            expected: system.len_vars(),
            given: values.len(),
        }));
    }
    let (vars, k) = c.vars();
    if let Some(&var) = vars
        .iter()
        .take(k)
        .find(|v| !values.get(v.index()).is_some_and(|x| x.is_finite()))
    {
        return Err(ResidualQueryError::Values(StartError::NotFinite { var }));
    }
    worst(c, values).map_err(ResidualQueryError::Residual)
}

/// The structural components ([`System::parts`]) as constraint and variable indices.
pub(crate) fn components(system: &System) -> Vec<(Vec<usize>, Vec<usize>)> {
    system
        .parts()
        .iter()
        .map(|p| {
            (
                p.constraints().iter().map(|c| c.index()).collect(),
                p.vars().iter().map(|v| v.index()).collect(),
            )
        })
        .collect()
}

/// One component: its constraints, unknowns (columns) and the variables that follow them,
/// each ascending.
struct Block {
    cons: Vec<usize>,
    cols: Vec<usize>,
    vars: Vec<usize>,
}

/// The unknowns variable `v` reads (none for a constant).
fn terms(red: &Reduction, v: usize) -> &[(usize, f64)] {
    match red.maps.get(v) {
        Some(VarMap::Free(a)) => a.terms(),
        _ => &[],
    }
}

/// The LM components over the reduction's unknowns, ordered by first constraint. A variable
/// bound to several unknowns joins them.
fn blocks(system: &System, red: &Reduction) -> Vec<Block> {
    let m = red.z.len();
    let mut parent: Vec<usize> = (0..m).collect();
    let active = |ci: usize| red.active.get(ci).copied().unwrap_or(false);
    for (ci, c) in system.constraints().iter().enumerate() {
        if !active(ci) {
            continue;
        }
        let (vars, k) = c.vars();
        let mut first: Option<usize> = None;
        for v in vars.iter().take(k) {
            for &(col, _) in terms(red, v.index()) {
                match first {
                    None => first = Some(col),
                    Some(f) => union_find::join(&mut parent, f, col),
                }
            }
        }
    }
    for v in 0..red.maps.len() {
        if let [(first, _), rest @ ..] = terms(red, v) {
            for &(col, _) in rest {
                union_find::join(&mut parent, *first, col);
            }
        }
    }
    let mut index_of_root: Vec<Option<usize>> = vec![None; m];
    let mut out: Vec<Block> = Vec::new();
    for (ci, c) in system.constraints().iter().enumerate() {
        if !active(ci) {
            continue;
        }
        let (vars, k) = c.vars();
        let Some(col) = vars
            .iter()
            .take(k)
            .find_map(|v| terms(red, v.index()).first().map(|t| t.0))
        else {
            continue;
        };
        let root = union_find::root(&mut parent, col);
        let at = match index_of_root.get_mut(root) {
            Some(Some(at)) => *at,
            Some(s) => {
                *s = Some(out.len());
                out.push(Block {
                    cons: Vec::new(),
                    cols: Vec::new(),
                    vars: Vec::new(),
                });
                out.len() - 1
            }
            None => continue,
        };
        if let Some(part) = out.get_mut(at) {
            part.cons.push(ci);
        }
    }
    for col in 0..m {
        let root = union_find::root(&mut parent, col);
        if let Some(Some(at)) = index_of_root.get(root)
            && let Some(part) = out.get_mut(*at)
        {
            part.cols.push(col);
        }
    }
    for v in 0..red.maps.len() {
        let Some(&(col, _)) = terms(red, v).first() else {
            continue;
        };
        let root = union_find::root(&mut parent, col);
        if let Some(Some(at)) = index_of_root.get(root)
            && let Some(part) = out.get_mut(*at)
        {
            part.vars.push(v);
        }
    }
    out
}

/// The normal matrix's storage for one component.
enum Normal {
    Dense(Dense),
    Sparse(Pattern),
}

/// One component's working state.
struct Lm<'a> {
    system: &'a System,
    maps: &'a [VarMap],
    cons: &'a [usize],
    /// The unknowns (global columns).
    cols: &'a [usize],
    /// The variables that follow them.
    vars: &'a [usize],
    /// Per constraint (in `cons` order): `(local variable, column, weight)`, the chain rule
    /// from its local variables to the component's columns.
    entries: Vec<Vec<(usize, usize, f64)>>,
    /// Per constraint, the normal matrix's slot of each entry pair `(i, j)` with
    /// `col_i >= col_j` (sparse only).
    slots: Vec<Vec<(usize, usize, usize)>>,
    normal: Normal,
    report: Component,
}

impl Lm<'_> {
    /// `F = ½|r|²` of the component at `x`, or `None` if a residual refuses.
    fn cost(&self, x: &[f64]) -> Option<f64> {
        let mut s = 0.0;
        for &ci in self.cons {
            let c = self.system.constraints().get(ci)?;
            let rows = c.value(local(c, x)).ok()?;
            for r in rows.r.iter().take(rows.len) {
                s += r * r;
            }
        }
        let f = 0.5 * s;
        f.is_finite().then_some(f)
    }

    /// Assembles `JᵀJ` and `g = Jᵀr` at `x`.
    fn linearize(&mut self, x: &[f64], g: &mut [f64]) {
        g.fill(0.0);
        match &mut self.normal {
            Normal::Dense(d) => d.clear(),
            Normal::Sparse(p) => p.clear(),
        }
        self.report.jacobians += 1;
        let mut w: Vec<(usize, f64)> = Vec::with_capacity(MAX_LOCAL);
        for (k, &ci) in self.cons.iter().enumerate() {
            let Some(c) = self.system.constraints().get(ci) else {
                continue;
            };
            let xl = local(c, x);
            let Ok(lin) = c.linearize(xl) else {
                // The value exists (the iterate was accepted) but the derivative does not: a
                // zero row for this iteration.
                self.report.dropped += c.rows() as u32;
                continue;
            };
            let Some(ents) = self.entries.get(k) else {
                continue;
            };
            for (r, d) in lin.rows() {
                // The row's derivative by column: `∂r/∂x_a` times `∂x_a/∂z_col`.
                w.clear();
                w.extend(
                    ents.iter()
                        .map(|&(a, col, coef)| (col, d.get(a).copied().unwrap_or(0.0) * coef)),
                );
                for &(col, wa) in &w {
                    if let Some(e) = g.get_mut(col) {
                        *e += wa * r;
                    }
                }
                match &mut self.normal {
                    Normal::Dense(m) => {
                        for &(ca, wa) in &w {
                            for &(cb, wb) in &w {
                                if ca >= cb {
                                    m.add(ca, cb, wa * wb);
                                }
                            }
                        }
                    }
                    Normal::Sparse(p) => {
                        if let Some(sl) = self.slots.get(k) {
                            for &(i, j, s) in sl {
                                let (Some(&(_, wi)), Some(&(_, wj))) = (w.get(i), w.get(j)) else {
                                    continue;
                                };
                                p.add(s, wi * wj);
                            }
                        }
                    }
                }
            }
        }
    }

    fn trace(&self) -> f64 {
        match &self.normal {
            Normal::Dense(d) => d.trace(),
            Normal::Sparse(p) => p.trace(),
        }
    }

    fn step(&mut self, mu: f64, rhs: &[f64]) -> Option<Vec<f64>> {
        match &mut self.normal {
            Normal::Dense(d) => d.solve(mu, rhs),
            Normal::Sparse(p) => p.solve(mu, rhs),
        }
    }

    /// Writes the component's variables in `x` from the unknowns `z`.
    fn expand(&self, z: &[f64], x: &mut [f64]) {
        for &v in self.vars {
            if let (Some(VarMap::Free(a)), Some(e)) = (self.maps.get(v), x.get_mut(v)) {
                *e = a.eval(z);
            }
        }
    }

    /// Runs LM on the component, moving the unknowns `z` and the values `x` (both whole
    /// vectors) to the best iterate.
    fn run(
        &mut self,
        x: &mut [f64],
        z: &mut [f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let n = self.cols.len();
        let size = self.size(x);
        let mut f = self.cost(x).ok_or(Halt::Internal)?;
        let mut g = vec![0.0; n];
        let mut mu = 0.0;
        let mut nu = 2.0;
        let mut first = true;
        let mut trial = x.to_vec();
        let mut trial_z = z.to_vec();
        'outer: loop {
            if f == 0.0 {
                self.report.end = End::Zero;
                return Ok(());
            }
            self.linearize(x, &mut g);
            if g.iter().all(|e| *e == 0.0) {
                self.report.end = End::Stationary;
                return Ok(());
            }
            let trace = self.trace();
            let floor = trace * (f64::EPSILON / 2.0);
            if first {
                mu = TAU * trace / n as f64;
                first = false;
            }
            mu = mu.max(floor);
            let rhs: Vec<f64> = g.iter().map(|e| -e).collect();
            let xnorm = self
                .cols
                .iter()
                .map(|&k| z.get(k).copied().unwrap_or(0.0))
                .map(|e| e * e)
                .sum::<f64>()
                .sqrt();
            loop {
                if !mu.is_finite() {
                    self.report.end = End::Stationary;
                    return Ok(());
                }
                stop.check().map_err(|_| Halt::Cancelled)?;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                self.report.trials += 1;
                let Some(h) = self.step(mu, &rhs) else {
                    mu *= nu;
                    nu *= 2.0;
                    continue;
                };
                let hnorm = h.iter().map(|e| e * e).sum::<f64>().sqrt();
                if hnorm <= STEP_FLOOR * (xnorm + size) {
                    self.report.end = End::Stationary;
                    return Ok(());
                }
                // Only the component's unknowns and variables differ between `z`, `x` and
                // the trial copies.
                for (&k, hk) in self.cols.iter().zip(&h) {
                    if let (Some(t), Some(zk)) = (trial_z.get_mut(k), z.get(k)) {
                        *t = zk + hk;
                    }
                }
                self.expand(&trial_z, &mut trial);
                match self.cost(&trial) {
                    Some(ft) if ft < f => {
                        // The model's predicted decrease, ½ hᵀ(μh - g) (MNT eq. 3.14).
                        let predicted = 0.5
                            * h.iter()
                                .zip(&g)
                                .map(|(hi, gi)| hi * (mu * hi - gi))
                                .sum::<f64>();
                        let rho = if predicted > 0.0 {
                            (f - ft) / predicted
                        } else {
                            1.0
                        };
                        let t = 2.0 * rho - 1.0;
                        mu *= (1.0 - t * t * t).max(1.0 / 3.0);
                        nu = 2.0;
                        for &k in self.cols {
                            if let (Some(e), Some(t)) = (z.get_mut(k), trial_z.get(k)) {
                                *e = *t;
                            }
                        }
                        for &v in self.vars {
                            if let (Some(e), Some(t)) = (x.get_mut(v), trial.get(v)) {
                                *e = *t;
                            }
                        }
                        f = ft;
                        self.report.iterations += 1;
                        continue 'outer;
                    }
                    _ => {
                        mu *= nu;
                        nu *= 2.0;
                    }
                }
            }
        }
    }

    /// The component's size: the largest distance target and the spread of the coordinates
    /// its constraints read.
    fn size(&self, x: &[f64]) -> f64 {
        let mut s: f64 = 0.0;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &ci in self.cons {
            let Some(c) = self.system.constraints().get(ci) else {
                continue;
            };
            s = s.max(c.target());
            let (vars, k) = c.vars();
            for v in vars.iter().take(k) {
                let e = x.get(v.index()).copied().unwrap_or(0.0);
                lo = lo.min(e);
                hi = hi.max(e);
            }
        }
        if hi >= lo { s.max(hi - lo) } else { s }
    }
}

pub(crate) enum Halt {
    Cancelled,
    Exhausted,
    /// A residual refused at an accepted iterate (cannot happen: the start was checked and
    /// every accepted trial evaluated).
    Internal,
}

/// `local_of[col]` is the column's index in the component.
fn new_lm<'a>(
    system: &'a System,
    red: &'a Reduction,
    part: &'a Block,
    local_of: &[Option<usize>],
) -> Lm<'a> {
    let (cons, cols, vars) = (&part.cons[..], &part.cols[..], &part.vars[..]);
    let n = cols.len();
    let entries: Vec<Vec<(usize, usize, f64)>> = cons
        .iter()
        .map(|&ci| {
            let mut out = Vec::new();
            if let Some(c) = system.constraints().get(ci) {
                let (lv, k) = c.vars();
                for (a, v) in lv.iter().enumerate().take(k) {
                    for &(col, coef) in terms(red, v.index()) {
                        if let Some(Some(l)) = local_of.get(col) {
                            out.push((a, *l, coef));
                        }
                    }
                }
            }
            out
        })
        .collect();
    let rows: usize = cons
        .iter()
        .filter_map(|&ci| system.constraints().get(ci))
        .map(Constraint::rows)
        .sum();
    let dense_fill = n * (n + 1) / 2;
    let mut path = Path::Dense;
    let mut fill = dense_fill;
    let mut normal = None;
    let mut slots = Vec::new();
    if n >= SPARSE_MIN {
        let groups: Vec<Vec<usize>> = entries
            .iter()
            .map(|e| e.iter().map(|t| t.1).collect())
            .collect();
        let p = Pattern::new(n, &groups);
        if p.flops().saturating_mul(SPARSE_OVERHEAD) < n * n * n / 6 {
            path = Path::Sparse;
            fill = p.fill();
            slots = entries
                .iter()
                .map(|e| {
                    let mut sl = Vec::new();
                    for (i, &(_, ci, _)) in e.iter().enumerate() {
                        for (j, &(_, cj, _)) in e.iter().enumerate() {
                            if ci >= cj
                                && let Some(s) = p.slot(ci, cj)
                            {
                                sl.push((i, j, s));
                            }
                        }
                    }
                    sl
                })
                .collect();
            normal = Some(Normal::Sparse(p));
        }
    }
    let first = cons
        .first()
        .and_then(|&ci| u32::try_from(ci).ok())
        .unwrap_or(0);
    Lm {
        system,
        maps: &red.maps,
        cons,
        cols,
        vars,
        entries,
        slots,
        normal: normal.unwrap_or_else(|| Normal::Dense(Dense::new(n))),
        report: Component {
            first: ConstraintId::new(first),
            constraints: cons.len(),
            unknowns: n,
            rows,
            path,
            fill,
            iterations: 0,
            jacobians: 0,
            trials: 0,
            dropped: 0,
            end: End::Stationary,
        },
    }
}

/// The largest `|residual|` over the system at `x` (a refusing residual counts as
/// infinite).
fn max_residual(system: &System, sel: &[bool], x: &[f64]) -> f64 {
    system
        .constraints()
        .iter()
        .zip(sel)
        .filter(|(_, s)| **s)
        .map(|(c, _)| worst(c, x).unwrap_or(f64::INFINITY))
        .fold(0.0, f64::max)
}

/// The first radius (in variable order) of a selected constraint's circle that is no larger
/// than `zone` at `x`, as [`SolveError::Collapsed`]. A fixed radius is the caller's and is not
/// judged.
fn collapsed(system: &System, sel: &[bool], x: &[f64], zone: f64) -> Option<SolveError> {
    let picked = || {
        system
            .constraints()
            .iter()
            .zip(sel)
            .enumerate()
            .filter(|(_, (_, s))| **s)
    };
    let radius = picked()
        .flat_map(|(_, (c, _))| c.radii().into_iter().flatten())
        .filter(|v| !system.is_fixed(*v))
        .filter(|v| x.get(v.index()).is_some_and(|r| r.is_nan() || *r <= zone))
        .min_by_key(|v| v.index())?;
    let constraints = picked()
        .filter(|(_, (c, _))| c.radii().contains(&Some(radius)))
        .map(|(ci, _)| ConstraintId::new(u32::try_from(ci).unwrap_or(u32::MAX)))
        .collect();
    Some(SolveError::Collapsed {
        best: x.to_vec(),
        radius,
        value: x.get(radius.index()).copied().unwrap_or(f64::NAN),
        constraints,
    })
}

/// The certified bound on every exact residual at `x`, by interval evaluation at the
/// points `x`; `None` when an enclosure refuses or its bound exceeds `zone`.
fn certify(system: &System, sel: &[bool], x: &[f64], zone: f64) -> Option<Length> {
    let mut bound: f64 = 0.0;
    for (c, _) in system.constraints().iter().zip(sel).filter(|(_, s)| **s) {
        let xl = c.gather(
            |v| Ivl::from(x.get(v.index()).copied().unwrap_or(f64::NAN)),
            Ivl::from(0.0),
        );
        let rows = c.enclose(xl).ok()?;
        for r in rows.r.iter().take(rows.len) {
            if !r.is_finite() {
                return None;
            }
            bound = bound.max(r.mag());
        }
    }
    (bound <= zone).then(|| Length::from_mm(bound))
}

/// Solves `system` from `start` (one value per variable; fixed variables keep theirs),
/// constructing and eliminating what it can before LM ([`Prepare::Construct`]).
///
/// # Errors
/// [`SolveError::Start`] for an unusable start; [`SolveError::Degenerate`] when a residual
/// has no value at the start; [`SolveError::Inconsistent`] when the iteration ends at a
/// point where some residual is outside `resolution`'s zone; [`SolveError::Collapsed`] when
/// it ends with a circle's radius within the zone; [`SolveError::Exhausted`] when
/// `budget` runs out (one unit a trial step); [`SolveError::Cancelled`] when `stop` is set.
pub fn solve(
    system: &System,
    start: &[f64],
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    solve_with(system, start, resolution, Prepare::Construct, budget, stop)
}

/// [`solve`] with the preparation chosen: [`Prepare::AsGiven`] hands every free variable
/// and every constraint on one to LM (`SK3a`'s solve).
///
/// # Errors
/// As [`solve`].
pub fn solve_with(
    system: &System,
    start: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    solve_for(
        system,
        start,
        resolution,
        prepare,
        Objective::Feasible,
        budget,
        stop,
    )
}

/// [`solve_with`] with the objective chosen: [`Objective::LeastMotion`] moves each part to
/// the solution nearest `start` (research 79 §39). One budget unit is also charged per
/// refinement step, after every LM component's; a halt in the refinement returns the best
/// iterate within the zone.
///
/// # Errors
/// As [`solve`].
pub fn solve_for(
    system: &System,
    start: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    objective: Objective,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    let sel = vec![true; system.constraints().len()];
    solve_selected(
        system,
        &sel,
        start,
        start,
        resolution,
        prepare,
        objective,
        budget,
        stop,
        Turns::Held,
    )
}

/// [`solve_for`] keeping the orientation of `reference`, the previous solution (research 79
/// SK8), where `start` is that solution with the caller's changes (a dragged point's new
/// place, say). Construction picks, of two mirrored places for a point, the one whose turn
/// about its loci's anchors (or side along a line from one) `reference` has, read at each
/// point's own values. A part whose fixed points all moved by one offset from `reference`
/// (a cluster dragged by its only held points) starts LM from `reference` moved by that
/// offset, which keeps every distance and turn, for [`Objective::Feasible`]; least motion
/// measures from `start` as given. [`solve_for`] is this with `reference` = `start`.
///
/// # Errors
/// As [`solve`]; [`SolveError::Reference`] for a reference of the wrong length or with a
/// value that is not finite.
#[allow(clippy::too_many_arguments)]
pub fn solve_from(
    system: &System,
    start: &[f64],
    reference: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    objective: Objective,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    if reference.len() != system.len_vars() {
        return Err(SolveError::Reference(StartError::Length {
            expected: system.len_vars(),
            given: reference.len(),
        }));
    }
    if let Some(i) = reference.iter().position(|v| !v.is_finite()) {
        return Err(SolveError::Reference(StartError::NotFinite {
            var: Var::new(u32::try_from(i).unwrap_or(u32::MAX)),
        }));
    }
    let sel = vec![true; system.constraints().len()];
    solve_selected(
        system,
        &sel,
        start,
        reference,
        resolution,
        prepare,
        objective,
        budget,
        stop,
        Turns::Held,
    )
}

/// The start with each part dragged whole (see [`solve_from`]): for every part whose points
/// are each fixed or free in both coordinates, and whose fixed points all moved by one
/// nonzero offset `t` from `reference`, the free points at `reference + t`. `None` when no
/// part is.
fn dragged(system: &System, start: &[f64], reference: &[f64]) -> Option<Vec<f64>> {
    // Nothing was dragged unless a held variable moved: one pass, no parts.
    let held_moved = start.iter().zip(reference).enumerate().any(|(i, (s, r))| {
        s.to_bits() != r.to_bits()
            && system.is_fixed(Var::new(u32::try_from(i).unwrap_or(u32::MAX)))
    });
    if !held_moved {
        return None;
    }
    let at = |x: &[f64], v: Var| x.get(v.index()).copied().unwrap_or(f64::NAN);
    let mut out: Option<Vec<f64>> = None;
    for part in system.parts() {
        let mut shift: Option<(f64, f64)> = None;
        let mut free = Vec::new();
        let mut whole = true;
        for id in part.constraints() {
            let Some(c) = system.constraints().get(id.index()) else {
                continue;
            };
            let (pts, k) = c.point_list();
            for p in pts.iter().take(k).flatten() {
                match (system.is_fixed(p.x), system.is_fixed(p.y)) {
                    (true, true) => {
                        let t = (
                            at(start, p.x) - at(reference, p.x),
                            at(start, p.y) - at(reference, p.y),
                        );
                        if shift.is_some_and(|s| s != t) {
                            whole = false;
                        }
                        shift = Some(t);
                    }
                    (false, false) => free.push(*p),
                    _ => whole = false,
                }
            }
        }
        let Some(t) = shift.filter(|t| whole && *t != (0.0, 0.0)) else {
            continue;
        };
        let x = out.get_or_insert_with(|| start.to_vec());
        for p in free {
            for (v, d) in [(p.x, t.0), (p.y, t.1)] {
                if let Some(e) = x.get_mut(v.index()) {
                    *e = at(reference, v) + d;
                }
            }
        }
    }
    out
}

/// Solves one [`Part`] of `system` alone: only its constraints are read and judged, only its
/// variables move, and every other variable keeps its start value. Merging the parts'
/// values (each part's [`Part::vars`]) in any order gives [`solve_with`]'s values, and
/// their components in part order give its components, to the bit (04, SK-arch).
///
/// # Errors
/// As [`solve`], for the part's constraints only (a start that refuses elsewhere in the
/// system is not this part's concern).
pub fn solve_part(
    system: &System,
    part: &Part,
    start: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    solve_part_for(
        system,
        part,
        start,
        resolution,
        prepare,
        Objective::Feasible,
        budget,
        stop,
    )
}

/// [`solve_part`] with the objective chosen ([`solve_for`]).
///
/// # Errors
/// As [`solve_part`].
pub fn solve_part_for(
    system: &System,
    part: &Part,
    start: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    objective: Objective,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, SolveError> {
    let mut sel = vec![false; system.constraints().len()];
    for id in part.constraints() {
        if let Some(e) = sel.get_mut(id.index()) {
            *e = true;
        }
    }
    solve_selected(
        system,
        &sel,
        start,
        start,
        resolution,
        prepare,
        objective,
        budget,
        stop,
        Turns::Held,
    )
}

/// The solve over the constraints selected by `sel`, keeping `reference`'s turns.
#[allow(clippy::too_many_arguments)]
fn solve_selected(
    system: &System,
    sel: &[bool],
    start: &[f64],
    reference: &[f64],
    resolution: Resolution,
    prepare: Prepare,
    objective: Objective,
    budget: &mut Budget,
    stop: &Stop,
    turns: Turns,
) -> Result<Solved, SolveError> {
    if start.len() != system.len_vars() {
        return Err(SolveError::Start(StartError::Length {
            expected: system.len_vars(),
            given: start.len(),
        }));
    }
    if let Some(i) = start.iter().position(|v| !v.is_finite()) {
        return Err(SolveError::Start(StartError::NotFinite {
            var: Var::new(u32::try_from(i).unwrap_or(u32::MAX)),
        }));
    }
    let zone = resolution.zone().mm();
    let given = system;
    // A distance the zone cannot tell from zero is coincidence (research 79 SK9).
    let snapped = system.snapped(zone);
    let system = snapped.as_ref().unwrap_or(system);
    let selected = |ci: usize| sel.get(ci).copied().unwrap_or(false);
    for (ci, c) in system.constraints().iter().enumerate() {
        if !selected(ci) {
            continue;
        }
        if let Err(cause) = c.value(local(c, start)) {
            return Err(SolveError::Degenerate {
                constraint: ConstraintId::new(u32::try_from(ci).unwrap_or(u32::MAX)),
                cause,
            });
        }
    }
    // Construction is bounded (research 79 §35.2) and not charged to the budget; a stop set
    // before the solve still cancels it.
    stop.check().map_err(|_| SolveError::Cancelled)?;
    // A cluster dragged whole by its held points starts where the drag puts it (SK8).
    let moved = if objective == Objective::Feasible && !core::ptr::eq(start, reference) {
        dragged(system, start, reference)
    } else {
        None
    };
    let seed = moved.as_deref().unwrap_or(start);
    let red = match prepare {
        Prepare::AsGiven => reduce::as_given(system, seed, sel),
        Prepare::Construct => {
            let red = reduce::reduce(system, seed, reference, zone, sel, turns);
            // A reduced start at which an LM residual refuses (a slide's foot on another
            // point, say) is not used: the system is solved as given.
            let refuses = system
                .constraints()
                .iter()
                .zip(&red.active)
                .any(|(c, a)| *a && c.value(local(c, &red.x)).is_err());
            if refuses {
                reduce::as_given(system, seed, sel)
            } else {
                red
            }
        }
    };
    let construction = Construction {
        placed: red.placed,
        eliminated: red.eliminated,
        unknowns: red.z.len(),
    };
    let mut x = red.x.clone();
    let mut z = red.z.clone();
    let mut local_of: Vec<Option<usize>> = vec![None; z.len()];
    let mut reports = Vec::new();
    // Each component gets the whole remaining budget on its own and is then charged, in
    // component order: its work does not depend on which components ran before it, so the
    // verdict does not depend on the order they are solved in (04, SK-arch (3)).
    let share = budget.remaining();
    for part in blocks(system, &red) {
        for (k, &col) in part.cols.iter().enumerate() {
            if let Some(e) = local_of.get_mut(col) {
                *e = Some(k);
            }
        }
        let mut lm = new_lm(system, &red, &part, &local_of);
        let mut own = Budget::new(share);
        let ran = lm.run(&mut x, &mut z, &mut own, stop);
        let charged = budget.charge(own.used());
        match ran {
            Err(Halt::Cancelled) => return Err(SolveError::Cancelled),
            Err(Halt::Internal) => {
                return Err(SolveError::Degenerate {
                    constraint: lm.report.first,
                    cause: ResidualError::Unrepresentable,
                });
            }
            Ok(()) if charged.is_ok() => {
                reports.push(lm.report);
                continue;
            }
            Err(Halt::Exhausted) | Ok(()) => {}
        }
        let residual = max_residual(system, sel, &x);
        return Err(SolveError::Exhausted {
            best: x,
            residual,
            limit: budget.limit(),
        });
    }
    let mut motion = Vec::new();
    if objective == Objective::LeastMotion {
        // Every part LM left within the zone is refined, in part order, each on its own
        // budget of what is left (as the LM components are).
        let share = budget.remaining();
        for part in system.parts() {
            let cons: Vec<usize> = part.constraints().iter().map(|c| c.index()).collect();
            if !cons.first().is_some_and(|&c| selected(c)) {
                continue;
            }
            let met = cons.iter().all(|&ci| {
                system
                    .constraints()
                    .get(ci)
                    .is_some_and(|c| worst(c, &x).is_ok_and(|w| w <= zone))
            });
            if !met {
                continue;
            }
            let size = cons
                .iter()
                .filter_map(|&ci| system.constraints().get(ci))
                .map(Constraint::target)
                .fold(0.0, f64::max);
            let mut own = Budget::new(share);
            let ran = motion::refine(
                system,
                &cons,
                part.vars(),
                start,
                &mut x,
                zone,
                size,
                &mut own,
                stop,
            );
            let charged = budget.charge(own.used());
            match ran {
                Err(Halt::Cancelled) => return Err(SolveError::Cancelled),
                Ok(r) if charged.is_ok() => {
                    motion.push(r);
                    continue;
                }
                // Refinement evaluates only residuals the solve already evaluated.
                Err(Halt::Internal | Halt::Exhausted) | Ok(_) => {}
            }
            let residual = max_residual(system, sel, &x);
            return Err(SolveError::Exhausted {
                best: x,
                residual,
                limit: budget.limit(),
            });
        }
    }
    let mut unmet = Vec::new();
    let mut residual: f64 = 0.0;
    for (ci, c) in system.constraints().iter().enumerate() {
        if !selected(ci) {
            continue;
        }
        let w = worst(c, &x).unwrap_or(f64::INFINITY);
        residual = residual.max(w);
        if w.is_nan() || w > zone {
            unmet.push(Unmet {
                constraint: ConstraintId::new(u32::try_from(ci).unwrap_or(u32::MAX)),
                residual: w,
            });
        }
    }
    // An angle met by turning a level or plumb line kept that line's sense from the start;
    // a solution may need the other, so an unmet constraint is judged by the solve that
    // leaves every angle to the iteration.
    if !unmet.is_empty() && red.turned {
        return solve_selected(
            given,
            sel,
            start,
            reference,
            resolution,
            prepare,
            objective,
            budget,
            stop,
            Turns::Free,
        );
    }
    // A line shorter than the zone has no resolved direction: an unmet turn of one is a
    // degenerate operand, not a conflict, and is refused by that name.
    if let Some(u) = unmet.iter().find(|u| {
        system
            .constraints()
            .get(u.constraint.index())
            .is_some_and(|c| c.short_line(local(c, &x), zone))
    }) {
        return Err(SolveError::Degenerate {
            constraint: u.constraint,
            cause: Degenerate::ShortLine.into(),
        });
    }
    if !unmet.is_empty() {
        let stationarity =
            match crate::rank::analyze_selected(system, sel, &x, resolution, budget, stop) {
                Ok(a) if a.certified() && a.rank < a.components.iter().map(|c| c.rows).sum() => {
                    Stationarity::Dependent
                }
                Ok(a) if a.certified() => Stationarity::Stalled,
                _ => Stationarity::Undecided,
            };
        return Err(SolveError::Inconsistent {
            best: x,
            residual,
            unmet,
            stationarity,
        });
    }
    if let Some(e) = collapsed(system, sel, &x, zone) {
        return Err(e);
    }
    let bound = certify(system, sel, &x, zone);
    Ok(Solved {
        values: x,
        residual,
        bound,
        construction,
        components: reports,
        motion,
    })
}
