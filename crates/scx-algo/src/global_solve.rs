// Moved from solidcore `solidcore/crates/solidcore/src/geom/global_solver.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmGlobalSolver.cpp`,
// `source/SMLib/inc/SmGlobalSolver.h`.
// Changes: (research 57 M10) the mutable `GlobalSolver` (setters, a solutions array swapped in
// and out, a recursion depth, a cancel token) is a pure call: `solve(trees, accumulator,
// hooks)` over an `Operation` that carries the vectors its tests read (`opt_vectors[i]` and
// `OperationCategory` are gone), the options value `SolveOptions`, and the `BranchSolver`
// hooks, which get the branch and the accumulator as arguments where the pin's virtuals read
// solver fields. The traversal is an explicit stack in the order of the pin's recursion, so
// there is no depth bound. A hook's `Result` is its own error type. The work is bounded by
// the caller's `&mut Budget`, one unit a branch (the pin's fixed `MAX_SOLVE_BRANCHES`, an
// invalid input there, is `SolveFailure::BranchesExhausted` here), and the caller's `&Stop`,
// polled at every branch (`SolveFailure::Cancelled`; the hooks' `BranchSolver::cancelled` and
// `SolveOptions::max_branches` are gone, 04, 11-27); every error hands back the accumulator
// as it stood, in `Unfinished` (research 57 M10). "No best answer yet" is `None`, which starts the maximising operations at 0 (the pin
// reset `SM_BIG_DOUBLE` for `Maximize` and `DirectedMaximize` but not `ProjectedMaximize`) and
// the others at infinity (the pin's 1e20 culled boxes more than 1e10 apart). A solution value
// of `SM_BIG_DOUBLE` is no longer skipped (no solver here makes the sentinel). The rayfire
// child order reads the children of the tree it splits (the pin read tree 1's whatever tree it
// split, and failed for a leaf there); the two-tree orderings leave a third tree's children in
// order (the pin failed). `SolutionRequested::FindAmbiguities` and
// `SolverOperation::{SurfaceProjectedIntersect}`'s curve-on-surface test stay out: the first
// is unused, the second reads curves (the curve crate's hook). The directed tests use the
// tolerance, and a margin that grows with the size (the pin: 1e-6 on a square, no tolerance);
// the spheres are sure to hold their boxes, and the perspective test bounds the whole image of a
// sphere (the pin: four offsets from its centre).
//! A global solver: a depth-first search over the branches of up to [`MAX_OBJECTS`]
//! [`SplitTree`]s (one node of each), which culls a branch by its boxes, solves it locally
//! once every node is a leaf, and otherwise splits its largest node and visits the two
//! halves, nearer one first. The caller's [`BranchSolver`] does the local solves (and may
//! cull, decide readiness and choose the split itself); the [`Accumulator`] keeps the
//! solutions, sorted, without duplicates, joined into ranges, and the best value so far.
//!
//! | Rust | Upstream |
//! |------|----------|
//! | [`solve`] | `SmGlobalSolver::SolveIt`, `SolveBranch`, `Subdivide` |
//! | [`Operation`], [`Goal`] | `SmSolverOperationType` with `cpOptVectors`, `SmOperationCategory` |
//! | [`Keep`] | `SmSolutionRequested` |
//! | [`SolveOptions`] | `SolveIt`'s arguments |
//! | [`Accumulator`], [`Accumulator::add_sorted`] | `m_cSolutions`, `m_dBestAnswerSoFarSq`, `AddSortedSolution` |
//! | [`Join`] | `bCombineContiguousRanges` |
//! | [`Branch`] | `SmTreeNode* apBranch[]` |
//! | [`BranchSolver`] | the virtual methods of `SmGlobalSolver` |
//! | [`may_contain`] | `SmGlobalSolver::BranchMayContainAnswers` |
//! | [`split_choice`], [`Split`], [`ChildOrder`] | `FindBestSubdivisionNode`, `sm_FindLargestNonLeaf` |
//! | [`record_nodes`] | `SmGlobalSolver::LocalSolve` |
//! | `solve`'s `&mut Budget` | (not upstream: solidcore `MAX_SOLVE_BRANCHES`) |
//! | [`Accumulator::add_sorted_paid`], [`Looks`] | (not upstream: the joins for a caller with a budget) |
//! | `solve`'s `&Stop` | the cancel token of `SmGlobalSolver` |
//! | [`Unfinished`] | (not upstream: the solutions found before a failure) |

// The box tests keep a branch when a bound is NaN, as upstream: `!(a > b)`, not `a <= b`.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::convert::Infallible;
use core::fmt;

use crate::error::{SolveError, SolveFailure};
use crate::geom;
use crate::geom::plane::point_project_to_plane;
use crate::solution::{
    Contact, End, EndClass, MAX_OBJECTS, Pairing, Prefer, Solution, SolutionKind, SolutionObject,
    SortKey, identical, tie_scale,
};
use crate::split_tree::{Node, NodeId, SplitTree};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent3d::{Extent3d, SphereBound};
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::tol::is_zero;
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};

const OP: &str = "global_solve::solve";

/// What a solve looks for (`SmSolverOperationType`), with the vectors of the generic tests
/// (upstream `cpOptVectors`). An operation whose vectors only a [`BranchSolver`] reads
/// carries none: the hooks hold them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Operation {
    /// Intersect the objects (`SM_SO_INTERSECT`).
    Intersect,
    /// Brep or curve intersections limited to vertices and edges (`SM_SO_INTERSECT_WIREFRAME`).
    IntersectWireframe,
    /// Whether two trees may intersect (`SM_SO_INTERSECTION_TEST`).
    IntersectionTest,
    /// Minimise the distance between two objects (`SM_SO_MINIMIZE`).
    Minimize,
    /// Maximise the distance between two objects (`SM_SO_MAXIMIZE`).
    Maximize,
    /// Points that project along the objects' normals (`SM_SO_NORMALIZE`).
    Normalize,
    /// Points of two objects at a distance (`SM_SO_AT_DISTANCE`).
    AtDistance(f64),
    /// A plain search (`SM_SO_FIND`).
    Find,
    /// The nearest intersections along a ray from the first tree's box (`SM_SO_RAYFIRE`).
    Rayfire {
        /// The ray direction, of unit length (`opt_vectors[0]`): the box test reads the
        /// distance along the ray in its lengths.
        direction: Vec3,
    },
    /// Minimise the 3D signed distance along `direction` (`SM_SO_3D_SIGNED_DIRECTED_MINIMIZE`).
    Signed3dDirectedMinimize {
        /// The direction (`opt_vectors[0]`).
        direction: Vec3,
    },
    /// Maximise the 3D signed distance along a vector (`SM_SO_3D_SIGNED_DIRECTED_MAXIMIZE`).
    Signed3dDirectedMaximize,
    /// Minimise the signed distance along `direction` projected onto the plane of `normal`
    /// (`SM_SO_SIGNED_DIRECTED_MINIMIZE`).
    SignedDirectedMinimize {
        /// The projection plane's normal (`opt_vectors[0]`).
        normal: Vec3,
        /// The direction (`opt_vectors[1]`).
        direction: Vec3,
    },
    /// Minimise the absolute projected distance along `direction` (`SM_SO_DIRECTED_MINIMIZE`).
    DirectedMinimize {
        /// The projection plane's normal (`opt_vectors[0]`).
        normal: Vec3,
        /// The direction (`opt_vectors[1]`).
        direction: Vec3,
    },
    /// Maximise the absolute projected distance along `direction` (`SM_SO_DIRECTED_MAXIMIZE`).
    DirectedMaximize {
        /// The projection plane's normal (`opt_vectors[0]`).
        normal: Vec3,
        /// The direction (`opt_vectors[1]`).
        direction: Vec3,
    },
    /// Minimise the distance projected along `normal`, measured as `|N x V x N|`
    /// (`SM_SO_PROJECTED_MINIMIZE`).
    ProjectedMinimize {
        /// The projection direction, not necessarily unit (`opt_vectors[0]`).
        normal: Vec3,
    },
    /// Maximise the distance projected along `normal` (`SM_SO_PROJECTED_MAXIMIZE`).
    ProjectedMaximize {
        /// The projection direction, not necessarily unit (`opt_vectors[0]`).
        normal: Vec3,
    },
    /// Intersect the objects projected along `normal` (`SM_SO_PROJECTED_INTERSECT`).
    ProjectedIntersect {
        /// The view plane's normal (`opt_vectors[0]`).
        normal: UnitVec3,
    },
    /// Intersect the objects rotated about an axis into a plane
    /// (`SM_SO_ROTATED_PROJECTED_INTERSECT`): two points meet when they are as far along the
    /// axis and as far from it, on whichever sides of it.
    RotatedProjectedIntersect {
        /// A point of the axis (`opt_vectors[0]`).
        point: Point3,
        /// The axis (`opt_vectors[1]`).
        axis: UnitVec3,
        /// The plane's x axis (`opt_vectors[2]`), which only places the picture: no test here
        /// reads it.
        x_axis: UnitVec3,
    },
    /// Intersect the objects' perspective projections (`SM_SO_PERSPECTIVE_INTERSECT`).
    PerspectiveIntersect {
        /// A point of the view plane (`opt_vectors[0]`).
        plane_point: Point3,
        /// The view plane's normal (`opt_vectors[1]`).
        normal: UnitVec3,
        /// The eye (`opt_vectors[2]`).
        eye: Point3,
    },
    /// Intersect the first curve projected onto the surface of the second
    /// (`SM_SO_SURFACE_PROJECTED_INTERSECT`); its test reads the curves, so it is the curve
    /// crate's hook.
    SurfaceProjectedIntersect,
    /// The minimum absolute angle to a plane (`SM_SO_ANGLE_MINIMIZE`).
    AngleMinimize,
    /// The minimum signed angle against a reference (`SM_SO_SIGNED_ANGLE_MINIMIZE`).
    SignedAngleMinimize,
    /// Projected tangency points of two curves (`SM_SO_PROJECTED_TANGENCY`).
    ProjectedTangency,
    /// The minimum pivot angle about `pivot` (`SM_SO_SIGNED_PIVOT_MINIMIZE`).
    SignedPivotMinimize {
        /// The pivot axis, of unit length (`opt_vectors[0]`): the box test reads the distance
        /// from it in the square of its length.
        axis: Vec3,
        /// The pivot point (`opt_vectors[1]`).
        pivot: Point3,
    },
    /// Curve points whose projected tangents pass through a point
    /// (`SM_SO_PROJECTED_TANGENT_THROUGH_POINT`).
    ProjectedTangentThroughPoint,
}

/// What kind of best an operation looks for (`SmOperationCategory`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Goal {
    /// The smallest value (`SM_OC_MINIMIZE`).
    Minimize,
    /// The largest value (`SM_OC_MAXIMIZE`).
    Maximize,
    /// The smallest signed value (`SM_OC_SIGNED`).
    Signed,
    /// No best: every solution (`SM_OC_OTHER`).
    Other,
}

impl Operation {
    /// Whether the best answer is the largest (`Maximize`, `DirectedMaximize`,
    /// `ProjectedMaximize`; solidcore WR-21).
    #[must_use]
    pub const fn maximizes(&self) -> bool {
        matches!(
            self,
            Self::Maximize | Self::DirectedMaximize { .. } | Self::ProjectedMaximize { .. }
        )
    }

    /// The kind of best the operation looks for (upstream `m_eOperationCategory`).
    #[must_use]
    pub const fn goal(&self) -> Goal {
        match self {
            Self::DirectedMinimize { .. }
            | Self::ProjectedMinimize { .. }
            | Self::Minimize
            | Self::AngleMinimize
            | Self::Rayfire { .. } => Goal::Minimize,
            Self::DirectedMaximize { .. } | Self::ProjectedMaximize { .. } | Self::Maximize => {
                Goal::Maximize
            }
            Self::SignedDirectedMinimize { .. }
            | Self::SignedAngleMinimize
            | Self::SignedPivotMinimize { .. }
            | Self::Signed3dDirectedMinimize { .. }
            | Self::Signed3dDirectedMaximize => Goal::Signed,
            _ => Goal::Other,
        }
    }

    /// Whether the operation measures a projection (upstream `m_bProjectedOperation`).
    #[must_use]
    pub const fn is_projected(&self) -> bool {
        matches!(
            self,
            Self::SignedDirectedMinimize { .. }
                | Self::DirectedMinimize { .. }
                | Self::ProjectedMinimize { .. }
                | Self::SignedAngleMinimize
                | Self::DirectedMaximize { .. }
                | Self::ProjectedMaximize { .. }
                | Self::SignedPivotMinimize { .. }
                | Self::Signed3dDirectedMaximize
        )
    }

    /// Whether [`Accumulator::add_sorted`] drops the solutions at the end that are not within
    /// tolerance of the first. The first is sure to be the best only where the key orders by the
    /// value.
    const fn trims_to_best(&self) -> bool {
        matches!(
            self,
            Self::Minimize
                | Self::Maximize
                | Self::Rayfire { .. }
                | Self::Signed3dDirectedMinimize { .. }
                | Self::DirectedMinimize { .. }
                | Self::DirectedMaximize { .. }
                | Self::ProjectedMinimize { .. }
                | Self::ProjectedMaximize { .. }
                | Self::SignedDirectedMinimize { .. }
                | Self::SignedPivotMinimize { .. }
        )
    }
}

/// Which solutions a solve keeps (`SmSolutionRequested`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Keep {
    /// Every solution within tolerance (`SM_SR_ALL`).
    #[default]
    All,
    /// Only the best (`SM_SR_SINGLE`): the first in sort order.
    Best,
    /// Only the tree nodes where solutions may lie (`SM_SR_NODES`); a [`BranchSolver`] reads
    /// it to record nodes ([`record_nodes`]) rather than solve.
    Nodes,
}

/// The options of a solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolveOptions {
    /// What to look for.
    pub operation: Operation,
    /// Which solutions to keep.
    pub keep: Keep,
    /// The 3D distance tolerance (`d3dTolerance`).
    pub tolerance: f64,
    /// The best squared value known before the solve (`dBestAnswerSoFarSq`); `None` for
    /// none, which is 0 for an operation that [maximises](Operation::maximizes) and
    /// infinity otherwise.
    pub incumbent_sq: Option<f64>,
}

impl SolveOptions {
    /// `operation`, keeping every solution, at `tolerance`, with no incumbent.
    #[must_use]
    pub const fn new(operation: Operation, tolerance: f64) -> Self {
        Self {
            operation,
            keep: Keep::All,
            tolerance,
            incumbent_sq: None,
        }
    }
}

/// Whether [`Accumulator::add_sorted`] joins ranges that only touch (`bCombineContiguousRanges`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Join {
    /// Join overlapping ranges and the points in them; keep touching ranges apart.
    Overlapping,
    /// Join touching ranges too.
    Touching,
}

/// The solutions of a solve and the best squared value so far (`m_cSolutions`,
/// `m_dBestAnswerSoFarSq`). Two are equal when their options, solutions and best values are.
#[derive(Debug, Clone)]
pub struct Accumulator<O> {
    options: SolveOptions,
    best_sq: f64,
    solutions: Vec<Solution<O>>,
    /// The mode of the last join. `None` before the first join: then nothing is known.
    settled: Option<Join>,
    /// No solution before this index combines in that mode with a later one, if neither of the two
    /// is `loose`.
    compared: usize,
    /// The indices of the solutions that changed after they were compared with the others, in
    /// ascending order, each once.
    loose: Vec<usize>,
}

/// What the joins remember about their pairs is no part of the value.
impl<O: PartialEq> PartialEq for Accumulator<O> {
    fn eq(&self, other: &Self) -> bool {
        self.options == other.options
            && self.best_sq == other.best_sq
            && self.solutions == other.solutions
    }
}

/// How many looks at held solutions make a unit of a caller's budget: about 5 to 15 us.
pub const LOOKS_A_UNIT: usize = 1024;

/// The looks at held solutions that a caller with a budget pays for
/// ([`Accumulator::add_sorted_paid`]). One count serves all the insertions of a caller, so that many
/// short ones are paid for too.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Looks {
    unpaid: usize,
}

impl Looks {
    /// No look yet.
    #[must_use]
    pub const fn new() -> Self {
        Self { unpaid: 0 }
    }

    /// Counts `more` looks. Each full [`LOOKS_A_UNIT`] of them charges a unit to `budget`, and
    /// `stop` is asked then.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] when the budget runs out, and [`Stopped`] when the flag is set.
    pub fn take<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        more: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), E> {
        self.unpaid = self.unpaid.saturating_add(more);
        if self.unpaid >= LOOKS_A_UNIT {
            let units = self.unpaid / LOOKS_A_UNIT;
            self.unpaid %= LOOKS_A_UNIT;
            budget.charge(units as u64)?;
            stop.check()?;
        }
        Ok(())
    }
}

impl<O: SolutionObject> Accumulator<O> {
    /// An empty accumulator for `options`.
    #[must_use]
    pub fn new(options: SolveOptions) -> Self {
        Self::with_solutions(options, Vec::new())
    }

    /// An accumulator for `options` holding `solutions` already (a caller that solves in
    /// pieces). They are kept as given: [`Accumulator::add_sorted`] places new ones among
    /// them, and its joins then compare the given ones too.
    #[must_use]
    pub fn with_solutions(options: SolveOptions, solutions: Vec<Solution<O>>) -> Self {
        let none = if options.operation.maximizes() {
            0.0
        } else {
            f64::INFINITY
        };
        let best_sq = options.incumbent_sq.unwrap_or(none);
        Self {
            options,
            best_sq,
            solutions,
            settled: None,
            compared: 0,
            loose: Vec::new(),
        }
    }

    /// The options.
    #[must_use]
    pub const fn options(&self) -> &SolveOptions {
        &self.options
    }

    /// The best squared value so far (`m_dBestAnswerSoFarSq`); signed (`v |v|`) for a
    /// [`Goal::Signed`] operation.
    #[must_use]
    pub const fn best_sq(&self) -> f64 {
        self.best_sq
    }

    /// The solutions, in sort order.
    #[must_use]
    pub fn solutions(&self) -> &[Solution<O>] {
        &self.solutions
    }

    /// The solutions, in sort order.
    #[must_use]
    pub fn into_solutions(self) -> Vec<Solution<O>> {
        self.solutions
    }

    /// Appends `solution` unsorted and unchecked (`m_cSolutions.Add`, as
    /// [`record_nodes`] does). The joins of the next [`Accumulator::add_sorted`] compare it with
    /// the others.
    pub fn push(&mut self, solution: Solution<O>) {
        // the largest index: the list stays in order
        self.loose.push(self.solutions.len());
        self.solutions.push(solution);
    }

    /// [`Accumulator::add_sorted_by`] with the default duplicate test ([`identical`]).
    pub fn add_sorted(&mut self, solution: &Solution<O>, key: SortKey, join: Join) {
        let larger = self.options.operation.maximizes();
        self.add_sorted_by(solution, key, join, |a, b| identical(a, b, larger));
    }

    /// Adds `solution` (`AddSortedSolution`): drops it when it is farther than the
    /// tolerance from the best so far (and otherwise tracks the best), replaces a held
    /// solution it duplicates by `same` with the one `same` prefers, and otherwise inserts it
    /// in `key` order; then joins ranges with the ranges and points they meet, keeps only the
    /// first for [`Keep::Best`], and for the operations that look for a best drops the
    /// solutions at the end that are not within tolerance of the first.
    ///
    /// The joins go on until no two held solutions combine, for any number of solutions. For
    /// [`Operation::Intersect`], a tight point splits a range that it is in, whichever of the two
    /// stands first in the list. The part from the range's start keeps the range's place and the
    /// part from the point keeps the point's, so a list in `key` order stays in it. The parts touch,
    /// and only a later join can make them one again ([`Join::Touching`]). A duplicate that is
    /// replaced starts no join either: the next insertion compares it, if its place or its value
    /// changed.
    ///
    /// The work has no bound but the number of solutions: a list of `n` can cost `n^2` pairs for
    /// one insertion, and more with many joins. A caller with a budget uses
    /// [`Accumulator::add_sorted_paid`].
    ///
    /// `same(new, held)` is the duplicate test (upstream's `IdenticalSolutions` override);
    /// [`Prefer::First`] keeps `new`.
    pub fn add_sorted_by(
        &mut self,
        solution: &Solution<O>,
        key: SortKey,
        join: Join,
        same: impl Fn(&Solution<O>, &Solution<O>) -> Pairing,
    ) {
        let free = |_| Ok::<(), Infallible>(());
        let Ok(()) = self.insert(solution, key, join, same, free);
    }

    /// [`Accumulator::add_sorted`] for a caller with a budget. It counts in `looks` each held
    /// solution that it looks at, each pair that it compares and each entry that it moves, in every
    /// walk, and it asks `stop` once at the start.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] when the budget runs out, and [`Stopped`] when `stop` is set. The solutions
    /// held then are no answer: the new one can be missing, and ranges that meet can be apart. A
    /// later insertion compares all the pairs again.
    pub fn add_sorted_paid<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        solution: &Solution<O>,
        key: SortKey,
        join: Join,
        looks: &mut Looks,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), E> {
        stop.check()?;
        let larger = self.options.operation.maximizes();
        let same = |a: &Solution<O>, b: &Solution<O>| identical(a, b, larger);
        self.insert(solution, key, join, same, |n| looks.take(n, budget, stop))
    }

    /// The insertion ([`Accumulator::add_sorted_by`]), and what it remembers after an error: nothing.
    fn insert<E>(
        &mut self,
        solution: &Solution<O>,
        key: SortKey,
        join: Join,
        same: impl Fn(&Solution<O>, &Solution<O>) -> Pairing,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let end = self.insert_paid(solution, key, join, same, &mut pay);
        if end.is_err() {
            self.settled = None;
            self.compared = 0;
            self.loose = Vec::new();
        }
        end
    }

    /// The steps of the insertion. Each tells `pay` its work before it does it, and the first error
    /// of `pay` ends them: each solution looked at, each pair, and each entry moved, dropped or
    /// adjusted. A move of a tail in one piece is one call.
    fn insert_paid<E>(
        &mut self,
        solution: &Solution<O>,
        key: SortKey,
        join: Join,
        same: impl Fn(&Solution<O>, &Solution<O>) -> Pairing,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let op = self.options.operation;
        let tol = self.options.tolerance;
        pay(1)?;
        if !self.track_best(solution.value()) {
            return Ok(());
        }
        // duplicates (values within SM_EFF_ZERO_SQRT and parameters within a scaled zero)
        for (i, held) in self.solutions.iter_mut().enumerate() {
            pay(1)?;
            if let Pairing::Identical(prefer) = same(solution, held) {
                let mut kept = match prefer {
                    Prefer::First => *solution,
                    Prefer::Second => *held,
                };
                kept.contact = held.contact.merged(solution.contact);
                kept.shared_contact = None;
                // what a join reads: the contact decides none
                if !kept.same_place(held) {
                    mark(&mut self.loose, i, pay)?;
                }
                *held = kept;
                return Ok(());
            }
        }
        let mut at = 0;
        while let Some(held) = self.solutions.get(at) {
            pay(1)?;
            if goes_before(op.maximizes(), key, solution, held) {
                break;
            }
            at += 1;
        }
        pay(self.solutions.len() - at)?;
        self.solutions.insert(at, *solution);
        raise(&mut self.loose, at, pay)?;
        self.join_ranges(join, pay)?;
        if self.options.keep == Keep::Best {
            self.solutions.truncate(1);
        }
        if op.trims_to_best() {
            self.trim_to_best(tol, pay)?;
        }
        let held = self.solutions.len();
        self.loose
            .truncate(self.loose.partition_point(|&i| i < held));
        Ok(())
    }

    /// Updates the best for a solution of value `v`; false when the solution is too far
    /// from the best to keep.
    fn track_best(&mut self, v: f64) -> bool {
        let op = self.options.operation;
        let tol = self.options.tolerance;
        let v_sq = v * v;
        // one square root here saves several below
        let best = sqrt(self.best_sq.abs());
        let (better, far) = match op.goal() {
            Goal::Signed => {
                let sgn = if v >= 0.0 { 1.0 } else { -1.0 };
                let best_sign = if self.best_sq < 0.0 { -1.0 } else { 1.0 };
                ((sgn * v_sq) < self.best_sq, v > best_sign * best + tol)
            }
            // (upstream tests the angle and pivot minimisations by category only)
            Goal::Minimize if !matches!(op, Operation::AngleMinimize) => {
                (v_sq < self.best_sq, v > best + tol)
            }
            Goal::Maximize => (v_sq > self.best_sq, v < best - tol),
            _ => (false, false),
        };
        if better {
            self.best_sq = v_sq;
        } else if far {
            return false;
        }
        true
    }

    /// Joins every pair that combines, until a walk over the pairs joins none. The first call
    /// for a mode knows nothing, and compares all the pairs.
    fn join_ranges<E>(
        &mut self,
        join: Join,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        if self.settled != Some(join) {
            self.settled = Some(join);
            self.compared = 0;
            self.loose = Vec::new();
        }
        while self.join_first(join, pay)? {}
        Ok(())
    }

    /// Joins the first pair that combines, in the order of the pairs; false when no pair does.
    /// Before `compared` it tests only the pairs with a loose solution, because no other pair
    /// combines. A join leaves the solutions before it compared, so that the next walk does not
    /// start again from nothing. A point that splits a range ([`combine`]) changes both: they
    /// stay loose after the walk. If the point stood first, its row starts again: the range that
    /// it is now can combine with solutions that the point did not.
    fn join_first<E>(
        &mut self,
        join: Join,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<bool, E> {
        let op = self.options.operation;
        let n = self.solutions.len();
        let mut split = Vec::new();
        for k in 0..n {
            pay(1)?;
            // the loose ones after `k` start here
            let mut next = self.loose.partition_point(|&i| i <= k);
            let is_loose = next > 0 && self.loose.get(next - 1) == Some(&k);
            let mut all = self.compared <= k || is_loose;
            let mut j = k;
            // the other part of a range that `k` split as a point: the two only touch
            let mut other = None;
            loop {
                if all {
                    j += 1;
                } else {
                    j = self.loose.get(next).copied().unwrap_or(n);
                    next += 1;
                }
                if j >= n {
                    break;
                }
                if other == Some(j) {
                    continue;
                }
                pay(1)?;
                let Some((head, tail)) = self.solutions.split_at_mut_checked(j) else {
                    break;
                };
                let (Some(min), Some(max)) = (head.get_mut(k), tail.first_mut()) else {
                    break;
                };
                let kinds = (min.kind(), max.kind());
                if let Some(combined) = combine(op, min, max, join) {
                    pay(n - j)?;
                    *min = combined;
                    self.solutions.remove(j);
                    if self.compared <= k {
                        self.compared = k;
                        self.loose = split;
                    } else if j < self.compared {
                        self.compared -= 1;
                    }
                    lower(&mut self.loose, j, pay)?;
                    mark(&mut self.loose, k, pay)?;
                    return Ok(true);
                }
                if (min.kind(), max.kind()) != kinds {
                    let point_first = min.kind() != kinds.0;
                    // from here on in this row `loose` is not read
                    all = true;
                    for i in [k, j] {
                        mark(&mut self.loose, i, pay)?;
                        mark(&mut split, i, pay)?;
                    }
                    if point_first {
                        other = Some(j);
                        j = k;
                    }
                }
            }
        }
        self.compared = n;
        self.loose = split;
        Ok(false)
    }

    /// Drops the solutions at the end whose value differs from the first's by more than
    /// the tolerance (for rayfire, the objects' tolerances).
    fn trim_to_best<E>(
        &mut self,
        tol: f64,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let (Some(first), Some(last)) = (self.solutions.first(), self.solutions.last()) else {
            return Ok(());
        };
        let first_value = first.value();
        let this_tol = if matches!(self.options.operation, Operation::Rayfire { .. }) {
            // to match the old behaviour, the distance between the points on the ray
            max2(tol, first.object_tolerance(0) + last.object_tolerance(0))
        } else {
            tol
        };
        while self.solutions.len() > 1 {
            pay(1)?;
            let is_far = |s: &Solution<O>| (first_value - s.value()).abs() > this_tol;
            if !self.solutions.last().is_some_and(is_far) {
                break;
            }
            self.solutions.pop();
        }
        Ok(())
    }
}

/// Puts the index `i` into the ascending list `loose`, unless it is there.
fn mark<E>(
    loose: &mut Vec<usize>,
    i: usize,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<(), E> {
    if let Err(at) = loose.binary_search(&i) {
        pay(loose.len() - at + 1)?;
        loose.insert(at, i);
    }
    Ok(())
}

/// The ascending indices `loose` after the insertion of a solution at `at`, which is loose too.
fn raise<E>(
    loose: &mut Vec<usize>,
    at: usize,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<(), E> {
    let first = loose.partition_point(|&i| i < at);
    for block in loose
        .get_mut(first..)
        .unwrap_or_default()
        .chunks_mut(LOOKS_A_UNIT)
    {
        pay(block.len())?;
        for i in block {
            *i += 1;
        }
    }
    mark(loose, at, pay)
}

/// The ascending indices `loose` after the removal of the solution at `at`.
fn lower<E>(
    loose: &mut Vec<usize>,
    at: usize,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<(), E> {
    let first = loose.partition_point(|&i| i < at);
    if loose.get(first) == Some(&at) {
        pay(loose.len() - first)?;
        loose.remove(first);
    }
    for block in loose
        .get_mut(first..)
        .unwrap_or_default()
        .chunks_mut(LOOKS_A_UNIT)
    {
        pay(block.len())?;
        for i in block {
            *i -= 1;
        }
    }
    Ok(())
}

/// `smos_Max` of two: `a > b ? a : b`.
const fn max2(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

/// Whether `new` is inserted before `held` (the insertion sort of `AddSortedSolution`).
///
/// The pin's band of a tie grows with `1 + t` of the held one, here with [`tie_scale`] of the two:
/// the pin's is negative below -1, so that equal parameters do not tie there (docs/12
/// `solution-order-band-below-minus-one`), and differs with which of the two is held.
fn goes_before<O>(maximizes: bool, key: SortKey, new: &Solution<O>, held: &Solution<O>) -> bool
where
    O: Copy,
{
    let by_value = |held_v: f64, new_v: f64| {
        if maximizes {
            // the best answer is the largest
            held_v < new_v
        } else {
            held_v > new_v
        }
    };
    let (held_v, new_v) = (held.value(), new.value());
    let (h, n) = (held.start(), new.start());
    match key {
        SortKey::BySolutionValue => by_value(held_v, new_v),
        SortKey::ByFirstTwoParameters => h.param(0) > n.param(0) && h.param(1) > n.param(1),
        SortKey::ByFirstParameter => {
            let (t0, s0) = (h.param(0), n.param(0));
            // a point goes before a range with the same start (closed curves)
            let scale = tie_scale(t0, s0) * EFF_ZERO;
            if (t0 - s0).abs() < scale {
                // (not upstream) whichever of the two is held: the pin puts a range that is added
                // second before a point that starts a hair after it
                match (held.kind(), new.kind()) {
                    (SolutionKind::Range, _) => return true,
                    (_, SolutionKind::Range) => return false,
                    _ => {}
                }
            }
            t0 > s0
        }
        SortKey::ByValueWithParameter => {
            if is_zero(held_v - new_v) {
                by_all_parameters(held, new)
            } else {
                by_value(held_v, new_v)
            }
        }
        SortKey::ByAllParameters => by_all_parameters(held, new),
    }
}

/// The parameter order of `AddSortedSolution`: by the first parameter, a tie (within a
/// scaled `SM_EFF_ZERO_SQRT`) settled by the next one that differs.
fn by_all_parameters<O: Copy>(held: &Solution<O>, new: &Solution<O>) -> bool {
    let (h, n) = (held.start(), new.start());
    let mut before = false;
    let mut decided = false;
    for j in 0..held.variables() {
        let (tj, sj) = (h.param(j), n.param(j));
        // the first parameter that differs at all gives the default answer
        if !decided {
            if tj > sj {
                decided = true;
                before = true;
            } else if tj < sj {
                decided = true;
                before = false;
            }
        }
        // a bigger tolerance than the duplicate test's
        let scale = tie_scale(tj, sj) * EFF_ZERO_SQRT;
        if (tj - sj).abs() > scale {
            break;
        }
        // a tie so far: the next parameter may settle it
        if j + 1 < held.variables() {
            let (tn, sn) = (h.param(j + 1), n.param(j + 1));
            let scale = tie_scale(tn, sn) * EFF_ZERO_SQRT;
            if (tn - sn).abs() > scale {
                before = tn > sn;
                break;
            }
        }
    }
    before
}

/// `sm_CombineMinMax`: the union of two solutions when they combine (a range taking in a
/// point at or inside it, overlapping ranges, and touching ones for [`Join::Touching`]).
/// For an intersection, a point inside a range that is tighter than the range's ends
/// instead splits the range there, in place, into two touching ranges, and `None` is
/// returned ([`take_in_or_split`]).
fn combine<O: SolutionObject>(
    op: Operation,
    min: &mut Solution<O>,
    max: &mut Solution<O>,
    join: Join,
) -> Option<Solution<O>> {
    if min.kind() == SolutionKind::Range {
        if max.kind() == SolutionKind::Point {
            return take_in_or_split(op, min, max);
        }
        // both ranges: where max's start and end lie against min
        let class1 = min.classify_end(max, End::Start);
        let class2 = min.classify_end(max, End::End);
        if class1 == EndClass::Inconsistent || class2 == EndClass::Inconsistent {
            return None;
        }
        // disjoint
        if class1 == EndClass::AboveEnd || class2 == EndClass::BelowStart {
            return None;
        }
        // touching, unless asked
        if join == Join::Overlapping
            && ((class1 == EndClass::AtEnd && class2 == EndClass::AboveEnd)
                || (class1 == EndClass::BelowStart && class2 == EndClass::AtStart))
        {
            return None;
        }
        let mut combined = ranged(*min, min.contact.absorbed(max.contact));
        if class1 == EndClass::Within && class2 == EndClass::Within {
            return Some(combined);
        }
        let start = if class1 == EndClass::BelowStart {
            *max.start()
        } else {
            *min.start()
        };
        let end = if class2 == EndClass::AboveEnd {
            *max.end()
        } else {
            *min.end()
        };
        combined.set_ends(start, end);
        return Some(combined);
    }
    // a point (or nodes) in a range
    if max.kind() == SolutionKind::Range {
        return take_in_or_split(op, max, min);
    }
    None
}

/// `s` with the contact of a range that two solutions make, or that one takes the other into (not
/// upstream).
fn ranged<O>(mut s: Solution<O>, contact: Contact) -> Solution<O> {
    s.contact = contact;
    s.unique = None;
    s.shared_contact = None;
    s
}

/// The range that takes in `point` when the point is at or inside `range`; `None` when it is not.
///
/// For an intersection, a point inside the range that is tighter than the range's ends is not
/// taken in. It splits the range, and the answer is `None`: `range` becomes the part from its start
/// to the point, and `point` the part from there to the range's end. Neither start changes, so a
/// list in sort order stays in it.
///
/// The pin splits only where the range stands first in the list, and takes a tight point that
/// stands first into the range.
fn take_in_or_split<O: SolutionObject>(
    op: Operation,
    range: &mut Solution<O>,
    point: &mut Solution<O>,
) -> Option<Solution<O>> {
    let class = range.classify_end(point, End::Start);
    if !class.is_at_or_within() {
        return None;
    }
    let both = range.contact.absorbed(point.contact);
    let (from, to, at) = (*range.start(), *range.end(), *point.start());
    let tight = at.value < from.value * 100.0 || at.value < to.value * 100.0;
    if class != EndClass::Within || !matches!(op, Operation::Intersect) || !tight {
        return Some(ranged(*range, both));
    }
    range.set_ends(from, at);
    *range = ranged(*range, both);
    point.make_range(to);
    *point = ranged(*point, both);
    None
}

/// A branch: one node of each tree.
#[derive(Debug)]
pub struct Branch<'a, T, const N: usize> {
    trees: [&'a SplitTree<T>; N],
    ids: [NodeId; N],
    nodes: [&'a Node<T>; N],
}

impl<'a, T, const N: usize> Branch<'a, T, N> {
    /// The branch of `ids` (one node of each tree); `None` when an id is not a node of its
    /// tree.
    #[must_use]
    pub fn new(trees: [&'a SplitTree<T>; N], ids: [NodeId; N]) -> Option<Self> {
        let first = trees.first()?.get(*ids.first()?)?;
        let mut nodes = [first; N];
        for ((slot, tree), id) in nodes.iter_mut().zip(trees).zip(ids) {
            *slot = tree.get(id)?;
        }
        Some(Self { trees, ids, nodes })
    }

    /// The trees.
    #[must_use]
    pub const fn trees(&self) -> &[&'a SplitTree<T>; N] {
        &self.trees
    }

    /// The node ids, one per tree.
    #[must_use]
    pub const fn ids(&self) -> &[NodeId; N] {
        &self.ids
    }

    /// The nodes, one per tree.
    #[must_use]
    pub const fn nodes(&self) -> &[&'a Node<T>; N] {
        &self.nodes
    }

    /// The nodes' boxes.
    #[must_use]
    pub fn boxes(&self) -> [Extent3d; N] {
        self.nodes.map(|n| *n.bbox())
    }
}

/// Which child of a split node a solve visits first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ChildOrder {
    /// The first child, then the second.
    Given,
    /// The second child, then the first.
    Swapped,
}

/// The node of a branch to split ([`split_choice`]): the index of its tree, and the order
/// to visit the two halves.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Split {
    /// The tree whose node is split.
    pub tree: usize,
    /// Which half first.
    pub order: ChildOrder,
}

/// Whether a local solve settled the branch.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Next {
    /// The branch is done.
    Done,
    /// The branch needs splitting further (upstream `needs_more_subdivision`).
    Split,
}

/// The hooks of a solve over `N` trees of pieces `T` (the virtual methods of
/// `SmGlobalSolver`). Only [`BranchSolver::local_solve`] is required; the others default to
/// the generic tests of this module.
pub trait BranchSolver<T, O: SolutionObject, const N: usize> {
    /// The hooks' own error (an evaluation failure, a cancellation).
    type Error;

    /// Solves a branch whose nodes are all [ready](BranchSolver::is_ready), adding what it
    /// finds to `found` (`LocalSolve`). Work beyond the branch itself, which [`solve`] has
    /// charged one unit, is charged to `budget`, the solve's own.
    ///
    /// # Errors
    ///
    /// The hook's errors, which end the solve.
    fn local_solve(
        &mut self,
        branch: &Branch<'_, T, N>,
        found: &mut Accumulator<O>,
        budget: &mut Budget,
    ) -> Result<Next, SolveError<Self::Error>>;

    /// Whether the branch may hold solutions (`BranchMayContainAnswers`); by default the
    /// box tests of [`may_contain`].
    ///
    /// # Errors
    ///
    /// The hook's errors, which end the solve.
    fn may_contain(
        &mut self,
        branch: &Branch<'_, T, N>,
        found: &Accumulator<O>,
    ) -> Result<bool, SolveError<Self::Error>> {
        let o = found.options();
        Ok(may_contain(
            &o.operation,
            &branch.boxes(),
            o.tolerance,
            found.best_sq(),
        ))
    }

    /// Whether the branch is ready for a local solve (`AreReadyForLocalSolve`); by default,
    /// when every node is a leaf.
    fn is_ready(&self, branch: &Branch<'_, T, N>) -> bool {
        branch.nodes().iter().all(|n| n.is_leaf())
    }

    /// The node to split (`FindBestSubdivisionNode`); by default [`split_choice`].
    ///
    /// # Errors
    ///
    /// [`SolveFailure::NoNodeToSubdivide`] by default when every node is a leaf; the hook's
    /// errors.
    fn split_choice(
        &self,
        branch: &Branch<'_, T, N>,
        found: &Accumulator<O>,
    ) -> Result<Split, SolveError<Self::Error>> {
        split_choice(&found.options().operation, branch).ok_or(SolveError::Failed {
            operation: "global_solve::split_choice",
            failure: SolveFailure::NoNodeToSubdivide { trees: N },
        })
    }
}

/// A solve that stopped with an error, and the accumulator as it stood: the solutions
/// found and the best value so far, which bound the answer of a solve cut short by its
/// [budget](Budget) or [stop flag](Stop).
#[derive(Debug, Clone, PartialEq)]
pub struct Unfinished<O, E> {
    /// Why the solve stopped.
    pub error: SolveError<E>,
    /// What it had found.
    pub found: Accumulator<O>,
}

impl<O, E: fmt::Display> fmt::Display for Unfinished<O, E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} ({} solutions found)",
            self.error,
            self.found.solutions.len()
        )
    }
}

impl<O: fmt::Debug, E: fmt::Debug + fmt::Display + 'static> std::error::Error for Unfinished<O, E> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.error)
    }
}

impl<O, E> From<Unfinished<O, E>> for SolveError<E> {
    fn from(u: Unfinished<O, E>) -> Self {
        u.error
    }
}

/// Records the branch's nodes as a [`SolutionKind::Nodes`] solution, unsorted (the base
/// `LocalSolve`: with no knowledge of the pieces, the nodes are all a solve can say).
pub fn record_nodes<T, O: SolutionObject, const N: usize>(
    branch: &Branch<'_, T, N>,
    found: &mut Accumulator<O>,
) -> Next {
    found.push(Solution::nodes(*branch.ids()));
    Next::Done
}

/// `SmGlobalSolver::SolveIt`: searches the branches of `trees` from their roots, depth
/// first, through `hooks`, adding to `found`.
///
/// The `budget` is the work bound: each branch visited charges one unit, so a limit of `n`
/// admits `n` branches and stops at the next, and the hooks' [`BranchSolver::local_solve`]
/// charges its own work to the same budget. `stop` changes no result but to end the solve.
///
/// # Errors
///
/// Each with the accumulator as it stood ([`Unfinished`]):
/// [`SolveFailure::BranchesExhausted`] (with the budget's limit) when a branch takes the
/// `budget` past its limit; [`SolveFailure::Cancelled`] when `stop` is set, asked after the
/// budget at every branch; [`SolveError::InvalidInput`]
/// for an empty tree or for a split the hooks choose of a leaf or of no tree; the hooks'
/// errors.
#[expect(
    clippy::result_large_err,
    reason = "the error hands back the accumulator, as the success does"
)]
pub fn solve<T, O, S, const N: usize>(
    trees: [&SplitTree<T>; N],
    mut found: Accumulator<O>,
    hooks: &mut S,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Accumulator<O>, Unfinished<O, S::Error>>
where
    O: SolutionObject,
    S: BranchSolver<T, O, N> + ?Sized,
{
    match search(trees, &mut found, hooks, budget, stop) {
        Ok(()) => Ok(found),
        Err(error) => Err(Unfinished { error, found }),
    }
}

/// The search of [`solve`], adding to `found`.
fn search<T, O, S, const N: usize>(
    trees: [&SplitTree<T>; N],
    found: &mut Accumulator<O>,
    hooks: &mut S,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SolveError<S::Error>>
where
    O: SolutionObject,
    S: BranchSolver<T, O, N> + ?Sized,
{
    const {
        assert!(
            N >= 1 && N <= MAX_OBJECTS,
            "a solve has 1 to MAX_OBJECTS trees"
        );
    };
    let invalid = |reason| SolveError::InvalidInput {
        operation: OP,
        reason,
    };
    let stopped = |failure| SolveError::Failed {
        operation: OP,
        failure,
    };
    let mut root = [None; N];
    for (slot, tree) in root.iter_mut().zip(trees) {
        *slot = tree.root();
    }
    let Some(&any) = root.iter().flatten().next() else {
        return Err(invalid("a tree is empty"));
    };
    if root.iter().any(Option::is_none) {
        return Err(invalid("a tree is empty"));
    }
    let mut stack = vec![root.map(|r| r.unwrap_or(any))];
    while let Some(ids) = stack.pop() {
        if budget.charge(1).is_err() {
            return Err(stopped(SolveFailure::BranchesExhausted {
                limit: budget.limit(),
            }));
        }
        if stop.is_set() {
            return Err(stopped(SolveFailure::Cancelled));
        }
        let branch = Branch::new(trees, ids).ok_or_else(|| invalid("a node is not in its tree"))?;
        // no answers in this branch
        if !hooks.may_contain(&branch, found)? {
            continue;
        }
        if hooks.is_ready(&branch) && hooks.local_solve(&branch, found, budget)? == Next::Done {
            continue;
        }
        let Split { tree, order } = hooks.split_choice(&branch, found)?;
        let [a, b] = branch
            .nodes()
            .get(tree)
            .and_then(|n| n.children())
            .ok_or_else(|| invalid("the split chosen is of a leaf or of no tree"))?;
        let (first, second) = match order {
            ChildOrder::Given => (a, b),
            ChildOrder::Swapped => (b, a),
        };
        let mut first_ids = ids;
        let mut second_ids = ids;
        if let (Some(f), Some(s)) = (first_ids.get_mut(tree), second_ids.get_mut(tree)) {
            *f = first;
            *s = second;
        }
        // the first half is visited (all of it) first, as the recursion upstream
        stack.push(second_ids);
        stack.push(first_ids);
    }
    Ok(())
}

/// The parameter of the point of the line `p + t v` nearest `q`, 0 for a line with no
/// direction (the global solver's reading of [`geom::line::line_closest_point`]).
fn closest_t(p: Point3, v: Vec3, q: Point3) -> f64 {
    geom::line::line_closest_point(p, v, q).unwrap_or(0.0)
}

/// The radius around the perspective image of `center` that holds the image of the sphere, for
/// `view` = (point of the plane, unit normal, eye). None when the sphere comes to the plane
/// through the eye: there an image can be at each distance.
///
/// With the eye as the origin, `c` the centre, `z = c.n` and `h` the height of the plane, the
/// images of `c + d` and of `c` differ by `h (z d - (d.n) c) / (z (z + d.n))`. The numerator is
/// `h n x (d x c)`, thus for `|d| <= r` they differ by at most `h r |c| / (z (z - r))`. The
/// image of the centre is not the centre of the image: offsets in some directions do not give
/// this bound.
///
/// `pad` is the margin for the rounding. It goes on the radius for `c` and `z`, on the height,
/// and on the result for the image of the centre, which grows with `|c| / z` as they do.
fn image_radius(
    center: Point3,
    radius: f64,
    view: (Point3, Vec3, Point3),
    pad: f64,
) -> Option<f64> {
    let (plane_point, normal, eye) = view;
    let away = center - eye;
    let depth = away.dot(normal).abs();
    let radius = radius + pad;
    let clear = depth - radius;
    if !(clear > pad) {
        return None;
    }
    let height = (plane_point - eye).dot(normal).abs() + pad;
    Some((height * (radius / clear) + pad) * (away.length() / depth))
}

/// `BranchMayContainAnswers`: whether nodes with `boxes` may hold solutions of `op` at
/// `tolerance` better than `best_sq`, by box and sphere tests. True for one box, for
/// operations with no test, and wherever a test cannot decide.
#[must_use]
#[inline]
pub fn may_contain(op: &Operation, boxes: &[Extent3d], tolerance: f64, best_sq: f64) -> bool {
    // no natural test for a single tree: a hook's job
    let [b0, b1, ..] = boxes else {
        return true;
    };
    let tol = tolerance;
    // the box-distance tests inline into a solve's loop; the others are out of line
    match *op {
        Operation::Minimize => nearest_may_beat(b0, b1, tol, best_sq),
        Operation::Maximize => farthest_may_beat(b0, b1, tol, best_sq),
        _ => may_contain_two(op, boxes, b0, b1, tol, best_sq),
    }
}

/// The share of the size that [`enclosing_sphere`] adds to a radius: `32 u`, `u = 2^-53`.
const RADIUS_PAD: f64 = 16.0 * f64::EPSILON;

/// The share of the size, times the spread, that [`directed`] keeps for its own rounding:
/// `512 u`, `u = 2^-53`.
const DIRECTED_PAD: f64 = 256.0 * f64::EPSILON;

/// The share of the size that a sphere test along one direction adds to the tolerance, for its
/// own rounding: `128 u`, `u = 2^-53`.
///
/// With `S` the size, one projection of a centre along the direction is wrong by at most
/// `37 u S` (`52 u S` for a signed distance, whose sign can be wrong too). A length adds
/// `14 u S`, the sums and the square at most `48 u S`, and the scale of [`projected_extreme`]
/// `28 u S`, but that test has no sign: each sum is less than `128 u S`.
const LINE_PAD: f64 = 64.0 * f64::EPSILON;

/// The share of the size that a sphere test around an axis adds to the tolerance, for its own
/// rounding: `256 u`, `u = 2^-53`. The size includes the point on the axis.
///
/// With `S` the size, the share leaves room for an error of `100 u S` in the distance of each
/// centre from the pivot's axis, as the sums add at most `40 u S`. The largest error that a search
/// found is `20 u S`. The rotated test compares heights along the axis only, and the same share is
/// enough for it.
///
/// The perspective test uses the same share of a size that includes the eye and the point of
/// the plane ([`image_radius`]).
const AXIS_PAD: f64 = 128.0 * f64::EPSILON;

/// The least size of a margin, so that the margin is more than the loss of a square that
/// underflows (a length below 1e-161).
const LEAST_SIZE: f64 = 1e-135;

/// The size from which the sphere tests prune nothing: the square of a distance between points
/// of a larger one can overflow, and an infinite distance is more than any radius.
const LARGEST_SIZE: f64 = 1e150;

/// The parameter of the foot of `q` on the line `p + t v` for a sphere test, `None` where the
/// test must keep its pair: `v` has no direction ([`geom::line::line_closest_point`]), or is so
/// long that `t` can lose digits, or a product with it overflow.
fn foot_parameter(p: Point3, v: Vec3, q: Point3) -> Option<f64> {
    if !(v.length_squared() < 1e200) {
        return None;
    }
    geom::line::line_closest_point(p, v, q)
}

/// The size from which the perspective test prunes nothing. An image can be `2^48` times as
/// far from the eye as the size ([`image_radius`]), and the square of that must be finite.
const LARGEST_VIEW: f64 = 1e138;

/// The size that bounds the rounding of a test of `b`: its largest coordinate, and at least
/// [`LEAST_SIZE`].
fn rounding_size(b: &Extent3d) -> f64 {
    b.max_dimension().max(LEAST_SIZE)
}

/// The size that bounds the rounding of a test of `b0` and `b1` ([`rounding_size`]).
fn pair_size(b0: &Extent3d, b1: &Extent3d) -> f64 {
    rounding_size(b0).max(rounding_size(b1))
}

/// [`Extent3d::sphere_bound`] with a radius that is sure to hold the box: the rounded radius
/// can be too small, and is 0 for `[1 + e, 1 + 2 e]^3` and `[0, 1e-170]^3`.
///
/// With `u = 2^-53` and `S` the size, the rounded centre is at most `3.5 u S` from the middle,
/// so the farthest corner is at most `7 u S` farther than the corner that gives the radius.
/// The rounding of the radius is at most `7 u S`, and that of the sum here `2 u S`. The sum
/// is less than `32 u S` ([`RADIUS_PAD`]).
fn enclosing_sphere(b: &Extent3d) -> SphereBound {
    let mut s = b.sphere_bound();
    s.radius += RADIUS_PAD * rounding_size(b);
    s
}

/// The minimise test: the boxes' nearest points may be within the tolerance of the best.
#[inline]
fn nearest_may_beat(b0: &Extent3d, b1: &Extent3d, tol: f64, best_sq: f64) -> bool {
    let d_sq = b0.min_distance_squared(b1);
    !(d_sq > best_sq && sqrt(d_sq) - tol > sqrt(best_sq))
}

/// The maximise test: the boxes' farthest points may be within the tolerance of the best.
#[inline]
fn farthest_may_beat(b0: &Extent3d, b1: &Extent3d, tol: f64, best_sq: f64) -> bool {
    let d_sq = b0.max_distance_squared(b1);
    !(d_sq < best_sq && sqrt(d_sq) + tol < sqrt(best_sq))
}

/// [`may_contain`] for two or more boxes, `b0` and `b1` the first two of `boxes`.
fn may_contain_two(
    op: &Operation,
    boxes: &[Extent3d],
    b0: &Extent3d,
    b1: &Extent3d,
    tol: f64,
    best_sq: f64,
) -> bool {
    match *op {
        Operation::Intersect | Operation::IntersectionTest => {
            for (i, bi) in boxes.iter().enumerate() {
                // a box grown past the finite range is disjoint from none
                let Some(grown) = bi.expanded(tol) else {
                    continue;
                };
                if boxes
                    .iter()
                    .skip(i + 1)
                    .any(|bj| grown.are_disjoint(bj, 0.0))
                {
                    return false;
                }
            }
            true
        }
        Operation::Minimize => nearest_may_beat(b0, b1, tol, best_sq),
        Operation::Maximize => farthest_may_beat(b0, b1, tol, best_sq),
        Operation::AtDistance(d) => {
            let at_sq = d * d;
            let max_sq = b0.max_distance_squared(b1);
            if max_sq < at_sq && sqrt(max_sq) + tol < sqrt(at_sq) {
                return false;
            }
            let min_sq = b0.min_distance_squared(b1);
            !(min_sq > at_sq && sqrt(min_sq) - tol > sqrt(at_sq))
        }
        Operation::ProjectedMinimize { normal } | Operation::ProjectedMaximize { normal } => {
            projected_extreme(op.maximizes(), normal, b0, b1, tol, best_sq)
        }
        Operation::ProjectedIntersect { .. } | Operation::PerspectiveIntersect { .. } => {
            projected_intersect(op, b0, b1, tol)
        }
        Operation::RotatedProjectedIntersect { point, axis, .. } => {
            turned_intersect(point, *axis, b0, b1, tol)
        }
        Operation::DirectedMinimize { normal, direction }
        | Operation::SignedDirectedMinimize { normal, direction }
        | Operation::DirectedMaximize { normal, direction } => {
            directed(op, normal, direction, b0, b1, tol, best_sq)
        }
        Operation::SignedPivotMinimize { axis, pivot } => {
            // the distances of the sphere centres from the pivot axis differ by more than
            // the radii: no pivot brings one sphere onto the other
            let s1 = enclosing_sphere(b0);
            let s2 = enclosing_sphere(b1);
            let v1 = axis.cross(s1.center - pivot).cross(axis);
            let v2 = axis.cross(s2.center - pivot).cross(axis);
            let size = pair_size(b0, b1).max(pivot.max_dimension());
            if !(size < LARGEST_SIZE) {
                return true;
            }
            let tol = tol + AXIS_PAD * size;
            !((v1.length() - v2.length()).abs() - tol > s1.radius + s2.radius)
        }
        Operation::Rayfire { direction } => rayfire(direction, b0, b1, tol, best_sq),
        Operation::Signed3dDirectedMinimize { direction } => {
            let s1 = enclosing_sphere(b0);
            let s2 = enclosing_sphere(b1);
            let size = pair_size(b0, b1);
            if !(size < LARGEST_SIZE) {
                return true;
            }
            let Some(t) = foot_parameter(s1.center, direction, s2.center) else {
                return true;
            };
            let closest = s1.center + t * direction;
            let tol = tol + LINE_PAD * size.max(tol);
            // the spheres do not meet along the direction
            if closest.distance(s2.center) > s1.radius + s2.radius + tol {
                return false;
            }
            let v = closest - s1.center;
            let along = if v.dot(direction) < 0.0 {
                -v.length()
            } else {
                v.length()
            };
            let min = along - s1.radius - s2.radius - tol;
            !(min * min.abs() > best_sq)
        }
        // no box test: normalise and find have none yet; a point of the tangent-through-
        // point solve may be arbitrarily far; the others are not handled upstream
        Operation::Normalize
        | Operation::Find
        | Operation::ProjectedTangentThroughPoint
        | Operation::IntersectWireframe
        | Operation::Signed3dDirectedMaximize
        | Operation::AngleMinimize
        | Operation::SignedAngleMinimize
        | Operation::ProjectedTangency
        | Operation::SurfaceProjectedIntersect => true,
    }
}

/// The projected minimise and maximise tests, in the objective's units: the objective is
/// `|N x V x N| = (N.N) |P(V)|` for the unscaled orthogonal projection `P`, which sends a
/// sphere of radius `r` inside radius `r (N.N)`.
fn projected_extreme(
    maximizes: bool,
    normal: Vec3,
    b0: &Extent3d,
    b1: &Extent3d,
    tol: f64,
    best_sq: f64,
) -> bool {
    let s1 = enclosing_sphere(b0);
    let s2 = enclosing_sphere(b1);
    let scale = normal.dot(normal);
    if scale <= 0.0 || !scale.is_finite() {
        return true;
    }
    // a normal too short to project along prunes nothing
    let Some(projected) = point_project_to_plane(s2.center, s1.center, normal) else {
        return true;
    };
    let size = pair_size(b0, b1);
    if !(size < LARGEST_SIZE) {
        return true;
    }
    let centres = s1.center.distance(projected) * scale;
    // the tolerance is in the objective's units, and so is the margin
    let tol = tol + LINE_PAD * (size * scale).max(tol);
    let r1 = s1.radius * scale + tol;
    let r2 = s2.radius * scale;
    let bound = if maximizes {
        centres + r1 + r2
    } else {
        centres - r1 - r2
    };
    if !bound.is_finite() {
        return true;
    }
    let excluded = if maximizes {
        bound * bound < best_sq
    } else {
        bound > 0.0 && bound * bound > best_sq
    };
    !excluded
}

/// The rotated intersection test: the spheres are apart along the axis. A turn about it keeps
/// each point's height along it. The distances from the axis are not compared: a pair that
/// differs in them alone is kept.
fn turned_intersect(point: Point3, axis: Vec3, b0: &Extent3d, b1: &Extent3d, tol: f64) -> bool {
    let s1 = enclosing_sphere(b0);
    let s2 = enclosing_sphere(b1);
    let size = pair_size(b0, b1).max(point.max_dimension());
    if !(size < LARGEST_SIZE) {
        return true;
    }
    let apart = (s2.center - s1.center).dot(axis).abs();
    !(apart - s1.radius - s2.radius > tol + AXIS_PAD * size)
}

/// The projected and perspective intersection tests: the spheres projected to a common plane
/// do not meet.
fn projected_intersect(op: &Operation, b0: &Extent3d, b1: &Extent3d, tol: f64) -> bool {
    let s1 = enclosing_sphere(b0);
    let s2 = enclosing_sphere(b1);
    // the tolerance goes on one radius
    let mut r1 = s1.radius + tol;
    let mut r2 = s2.radius;
    let (p1, p2) = match *op {
        Operation::PerspectiveIntersect {
            plane_point,
            normal,
            eye,
        } => {
            let n = *normal;
            let p1 = s1
                .center
                .perspective_project_point_to_plane(plane_point, n, eye);
            let p2 = s2
                .center
                .perspective_project_point_to_plane(plane_point, n, eye);
            let size = pair_size(b0, b1)
                .max(tol)
                .max(plane_point.max_dimension())
                .max(eye.max_dimension());
            if !(size < LARGEST_VIEW) {
                return true;
            }
            let view = (plane_point, n, eye);
            let pad = AXIS_PAD * size;
            let image1 = image_radius(s1.center, s1.radius, view, pad);
            let image2 = image_radius(s2.center, s2.radius, view, pad);
            let (Some(image1), Some(image2)) = (image1, image2) else {
                return true;
            };
            r1 = image1 + tol;
            r2 = image2;
            (p1, p2)
        }
        Operation::ProjectedIntersect { normal } => {
            let size = pair_size(b0, b1);
            if !(size < LARGEST_SIZE) {
                return true;
            }
            r1 += LINE_PAD * size;
            match point_project_to_plane(s2.center, s1.center, *normal) {
                Some(p2) => (s1.center, p2),
                None => return true,
            }
        }
        _ => return true,
    };
    !(p1.distance(p2) - r1 - r2 > 0.0)
}

/// The directed tests: the sphere centres project apart along the direction by more than
/// the radii and the tolerance, or nearer or farther than the best allows.
///
/// The margin for the rounding: with `u = 2^-53`, `S` the size and `k >= 1` the spread, a
/// centre projected two times is wrong by at most `74 u S`, and about `11 u S k` for the
/// rounded cross product. A wrong sign of the signed distance adds about `172 u S k`, and the
/// lengths, the sums and the squares about `76 u S`. The sum is less than `512 u S k`
/// ([`DIRECTED_PAD`]). When `u k` is not small, that margin is more than each distance here.
/// The radii carry their own margin ([`enclosing_sphere`]).
fn directed(
    op: &Operation,
    normal: Vec3,
    direction: Vec3,
    b0: &Extent3d,
    b1: &Extent3d,
    tol: f64,
    best_sq: f64,
) -> bool {
    // a plane through one centre whose normal is across the direction: the other centre is
    // farther from it than the radii
    let plane_normal = direction.cross(normal);
    let s1 = enclosing_sphere(b0);
    let s2 = enclosing_sphere(b1);
    // a direction along the normal, or a normal too short, prunes nothing (upstream's NaN
    // projection fails every test below)
    let Some(proj) = point_project_to_plane(s2.center, s1.center, plane_normal) else {
        return true;
    };
    // one over the sine of the angle between the direction and the normal: the rounding of
    // the cross product turns the plane by up to this many roundings
    let spread =
        sqrt(direction.length_squared() * normal.length_squared() / plane_normal.length_squared());
    let size = pair_size(b0, b1).max(tol);
    // a spread below 0.5 is an underflow or an overflow, and the squares of a larger size can
    // overflow
    if !(spread > 0.5 && size < LARGEST_SIZE) {
        return true;
    }
    let reach = s1.radius + s2.radius + tol + DIRECTED_PAD * size * spread;
    if proj.distance_squared(s2.center) > reach * reach {
        return false;
    }
    // then onto the projection plane through the first centre
    let Some(proj) = point_project_to_plane(proj, s1.center, normal) else {
        return true;
    };
    match op {
        Operation::SignedDirectedMinimize { .. } => {
            let v = proj - s1.center;
            let along = if v.dot(direction) < 0.0 {
                -v.length()
            } else {
                v.length()
            };
            let min = along - reach;
            !(min * min.abs() > best_sq)
        }
        Operation::DirectedMinimize { .. } => {
            let min = proj.distance(s1.center) - reach;
            !(min > 0.0 && min * min > best_sq)
        }
        Operation::DirectedMaximize { .. } => {
            let max = proj.distance(s1.center) + reach;
            !(max * max < best_sq)
        }
        _ => true,
    }
}

/// The ray tests: the ray from the first box's corner misses the second box's sphere or
/// box, starts past it, or reaches it only beyond the best.
fn rayfire(direction: Vec3, b0: &Extent3d, b1: &Extent3d, tol: f64, best_sq: f64) -> bool {
    let start = b0.min();
    let s = enclosing_sphere(b1);
    // the size includes the start, a corner of the first box
    let size = pair_size(b0, b1);
    if !(size < LARGEST_SIZE) {
        return true;
    }
    let Some(t) = foot_parameter(start, direction, s.center) else {
        return true;
    };
    let closest = start + t * direction;
    let margin = LINE_PAD * size;
    let tol = tol + margin;
    // the sphere misses the line
    if closest.distance(s.center) > s.radius + tol {
        return false;
    }
    // the sphere is behind the start
    if t + s.radius + margin < 0.0 {
        return false;
    }
    // the sphere is farther along than the best
    let nearest = t - s.radius - tol;
    if nearest > 0.0 && nearest * nearest > best_sq {
        return false;
    }
    // the ray's box misses the second box
    let length = 2.0 * (t.abs() + s.radius);
    // a ray box past the finite range misses nothing
    Extent3d::spanning(start - length * direction, start + length * direction)
        .and_then(|b| b.expanded(tol))
        .is_none_or(|ray_box| !ray_box.are_disjoint(b1, 0.0))
}

/// `FindBestSubdivisionNode`: the node of the branch with the largest box diagonal that
/// has children (the last on ties), and which half to visit first — the one nearer the
/// other box for the minimising operations, farther for the maximising ones, nearer the
/// ray's start along the ray for rayfire. `None` when every node is a leaf.
#[must_use]
pub fn split_choice<T, const N: usize>(op: &Operation, branch: &Branch<'_, T, N>) -> Option<Split> {
    let mut best = None;
    let mut max_size = 0.0;
    for (i, node) in branch.nodes().iter().enumerate() {
        if node.is_leaf() {
            continue;
        }
        let size = node.diagonal_squared();
        if size >= max_size {
            max_size = size;
            best = Some(i);
        }
    }
    let tree = best?;
    let nodes = branch.nodes();
    // the middles of the node's halves
    let halves = nodes
        .get(tree)
        .and_then(|n| n.children())
        .and_then(|[a, b]| {
            let t = branch.trees().get(tree)?;
            Some((t.get(a)?.middle(), t.get(b)?.middle()))
        });
    // the other node of a two-tree ordering
    let other = if tree < 2 { nodes.get(1 - tree) } else { None };
    let swapped = match (op, halves) {
        (Operation::Rayfire { direction }, Some((h1, h2))) => {
            let start = nodes.first().map(|n| n.bbox().min());
            start.is_some_and(|p| closest_t(p, *direction, h2) < closest_t(p, *direction, h1))
        }
        (Operation::Signed3dDirectedMinimize { direction }, Some((h1, h2))) => {
            other.is_some_and(|o| {
                let p = o.middle();
                closest_t(p, *direction, h2) < closest_t(p, *direction, h1)
            })
        }
        (
            Operation::Minimize
            | Operation::DirectedMinimize { .. }
            | Operation::SignedDirectedMinimize { .. }
            | Operation::ProjectedMinimize { .. },
            Some((h1, h2)),
        ) => other.is_some_and(|o| {
            let p = o.middle();
            (h2 - p).length_squared() < (h1 - p).length_squared()
        }),
        (_, Some((h1, h2))) if op.maximizes() => other.is_some_and(|o| {
            let p = o.middle();
            (h2 - p).length_squared() > (h1 - p).length_squared()
        }),
        _ => false,
    };
    Some(Split {
        tree,
        order: if swapped {
            ChildOrder::Swapped
        } else {
            ChildOrder::Given
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::extent1d::Extent1d;

    #[derive(Debug, Clone, Copy, PartialEq)]
    struct Piece(usize);

    impl SolutionObject for Piece {
        fn parameter_count(&self) -> Option<usize> {
            Some(0)
        }
        fn parameter_interval(&self, _: usize) -> Option<Extent1d> {
            None
        }
        fn tolerance(&self) -> f64 {
            0.0
        }
    }

    /// A tree over unit cubes at the given x, balanced by halving.
    fn row(xs: &[f64]) -> SplitTree<usize> {
        fn build(t: &mut SplitTree<usize>, xs: &[(usize, f64)]) -> NodeId {
            let b = |x: f64| {
                Extent3d::spanning(Point3::new(x, 0.0, 0.0), Point3::new(x + 1.0, 1.0, 1.0))
                    .unwrap()
            };
            if let [(i, x)] = xs {
                return t.leaf(b(*x), *i).unwrap();
            }
            let (l, r) = xs.split_at(xs.len() / 2);
            let a = build(t, l);
            let c = build(t, r);
            let bbox = t.get(a).unwrap().bbox().union(*t.get(c).unwrap().bbox());
            t.split(bbox, usize::MAX, [a, c]).unwrap()
        }
        let mut t = SplitTree::new();
        let v: Vec<(usize, f64)> = xs.iter().copied().enumerate().collect();
        build(&mut t, &v);
        t
    }

    struct Nodes;
    impl BranchSolver<usize, Piece, 2> for Nodes {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 2>,
            found: &mut Accumulator<Piece>,
            _: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            Ok(record_nodes(branch, found))
        }
    }

    #[test]
    fn intersect_finds_the_overlapping_leaves() {
        let a = row(&[0.0, 2.0, 4.0, 6.0]);
        let b = row(&[4.5, 10.0]);
        let found = solve(
            [&a, &b],
            Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0)),
            &mut Nodes,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let pairs: Vec<(usize, usize)> = found
            .solutions()
            .iter()
            .map(|s| {
                let n = s.tree_nodes();
                let (x, y) = (n[0].unwrap(), n[1].unwrap());
                (*a.get(x).unwrap().item(), *b.get(y).unwrap().item())
            })
            .collect();
        assert_eq!(pairs, [(2, 0)]);
    }

    struct Distance<'a>(&'a [f64], &'a [f64]);
    impl BranchSolver<usize, Piece, 2> for Distance<'_> {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 2>,
            found: &mut Accumulator<Piece>,
            _: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            let [i, j] = branch.nodes().map(|n| *n.item());
            let d = (self.0[i] - self.1[j]).abs().max(1.0) - 1.0;
            let s = Solution::point(d, []).with_objects([Some(Piece(i)), Some(Piece(j))]);
            found.add_sorted(&s, SortKey::BySolutionValue, Join::Overlapping);
            Ok(Next::Done)
        }
    }

    /// The tolerance widens the distance on both sides: two points 0.9995 or 1.0005 apart are
    /// within 1e-3 of the distance 1.
    #[test]
    fn at_distance_keeps_boxes_within_the_tolerance_of_the_distance() {
        let point = |x: f64| {
            let p = Point3::new(x, 0.0, 0.0);
            Extent3d::spanning(p, p).expect("finite")
        };
        for (x, kept) in [
            (0.9985, false),
            (0.9995, true),
            (1.0, true),
            (1.0005, true),
            (1.0015, false),
        ] {
            let boxes = [point(0.0), point(x)];
            let may = may_contain(&Operation::AtDistance(1.0), &boxes, 1e-3, f64::INFINITY);
            assert_eq!(may, kept, "{x}");
        }
    }

    /// The sphere holds its box where the rounded radius is 0 or too small, near the origin
    /// and far from it.
    #[test]
    fn the_enclosing_sphere_holds_the_box() {
        let cube = |lo: f64, hi: f64| {
            Extent3d::spanning(Point3::new(lo, lo, lo), Point3::new(hi, hi, hi)).expect("finite")
        };
        let e = f64::EPSILON;
        let mut boxes = vec![
            cube(1.0 + e, 1.0 + 2.0 * e),
            cube(0.0, 1e-170),
            cube(0.0, 0.0),
        ];
        assert!(boxes.iter().all(|b| b.sphere_bound().radius == 0.0));
        for i in 1..200 {
            let t = f64::from(i) * 0.37;
            for size in [1e-9, 1.0, 1e12] {
                let corner = Point3::new(t * size, -2.0 * t * size, 0.3 * t * size);
                let sides = Vec3::new(1.0 / t, 0.01 * t, 0.7) * size;
                boxes.extend(Extent3d::spanning(corner, corner + sides));
            }
        }
        assert_eq!(boxes.len(), 600);
        for b in boxes {
            let s = enclosing_sphere(&b);
            // `radius_upper` is rounded outward: at least the distance of each corner
            assert!(s.radius >= b.radius_upper(s.center), "{b:?}");
        }
    }

    #[test]
    fn minimize_keeps_the_nearest_pair() {
        let xa = [0.0, 3.0, 9.0, 20.0];
        let xb = [14.0, 30.0];
        let (a, b) = (row(&xa), row(&xb));
        let found = solve(
            [&a, &b],
            Accumulator::new(SolveOptions::new(Operation::Minimize, 1e-9)),
            &mut Distance(&xa, &xb),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(found.best_sq(), 16.0);
        let s = found.solutions();
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].objects(), [Some(Piece(2)), Some(Piece(0))]);
    }

    #[test]
    fn a_leaf_only_branch_with_more_to_split_fails() {
        struct Again;
        impl BranchSolver<usize, Piece, 2> for Again {
            type Error = ();
            fn local_solve(
                &mut self,
                _: &Branch<'_, usize, 2>,
                _: &mut Accumulator<Piece>,
                _: &mut Budget,
            ) -> Result<Next, SolveError<()>> {
                Ok(Next::Split)
            }
        }
        let a = row(&[0.0]);
        let r = solve(
            [&a, &a],
            Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0)),
            &mut Again,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(matches!(
            r,
            Err(Unfinished {
                error: SolveError::Failed {
                    failure: SolveFailure::NoNodeToSubdivide { trees: 2 },
                    ..
                },
                ..
            })
        ));
    }

    /// The options of `minimize_keeps_the_nearest_pair`.
    fn nearest_pair() -> SolveOptions {
        SolveOptions::new(Operation::Minimize, 1e-9)
    }

    /// Sets the stop flag in its `after`th local solve (counting from 0).
    struct StopAfter<'a> {
        inner: Distance<'a>,
        stop: &'a Stop,
        solved: u64,
        after: u64,
    }
    impl BranchSolver<usize, Piece, 2> for StopAfter<'_> {
        type Error = ();
        fn local_solve(
            &mut self,
            branch: &Branch<'_, usize, 2>,
            found: &mut Accumulator<Piece>,
            budget: &mut Budget,
        ) -> Result<Next, SolveError<()>> {
            if self.solved == self.after {
                self.stop.set();
            }
            self.solved += 1;
            self.inner.local_solve(branch, found, budget)
        }
    }

    #[test]
    fn the_budget_bounds_the_branches_and_keeps_the_partial_answer() {
        let xa = [0.0, 3.0, 9.0, 20.0];
        let xb = [14.0, 30.0];
        let (a, b) = (row(&xa), row(&xb));
        // the whole solve, counted by the budget: one unit a branch
        let mut all = Budget::unlimited();
        let full = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut Distance(&xa, &xb),
            &mut all,
            &Stop::new(),
        )
        .unwrap();
        let visits = all.used();
        assert!(visits > 2);
        // exactly enough branches finishes with the same answer
        let mut exactly = Budget::new(visits);
        let exact = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut Distance(&xa, &xb),
            &mut exactly,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(exact.solutions(), full.solutions());
        assert_eq!(exact.best_sq(), full.best_sq());
        // one fewer stops, with what it had found
        let cut = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut Distance(&xa, &xb),
            &mut Budget::new(visits - 1),
            &Stop::new(),
        )
        .unwrap_err();
        assert_eq!(
            cut.error,
            SolveError::Failed {
                operation: OP,
                failure: SolveFailure::BranchesExhausted { limit: visits - 1 },
            }
        );
        assert_eq!(
            SolveFailure::BranchesExhausted { limit: 1 }.kind(),
            scx_num::error::ErrorKind::Exhausted
        );
        // the partial answer bounds the full one
        assert!(cut.found.best_sq() >= full.best_sq());
        assert!(!cut.found.solutions().is_empty());
        // no budget visits nothing
        let none = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut Distance(&xa, &xb),
            &mut Budget::new(0),
            &Stop::new(),
        )
        .unwrap_err();
        assert!(none.found.solutions().is_empty());
        assert_eq!(none.found.best_sq(), f64::INFINITY);
    }

    #[test]
    fn a_stop_ends_the_solve_before_the_next_branch_and_keeps_the_partial_answer() {
        let xa = [0.0, 3.0, 9.0, 20.0];
        let xb = [14.0, 30.0];
        let (a, b) = (row(&xa), row(&xb));
        let full = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut Distance(&xa, &xb),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // set before the root: nothing found, and the budget charged for the branch asked
        let set = Stop::new();
        set.set();
        let mut spent = Budget::unlimited();
        let u = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut Distance(&xa, &xb),
            &mut spent,
            &set,
        )
        .unwrap_err();
        assert_eq!(
            u.error,
            SolveError::Failed {
                operation: OP,
                failure: SolveFailure::Cancelled,
            }
        );
        assert_eq!(spent.used(), 1);
        assert!(u.found.solutions().is_empty());
        // set in the first local solve: the next branch ends the solve, with an answer
        // that bounds the full one
        let flag = Stop::new();
        let mut hooks = StopAfter {
            inner: Distance(&xa, &xb),
            stop: &flag,
            solved: 0,
            after: 0,
        };
        let u = solve(
            [&a, &b],
            Accumulator::new(nearest_pair()),
            &mut hooks,
            &mut Budget::unlimited(),
            &flag,
        )
        .unwrap_err();
        assert_eq!(hooks.solved, 1);
        assert_eq!(
            SolveFailure::Cancelled.kind(),
            scx_num::error::ErrorKind::Cancelled
        );
        assert!(u.found.best_sq() >= full.best_sq());
        // the error converts for a caller that only wants it
        let e: SolveError<()> = u.into();
        assert!(matches!(
            e,
            SolveError::Failed {
                failure: SolveFailure::Cancelled,
                ..
            }
        ));
        assert_eq!(
            SolveFailure::Cancelled.to_string(),
            "the solve was cancelled"
        );
    }
}
