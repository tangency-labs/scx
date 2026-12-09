// Written for solidcorex. Apache-2.0.
//! The sketch constraint residuals, written once over a scalar ring and evaluated in `f64`,
//! in intervals ([`Ivl`](scx_num::interval::Ivl)) and in the gradient dual [`Grad`].
//!
//! - [`Grad`] is a value and its gradient in `N` variables (forward-mode differentiation),
//!   with `fmath` values and exact derivative rules: no small-value cut-offs. Where the
//!   derivative does not exist the rule says so (a NaN derivative, refused by the residuals
//!   as [`ResidualError::Unrepresentable`]) and the residuals that can reach such a point
//!   decide it first and return a typed [`Degenerate`].
//! - [`Scalar`] is the ring the residuals take: [`Elem`](scx_num::trig::Elem) plus the value
//!   bounds that exact decisions need and a scaled 3-D length.
//! - [`residual`] holds the residual library (research 79 §1.3, SK1), [`operand`] the helpers
//!   that build a residual's operands from frames, [`arc`] the 2-D arc arithmetic of
//!   `scx_num::math` (SK2) re-exported, [`wire`] the 3-D wire sketch solve (research 88 PT25).
//! - [`fillet`] keeps each fillet an arc of its corner through a solve (the pin's
//!   `solve_sensed`, PF1362); [`constraint_residual`] reads one constraint's residual.
//! - [`pierce`] gives the point a Pierce constraint holds a point at: where another sketch's
//!   curve crosses this sketch's plane (research 88 PT26).
//!
//! Every residual returns `Result`: coincident line points, collinear circle points and a zero
//! vector are decided exactly on the operands' values (when the operands are points, not
//! ranges) and give [`Degenerate`], never NaN. On ranges the decisions are skipped and the
//! enclosure stays sound (a division by a range holding zero is the whole line).

/// The 2-D arc arithmetic (research 79 §27, SK2), re-exported from `scx_num::math`.
pub mod arc {
    pub use scx_num::math::{
        ArcCircle2, ArcPoint2, ArcRefusal, ThreePointArc2, arc_third_point_2d, bisector_centre_2d,
        circumcentre_2d, is_square_to_radius_2d, left_normal_between_2d, shorter_piece_middle_2d,
        tangent_arc_centre_2d, three_point_circle_2d, unit_2d, unit_between_2d,
    };
}

mod chol;
mod error;
pub mod fillet;
mod grad;
mod motion;
pub mod operand;
pub mod pierce;
pub mod rank;
mod reduce;
pub mod residual;
mod scalar;
pub mod solve;
pub mod system;
pub mod wire;

pub use error::{Degenerate, ResidualError, SeedOutOfRange};
pub use grad::Grad;
pub use motion::{MotionEnd, Refinement};
pub use scalar::Scalar;
pub use solve::{
    Component, Construction, End, Objective, Path, Prepare, ResidualQueryError, SolveError, Solved,
    StartError, Stationarity, Unmet, constraint_residual, solve, solve_for, solve_from, solve_part,
    solve_part_for, solve_with,
};
pub use system::{
    CircleVar, Constraint, ConstraintId, Contact, Part, PatternDirection, PointVar, Side,
    SmoothEnd, System, SystemError, Var,
};
