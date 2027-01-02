// Written for solidcorex. Apache-2.0.
//! Layer 0 of solidcorex: plain numbers. Constants, 2D and 3D vectors, small and
//! general matrices, the two transforms, 1D/2D/3D and periodic extents, rounding
//! bounds, the scalar tolerance functions, and interval arithmetic with outward
//! rounding (intervals, interval vectors, Taylor models and the certificate's series,
//! [`interval`], [`taylor_model`], [`series`], [`ring`]; an interval vector is a `Vec3<Ivl>`, and
//! a box of `N` unknowns a `[Ivl; N]`, [`interval_box`]), the
//! certificate types ([`cert`]), the fixed-order jets of curves and surfaces ([`jet`]),
//! the work budget and stop flag of an iterating routine ([`budget`]), a query's nearest point
//! as a value ([`invert`]), and the error-free transformations ([`eft`]) and the
//! transcendental functions on them ([`fmath`]), and the exact orientation and in-circle
//! predicates ([`predicates`]), and an exact sum of triple products ([`exact_sum`]), and exact
//! rationals of bounded size that refuse past it ([`rational`]), and the binomial coefficients
//! as doubles, with the product of two polynomials in Bernstein form ([`binomial`]), and the free
//! end of a round face as a frame ([`seat`]), and the bits of a number as a key ([`key_bits`]), and
//! the order of numbers by value ([`value_cmp`]), and an angle brought into `(-π, π]`
//! ([`wrap_angle`]), and the Gauss-Legendre rules past the tables of [`consts`] ([`quadrature`]).
//! [`eft`] and [`fmath`] are `scx-fmath`'s, re-exported for the crates that still take them from
//! here. Depends only on `scx-base` and `scx-fmath`.
//!
//! Every module but [`angle`], [`binomial`], [`budget`], [`cert`], [`consts`], [`de_casteljau`], [`dense`],
//! [`eft`], [`exact_sum`], [`fmath`], [`interval_box`], [`invert`], [`jet`], [`key`], [`quadrature`],
//! [`trig`], [`units`],
//! [`error`] and the
//! crate's own `expansion` (exact sums and products) is moved from solidcore at commit
//! `03e16c9ee766de5b9b1ced845e5149d62ff493b8` with its results unchanged bit for bit
//! (`docs/research/52-num-move.md`; the interval modules, `53-interval-and-algo.md`), except
//! that the transcendental functions are [`fmath`]'s in place of the C library's, which may
//! differ in the last bit, that the 2D arc helpers ([`math::unit_2d`] to
//! [`math::arc_third_point_2d`]) decide exactly, refuse with a [`math::ArcRefusal`] in place of
//! the pin's length and area floors, and return each result with a certified bound on its
//! error (a float filter's, or once rounded from exact expansions where the filter cannot
//! certify `2^-42`), and that
//! [`predicates::orient3d`] and [`predicates::orient3d_exact`] are new. [`rational`] is
//! moved from solidcore at commit `22ba5d37ce4c33bd1e109fc25ee869cf294da123` (its header).

// `cert`'s `owed_sites!` takes one line of the Owed table a step.
#![recursion_limit = "1024"]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod affine_fit;
pub mod angle;
pub mod banded;
pub mod binomial;
pub mod budget;
pub mod cert;
pub mod certified;
pub mod consts;
pub mod de_casteljau;
pub mod dense;
pub mod domain;
pub mod ellipse_axes;
pub mod error;
pub mod exact_sum;
pub mod expansion;
pub mod extent1d;
pub mod extent2d;
pub mod extent3d;
pub mod frame;
pub mod interval;
pub mod interval_box;
pub mod invert;
pub mod jet;
pub mod key;
pub mod limits;
pub mod line;
pub mod math;
pub mod matrix;
pub mod mesh_edit;
pub mod motion2;
pub mod motion3;
pub mod ordered_solve;
pub mod periodic_extent1d;
pub mod polygon;
pub mod predicates;
pub mod qp;
pub mod quadrature;
pub mod rational;
pub mod regularized;
pub mod ring;
pub mod seat;
pub mod series;
pub mod small_matrix;
pub mod taylor_model;
pub mod tol;
pub mod transform;
pub mod trig;
pub mod units;
pub mod vector2d;
pub mod vector3d;
mod wide;

pub use angle::wrap_angle;
pub use cert::{Basis, Cert, Claim, EdgeEnd, Method, Owed, Proofs, Reads, Recorded};
pub use error::{NumError, NumFailure, Result};
pub use key::{key_bits, value_cmp};
/// `scx-fmath`'s modules, here until every crate names `scx_fmath` itself (issue 2335).
pub use scx_fmath::{eft, fmath};
pub use units::{Accuracy, Length, ParamTol, Resolution, coincident};
