// Written for solidcorex. Apache-2.0.
//! The containment of a fill's patch beside curved faces (#2343; the pin's
//! `blend_setback/curved.rs` `containment_curved`, made exact), and why the curved fill
//! (`planar_fill/curved/fill.rs`) refuses, typed.
//!
//! **Contained.** Each face's implicit form at a patch, signed so that it is not negative on
//! the fill's side (in the material at a convex corner, out of it at a concave one), with
//! `U = H_xyz - w o`: a plane's `U . n`; a cylinder's or cone's
//! `|U - h z|^2 - (r w + k h)^2`, `h = U . z` (its radius `r w + k h` certified positive over
//! the patch, so the form's sign is the distance's); a sphere's `|U|^2 - r^2 w^2`. It is
//! decided from Bernstein coefficients, halved up to [`DEPTH`] times, to the caller's slack
//! of its scale. Along the patch's side on the face (the spring's half) the form vanishes to
//! second order, the patch G1 to the face there: its two outer lines of coefficients are
//! rounding (within [`DROPPED`] of its scale), set to zero, and the form divided by the
//! square of the side's distance (exact in Bernstein form); the quotient is decided instead
//! (the pin's division by `v^2`).

use scx_algo::bernstein::{Bernstein2, Nonneg};
use scx_brep::FaceId;
use scx_num::vector3d::Vec3;

use crate::corner::quadric_ball::Quadric;

/// How many times a piece is halved each way (the pin's `GRAPH_DEPTH`).
const DEPTH: usize = 6;

/// The size, relative to its scale, of a form's coefficients on a side of the patch lying
/// on the face, read as rounding (the pin's `1e-11`).
const DROPPED: f64 = 1.0e-11;

/// Why a fill beside curved faces is not certified.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CurvedFillWhy {
    /// The faces' normals at the vertex sum to no axis.
    NoAxis,
    /// A round's end section is not a circular arc (its ends and middle collinear, or off
    /// the sphere about their circumcentre).
    SectionNotArc {
        /// The round, in the fill's order.
        round: usize,
    },
    /// A round's end section turns through a half circle or more.
    SectionTooWide {
        /// The round.
        round: usize,
    },
    /// A rail turns back against its round's end section's plane.
    RailTurnsBack {
        /// The round.
        round: usize,
    },
    /// A round's end row crosses the corner's axis or its ball's centre (no certified sign).
    SectionAcrossAxis {
        /// The round.
        round: usize,
    },
    /// No curvature bound of a round's end row is certified.
    CurvatureUnbounded {
        /// The round.
        round: usize,
    },
    /// A spring half's tangent does not agree with its round's at the rail end.
    SpringUnmatched {
        /// The half, in the fill's order.
        side: usize,
    },
    /// A spring half's weight would not stay positive at the base point.
    SpringWeight {
        /// The half.
        side: usize,
    },
    /// The rounds' rail ends are one point: the corner has no size.
    RailEndsCoincide,
    /// No spring curve on a face joins its two rounds' rail ends.
    NoSpring {
        /// The face, in the fill's order.
        face: usize,
        /// Why.
        why: crate::SpringWhy,
    },
    /// A cone's apex lies within the fill's reach on it (its radius there not positive).
    ConeApex {
        /// The face, in the fill's order.
        face: usize,
    },
    /// A round's ball has no path at its end section: its faces' normals at its centre are
    /// parallel, or the centre lies on a face's axis or centre.
    NoBallPath {
        /// The round, in the fill's order.
        round: usize,
    },
    /// A spring curve on `face` is not proved clear of the face's other edges at the
    /// corner's setbacks (#2343 (d), condition 1): it may leave its face.
    SpringLeaves {
        /// The face.
        face: FaceId,
        /// The largest common scale of the setbacks, at or above their least, at which every
        /// spring curve is proved clear (to the corner's tolerance); `None` where there is
        /// none.
        clear: Option<f64>,
    },
    /// The setbacks grown until the fill certifies (`grown` times the rule's) take a spring
    /// curve on `face` off its face, as above: no setback builds.
    GrownSpringLeaves {
        /// The face.
        face: FaceId,
        /// The scale the growth reached.
        grown: f64,
    },
    /// The piece the corner takes out of `face`, between its spring curve and the vertex,
    /// holds another edge or loop of the face, or is not shown not to (the pin's
    /// `pieces_hold`, #2343 (d) condition 2): the fill would be built over it.
    PieceHolds {
        /// The face.
        face: FaceId,
        /// The largest common scale of the setbacks, at or above their least, at which every
        /// spring curve keeps clear and no piece holds an edge (to the corner's tolerance);
        /// `None` where there is none.
        clear: Option<f64>,
    },
    /// The setbacks grown until the fill certifies (`grown` times the rule's) take a piece
    /// out of `face` that holds another edge or loop of it, as above: no setback builds.
    GrownPieceHolds {
        /// The face.
        face: FaceId,
        /// The scale the growth reached.
        grown: f64,
    },
}

impl CurvedFillWhy {
    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoAxis => "curved_fill_no_axis",
            Self::SectionNotArc { .. } => "curved_fill_section_not_arc",
            Self::SectionTooWide { .. } => "curved_fill_section_too_wide",
            Self::RailTurnsBack { .. } => "curved_fill_rail_turns_back",
            Self::SectionAcrossAxis { .. } => "curved_fill_section_across_axis",
            Self::CurvatureUnbounded { .. } => "curved_fill_curvature_unbounded",
            Self::SpringUnmatched { .. } => "curved_fill_spring_unmatched",
            Self::SpringWeight { .. } => "curved_fill_spring_weight",
            Self::RailEndsCoincide => "curved_fill_rail_ends_coincide",
            Self::NoSpring { .. } => "curved_fill_no_spring",
            Self::ConeApex { .. } => "curved_fill_cone_apex",
            Self::NoBallPath { .. } => "curved_fill_no_ball_path",
            Self::SpringLeaves { .. } => "curved_fill_spring_leaves",
            Self::GrownSpringLeaves { .. } => "curved_fill_grown_spring_leaves",
            Self::PieceHolds { .. } => "curved_fill_piece_holds",
            Self::GrownPieceHolds { .. } => "curved_fill_grown_piece_holds",
        }
    }
}

impl core::fmt::Display for CurvedFillWhy {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoAxis => write!(f, "the faces' normals at the vertex sum to no axis"),
            Self::SectionNotArc { round } => {
                write!(f, "round {round}'s end section is not a circular arc")
            }
            Self::SectionTooWide { round } => {
                write!(f, "round {round}'s end section turns through a half circle")
            }
            Self::RailTurnsBack { round } => write!(f, "a rail of round {round} turns back"),
            Self::SectionAcrossAxis { round } => {
                write!(
                    f,
                    "which side of the axis round {round}'s end row lies on is not found"
                )
            }
            Self::CurvatureUnbounded { round } => {
                write!(f, "how far round {round}'s end row bends is not found")
            }
            Self::SpringUnmatched { side } => {
                write!(f, "spring half {side} cannot be matched to its round's end")
            }
            Self::SpringWeight { side } => {
                write!(f, "spring half {side}'s weight would not stay positive")
            }
            Self::RailEndsCoincide => write!(f, "the rounds' rail ends are one point"),
            Self::NoSpring { face, why } => {
                write!(f, "no spring curve on face {face} joins its rounds: {why}")
            }
            Self::ConeApex { face } => {
                write!(f, "face {face}'s cone apex lies within the fill's reach")
            }
            Self::SpringLeaves { clear, .. } => match clear {
                Some(k) => write!(
                    f,
                    "a spring curve may leave its face; setbacks up to {k} times these keep it on"
                ),
                None => write!(
                    f,
                    "a spring curve may leave its face at every setback at or above the least"
                ),
            },
            Self::GrownSpringLeaves { grown, .. } => write!(
                f,
                "the first fill found to bend one way used {grown} times the setbacks, where a spring curve \
                 may leave its face"
            ),
            Self::PieceHolds { clear, .. } => match clear {
                Some(k) => write!(
                    f,
                    "the corner's piece of a face may hold another edge of it; setbacks up to \
                     {k} times these take none"
                ),
                None => write!(
                    f,
                    "the corner's piece of a face may hold another edge of it at every setback \
                     at or above the least"
                ),
            },
            Self::GrownPieceHolds { grown, .. } => write!(
                f,
                "the first fill found to bend one way used {grown} times the setbacks, where the corner's \
                 piece of a face may hold another edge of it"
            ),
            Self::NoBallPath { round } => {
                write!(f, "round {round}'s ball has no path at its end section")
            }
        }
    }
}

impl core::error::Error for CurvedFillWhy {}

/// Whether the patch `h` (homogeneous, in `q`'s frame) is proved on the fill's side `s` of
/// the face `q` (module docs), each form decided to `slack` of its scale.
pub(crate) fn inside(h: &[Bernstein2; 4], q: &Quadric, s: f64, slack: impl Fn(f64) -> f64) -> bool {
    implicit(h, q, s)
        .and_then(|(g, scale)| Some((off_side(&g, scale)?.0, scale)))
        .is_some_and(|(g, scale)| g.nonneg(slack(scale), DEPTH) == Nonneg::Proved)
}

/// The face's implicit form at the patch `h` (about the vertex), not negative on the fill's
/// side (`s`), and its scale (module docs). `None` where a cone's radius is not proved
/// positive over the patch, or the algebra fails.
fn implicit(h: &[Bernstein2; 4], q: &Quadric, s: f64) -> Option<(Bernstein2, f64)> {
    let [x, y, z, w] = h;
    let u = |o: Vec3| -> Option<[Bernstein2; 3]> {
        Some([
            x.add_scaled(w, -o.x).ok()?,
            y.add_scaled(w, -o.y).ok()?,
            z.add_scaled(w, -o.z).ok()?,
        ])
    };
    let dot = |a: &[Bernstein2; 3], d: Vec3| -> Option<Bernstein2> {
        Bernstein2::constant(0.0)
            .add_scaled(&a[0], d.x)
            .ok()?
            .add_scaled(&a[1], d.y)
            .ok()?
            .add_scaled(&a[2], d.z)
            .ok()
    };
    let square = |a: &[Bernstein2; 3]| -> Option<Bernstein2> {
        let mut out = Bernstein2::constant(0.0);
        for c in a {
            out = out.add(&c.mul(c).ok()?).ok()?;
        }
        Some(out)
    };
    let (f, scale) = match *q {
        Quadric::Plane { o, n } => {
            let u = u(o)?;
            let scale = u
                .iter()
                .zip([n.x, n.y, n.z])
                .map(|(c, k)| k.abs() * c.max_abs_coefficient())
                .sum();
            (dot(&u, n)?, scale)
        }
        Quadric::Round { o, z, r, k, sign } => {
            let u = u(o)?;
            let along = dot(&u, z)?;
            let radial = [
                u[0].add_scaled(&along, -z.x).ok()?,
                u[1].add_scaled(&along, -z.y).ok()?,
                u[2].add_scaled(&along, -z.z).ok()?,
            ];
            let rho = w.scale(r).add_scaled(&along, k).ok()?;
            if !rho.coefficients().iter().all(|&c| c > 0.0) {
                return None;
            }
            let (a, b) = (square(&radial)?, rho.mul(&rho).ok()?);
            let scale = a.max_abs_coefficient() + b.max_abs_coefficient();
            (a.sub(&b).ok()?.scale(sign), scale)
        }
        Quadric::Sphere { o, r, sign } => {
            let u = u(o)?;
            let (a, b) = (square(&u)?, w.mul(w).ok()?.scale(r * r));
            let scale = a.max_abs_coefficient() + b.max_abs_coefficient();
            (a.sub(&b).ok()?.scale(sign), scale)
        }
    };
    Some((f.scale(-s), scale))
}

/// `g` turned so that side `side` of the square (0 `v = 0`, 1 `v = 1`, 2 `u = 0`, 3 `u = 1`)
/// is its `v = 1`.
fn to_top(g: &Bernstein2, side: usize) -> Bernstein2 {
    match side {
        0 => g.flip_v(),
        2 => g.transpose_uv().flip_v(),
        3 => g.transpose_uv(),
        _ => g.clone(),
    }
}

/// `g` divided by the square of the distance from the side of the square it vanishes on to
/// second order (module docs), and that side; `g` itself where it vanishes so on none.
/// `None` where the division fails.
fn off_side(g: &Bernstein2, scale: f64) -> Option<(Bernstein2, Option<usize>)> {
    for side in 0..4 {
        let t = to_top(g, side);
        let (du, dv) = t.degrees();
        if dv < 2 {
            continue;
        }
        let top = |j: usize| j + 2 > dv;
        let c = t.coefficients();
        let on = c.chunks(dv + 1).all(|row| {
            row.iter()
                .enumerate()
                .all(|(j, &x)| !top(j) || x.abs() <= DROPPED * scale)
        });
        if !on {
            continue;
        }
        let mut kept = c.to_vec();
        for row in kept.chunks_mut(dv + 1) {
            for (j, x) in row.iter_mut().enumerate() {
                if top(j) {
                    *x = 0.0;
                }
            }
        }
        // the first quotient's column at `v = 1` is the zeroed one next to the top, times
        // `dv`: zero too, so `1 - v` divides it again
        let q = Bernstein2::new(du, dv, kept).ok()?.div_v1()?.div_v1()?;
        return Some((q, Some(side)));
    }
    Some((g.clone(), None))
}

impl scx_brep::Located for CurvedFillWhy {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::SpringLeaves { face, .. }
            | Self::GrownSpringLeaves { face, .. }
            | Self::PieceHolds { face, .. }
            | Self::GrownPieceHolds { face, .. } => face.loci(),
            Self::NoAxis
            | Self::SectionNotArc { .. }
            | Self::SectionTooWide { .. }
            | Self::RailTurnsBack { .. }
            | Self::SectionAcrossAxis { .. }
            | Self::CurvatureUnbounded { .. }
            | Self::SpringUnmatched { .. }
            | Self::SpringWeight { .. }
            | Self::RailEndsCoincide
            | Self::NoSpring { .. }
            | Self::ConeApex { .. }
            | Self::NoBallPath { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests;
