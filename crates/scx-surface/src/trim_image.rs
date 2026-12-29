// Written for solidcorex. Apache-2.0.
//! A certified lower bound on the radius of curvature, or on the speed, or a bound on the heading,
//! of a uv trim's image
//! on its surface (row `R10K1`, the pin's `nurbs::b_spline_curve::trim_image`,
//! tangency-labs/solidcraft#23062): what lets a trim check pass over a turn that is sharp
//! in (u, v) but smooth on the surface, as the exact trim of a smooth curve passing near a
//! sphere's pole is, or over a trim slow in (u, v) whose image is not.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `radius_clears_on_surface`, `speed_clears_on_surface`, `image_clears` | [`certify_image`] with [`ImageBound::Radius`], [`ImageBound::Speed`] |
//! | `false` (not certified) | a typed [`ImageRefusal`] |
//! | `ImageBound::tol` | [`ImageBound::tol`] |
//! | `has_corner_knot`, `piece_clears`, `piece_range`, `spans_met`, `patch_clears`, the polynomial helpers | private, the same names |
//! | `as_b_spline` (every surface's net) | [`Surface::to_nurbs`] over the trim's control box (exact, the same uv); a NURBS surface itself |
//! | a procedural blend refused (its net approximates it) | accepted: a blend face here *is* its net ([`crate::Procedural`]'s point is the net's) |
//! | `stretch_clears_on_surface` (the zero-speed stretches) | [`certify_stretch`]; `false` a typed [`ImageRefusal`] |
//! | `sliver_within`, `jacobian_over` | private, the same names; the Jacobian from [`NurbsSurface::partials_over_piece`] |
//!
//! **The bound.** Take a piece `[a, b]` of the trim inside one of its knot spans, with
//! `t = m + h s`, `s` in `[-1, 1]`, `m` the piece's middle and `h` half its length rounded
//! up. The trim is a polynomial there: its power coefficients in `s` come from its exact
//! derivatives at `m` (in rounded intervals, [`NurbsCurve::jet_over`]). On a polynomial
//! piece (spans `ku`, `kv`) of the surface, the homogeneous surface `(H, W)` is a polynomial
//! of degree `(p, q)`, so its Taylor expansion at a point `(u0, v0)` is exact
//! ([`Expansion::homogeneous`]); composed with the trim it gives the homogeneous image
//! `(Q(s), W(s))` as polynomials in `s`, every coefficient an interval holding the exact
//! one. `Q` is taken about a point `s0` near the image (`H - s0 W`), which moves the image
//! and changes none of its derivatives.
//!
//! The image is `g = Q / W + s0`, `g' = N / W^2` with `N = Q' W - Q W'`, and
//! `g' x g'' = (N x N') / W^4`. Over `s` in `[-1, 1]` a polynomial's value lies within the
//! sum of its coefficients' magnitudes, and its value along a direction `n` is at least its
//! constant term less the other terms' magnitudes. So
//! - `W >= W_lo = w_0 - sum |w_j|` (it must be positive) and `W <= W_hi`;
//! - `|g'| >= (N . n)_lo / (|n| W_hi^2)`, with `n` the middle of `N`'s constant term;
//! - `|g' x g''| <= |N x N'|_hi / W_lo^4`, with `N x N'` composed coefficient by
//!   coefficient, so the parameter's own acceleration along the curve cancels;
//! - the radius `|g'|^3 / |g' x g''|` (the same in every parameter) is at least the
//!   quotient of those bounds; the speed in `t` is `|g'|` over `h` (rounded up).
//!
//! The bounds are taken from the composed coefficients, never from enclosures of the
//! surface's partials over a box: near a pole the partials are large and cancel to a small
//! image speed, which an enclosure over a box loses and the composition keeps to rounding.
//!
//! **Pieces.** `[lo, hi]` is cut at the trim's knots. A piece whose points can lie on more
//! than [`MAX_PATCHES`] polynomial pieces of the surface, whose rounded (u, v) range runs off
//! the surface's knots, or that does not clear, is halved, breadth first. Every point of a
//! piece lies on one of the surface pieces its parameter range meets, so the piece clears
//! only where it clears on every one of them. A piece's (u, v) range is what two enclosures
//! of it share ([`piece_range`]): its power coefficients' range over `s` in `[-1, 1]`, and
//! its knot span's control points' (the strong convex hull property, exact: the points are
//! read, not computed), so a trim ending on the top of the surface's knot range is enclosed.
//!
//! On a net that repeats along an axis ([`NurbsSurface::with_period`]) a piece past the domain
//! is moved back by whole periods, in rounded intervals: the surface there is the same one, and
//! a trim that runs on over the seam is the trim of one turn after another. A piece that holds
//! the seam is to clear on the last surface piece of the one turn and the first of the next.
//!
//! **Rounding.** Every coefficient is computed in rounded interval arithmetic ([`Ivl`]): the
//! net and a polynomial trim's control points enter exactly, the basis derivatives are
//! rounded intervals, and so is every sum and product after them. A NaN or an infinite
//! bound clears nothing.
//!
//! **Cost.** No recursion: a queue of pieces, at most [`MAX_PIECES`] enclosed and each
//! halved at most [`MAX_HALVINGS`] times. A trim the bound fails to clear costs every piece
//! the budget allows before it is refused, as at the pin.

use std::collections::VecDeque;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, MAX_ORDER, NurbsCurve};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use crate::one_to_one::Halted;
use crate::{Surface, SurfaceError};

/// How many pieces [`certify_image`] encloses at most: it refuses once those enclosed and those
/// waiting are more.
const MAX_PIECES: usize = 4096;

/// How many pieces [`certify_heading`] encloses at most, as [`certify_image`] does its own.
pub const HEADING_PIECES: usize = 256;

/// How many times one piece is halved at most before [`certify_image`] refuses.
const MAX_HALVINGS: u32 = 64;

/// How many polynomial pieces of the surface one piece of the trim may meet before it is
/// halved instead of enclosed on each.
const MAX_PATCHES: usize = 4;

/// How far, relative to the knots' largest end (or 1), a trim piece's parameter range may
/// pass the surface's knot range and still be enclosed on the end span: 64 units in the
/// last place, for control points that pass the knots by the rounding of whatever made
/// them. That the stretch past the knots holds no feature of the surface is ARGUED (it is
/// rounding of a point on the boundary), as at the pin. The same rounding bounds how far an
/// edge's parameter range may fall short of a boundary edge's on the same curve
/// (`scx-boolean` `own_edge`).
pub const KNOT_RANGE_SLACK: f64 = 64.0 * f64::EPSILON;

/// The turn, in units of `ε` (as a cross product over the lengths), below which a C0
/// knot's two tangents are parallel to rounding ([`has_corner_knot`]).
const PARALLEL_ULPS: f64 = 64.0;

/// The most dyadic pieces [`certify_stretch`] certifies a zero-speed stretch in: out to
/// `2^-52` of the stretch from its end (the pin's `STRETCH_PIECES`).
const STRETCH_PIECES: u32 = 52;

/// The (u, v) extent, in units of `ε` times the trim's largest control point, that the
/// sliver [`certify_stretch`] leaves to a certified extent bound instead of the radius bound
/// may have: the radius enclosure's coefficients carry absolute widths of a few `ε |P|`
/// (the trim's own rounding), and a piece whose image shrinks to that cannot clear (the
/// pin's `STRETCH_SLIVER_ULPS`).
const STRETCH_SLIVER_ULPS: f64 = 1024.0;

/// The 3-D diameter, in units of `ε` times the larger of the surface net's largest
/// coordinate and the trim's largest coordinate carried to 3-D, that a sliver's image may
/// have (the pin's `SLIVER_3D_ULPS`).
const SLIVER_3D_ULPS: f64 = 1024.0;

/// A polynomial in `s` by its power coefficients, each an interval.
type Poly = Vec<Ivl>;

/// What a trim's image must clear on every piece.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ImageBound {
    /// A radius of curvature `|g'|^3 / |g' x g''|` of at least this (the pin's test 13).
    Radius(f64),
    /// A speed `|d/dt S(c(t))|` in the trim's parameter of at least this (test 11).
    Speed(f64),
    /// A heading whose angles to the two directions `arms` add up to `spread` at the most, in
    /// radians (the scx check's corners on a crease, row PF11407).
    Heading {
        /// The two directions.
        arms: [Vec3; 2],
        /// The most their angles to the heading may add up to.
        spread: f64,
    },
}

impl ImageBound {
    /// The tolerance.
    #[must_use]
    pub const fn tol(self) -> f64 {
        match self {
            Self::Radius(t) | Self::Speed(t) | Self::Heading { spread: t, .. } => t,
        }
    }
}

/// Why [`certify_image`] did not certify the bound: the caller keeps whatever it found.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ImageRefusal {
    /// The range is not ordered, or the tolerance is not finite.
    BadInput {
        /// The range's start.
        lo: f64,
        /// The range's end.
        hi: f64,
        /// The tolerance.
        tol: f64,
    },
    /// The trim has a weight other than 1: its homogeneous coordinates are not its points.
    RationalTrim,
    /// A C0 knot inside the range whose two tangents are not certified parallel: a corner,
    /// whose radius is 0 (radius bound only).
    CornerKnot {
        /// The knot.
        at: f64,
    },
    /// The surface has no exact NURBS image over the trim's control box.
    NoExactNet(SurfaceError),
    /// A piece did not clear after 64 halvings, or could not be halved.
    NotCleared {
        /// The piece's start.
        lo: f64,
        /// The piece's end.
        hi: f64,
    },
    /// More pieces than are allowed would have to be enclosed (4096, or [`HEADING_PIECES`] by [`certify_heading`]).
    TooManyPieces,
    /// The sliver at a zero-speed end ([`certify_stretch`]) is not certified within the
    /// trim's rounding: it crosses a knot, or its (u, v) or 3-D extent is over the bound.
    SliverNotWithin {
        /// The sliver's start.
        lo: f64,
        /// The sliver's end.
        hi: f64,
    },
}

impl core::fmt::Display for ImageRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::BadInput { lo, hi, tol } => {
                write!(f, "no bound over [{lo}, {hi}] to tolerance {tol}")
            }
            Self::RationalTrim => f.write_str("the trim is rational"),
            Self::CornerKnot { at } => write!(f, "the trim may turn a corner at {at}"),
            Self::NoExactNet(e) => write!(f, "the surface has no exact net there: {e}"),
            Self::NotCleared { lo, hi } => write!(f, "the piece [{lo}, {hi}] does not clear"),
            Self::TooManyPieces => f.write_str("more pieces than are allowed"),
            Self::SliverNotWithin { lo, hi } => {
                write!(
                    f,
                    "the sliver [{lo}, {hi}] is not within the trim's rounding"
                )
            }
        }
    }
}

impl std::error::Error for ImageRefusal {}

/// Certifies that the image of the uv trim `trim` on `surface`, the 3-D curve `S(c(t))`,
/// meets `bound` at every parameter of `[lo, hi]` (from either side of a knot of the trim or
/// of the surface), as the module docs describe.
///
/// # Errors
///
/// An [`ImageRefusal`] where the bound is not certified: the input, a rational trim, a
/// corner knot (radius only: a corner changes no speed on either side), a surface with no
/// exact net over the trim's control box, or a piece that does not clear within the
/// budget.
pub fn certify_image(
    trim: &NurbsCurve<2>,
    surface: &Surface,
    lo: f64,
    hi: f64,
    bound: ImageBound,
) -> Result<(), ImageRefusal> {
    let mut free = Budget::unlimited();
    certify_pieces(
        trim,
        surface,
        [lo, hi],
        bound,
        MAX_PIECES,
        &mut free,
        &Stop::new(),
    )
    .unwrap_or(Err(ImageRefusal::TooManyPieces))
}

/// [`certify_image`] of [`ImageBound::Heading`] over `over`, on [`HEADING_PIECES`] pieces at the
/// most. The outer error is a cut-off, the inner one no proof.
///
/// # Errors
///
/// [`Halted`]: a unit is charged for each control point read over once (the trim's, and those of a
/// procedural surface's net) and for each piece before it is enclosed. Inside, as
/// [`certify_image`].
pub fn certify_heading(
    trim: &NurbsCurve<2>,
    surface: &Surface,
    over: [f64; 2],
    arms: [Vec3; 2],
    spread: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<(), ImageRefusal>, Halted> {
    let copied = match surface {
        Surface::Nurbs(_) => 0,
        s => s.net().map_or(0, |n| n.points().points().len()),
    };
    pay(trim.points().len() + copied, budget, stop)?;
    let bound = ImageBound::Heading { arms, spread };
    certify_pieces(trim, surface, over, bound, HEADING_PIECES, budget, stop)
}

/// Charges `units` before the work they stand for.
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    stop.check().map_err(|_| Halted::Stopped)?;
    budget.charge(units as u64).map_err(Halted::Exhausted)
}

/// Whether a direction within `lean` (the tangent of the angle) of `middle` has angles to `arms`
/// that add up to `spread` at the most: each angle grows by `lean` at the most. The angles are
/// read to rounding, for which `1e-12` is kept.
#[must_use]
pub fn heads_within(middle: Vec3, lean: f64, arms: [Vec3; 2], spread: f64) -> bool {
    let [a, b] = arms.map(|d| middle.angle_between(d));
    matches!((a, b), (Ok(a), Ok(b)) if a + b + 2.0 * lean <= spread - 1e-12)
}

/// [`certify_image`] on `most` pieces at the most, a unit charged before each.
fn certify_pieces(
    trim: &NurbsCurve<2>,
    surface: &Surface,
    [lo, hi]: [f64; 2],
    bound: ImageBound,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<(), ImageRefusal>, Halted> {
    // (written to accept: a NaN fails)
    let ordered = lo <= hi;
    if !ordered || !bound.tol().is_finite() {
        return Ok(Err(ImageRefusal::BadInput {
            lo,
            hi,
            tol: bound.tol(),
        }));
    }
    let polynomial = trim.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0));
    if !polynomial {
        return Ok(Err(ImageRefusal::RationalTrim));
    }
    if matches!(bound, ImageBound::Radius(_))
        && let Some(at) = corner_knot(trim, lo, hi)
    {
        return Ok(Err(ImageRefusal::CornerKnot { at }));
    }
    let owned;
    let net: &NurbsSurface<3> = if let Surface::Nurbs(n) = surface {
        n
    } else {
        owned = match exact_net(trim, surface) {
            Ok(n) => n,
            Err(e) => return Ok(Err(ImageRefusal::NoExactNet(e))),
        };
        &owned
    };
    let mut cuts = vec![lo];
    let knots = trim.knots();
    let inside = knots.partition_point(|&k| k <= lo)..knots.partition_point(|&k| k < hi);
    for &x in knots.get(inside).unwrap_or_default() {
        if cuts.last().is_some_and(|&l| x > l) {
            cuts.push(x);
        }
        if cuts.len() > most {
            return Ok(Err(ImageRefusal::TooManyPieces));
        }
    }
    cuts.push(hi);
    let mut enclosed = 0_usize;
    let mut pieces: VecDeque<(f64, f64, u32)> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| (a, b, 0))
        .collect();
    while let Some((a, b, halvings)) = pieces.pop_front() {
        enclosed += 1;
        pay(1, budget, stop)?;
        // A piece whose rounded (u, v) range runs off the surface's knots (easy near a pole
        // on the domain's boundary) is halved like one that does not clear.
        if piece_clears(trim, net, a, b, bound) == Some(true) {
            continue;
        }
        let m = 0.5 * (a + b);
        let splits = a < m && m < b;
        if halvings >= MAX_HALVINGS || !splits {
            return Ok(Err(ImageRefusal::NotCleared { lo: a, hi: b }));
        }
        // the two halves would be enclosed too
        if enclosed + pieces.len() + 2 > most {
            return Ok(Err(ImageRefusal::TooManyPieces));
        }
        pieces.push_back((a, m, halvings + 1));
        pieces.push_back((m, b, halvings + 1));
    }
    Ok(Ok(()))
}

/// Certifies that the image on `surface` of the uv trim `trim` has, over the zero-speed
/// stretch of length `stretch` at its end `end` (0: the start, 1: the end of its domain), a
/// radius of curvature of at least half the growth line the stretch stands for,
/// `r >= (radius_tol / stretch) |t - t_end| / 2`, at each piece's near edge, except within
/// a sliver at the end whose extent is certified at the trim's rounding (the pin's
/// `stretch_clears_on_surface`, the zero-speed half of #23062).
///
/// **The sliver.** It runs from the end out to `cut`, the largest of
/// - `ulp(t_end)` and `stretch 2^-52`: nearer the end the pieces would round onto the end;
/// - the parameter length over which the trim covers a (u, v) length of `L / 4`,
///   `L = 1024 ε |P|_max` ([`STRETCH_SLIVER_ULPS`]), to second order
///   (`|c'| t + |c''| t^2 / 2 = L / 4` at the end): a piece whose image is that short
///   cannot clear, the enclosure's coefficients carrying widths of a few `ε |P|`;
///
/// capped at the first knot from the end, so that the sliver is one polynomial piece. Its
/// (u, v) diameter, bounded from all of its power coefficients in rounded intervals, must be
/// at most `L`, and its 3-D diameter, that times a bound on the surface's Jacobian over its
/// (u, v) box, at most [`SLIVER_3D_ULPS`] `ε` times the larger of the net's largest
/// coordinate and the Jacobian bound times the trim's largest control point. Within the
/// sliver the radius vanishes with the speed and no positive tolerance clears it; that an
/// image at the image of the trim's own rounding holds no corner the trim could represent
/// is ARGUED, as at the pin.
///
/// **The pieces.** From `cut` out, the stretch is cut into the dyadic pieces from
/// `stretch 2^-(j+1)` to `stretch 2^-j` from the end, the last one's near edge at `cut` (at
/// most [`STRETCH_PIECES`]). Each must clear [`certify_image`] with
/// [`ImageBound::Radius`] of half the growth line's value at its near edge. This half-line
/// is the pin's proposed DEFINITION of the defect inside a zero-speed stretch: a genuine
/// zero-speed end has its radius on the line to first order, so the full line would leave
/// it no margin at the near edges.
///
/// # Errors
///
/// [`ImageRefusal::BadInput`] for an end other than 0 or 1, a stretch that is not finite
/// and positive, or a sliver or knot cap that is not finite and positive;
/// [`ImageRefusal::RationalTrim`]; [`ImageRefusal::NoExactNet`];
/// [`ImageRefusal::SliverNotWithin`]; and the first piece's refusal by [`certify_image`].
pub fn certify_stretch(
    trim: &NurbsCurve<2>,
    surface: &Surface,
    end: usize,
    stretch: f64,
    radius_tol: f64,
) -> Result<(), ImageRefusal> {
    let domain = trim.domain();
    let start = end == 0;
    let t_end = if start { domain.min() } else { domain.max() };
    let bad = ImageRefusal::BadInput {
        lo: domain.min(),
        hi: domain.max(),
        tol: radius_tol,
    };
    if end > 1 {
        return Err(bad);
    }
    let polynomial = trim.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0));
    if !polynomial {
        return Err(ImageRefusal::RationalTrim);
    }
    // The spacing of doubles above |t_end|.
    let mag = t_end.abs();
    let ulp = f64::from_bits(mag.to_bits().saturating_add(1)) - mag;
    let p_max = trim
        .points()
        .iter()
        .fold(0.0_f64, |m, p| m.max((p[0] * p[0] + p[1] * p[1]).sqrt()));
    let side = if start {
        Approach::Above
    } else {
        Approach::Below
    };
    let len = |d: [f64; 2]| (d[0] * d[0] + d[1] * d[1]).sqrt();
    let (speed, accel) = trim
        .derivs::<3>(t_end, side)
        .map_or((f64::NAN, f64::NAN), |[_, d1, d2]| (len(d1), len(d2)));
    // The first knot from the end inside the domain (the domain's other end if none).
    let knots = trim.knots();
    let knot = if start {
        knots
            .iter()
            .copied()
            .find(|&x| x > t_end && x < domain.max())
            .unwrap_or_else(|| domain.max())
    } else {
        knots
            .iter()
            .rev()
            .copied()
            .find(|&x| x < t_end && x > domain.min())
            .unwrap_or_else(|| domain.min())
    };
    let cap = (knot - t_end).abs();
    // The positive root of `|c''| t^2 / 2 + |c'| t = L / 4`, in the form that does not
    // cancel.
    let length = STRETCH_SLIVER_ULPS * f64::EPSILON * p_max;
    let quarter = 0.25 * length;
    let sliver = 2.0 * quarter / (speed + (speed * speed + 2.0 * accel * quarter).sqrt());
    let floor = (0..STRETCH_PIECES).fold(stretch, |x, _| 0.5 * x);
    let wanted = ulp.max(floor).max(sliver);
    // (written to accept: a NaN or infinite stretch, end, sliver or knot certifies nothing)
    let finite = stretch > 0.0
        && stretch.is_finite()
        && ulp.is_finite()
        && sliver.is_finite()
        && wanted.is_finite()
        && cap > 0.0
        && cap.is_finite()
        && radius_tol.is_finite();
    if !finite {
        return Err(bad);
    }
    let capped = wanted >= cap;
    let cut = if capped { cap } else { wanted };
    // The sliver's inner edge: the knot itself where the cap binds.
    let edge = match (capped, start) {
        (true, _) => knot,
        (false, true) => t_end + cut,
        (false, false) => t_end - cut,
    };
    let (slo, shi) = if start { (t_end, edge) } else { (edge, t_end) };
    let owned;
    let net: &NurbsSurface<3> = if let Surface::Nurbs(n) = surface {
        n
    } else {
        owned = exact_net(trim, surface).map_err(ImageRefusal::NoExactNet)?;
        &owned
    };
    if !sliver_within(trim, net, slo, shi, length) {
        return Err(ImageRefusal::SliverNotWithin { lo: slo, hi: shi });
    }
    let mut far = stretch;
    for _ in 0..STRETCH_PIECES {
        if far <= cut {
            break;
        }
        let dyadic = 0.5 * far;
        let last = dyadic <= cut;
        let near = if last { cut } else { dyadic };
        let along = |x: f64| if start { t_end + x } else { t_end - x };
        let near_t = if last { edge } else { along(near) };
        let far_t = along(far);
        let (lo, hi) = if start {
            (near_t, far_t)
        } else {
            (far_t, near_t)
        };
        let tol = radius_tol * (near / stretch) * 0.5;
        certify_image(trim, surface, lo, hi, ImageBound::Radius(tol))?;
        if last {
            break;
        }
        far = dyadic;
    }
    Ok(())
}

/// Whether the piece `[lo, hi]` of the polynomial trim (inside one of its knot spans) has a
/// (u, v) diameter of at most `length` and an image on `net` of at most [`SLIVER_3D_ULPS`]
/// `ε` times the larger of the net's largest coordinate and the Jacobian bound times the
/// trim's largest control point (the pin's `sliver_within`). The (u, v) diameter is twice
/// the length of the power coefficients' magnitudes past the constant term, `h^j |C^(j)| /
/// j!` at the middle, in rounded intervals; the image is that times [`jacobian_over`] the
/// piece's (u, v) range. `false` for a piece that crosses a knot or is not ordered, and a
/// bound that is not finite.
fn sliver_within(
    trim: &NurbsCurve<2>,
    net: &NurbsSurface<3>,
    lo: f64,
    hi: f64,
    length: f64,
) -> bool {
    // (written to accept: a NaN fails)
    let ordered = lo <= hi;
    if !ordered || !length.is_finite() {
        return false;
    }
    let m = 0.5 * (lo + hi);
    let gap = if hi - m > m - lo { hi - m } else { m - lo };
    let h = Ivl::from(round_up(gap));
    let Ok(span_t) = trim.knot_vector().span(m, Approach::Above) else {
        return false;
    };
    let knots = trim.knots();
    let (Some(&k0), Some(&k1)) = (knots.get(span_t), knots.get(span_t + 1)) else {
        return false;
    };
    let inside = k0 <= lo && hi <= k1;
    if !inside {
        return false;
    }
    let d = trim_derivs(trim, m, Approach::Above);
    let Some((d0, rest)) = d.split_first() else {
        return false;
    };
    let (mut ru, mut rv) = (Ivl::from(0.0), Ivl::from(0.0));
    let mut scale = Ivl::from(1.0);
    for (j, dj) in rest.iter().enumerate() {
        scale = scale * h / Ivl::from((j + 1) as f64);
        ru = ru + Ivl::from((dj[0] * scale).mag());
        rv = rv + Ivl::from((dj[1] * scale).mag());
    }
    let diameter = Ivl::from(2.0) * (ru * ru + rv * rv).sqrt();
    let short = diameter.hi.is_finite() && diameter.hi <= length;
    if !short {
        return false;
    }
    let taylor = (
        Ivl::checked((d0[0] - ru).lo, (d0[0] + ru).hi),
        Ivl::checked((d0[1] - rv).lo, (d0[1] + rv).hi),
    );
    let Some((ur, vr)) = piece_range(trim, span_t, taylor) else {
        return false;
    };
    let Some(jacobian) = jacobian_over(net, ur, vr) else {
        return false;
    };
    // The net's points are stored Euclidean: read exactly.
    let net_max = net
        .points()
        .points()
        .iter()
        .flat_map(|p| p.iter().map(|x| x.abs()))
        .fold(0.0_f64, f64::max);
    let trim_max = trim.points().iter().fold(0.0_f64, |acc, p| {
        let (x, y) = (Ivl::from(p[0]), Ivl::from(p[1]));
        acc.max((x * x + y * y).sqrt().hi)
    });
    let image = (diameter * Ivl::from(jacobian)).hi;
    let carried = (Ivl::from(jacobian) * Ivl::from(trim_max)).lo;
    let allowed = (Ivl::from(SLIVER_3D_ULPS * f64::EPSILON) * Ivl::from(net_max.max(carried))).lo;
    image.is_finite() && image <= allowed
}

/// An upper bound on the surface's Jacobian norm `sqrt(|S_u|^2 + |S_v|^2)` over the (u, v)
/// box `ur x vr`, on every polynomial piece of `net` the box meets on any turn ([`pieces_met`], at
/// most [`MAX_PATCHES`]), the box clamped to each piece's spans
/// ([`NurbsSurface::partials_over_piece`], the pin's basis sums and quotient rule). `None`
/// where the box leaves the knots, a weight's enclosure is not positive, or the bound is not
/// finite (the pin's `jacobian_over`).
fn jacobian_over(net: &NurbsSurface<3>, ur: Ivl, vr: Ivl) -> Option<f64> {
    let us = pieces_met(net, ParamAxis::U, ur)?;
    let vs = pieces_met(net, ParamAxis::V, vr)?;
    if us.len() * vs.len() > MAX_PATCHES {
        return None;
    }
    let clamp = |x: Ivl, axis: ParamAxis, k: usize| {
        let knots = net.knots(axis);
        let (a, b) = (*knots.get(k)?, *knots.get(k + 1)?);
        let (lo, hi) = (x.lo.max(a), x.hi.min(b));
        (lo <= hi).then_some(Ivl::new(lo, hi))
    };
    let sq = |d: [Ivl; 3]| d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let mut worst = 0.0_f64;
    for &(ku, du) in &us {
        for &(kv, dv) in &vs {
            let uv = [
                clamp(ur - du, ParamAxis::U, ku)?,
                clamp(vr - dv, ParamAxis::V, kv)?,
            ];
            let jet = net
                .partials_over_piece::<1>([ku, kv], uv, About::Origin)
                .ok()?;
            let norm = (sq(jet.get(1, 0)?) + sq(jet.get(0, 1)?)).sqrt().hi;
            if !norm.is_finite() {
                return None;
            }
            worst = worst.max(norm);
        }
    }
    Some(worst)
}

/// The exact NURBS image of a surface that is not one, over the trim's control box (every
/// point of the trim lies in it), each direction one point wide widened to a box inside a
/// bounded domain.
fn exact_net(trim: &NurbsCurve<2>, surface: &Surface) -> Result<NurbsSurface<3>, SurfaceError> {
    // The control box, one (lo, hi) per direction.
    let mut range = [(f64::INFINITY, f64::NEG_INFINITY); 2];
    for p in trim.points() {
        for (r, &x) in range.iter_mut().zip(p) {
            *r = (r.0.min(x), r.1.max(x));
        }
    }
    let domain = surface.domain();
    for (r, d) in range.iter_mut().zip([domain.u, domain.v]) {
        if r.0 == r.1 {
            let w = 1e-6 * r.0.abs().max(1.0);
            let (mut a, mut b) = (r.0 - w, r.1 + w);
            if let scx_num::domain::ParamDomain::Bounded(x) = d {
                (a, b) = (a.max(x.min()), b.min(x.max()));
            }
            *r = (a, b);
        }
    }
    let [(u0, u1), (v0, v1)] = range;
    let over = Extent2d::from_bounds(u0, v0, u1, v1).ok_or(SurfaceError::EmptyExtent {
        axis: ParamAxis::U,
        at: u0,
    })?;
    surface.to_nurbs(&over)
}

/// The first knot of `trim` strictly inside its domain and within `[lo, hi]` (ends
/// included) where it may turn a corner: of multiplicity equal to its degree (C0; a
/// [`NurbsCurve`] has none above it) with left and right tangents not parallel to rounding.
/// The tangents on both sides are enclosed in rounded intervals. They are parallel to
/// rounding where the cross product's enclosure is at most [`PARALLEL_ULPS`] `ε` times the
/// product of their lengths plus twice each enclosure's half-width times the other's length
/// (the rounding of the derivatives' sums), and the dot product's is positive: a G1 join is
/// not a corner. That a turn below that is rounding, not a corner, is ARGUED, as at the
/// pin. A side whose tangent can vanish is a corner.
fn corner_knot(trim: &NurbsCurve<2>, lo: f64, hi: f64) -> Option<f64> {
    let p = trim.degree();
    let (first, last) = (trim.domain().min(), trim.domain().max());
    trim.knot_vector()
        .breakpoints()
        .filter(|&(x, mult)| x > first && x < last && x >= lo && x <= hi && mult >= p)
        .map(|(x, _)| x)
        .find(|&x| {
            let tangent = |side| trim.jet_over::<Ivl, 1>(Ivl::from(x), side).1[0];
            let (a, b) = (tangent(Approach::Below), tangent(Approach::Above));
            let cross = a[0] * b[1] - a[1] * b[0];
            let dot = a[0] * b[0] + a[1] * b[1];
            let len = |v: [Ivl; 2]| (v[0] * v[0] + v[1] * v[1]).sqrt();
            // The enclosures' own widths: the rounding of the derivatives' sums.
            let width = |v: [Ivl; 2]| {
                let half = |x: Ivl| Ivl::from(0.5) * (Ivl::from(x.hi) - Ivl::from(x.lo));
                (half(v[0]) * half(v[0]) + half(v[1]) * half(v[1])).sqrt()
            };
            let (la, lb) = (len(a), len(b));
            let rounding = (Ivl::from(PARALLEL_ULPS * f64::EPSILON) * la * lb
                + Ivl::from(2.0) * (width(a) * lb + la * width(b)))
            .hi;
            let parallel = cross.mag() <= rounding && dot.lo > 0.0;
            !parallel
        })
}

/// The derivatives `C^(j)(m)`, `j <= p`, on the span `side` picks at `m`, in intervals.
fn trim_derivs(trim: &NurbsCurve<2>, m: f64, side: Approach) -> Vec<[Ivl; 2]> {
    fn take<const K: usize>(trim: &NurbsCurve<2>, m: f64, side: Approach) -> Vec<[Ivl; 2]> {
        let (c, d) = trim.jet_over::<Ivl, K>(Ivl::from(m), side);
        let p = trim.degree();
        core::iter::once(c).chain(d).take(p + 1).collect()
    }
    match trim.degree() {
        0..=3 => take::<3>(trim, m, side),
        4..=7 => take::<7>(trim, m, side),
        _ => take::<MAX_ORDER>(trim, m, side),
    }
}

/// One piece `[a, b]` of the trim (inside one of its knot spans): `Some(true)` where the
/// bound clears its tolerance on every surface piece the trim's points can lie on,
/// `Some(false)` where it does not (or the piece meets too many surface pieces), `None`
/// where the piece's parameter range runs off the surface's knots.
fn piece_clears(
    trim: &NurbsCurve<2>,
    net: &NurbsSurface<3>,
    a: f64,
    b: f64,
    bound: ImageBound,
) -> Option<bool> {
    let m = 0.5 * (a + b);
    let gap = if b - m > m - a { b - m } else { m - a };
    let h = Ivl::from(round_up(gap));
    // Between ends an ulp or two apart the middle rounds onto one of them, which may be a knot:
    // the piece's own span is the one on its side of it.
    let side = if m < b {
        Approach::Above
    } else {
        Approach::Below
    };
    let Ok(span_t) = trim.knot_vector().span(m, side) else {
        return Some(false);
    };
    let d = trim_derivs(trim, m, side);
    // The trim's power coefficients in s: D_j h^j / j!.
    let (mut cu, mut cv) = (Poly::new(), Poly::new());
    let mut scale = Ivl::from(1.0);
    for (j, dj) in d.iter().enumerate() {
        if j > 0 {
            scale = scale * h / Ivl::from(j as f64);
        }
        cu.push(dj[0] * scale);
        cv.push(dj[1] * scale);
    }
    let Some((ur, vr)) = piece_range(trim, span_t, (range(&cu), range(&cv))) else {
        return Some(false);
    };
    let us = pieces_met(net, ParamAxis::U, ur)?;
    let vs = pieces_met(net, ParamAxis::V, vr)?;
    if us.len() * vs.len() > MAX_PATCHES {
        return Some(false);
    }
    // the trim moved by whole periods alone: the same points
    let moved = |c: &Poly, by: Ivl| {
        let mut c = c.clone();
        if let Some(c0) = c.first_mut() {
            *c0 = *c0 - by;
        }
        c
    };
    for &(ku, du) in &us {
        for &(kv, dv) in &vs {
            let (cu, cv) = (moved(&cu, du), moved(&cv, dv));
            if !patch_clears(net, [ku, kv], [&cu, &cv], [ur - du, vr - dv], bound, h) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The (u, v) range of a piece of the polynomial trim inside its knot span `k`: what
/// `taylor` (the ranges of the piece's power coefficients) and the range of the span's
/// control points `k - p ..= k` share. Both hold every point of the piece, so what they
/// share does; the control points' range is exact. `None` where the span has no control
/// points or the two share nothing.
fn piece_range(trim: &NurbsCurve<2>, k: usize, taylor: (Ivl, Ivl)) -> Option<(Ivl, Ivl)> {
    let points = trim.points().get(k.checked_sub(trim.degree())?..=k)?;
    let (first, rest) = points.split_first()?;
    let (hu, hv) = rest
        .iter()
        .fold((Ivl::from(first[0]), Ivl::from(first[1])), |(u, v), q| {
            (u.hull(Ivl::from(q[0])), v.hull(Ivl::from(q[1])))
        });
    // Both hold the piece, so they overlap (written to accept: a pair that does not is no
    // range).
    let shared = |a: Ivl, b: Ivl| {
        let lo = if b.lo > a.lo { b.lo } else { a.lo };
        let hi = if b.hi < a.hi { b.hi } else { a.hi };
        (lo <= hi).then_some(Ivl::new(lo, hi))
    };
    Some((shared(taylor.0, hu)?, shared(taylor.1, hv)?))
}

/// The polynomial pieces of `net` along `axis` that `x` meets, each with the whole periods from the
/// net's own turn to the one it is met on ([`spans_met`], 0 where the net does not repeat): a range
/// that holds the seam meets the last piece of one turn and the first of the next, and so does one
/// so near the seam that the turn it lies on is rounding: which of the two a reader of the net takes
/// there is rounding too. A range within the net's own domain is read there alone. `None` as
/// [`spans_met`], where `x` may meet more than three turns, and past [`FARTHEST_TURN`].
fn pieces_met(net: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> Option<Vec<(usize, Ivl)>> {
    let vector = net.knot_vector(axis);
    let met = |x: Ivl| spans_met(net.knots(axis), vector.degree(), x);
    let Some(p) = net.period(axis) else {
        return Some(met(x)?.into_iter().map(|k| (k, Ivl::from(0.0))).collect());
    };
    let (first, last) = (vector.domain().min(), vector.domain().max());
    if first <= x.lo && x.hi <= last {
        return Some(met(x)?.into_iter().map(|k| (k, Ivl::from(0.0))).collect());
    }
    let turns = (x - Ivl::from(first)) / Ivl::from(p);
    let (from, to) = (turns.lo.floor(), turns.hi.floor());
    // (written to accept: a NaN fails)
    let told = from >= -FARTHEST_TURN && to <= FARTHEST_TURN && to - from <= 2.0;
    if !told {
        return None;
    }
    let mut out = Vec::new();
    // whole numbers within `FARTHEST_TURN`
    for j in from as i32..=to as i32 {
        let by = Ivl::from(f64::from(j)) * Ivl::from(p);
        let y = x - by;
        // the part of the range on this turn: what is past it is met on the others
        let (lo, hi) = (y.lo.max(first), y.hi.min(last));
        if lo <= hi {
            out.extend(met(Ivl::new(lo, hi))?.into_iter().map(|k| (k, by)));
        }
    }
    (!out.is_empty()).then_some(out)
}

/// The most turns off a net's own one a trim is read on: a shift by so many is exact to about 1e-13
/// of the period.
const FARTHEST_TURN: f64 = 1024.0;

/// The non-empty knot spans `k` (`U[k] < U[k+1]`, `p <= k < n`) that `x` meets; `None`
/// where `x` passes the knots' range by more than [`KNOT_RANGE_SLACK`] or is not finite.
fn spans_met(knots: &[f64], p: usize, x: Ivl) -> Option<Vec<usize>> {
    let n = knots.len().checked_sub(p + 1)?;
    let (first, last) = (*knots.get(p)?, *knots.get(n)?);
    let big = first.abs().max(last.abs()).max(1.0);
    let slack = KNOT_RANGE_SLACK * big;
    // (written to accept: a NaN end fails)
    let inside = x.lo >= first - slack && x.hi <= last + slack && x.lo <= x.hi;
    if !inside {
        return None;
    }
    let mut out = Vec::new();
    // the spans from the last that starts below the range to the last that starts in it
    let from = knots.partition_point(|&k| k < x.lo).clamp(p + 1, n) - 1;
    let to = knots.partition_point(|&k| k <= x.hi).clamp(p + 1, n);
    for k in from..to {
        // more than are asked of: the caller halves
        if out.len() > MAX_PATCHES {
            break;
        }
        let (k0, k1) = (*knots.get(k)?, *knots.get(k + 1)?);
        if k0 >= k1 {
            continue;
        }
        // The end spans hold the slack past the knots.
        let lo_ok = x.hi >= k0 || (k == p && x.hi >= first - slack);
        let hi_ok = x.lo <= k1 || (k + 1 == n && x.lo <= last + slack);
        if lo_ok && hi_ok {
            out.push(k);
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Whether the bound clears its tolerance with the surface's polynomial piece `span`
/// composed with the trim piece `[cu, cv]` (power coefficients in `s`; `[ur, vr]` their
/// ranges; `h` the piece's half-length rounded up, `t = m + h s`).
fn patch_clears(
    net: &NurbsSurface<3>,
    span: [usize; 2],
    [cu, cv]: [&Poly; 2],
    [ur, vr]: [Ivl; 2],
    bound: ImageBound,
    h: Ivl,
) -> bool {
    let clamp = |x: Ivl, axis: ParamAxis, k: usize| {
        let knots = net.knots(axis);
        match (knots.get(k), knots.get(k + 1)) {
            (Some(&a), Some(&b)) => Some(x.mid().clamp(a, b)),
            _ => None,
        }
    };
    let (Some(u0), Some(v0)) = (
        clamp(ur, ParamAxis::U, span[0]),
        clamp(vr, ParamAxis::V, span[1]),
    ) else {
        return false;
    };
    let (p, q) = (
        net.knot_vector(ParamAxis::U).degree(),
        net.knot_vector(ParamAxis::V).degree(),
    );
    // The homogeneous Taylor coefficients H^(a,b) / (a! b!) at (u0, v0), one point wide
    // each way, every order to the degree held.
    let Ok(ex) = net.expansion::<MAX_ORDER>(span, [Ivl::from(u0), Ivl::from(v0)], About::Origin)
    else {
        return false;
    };
    let mut taylor = vec![[Ivl::from(0.0); 4]; (p + 1) * (q + 1)];
    let mut fa = 1.0_f64;
    for a in 0..=p {
        if a > 0 {
            fa *= a as f64;
        }
        let mut fb = 1.0_f64;
        for b in 0..=q {
            if b > 0 {
                fb *= b as f64;
            }
            let Some(([x, y, z], w)) = ex.homogeneous(a, b) else {
                return false;
            };
            // a! and b! are exact for the degrees a surface has (below 2^53).
            let f = Ivl::from(fa) * Ivl::from(fb);
            if let Some(t) = taylor.get_mut(a * (q + 1) + b) {
                *t = [x, y, z, w].map(|c| c / f);
            }
        }
    }
    // A point near the image, to take the image about.
    let h00 = taylor.first().copied().unwrap_or([Ivl::whole(); 4]);
    let s0 = [h00[0], h00[1], h00[2]].map(|x| (x / h00[3]).mid());
    // u - u0 and v - v0 in s, and their powers.
    let powers = |c: &Poly, x0: f64, n: usize| {
        let mut base = c.clone();
        if let Some(c0) = base.first_mut() {
            *c0 = *c0 - Ivl::from(x0);
        }
        let mut out: Vec<Poly> = vec![vec![Ivl::from(1.0)]];
        for _ in 0..n {
            let next = out.last().map_or_else(Poly::new, |l| mul(l, &base));
            out.push(next);
        }
        out
    };
    let (du, dv) = (powers(cu, u0, p), powers(cv, v0, q));
    // The homogeneous image (Q about s0, W).
    let mut qs: [Poly; 3] = [Poly::new(), Poly::new(), Poly::new()];
    let mut w = Poly::new();
    for (a, pa) in du.iter().enumerate() {
        for (b, pb) in dv.iter().enumerate() {
            let Some(hab) = taylor.get(a * (q + 1) + b) else {
                return false;
            };
            let basis = mul(pa, pb);
            for ((qe, &he), &se) in qs.iter_mut().zip(hab.iter()).zip(s0.iter()) {
                add_into(qe, &basis, he - Ivl::from(se) * hab[3]);
            }
            add_into(&mut w, &basis, hab[3]);
        }
    }
    let wd = deriv(&w);
    let n: [Poly; 3] = qs.map(|qe| {
        let mut ne = mul(&deriv(&qe), &w);
        add_into(&mut ne, &mul(&qe, &wd), Ivl::from(-1.0));
        ne
    });

    // The bounds over s in [-1, 1].
    let w_lo = lower_bound(&w);
    let w_hi = upper_magnitude(&w);
    let dir = n
        .each_ref()
        .map(|c| c.first().map_or(f64::NAN, |x| x.mid()));
    let dir_len = dir
        .iter()
        .map(|&x| Ivl::from(x) * Ivl::from(x))
        .fold(Ivl::from(0.0), |s, x| s + x)
        .sqrt()
        .hi;
    let mut along = Poly::new();
    for (ne, &de) in n.iter().zip(&dir) {
        add_into(&mut along, ne, Ivl::from(de));
    }
    let n_lo = lower_bound(&along);
    let finite = [w_lo, w_hi, dir_len, n_lo].iter().all(|x| x.is_finite());
    let positive = w_lo > 0.0 && n_lo > 0.0 && dir_len > 0.0;
    if !finite || !positive {
        return false;
    }
    // g' is N by a positive factor, so its angle to n has the tangent |N x n| / N . n.
    if let ImageBound::Heading { arms, spread } = bound {
        let off = |i: usize, j: usize| {
            let (Some(ni), Some(nj), Some(&di), Some(&dj)) =
                (n.get(i), n.get(j), dir.get(i), dir.get(j))
            else {
                return Ivl::whole();
            };
            let mut c = Poly::new();
            add_into(&mut c, ni, Ivl::from(dj));
            add_into(&mut c, nj, Ivl::from(-di));
            Ivl::from(upper_magnitude(&c))
        };
        let [x, y, z] = [off(1, 2), off(2, 0), off(0, 1)];
        let lean = ((x * x + y * y + z * z).sqrt() / Ivl::from(n_lo)).hi;
        return lean.is_finite() && heads_within(Vec3::from_array(dir), lean, arms, spread);
    }
    // |g'| (in s) = |N| / W^2 >= (N . n)_lo / (|n| W_hi^2).
    let (w_lo, w_hi) = (Ivl::from(w_lo), Ivl::from(w_hi));
    let speed = Ivl::from(n_lo) / (Ivl::from(dir_len) * w_hi * w_hi);
    let speed_lo = Ivl::from(speed.lo);
    let tol = match bound {
        ImageBound::Speed(tol) => {
            // In t = m + h s: d/dt = (d/ds) / h, with h rounded up.
            let in_t = (speed_lo / h).lo;
            return in_t.is_finite() && in_t >= tol;
        }
        ImageBound::Radius(tol) => tol,
        // answered above
        ImageBound::Heading { .. } => return false,
    };
    let nd: [Poly; 3] = n.each_ref().map(|ne| deriv(ne));
    // N x N': g' x g'' = (N x N') / W^4, the tangential part cancelled in the coefficients.
    let cross_of = |i: usize, j: usize| {
        let (Some(ni), Some(nj), Some(ndi), Some(ndj)) = (n.get(i), n.get(j), nd.get(i), nd.get(j))
        else {
            return Ivl::whole();
        };
        let mut c = mul(ni, ndj);
        add_into(&mut c, &mul(nj, ndi), Ivl::from(-1.0));
        Ivl::from(upper_magnitude(&c))
    };
    let [x, y, z] = [cross_of(1, 2), cross_of(2, 0), cross_of(0, 1)];
    let cross_hi = (x * x + y * y + z * z).sqrt().hi;
    if !cross_hi.is_finite() {
        return false;
    }
    // radius = |g'|^3 / |g' x g''| >= (|N|_lo / W_hi^2)^3 / (|N x N'|_hi / W_lo^4).
    let turn = Ivl::from(cross_hi) / (w_lo * w_lo * w_lo * w_lo);
    let lhs = (speed_lo * speed_lo * speed_lo).lo;
    let rhs = (Ivl::from(tol) * Ivl::from(turn.hi)).hi;
    lhs.is_finite() && rhs.is_finite() && lhs >= rhs
}

/// The product of two polynomials.
fn mul(a: &[Ivl], b: &[Ivl]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Poly::new();
    }
    let mut out = vec![Ivl::from(0.0); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (o, &y) in out.iter_mut().skip(i).zip(b) {
            *o = *o + x * y;
        }
    }
    out
}

/// `acc += c p`.
fn add_into(acc: &mut Poly, p: &[Ivl], c: Ivl) {
    if acc.len() < p.len() {
        acc.resize(p.len(), Ivl::from(0.0));
    }
    for (o, &x) in acc.iter_mut().zip(p) {
        *o = *o + c * x;
    }
}

/// The derivative in `s`.
fn deriv(p: &[Ivl]) -> Poly {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(j, &x)| x * Ivl::from(j as f64))
        .collect()
}

/// The values over `s` in `[-1, 1]`: the constant term widened by the other terms'
/// magnitudes.
fn range(p: &[Ivl]) -> Ivl {
    let rest = p
        .iter()
        .skip(1)
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()));
    let c0 = p.first().copied().unwrap_or_else(|| Ivl::from(0.0));
    Ivl::checked((c0 - rest).lo, (c0 + rest).hi)
}

/// A lower bound of the values over `s` in `[-1, 1]` (NaN where not finite).
fn lower_bound(p: &[Ivl]) -> f64 {
    range(p).lo
}

/// An upper bound of the magnitudes over `s` in `[-1, 1]`.
fn upper_magnitude(p: &[Ivl]) -> f64 {
    p.iter()
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()))
        .hi
}

#[cfg(test)]
mod tests;
