// Written for solidcorex (docs/research/78-step8-idiom-prep.md §2.5, LO1). Apache-2.0.
//! A surface over a wider face domain, exactly: [`extend`].
//!
//! - A plane, cylinder, cone, sphere or torus is unbounded (or closed) already: its face
//!   domain widens and the surface is itself. The ask is checked against the kind's domain:
//!   past a sphere's pole or a cone's apex, or more than a period around, it is refused.
//! - A NURBS surface is continued past each end the ask reaches beyond by its end spans'
//!   own polynomial pieces ([`NurbsSurface::extended`]): the same surface, not a fit. Its
//!   net on the old domain is kept bit for bit where the end knots are clamped, and each
//!   continued end is a [`Joint`]. A direction it repeats along has no end to continue: any
//!   ask there is met by whole periods.
//! - A procedural surface carries its definition: an extrusion's or revolution's generator
//!   (a line widened, a conic out to the whole quarter arcs that cover the ask, a NURBS
//!   generator continued as above) and an extrusion's `v`; a sweep's turn, a screw's by
//!   stations past its ends, a path's by its end legs run on (row PF5521). A surface carried
//!   through a volume map has no exact continuation yet and is named
//!   ([`SurfaceError::NotExtendable`]).
//!
//! Continuity across a joint is reported, never requested: a continued piece is the end
//! span's polynomial, so the joint's knot of multiplicity equal to the degree is the
//! representation's, not a crease ([`Continuity::SamePiece`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Surface::extended_by_distance` (`surface/extend.rs`), Natural mode on the NURB at its form's end | [`extend_by_distance`]: the pin's solve (module `mirror`) on [`scx_nurbs_surface::SideRows::grown`]'s Natural continuation (PF1866); off the form's end (the pin refuses it), the continued middle iso curve's arc length, then [`extend`] to that box |
//! | its Tangent, Curvature and Ruled modes (a requested continuity, the boundary piece mirrored or a ruled span) | [`scx_nurbs_surface::SideRows::grown`] on the NURB, one side by a parameter step, with the pin's rounding bound, by the same solve |
//! | `extended_sides` (`surface/extend.rs`) on an analytic kind's NURB | the analytic kind itself, its face domain widened |
//! | `extended_sides` (`surface/extend/sides.rs`, `extended_in_turn`) on a B-spline | [`extend_sides`]: [`extend_by_distance_at`] side by side |
//! | `extended_by_margin`, `shortest_across` (`offset_executive/reach.rs`) | [`extend_by_margin`]: a face's box grown by a length, asked again where the rows narrow (rows `PT80`, `PT80c`) |

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;
use scx_nurbs::arc_length::AtLength;
use scx_nurbs_surface::closure::ends_within;
use scx_nurbs_surface::{Boundary, NurbsSurface, NurbsSurfaceError, ParamAxis};

use crate::procedural::{Definition, Offset, Procedural};
use crate::{Result, Surface, SurfaceError};

mod across;
mod hold;
mod mirror;
mod offset_across;
mod sides;
mod turn;
mod uniform;

pub use across::{Carried, CarryError, NotCarried, carry_across};
pub use hold::{Held, HoldError, Ray, extend_as_itself, extend_to_hold};
pub use offset_across::{AcrossOffset, extend_offset_across};
pub use sides::{ExtendedSides, SideGrown, extend_sides, extend_sides_over, extend_sides_over_by};
pub use turn::{
    extend_short_of_itself, extend_turned_arc, offset_short_of_crossing, ruled_short_of_crossing,
    turned_arc_along_meridian,
};
pub use uniform::distance_is_uniform;

/// A surface over a wider domain ([`extend`]): the surface and where continued pieces meet
/// the old ones.
#[derive(Debug, Clone, PartialEq)]
pub struct Extended {
    /// The surface: the same parameters, over a domain that covers the ask.
    pub surface: Surface,
    /// Where a continued piece meets the old surface: one per continued end of a NURBS
    /// surface or NURBS generator, none for an analytic kind.
    pub joints: Vec<Joint>,
}

/// Where a continued piece meets the old surface: the iso line `axis = at`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// The direction continued.
    pub axis: ParamAxis,
    /// The old end of the domain in that direction.
    pub at: f64,
    /// How the surface continues across it.
    pub continuity: Continuity,
}

/// How a surface continues across a [`Joint`], as built (reported, not requested).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Continuity {
    /// The piece past the joint is the end piece's own polynomial (rational: on the
    /// homogeneous points): smooth to every order, a knot of the representation only.
    SamePiece,
    /// Tangent continuous: the homogeneous surface is C1 across the joint (a mirror of the
    /// boundary piece, or a ruled span along the side's end tangent).
    Tangent,
    /// Curvature continuous: the homogeneous surface is C2 across the joint (the mirror with
    /// its second row from the C2 condition).
    Curvature,
}

/// Whether `surface` is a revolution or an extrusion along a NURBS generator, which [`extend`]
/// continues by the generator's end spans' own polynomial pieces. An angle's quarter arcs state
/// such a wall's rows on its own domain and not past an end on a break, where the turn takes up the
/// next arc's formula and the piece runs on by its own.
#[must_use]
pub fn swept_along_net(surface: &Surface) -> bool {
    let generator = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => r.generator(),
            Definition::Extrusion(e) => e.generator(),
            _ => return false,
        },
        _ => return false,
    };
    matches!(generator, crate::Generator::Nurbs(_))
}

/// Whether `e` lies in `d`: inside its ends, and no longer than its period.
pub(crate) fn within(d: ParamDomain, e: Extent1d) -> bool {
    match d {
        ParamDomain::Bounded(b) => b.min() <= e.min() && e.max() <= b.max(),
        ParamDomain::AtLeast { from, .. } => from <= e.min(),
        ParamDomain::AtMost { to, .. } => e.max() <= to,
        ParamDomain::Periodic { period, .. } => e.max() - e.min() <= period,
        ParamDomain::Unbounded => true,
    }
}

/// `surface` over a domain that covers `to`, on the same parameters (module docs): an
/// analytic kind is itself, a NURBS surface continued by its end pieces, a procedural one
/// by its definition. The surface on the old domain is unchanged; where `to` lies inside
/// the domain the surface comes back as it is (the same `Arc`), with no joints.
///
/// # Errors
///
/// `Refused`: [`SurfaceError::EmptyExtent`] for a `to` that is a single value in a
/// direction; [`SurfaceError::OutsideDomain`] past a sphere's pole or a cone's apex, or for
/// more than a period of a periodic direction (more than a turn of a conic generator);
/// [`SurfaceError::Nurbs`] where a continuation is refused (a rational one whose new weight
/// is not positive: its denominator may vanish past the domain) or overflows, or where a
/// surface that repeats the other way no longer closes past its end.
/// `Unsupported`: [`SurfaceError::NotExtendable`] past a surface carried through a volume
/// map. [`SurfaceError::Procedural`] where an extended definition's net cannot be built, or
/// past a path sweep's ends where its law does not carry on.
pub fn extend(surface: &Surface, to: Extent2d) -> Result<Extended> {
    extend_paid(surface, to, &mut Budget::unlimited(), &Stop::new())
}

/// [`extend`] on the caller's budget and stop: a blend run on along its spine is a net marched
/// and certified over what it adds, a unit a span asked. The other kinds charge nothing.
///
/// # Errors
///
/// Those of [`extend`]; [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`].
pub fn extend_paid(
    surface: &Surface,
    to: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extended> {
    let sides = [
        (ParamAxis::U, to.x_interval()),
        (ParamAxis::V, to.y_interval()),
    ];
    for (axis, e) in sides {
        if e.min() == e.max() {
            return Err(SurfaceError::EmptyExtent { axis, at: e.min() });
        }
    }
    let same = |surface: Surface| Extended {
        surface,
        joints: Vec::new(),
    };
    let joints = |at: Vec<(ParamAxis, f64)>| {
        at.into_iter()
            .map(|(axis, at)| Joint {
                axis,
                at,
                continuity: Continuity::SamePiece,
            })
            .collect()
    };
    match surface {
        Surface::Nurbs(n) => {
            let d = n.domain();
            let mut at = Vec::new();
            let mut asked = [d.x_interval(), d.y_interval()];
            let mut round = Vec::new();
            for ((axis, e), have) in sides.into_iter().zip(&mut asked) {
                if n.period(axis).is_some() {
                    round.push(axis);
                    continue;
                }
                if e.min() < have.min() {
                    at.push((axis, have.min()));
                }
                if e.max() > have.max() {
                    at.push((axis, have.max()));
                }
                *have = e;
            }
            if at.is_empty() {
                return Ok(same(surface.clone()));
            }
            let [u, v] = asked;
            let mut s = n
                .extended(Extent2d::from_intervals(u, v))
                .map_err(SurfaceError::Nurbs)?;
            // The two edges are continued alike; whether they still meet is proved again.
            for axis in round {
                s = s.with_period(axis).map_err(SurfaceError::Nurbs)?;
            }
            Ok(Extended {
                surface: Surface::Nurbs(Arc::new(s)),
                joints: joints(at),
            })
        }
        Surface::Procedural(p) => match p.extended_paid(to, budget, stop)? {
            None => Ok(same(surface.clone())),
            Some((s, at)) => Ok(Extended {
                surface: Surface::Procedural(Arc::new(s)),
                joints: joints(at),
            }),
        },
        _ => {
            let d = surface.domain();
            for ((axis, e), dom) in sides.into_iter().zip([d.u, d.v]) {
                if !within(dom, e) {
                    return Err(SurfaceError::OutsideDomain {
                        axis,
                        min: e.min(),
                        max: e.max(),
                    });
                }
            }
            Ok(same(surface.clone()))
        }
    }
}

/// A certified bound on how far [`extend`] of `surface` to `to` is from the surface's exact
/// continuation ([`NurbsSurface::extended_within`], row PF6348): two continuations of one
/// surface are within the sum of their bounds of each other. 0 where nothing is continued and
/// for an analytic kind, its own continuation; `None` for a procedural surface, whose
/// continued definition carries no bound, and where the net has none.
///
/// [`NurbsSurface::extended_within`]: scx_nurbs_surface::NurbsSurface::extended_within
// perf: the continuation built again for its bound, once per ask past a net's domain
#[must_use]
pub fn extended_within(surface: &Surface, to: Extent2d) -> Option<f64> {
    within_of(surface, to, |n, to| n.extended_within(to).ok()?.1)
}

/// [`extend_ruling`]'s bound over the box `used` alone
/// ([`NurbsSurface::extended_ruled_within_over`], row PF9615): what a curve in that box is off by.
///
/// [`NurbsSurface::extended_ruled_within_over`]: scx_nurbs_surface::NurbsSurface::extended_ruled_within_over
// perf: up to three continuations built for the bound, once per ask past a net's domain
#[must_use]
pub fn extend_ruling_within_over(surface: &Surface, to: Extent2d, used: Extent2d) -> Option<f64> {
    within_of(surface, to, |n, to| {
        n.extended_ruled_within_over(to, used).ok()?
    })
}

/// `net`'s bound of a NURBS surface over `to`, a direction it repeats along not continued; 0 for
/// an analytic kind and `None` for a procedural surface.
fn within_of(
    surface: &Surface,
    to: Extent2d,
    net: impl FnOnce(&NurbsSurface<3>, Extent2d) -> Option<f64>,
) -> Option<f64> {
    let n = match surface {
        Surface::Nurbs(n) => n,
        Surface::Procedural(_) => return None,
        _ => return Some(0.0),
    };
    // a direction the surface repeats along is not continued, as in `extend`
    let d = n.domain();
    let ask = |axis, have: Extent1d, e: Extent1d| if n.period(axis).is_some() { have } else { e };
    let to = Extent2d::from_intervals(
        ask(ParamAxis::U, d.x_interval(), to.x_interval()),
        ask(ParamAxis::V, d.y_interval(), to.y_interval()),
    );
    net(n, to)
}

/// [`extend`], but a NURBS surface with a ruled direction (degree 1, two lines across) is
/// continued along it as itself, each ruling one segment over the grown span
/// ([`NurbsSurface::extended_ruled_within`]), so no knot is left at its old end. With it, a
/// certified bound on how far it is from the surface's exact continuation, on the old domain
/// too: there [`extend`] keeps the surface bit for bit, and this one is within rounding of it.
/// For any other surface, [`extend`] and [`extended_within`].
///
/// A solve that splits at knots reads the line at an old end as a piece's edge, though the
/// surface has nothing there; one on this continuation does not (row `PF7972`).
///
/// # Errors
///
/// Those of [`extend`].
///
/// [`NurbsSurface::extended_ruled_within`]: scx_nurbs_surface::NurbsSurface::extended_ruled_within
pub fn extend_ruling(surface: &Surface, to: Extent2d) -> Result<(Surface, Option<f64>)> {
    let ruled = match surface {
        Surface::Nurbs(n) if n.ruling_pairs().is_some() => n,
        _ => return Ok((extend(surface, to)?.surface, extended_within(surface, to))),
    };
    // a direction the surface repeats along is not continued, as in `extend`
    let d = ruled.domain();
    let round = [ParamAxis::U, ParamAxis::V].map(|axis| ruled.period(axis).is_some());
    let ask = |round: bool, have: Extent1d, to: Extent1d| if round { have } else { to };
    let to = Extent2d::from_intervals(
        ask(round[0], d.x_interval(), to.x_interval()),
        ask(round[1], d.y_interval(), to.y_interval()),
    );
    if to.is_contained_by(&d, 0.0) {
        return Ok((surface.clone(), Some(0.0)));
    }
    let (mut s, within) = ruled
        .extended_ruled_within(to)
        .map_err(SurfaceError::Nurbs)?;
    for (axis, round) in [ParamAxis::U, ParamAxis::V].into_iter().zip(round) {
        if round && s.period(axis).is_none() {
            s = s.with_period(axis).map_err(SurfaceError::Nurbs)?;
        }
    }
    Ok((Surface::Nurbs(Arc::new(s)), within))
}

/// The stations an edge is read at when an extension margin is sized (the pin's
/// `EDGE_SAMPLES` intervals: `scx_local`'s local reach, `scx_offset`'s face reach).
pub const MARGIN_STATIONS: u32 = 8;

/// The basis of the extension margins scx reads at stations where the pin bounds them:
/// `scx_local`'s local reach round a replacement, read at [`MARGIN_STATIONS`] stations per
/// edge and at the vertices (the pin bounds it over each edge piece and corner,
/// `local_extension_reach`, `corner`). It sizes the continuation only; a short margin is the gap refusal,
/// never a wrong body. (`scx_offset`'s face reach is read at stations as the pin reads it,
/// `extension_reach`: no proof is owed there.)
pub const MARGIN_BASIS: Basis = Basis::Sampled {
    owed: Owed::ReachSampled,
};

/// The angle within which two faces, or two edges at a corner, are taken as tangent when an
/// extension margin is sized (they add no reach): the pin's executive default, two degrees.
pub const MARGIN_ANGLE: f64 = 2.0 * core::f64::consts::PI / 180.0;

/// An estimate, from below, of the least distance from each side of `fb` to the same side of
/// `to` on the continued NURBS surface `s`, over the side's stations on `fb` (the pin's
/// `shortest_across`, `offset_executive/reach.rs`): `None` where `s` is no NURBS surface
/// (the pin asks again only for a B-spline), no side moved, a side's two rows differ in
/// weights or knots, or the estimate is not positive.
///
/// **What it is read on.** Each row is the iso curve at the side ([`NurbsSurface::iso`]), cut to
/// the other direction's range of `fb` ([`scx_nurbs::NurbsCurve::trimmed`]). [`stored_step`] is a
/// lower bound for the two rows *as stored*. It is none for the surface: the two cuts round
/// each row by its own size, not by the step's, so on a net far from the origin the estimate can
/// be more than the true distance by a few roundings of the net's largest control point (`1e-8`
/// for a step of 1 at `1.3e8`).
///
/// **What it may be used for.** The size of a second ask, nothing else: a continuation a little
/// short or long is the same surface over another box, and callers certify what they build over the box
/// they get and refuse an edge that runs past it. Whoever needs a proof that a margin is reached
/// must carry the net's own errors through the cuts.
///
/// Past the box's corners the rows go on narrowing; the margin's one offset past the reach stands
/// for them, as in the pin.
///
/// [`NurbsSurface::iso`]: scx_nurbs_surface::NurbsSurface::iso
fn estimated_across(s: &Surface, fb: Extent2d, to: Extent2d) -> Option<f64> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    let (u, v, tu, tv) = (
        fb.x_interval(),
        fb.y_interval(),
        to.x_interval(),
        to.y_interval(),
    );
    let mut least = f64::INFINITY;
    let mut moved = false;
    // `axis` is the parameter held at the side, `along` the other's range on `fb`.
    for (axis, near, far, along) in [
        (ParamAxis::U, u.min(), tu.min(), v),
        (ParamAxis::U, u.max(), tu.max(), v),
        (ParamAxis::V, v.min(), tv.min(), u),
        (ParamAxis::V, v.max(), tv.max(), u),
    ] {
        if near == far {
            continue;
        }
        moved = true;
        let row = |at: f64| n.iso(axis, at).ok()?.trimmed(along).ok();
        let (a, b) = (row(near)?, row(far)?);
        if a.points().len() != b.points().len()
            || a.weights() != b.weights()
            || a.knot_vector() != b.knot_vector()
        {
            return None;
        }
        least = least.min(stored_step(&a, &b));
    }
    (moved && least.is_finite() && least > 0.0).then_some(least)
}

/// A lower bound of the distance between the curves `a` and `b` as stored, at one parameter, both
/// in one basis with the same weights ([`estimated_across`]'s rows). Over a knot span the
/// difference is `sum w_i N_i (B_i - A_i) / sum w_i N_i` over the span's `degree + 1` control
/// points, the weights positive, so its length is at least the least of those steps along any
/// one unit vector. Taken along the span's own mean step, or along the whole side's (the
/// pin's one direction) where that proves more; the least of the spans'. Not positive where some
/// span's steps have no common direction either way.
///
/// The pin's one direction reads nearly nothing on a side that turns round: a coil's wall of
/// 1.5 turns, continued 2.4 mm, read as 0.1 and was asked again for 54 mm, where it turns back
/// on itself (row PF9008). From half a turn on it reads nothing, and the pin does not ask again: an
/// auger's flank ended short of a plane its inner radius had to reach (row PF8816).
///
/// **Rounding.** The steps are read from the stored homogeneous points. `gamma(16 (degree + 1))`
/// of the largest point of either row is taken off for the arithmetic here: each point's
/// division by its weight, the difference, the unit vector and the dot product. How `a` and `b` came
/// to be stored is not in it.
fn stored_step(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> f64 {
    let at = |c: &NurbsCurve<3>| -> Vec<Vec3> {
        match (c.weighted_points(), c.weights()) {
            (Some(h), Some(w)) => h.iter().zip(w).map(|(&h, &w)| Vec3::from(h) / w).collect(),
            _ => c.points().iter().map(|&p| Vec3::from(p)).collect(),
        }
    };
    let (from, to) = (at(a), at(b));
    let size = from
        .iter()
        .chain(&to)
        .map(|p| p.length())
        .fold(0.0, f64::max);
    let steps: Vec<Vec3> = from.iter().zip(&to).map(|(&p, &q)| q - p).collect();
    let mean = |of: &[Vec3]| {
        let sum = of.iter().fold(Vec3::ZERO, |m, &d| m + d);
        sum.length_and_unit().map(|(_, w)| w.as_vec())
    };
    let along = |of: &[Vec3], w: Option<Vec3>| {
        w.map_or(0.0, |w| {
            of.iter().map(|d| d.dot(w)).fold(f64::INFINITY, f64::min)
        })
    };
    let (whole, p) = (mean(&steps), a.degree());
    // the span `[U_i+p, U_i+p+1]` has the control points `i ..= i + p`
    let least = steps
        .windows(p + 1)
        .zip(a.knots().windows(2).skip(p))
        .filter(|(_, u)| u.first() < u.last())
        .map(|(span, _)| along(span, mean(span)).max(along(span, whole)))
        .fold(f64::INFINITY, f64::min);
    least - gamma(16 * (p + 1)) * size
}

/// How far (in model length) a face's box is grown past each of its sides
/// ([`grown_by_sides`], [`extend_by_side_margins`]): a side whose margin is not finite and
/// positive is not grown.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SideMargins {
    /// Past the side at the least `u`.
    pub u_min: f64,
    /// Past the side at the greatest `u`.
    pub u_max: f64,
    /// Past the side at the least `v`.
    pub v_min: f64,
    /// Past the side at the greatest `v`.
    pub v_max: f64,
}

impl SideMargins {
    /// `margin` past every side.
    #[must_use]
    pub const fn all(margin: f64) -> Self {
        Self {
            u_min: margin,
            u_max: margin,
            v_min: margin,
            v_max: margin,
        }
    }

    /// The largest of the four that grows its side (0 where none does).
    #[must_use]
    pub fn largest(&self) -> f64 {
        [self.u_min, self.u_max, self.v_min, self.v_max]
            .into_iter()
            .map(grows)
            .fold(0.0, f64::max)
    }

    /// Each side's margin times `k`.
    fn scaled(self, k: f64) -> Self {
        Self {
            u_min: self.u_min * k,
            u_max: self.u_max * k,
            v_min: self.v_min * k,
            v_max: self.v_max * k,
        }
    }
}

/// `m` where it is finite and positive, else 0 (the side is not grown).
fn grows(m: f64) -> f64 {
    if m.is_finite() && m > 0.0 { m } else { 0.0 }
}

/// The face's box `fb` grown on every side by `margin` (in model length) at the face's
/// least chord speed across the box in each direction, the same `scale` in both. A direction
/// that repeats is grown to one period at most, a net that closes with no crease and records no
/// period to its own ends at most (row PF7739), and a side that is one point (a pole) is
/// not grown: past it the surface turns over itself; nor is a revolved line grown past its
/// apex ([`crate::Revolution::line_apex`]).
#[must_use]
pub fn grown_by(s: &Surface, fb: Extent2d, margin: f64) -> Extent2d {
    grown_by_sides(s, fb, SideMargins::all(margin))
}

/// A box of `s` that holds the foot of every point within `margin` of the box `fb` along the
/// surface: [`grown_by`], where it grew past both sides of each direction or the direction is a
/// whole turn already, or the whole of a sphere. `None` where it could not grow (a pole, an apex,
/// a side with no speed): the box it gives there falls short, and says nothing of what is past it.
///
/// A net whose two ends along a direction are proved one line, or two within `margin` of each other
/// ([`ends_within`]), and that records no period there: where the margin reaches an end, what is
/// past it lies at the other end, so the box holds the net's whole range in that direction (row
/// PF7739). The growth must have gone past both sides of `fb` there all the same: a face the whole way
/// round has no chord to read a speed from, and is `None`.
///
/// The growth is read in each direction by itself, from chords ([`grown_by`]'s sizing), and is no
/// proved bound where the two run into each other (a skewed net).
#[must_use]
pub fn grown_to_hold(s: &Surface, fb: Extent2d, margin: f64) -> Option<Extent2d> {
    if matches!(s, Surface::Sphere(_)) {
        // A turn of `u` is 1, and `v` runs from pole to pole over `[0, 1]` ([`crate::Sphere::domain`]).
        let u = fb.x_interval().min();
        return Extent2d::from_bounds(u, 0.0, u + 1.0, 1.0);
    }
    // Not stopped at the ends of a net that closes: whether it went past them is what decides.
    let to = grown_sides(s, fb, SideMargins::all(margin), false);
    let d = s.domain();
    let holds = |axis: ParamAxis, d: ParamDomain, from: Extent1d, to: Extent1d| {
        // A turn as whole as its ends' rounding tells.
        if (d.period()).is_some_and(|p| to.length() >= p * (1.0 - 8.0 * f64::EPSILON)) {
            return Some(to);
        }
        if !(to.min() < from.min() && to.max() > from.max()) {
            return None;
        }
        if let Surface::Nurbs(n) = s
            && n.period(axis).is_none()
        {
            let own = own_range(n, axis);
            if to.min() <= own.min() || to.max() >= own.max() {
                if n.closes_smoothly(axis) {
                    return Some(from.union(own));
                }
                if ends_within(n, axis, margin) {
                    return Some(to.union(own));
                }
            }
        }
        Some(to)
    };
    let u = holds(ParamAxis::U, d.u, fb.x_interval(), to.x_interval())?;
    let v = holds(ParamAxis::V, d.v, fb.y_interval(), to.y_interval())?;
    Some(Extent2d::from_intervals(u, v))
}

/// The range of `n`'s own parameters along `axis`.
fn own_range(n: &NurbsSurface<3>, axis: ParamAxis) -> Extent1d {
    match axis {
        ParamAxis::U => n.domain().x_interval(),
        ParamAxis::V => n.domain().y_interval(),
    }
}

/// [`grown_by`] with a margin of its own past each side: each side grown by its margin at the
/// least chord speed across the box in its direction.
#[must_use]
pub fn grown_by_sides(s: &Surface, fb: Extent2d, margins: SideMargins) -> Extent2d {
    grown_sides(s, fb, margins, true)
}

/// [`grown_by_sides`]; with `capped` false, a net that closes and records no period is grown past
/// its ends as any other, for [`grown_to_hold`] to see that it was.
fn grown_sides(s: &Surface, fb: Extent2d, margins: SideMargins, capped: bool) -> Extent2d {
    let (u, v) = (fb.x_interval(), fb.y_interval());
    let mid = |e: Extent1d| 0.5 * (e.min() + e.max());
    // The least chord speed across the box in one direction, at the other's ends and middle.
    let speed = |across: Extent1d, along: Extent1d, swap: bool| {
        let at = |a: f64, b: f64| {
            if swap {
                s.point(Point2::new(b, a))
            } else {
                s.point(Point2::new(a, b))
            }
        };
        let w = across.length();
        [along.min(), mid(along), along.max()]
            .iter()
            .map(|&b| at(across.max(), b).distance(at(across.min(), b)) / w)
            .fold(f64::INFINITY, f64::min)
    };
    // A direction with no speed (a box collapsed to a pole) is not grown.
    let by = |margin: f64, sp: f64| {
        if sp.is_finite() && sp > 0.0 {
            grows(margin) / sp
        } else {
            0.0
        }
    };
    let room = |d: ParamDomain, e: Extent1d| {
        d.period()
            .map_or(f64::INFINITY, |p| (0.5 * (p - e.length())).max(0.0))
    };
    // A net that closes with no crease and records no period goes on past either end as its own
    // other end: it is grown to its ends at most, past which it would lie over itself (the pin
    // leaves such a side, `SideExtension::Closed`, `surface/extend/analytic.rs`).
    let ends = |axis: ParamAxis| match s {
        Surface::Nurbs(n) if capped && n.period(axis).is_none() && n.closes_smoothly(axis) => {
            Some(own_range(n, axis))
        }
        _ => None,
    };
    // The sides of `e` moved out by `lo` and `hi`, to those ends themselves and never inside `e`.
    let moved = |axis: ParamAxis, e: Extent1d, (lo, hi): (f64, f64)| {
        let (a, b) = (e.min() - lo, e.max() + hi);
        ends(axis).map_or((a, b), |own| {
            (a.max(own.min()).min(e.min()), b.min(own.max()).max(e.max()))
        })
    };
    let d = s.domain();
    let (su, sv) = (speed(u, v, false), speed(v, u, true));
    let (ru, rv) = (room(d.u, u), room(d.v, v));
    let past = |side: Boundary, by: f64| if s.collapsed_side(side) { 0.0 } else { by };
    // a revolved line is grown in `v` to its apex at most: past it the surface turns over
    // itself, as past a pole (row `PF1766`)
    let apex = match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => r.line_apex(),
            _ => None,
        },
        _ => None,
    };
    let (below, above) = match apex {
        Some(t) if t <= v.min() => (v.min() - t, f64::INFINITY),
        Some(t) if t >= v.max() => (f64::INFINITY, t - v.max()),
        _ => (f64::INFINITY, f64::INFINITY),
    };
    let out =
        |side: Boundary, margin: f64, speed: f64, r: f64| past(side, by(margin, speed).min(r));
    let (u0, u1) = moved(
        ParamAxis::U,
        u,
        (
            out(Boundary::UMin, margins.u_min, su, ru),
            out(Boundary::UMax, margins.u_max, su, ru),
        ),
    );
    let (v0, v1) = moved(
        ParamAxis::V,
        v,
        (
            out(Boundary::VMin, margins.v_min, sv, rv).min(below),
            out(Boundary::VMax, margins.v_max, sv, rv).min(above),
        ),
    );
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(fb)
}

/// `to` kept from running past a side of a NURBS surface that is one point (a pole,
/// [`Surface::collapsed_side`]), where it is not already inside: past its pole a net turns over
/// itself, and [`extend`] would leave the point inside it. Any other side, and any other kind,
/// is as asked.
///
/// For a caller that pads a face's box before it continues the surface over it (row PF9540).
#[must_use]
pub fn short_of_poles(s: &Surface, to: Extent2d) -> Extent2d {
    let Surface::Nurbs(n) = s else {
        return to;
    };
    let (d, (u, v)) = (n.domain(), (to.x_interval(), to.y_interval()));
    let low = |side, own: f64, x: f64| {
        if x < own && s.collapsed_side(side) {
            own
        } else {
            x
        }
    };
    let high = |side, own: f64, x: f64| {
        if x > own && s.collapsed_side(side) {
            own
        } else {
            x
        }
    };
    let (x, y) = (d.x_interval(), d.y_interval());
    Extent2d::from_bounds(
        low(Boundary::UMin, x.min(), u.min()),
        low(Boundary::VMin, y.min(), v.min()),
        high(Boundary::UMax, x.max(), u.max()),
        high(Boundary::VMax, y.max(), v.max()),
    )
    .unwrap_or(to)
}

/// `s` continued past a face's box `fb` by `margin` (model length) on every side, and the
/// box it is continued over (the pin's `extended_by_margin`): the box is grown at the
/// face's least chord speed across it, and where the continuation of a NURBS surface may
/// reach less than `margin` across a side (an estimate from the control rows, as the
/// pin's `shortest_across`), it is asked again by `margin^2 / shortest`; a continuation
/// refused that far keeps the first. Other kinds are not asked again, as in the pin. A
/// margin of 0, or a continuation refused, is `s` over `fb`.
///
/// **Sizing.** The chord speeds are read at the box's ends and middle (the pin extends
/// by a distance met at each side's middle). The result is the same surface over a wider domain ([`extend`]); callers
/// certify whatever they build on it over the domain it has, so a short continuation costs
/// them a refusal, never a wrong result.
#[must_use]
pub fn extend_by_margin(s: &Surface, fb: Extent2d, margin: f64) -> (Surface, Extent2d) {
    extend_by_side_margins(s, fb, SideMargins::all(margin))
}

/// [`extend_by_margin`] with a margin of its own past each side ([`grown_by_sides`]): a side
/// whose margin is 0 is not grown. Where the continuation may reach less than the largest
/// margin across a side (`shortest`), every side is asked again by its margin times
/// `largest / shortest`, which is the pin's `margin^2 / shortest` where the four agree.
///
/// A side that lands on the net's own end but for rounding stops there ([`on_net_ends`]).
#[must_use]
pub fn extend_by_side_margins(
    s: &Surface,
    fb: Extent2d,
    margins: SideMargins,
) -> (Surface, Extent2d) {
    let largest = margins.largest();
    if largest <= 0.0 {
        return (s.clone(), fb);
    }
    let to = on_net_ends(s, fb, grown_by_sides(s, fb, margins), margins, None);
    let Ok(made) = extend(s, to) else {
        return (s.clone(), fb);
    };
    let first = (made.surface, to);
    match estimated_across(&first.0, fb, to) {
        Some(shortest) if shortest < largest * (1.0 - 1.0e-9) => {
            let asked = margins.scaled(largest / shortest);
            let wider = on_net_ends(s, fb, grown_by_sides(s, fb, asked), asked, Some(shortest));
            extend(s, wider).map_or(first, |x| (x.surface, wider))
        }
        _ => first,
    }
}

/// `to`, `fb` grown on `s` by `asked`, with every side that passes the net's own end by no more
/// than the roundings of its own growth put on that end. Such a side comes to the end: the
/// overshoot is noise (a round's moved contact 4 below a wall's end, asked again to grow by 4,
/// came 2.6e-13 past it). Kept, it would add a knot span that wide, no part of the surface, over
/// which no fit of the offset is certified.
///
/// **The roundings.** A side grows by `margin / speed`, and `asked` holds the margins times
/// `largest / shortest` where `shortest` is given. The speed is a distance of two of the surface's points over
/// the box's width, and `shortest` a distance of two rows cut from the net less the amount
/// [`stored_step`] takes off. Both are read by convex combinations of the net's points, at most
/// `3 (p + q)` deep at degrees `p` and `q`, with four roundings each, on two rows or points; and
/// [`stored_step`] takes off `gamma(16 (p + 1))` more. `gamma(64 (p + q + 1))` of the net's
/// largest point covers them, times the largest weight over the least on a rational net. So the
/// growth is off by that over each distance, relatively, and the side by a few roundings of the
/// parameters it is summed from. It goes with the net's size and place, not with the growth
/// alone: far from the origin it is more than any fixed share of a small growth.
///
/// It sizes a choice and proves nothing: a side put on the end wrongly is short by that much, and
/// one left past it keeps its span, as before.
///
/// **What is stated.** The box returned is the one the surface is continued over, so it is
/// no more than what is there; no caller is told that a margin was reached
/// ([`estimated_across`]). A side of `fb` on the net's end is always grown.
fn on_net_ends(
    s: &Surface,
    fb: Extent2d,
    to: Extent2d,
    asked: SideMargins,
    shortest: Option<f64>,
) -> Extent2d {
    let Surface::Nurbs(n) = s else {
        return to;
    };
    let net = n.domain();
    let sides = [
        (net.x_min() - to.x_min(), fb.x_min() - to.x_min()),
        (net.y_min() - to.y_min(), fb.y_min() - to.y_min()),
        (to.x_max() - net.x_max(), to.x_max() - fb.x_max()),
        (to.y_max() - net.y_max(), to.y_max() - fb.y_max()),
    ];
    // perf: most boxes end well inside the net or on its end, and read no point of it.
    if !(sides.iter()).any(|&(past, grew)| past > 0.0 && past < 0.5 * grew) {
        return to;
    }
    let size = n
        .points()
        .points()
        .iter()
        .map(|&p| Vec3::from(p).length())
        .fold(0.0, f64::max);
    let ratio = n.weights().map_or(1.0, |w| {
        let all = w.points().iter().copied();
        all.clone().fold(0.0, f64::max) / all.fold(f64::INFINITY, f64::min)
    });
    let off = gamma(64 * (n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 1)) * size * ratio;
    let again = shortest.map_or(0.0, |across| off / across);
    // One side, from the face's `own` to `grown`, where the net ends at `end`.
    let put = |own: f64, grown: f64, end: f64, margin: f64, width: f64, i: usize| {
        let Some(&(past, grew)) = sides.get(i) else {
            return grown;
        };
        // the speed is `margin / grew`, read over `width`
        let noise = grew * (again + off * grew / (margin * width))
            + 4.0 * f64::EPSILON * own.abs().max(end.abs());
        if past > 0.0 && past < 0.5 * grew && past <= noise {
            end
        } else {
            grown
        }
    };
    let (w, h) = (fb.x_max() - fb.x_min(), fb.y_max() - fb.y_min());
    Extent2d::from_bounds(
        put(fb.x_min(), to.x_min(), net.x_min(), asked.u_min, w, 0),
        put(fb.y_min(), to.y_min(), net.y_min(), asked.v_min, h, 1),
        put(fb.x_max(), to.x_max(), net.x_max(), asked.u_max, w, 2),
        put(fb.y_max(), to.y_max(), net.y_max(), asked.v_max, h, 3),
    )
    .unwrap_or(to)
}

/// A face's surface continued for its offset as the pin's `extended_by_margin`
/// (`offset_executive/reach.rs`) continues it: a NURBS surface's net is grown `margin` past
/// each of its own sides, Ruled ([`extend_sides_over`], the pin's
/// `extended_sides_keeping_parameters(.., Continuity::Ruled, ..)`), and where the grown rows
/// may reach less than `margin` across a side (`shortest`, an estimate from the control
/// rows), grown again by `margin^2 / shortest`, the pin's second ask. A second ask refused
/// keeps the first, as the pin keeps it on `ExtendRefused` (not a retry after a failure: the
/// pin's two-step sizing, decided by the first extension's geometry).
///
/// The box returned is where the offset is wanted: past a side of `fb` on its net's end, the
/// grown side; past a side inside the net, `fb` grown by `margin` ([`grown_by`]) within the
/// net, where the surface itself goes on. The pin offsets its whole grown surface; the box
/// here is the face's part of it. So the surface returned may reach far past the box, on the sides the
/// face stops short of: a caller that keeps it without the box looks at its own domain
/// ([`ruled_short_of_crossing`]).
///
/// Every other surface is grown as [`extend_by_margin`] grows it (an analytic kind is its own
/// continuation either way). A first ask refused leaves the surface as it is and the box `fb`,
/// as [`extend_by_side_margins`] does.
///
/// The offset's meets take it where the Natural continuation is not proved to keep its normal
/// (row PF2933, ruled 12-11): a NURBS end piece's own
/// polynomial continued far past its span may lose its normal (a degree-4 quarter round
/// grown 0.96 of its domain past its end, SolidCraft's railed-loft shell, PF2625), where the
/// offset has no definition; a row continued along its end tangent keeps it.
///
/// Returns the grown surface, the box, and what the growth owes (the closure test's
/// [`Owed::SurfaceClosure`], sampled as the pin's `base_is_closed`), for the caller to note.
#[must_use]
pub fn extend_ruled_by_margin(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> (Surface, Extent2d, Vec<Owed>) {
    let margin = grows(margin);
    let Surface::Nurbs(n) = s else {
        let (grown, to) = extend_by_margin(s, fb, margin);
        return (grown, to, Vec::new());
    };
    if margin == 0.0 {
        return (s.clone(), fb, Vec::new());
    }
    let net = n.domain();
    let Ok(first) = extend_sides_over(s, net, ContinueAs::Ruled, margin, budget, stop) else {
        return (s.clone(), fb, Vec::new());
    };
    let made = match estimated_across(&first.surface, net, first.to) {
        Some(shortest) if shortest < margin * (1.0 - 1.0e-9) => {
            let again = margin * (margin / shortest);
            extend_sides_over(s, net, ContinueAs::Ruled, again, budget, stop).unwrap_or(first)
        }
        _ => first,
    };
    let inside = grown_by(s, fb, margin);
    let to = made.to;
    let along = |axis: ParamAxis, own: Extent1d, of: Extent1d, to: Extent1d, inside: Extent1d| {
        let held = of.min() <= own.min() && own.max() <= of.max();
        // off the net's own parameters in a direction that repeats: the net goes on there too
        if n.period(axis).is_some() && !held {
            return (inside.min(), inside.max());
        }
        let lo = if own.min() <= of.min() {
            to.min()
        } else {
            inside.min().max(of.min())
        };
        let hi = if own.max() >= of.max() {
            to.max()
        } else {
            inside.max().min(of.max())
        };
        (lo, hi)
    };
    let (u0, u1) = along(
        ParamAxis::U,
        fb.x_interval(),
        net.x_interval(),
        to.x_interval(),
        inside.x_interval(),
    );
    let (v0, v1) = along(
        ParamAxis::V,
        fb.y_interval(),
        net.y_interval(),
        to.y_interval(),
        inside.y_interval(),
    );
    let over = Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(fb);
    (made.surface, over, made.owed)
}

/// A face's surface continued past its box by its side margins, Ruled past the sides `ruled`
/// holds and Natural past the rest (row PF2409): where an offset face's neighbours' offsets part
/// from its own at an edge (a join by extension), the continuation past that side is part of
/// the result, and the pin continues it along the rows' end tangents
/// (`extended_by_margin`, `Continuity::Ruled`), which is the extension's truth; past a side
/// where the offsets cross, the continuation only carries the meet and is trimmed away, and it
/// stays the surface's own (as [`extend_by_side_margins`]).
///
/// A side is continued Ruled only where it is the net's own end (a Ruled span grows the net);
/// one inside the net is Natural, the surface itself going on, as in
/// [`extend_ruled_by_margin`]. The Ruled sides are grown first ([`extend_sides_over_by`], the
/// pin's order), each by its margin, asked again by the largest Ruled margin over the shortest
/// the grown rows may reach across (the pin's `margin^2 / shortest`, as
/// [`extend_by_side_margins`] scales it); a second ask refused keeps the first. Then the
/// Natural sides are grown on that ([`extend_by_side_margins`]). With no side Ruled this is
/// [`extend_by_side_margins`]; a first Ruled ask refused leaves the Ruled sides ungrown.
///
/// Returns the grown surface, the box it is continued over, and what the Ruled growth owes
/// (the closure test's [`Owed::SurfaceClosure`]), for the caller to note.
#[must_use]
pub fn extend_ruled_past(
    s: &Surface,
    fb: Extent2d,
    margins: SideMargins,
    ruled: [bool; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> (Surface, Extent2d, Vec<Owed>) {
    let Surface::Nurbs(n) = s else {
        let (grown, to) = extend_by_side_margins(s, fb, margins);
        return (grown, to, Vec::new());
    };
    let net = n.domain();
    let at_end = [
        fb.x_min() <= net.x_min(),
        fb.x_max() >= net.x_max(),
        fb.y_min() <= net.y_min(),
        fb.y_max() >= net.y_max(),
    ];
    let each = [margins.u_min, margins.u_max, margins.v_min, margins.v_max];
    let mut asked = [None; 4];
    for (((a, &r), &end), &m) in asked.iter_mut().zip(&ruled).zip(&at_end).zip(&each) {
        if r && end && grows(m) > 0.0 {
            *a = Some(m);
        }
    }
    let natural_rest = |grown: &Surface, from: Extent2d, ruled_now: [Option<f64>; 4]| {
        let keep = |m: f64, r: Option<f64>| if r.is_some() { 0.0 } else { m };
        let rest = SideMargins {
            u_min: keep(margins.u_min, ruled_now[0]),
            u_max: keep(margins.u_max, ruled_now[1]),
            v_min: keep(margins.v_min, ruled_now[2]),
            v_max: keep(margins.v_max, ruled_now[3]),
        };
        extend_by_side_margins(grown, from, rest)
    };
    let largest = asked.iter().flatten().copied().fold(0.0, f64::max);
    if largest <= 0.0 {
        let (grown, to) = extend_by_side_margins(s, fb, margins);
        return (grown, to, Vec::new());
    }
    let Ok(first) = extend_sides_over_by(s, net, ContinueAs::Ruled, asked, budget, stop) else {
        let (grown, to) = natural_rest(s, fb, asked);
        return (grown, to, Vec::new());
    };
    let made = match estimated_across(&first.surface, net, first.to) {
        Some(shortest) if shortest < largest * (1.0 - 1.0e-9) => {
            let k = largest / shortest;
            let again = asked.map(|a| a.map(|m| m * k));
            extend_sides_over_by(s, net, ContinueAs::Ruled, again, budget, stop).unwrap_or(first)
        }
        _ => first,
    };
    // The face's box, out to the grown net past each side grown Ruled.
    let to = made.to;
    let pick = |grown: bool, out: f64, own: f64| if grown { out } else { own };
    let from = Extent2d::from_bounds(
        pick(asked[0].is_some(), to.x_min(), fb.x_min()),
        pick(asked[2].is_some(), to.y_min(), fb.y_min()),
        pick(asked[1].is_some(), to.x_max(), fb.x_max()),
        pick(asked[3].is_some(), to.y_max(), fb.y_max()),
    )
    .unwrap_or(fb);
    let (grown, over) = natural_rest(&made.surface, from, asked);
    (grown, over, made.owed)
}

/// How a face's surface is continued past its box when a caller asks for `asked`: the pin's
/// rule "analytic kinds as themselves" (`Surface::extended_sides_with` ->
/// `analytic_extended_sides`, `surface/extend/sides.rs` and `analytic.rs`, row PF1512). A
/// plane, cylinder, cone, sphere or torus is continued by its own form, [`ContinueAs::Natural`],
/// whatever continuity is asked, so the continuation stays on the analytic surface; so is a
/// NURBS surface that [`crate::recognize`] proves to be one of them over face box `fb` within
/// `accuracy` (a certificate over every patch, not a fit: the pin reads the face's analytic
/// label, which scx's NURBS faces do not carry, and drops a label its form does not prove).
/// Every other surface is continued as asked. Decided once, before anything is extended: one
/// rule for every caller that continues a face (the offset executive's meets, the face
/// replacement's widening, a blend's end boxes).
///
/// The pin's analytic route also builds the points past the joint on the analytic from its
/// definition and caps the turn round its axis at a quarter of what the face leaves open;
/// here the Natural continuation of an exact form is the same conic row by row, and the
/// callers' grown box ([`grown_by_sides`]) caps a periodic direction at half the period left
/// and stops at a pole.
///
/// `budget` and `stop` are the recognition certificate's (a leaf query: one unit per patch
/// piece, its first step refutes a free-form surface from a few samples).
///
/// # Errors
///
/// [`crate::recognize`]'s: [`SurfaceError::Exhausted`], [`SurfaceError::Stopped`], an `fb`
/// outside the surface's domain, a defect of its Bernstein form.
pub fn continuation_for(
    s: &Surface,
    fb: Extent2d,
    asked: ContinueAs,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ContinueAs> {
    Ok(match s {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => ContinueAs::Natural,
        Surface::Nurbs(_) => match crate::recognize(s, &fb, accuracy, budget, stop)? {
            Some(_) => ContinueAs::Natural,
            None => asked,
        },
        Surface::Procedural(_) => asked,
    })
}

/// The pin's `STOP` (`surface/extend.rs`): the length across the side is enclosed within
/// this share of the distance.
pub const ACROSS_STOP: f64 = 1e-9;

/// The pin's `BRACKET_TRIES`: doublings of the trial extension before the distance is taken
/// as not reached.
const BRACKET_TRIES: usize = 60;

/// How a surface continues past its side when extended by a distance ([`extend_by_distance`]):
/// the pin's `surface::extend::Continuity`, asked for (where [`Continuity`] reports what was
/// built).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ContinueAs {
    /// The surface itself, continued: its boundary span's polynomial.
    Natural,
    /// Tangent continuous: the boundary piece mirrored.
    Tangent,
    /// Curvature continuous: the mirror with its second row from the C2 condition.
    Curvature,
    /// Tangent continuous and ruled: each row continued along its end tangent.
    Ruled,
}

/// A surface extended past one side by a distance ([`extend_by_distance`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ByDistance {
    /// The extension.
    pub extended: Extended,
    /// The face box, grown past the side to where the length across it is the distance.
    pub to: Extent2d,
    /// A bound on how far the length across, at the side's middle, may lie from the
    /// distance: at most [`ACROSS_STOP`] of it (a mirror's or a ruled span's, held wider by
    /// its rounding, at most `1e-6` of it).
    pub bound: f64,
    /// A certified bound on the 3D distance of the part past the side from its construction
    /// (the mirror, the C2 row, the line, Natural's rows continued):
    /// [`scx_nurbs_surface::SideExtension::extension`]. `None` for Natural off the net's end,
    /// the surface's own continuation by [`extend`].
    pub extension: Option<f64>,
    /// A certified bound on the 3D distance of the result over the source's box from the
    /// source: 0 but for a Ruled span past its rows' reach, which writes the source in its
    /// product form ([`scx_nurbs_surface::SideExtension::source`]).
    pub source: f64,
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) where an ask was refused and a
    /// shorter one taken (a blend's, RD4): the caller notes it on its operation
    /// (`Scratch::owe`). `None` where no retry was taken.
    pub retried: Option<Owed>,
}

/// A NURBS surface continued past side `side` of its face box `dom` by `distance`, measured
/// across the side at its middle (the pin's `Surface::extended_by_distance`), as `how` says.
///
/// A revolution or an extrusion is extended by its exact B-spline form
/// ([`Procedural::to_nurbs`], the pin's `as_b_spline` arm, PF1883), over the definition's
/// range in each bounded direction: the result is that form's extension, a NURBS surface. A
/// blend is continued by its definition (module `mirror`, `blend_by_distance`).
///
/// Natural, where `dom`'s side is the end of the net (PF1866, the pin's route): the rows'
/// own continuation ([`scx_nurbs_surface::SideRows::grown`], Natural) solved for the distance
/// by the same bracket and Illinois steps as a mirror's, below. The joint is
/// [`Continuity::SamePiece`].
///
/// Natural off the net's end (a face box inside the net; the pin refuses it): the box grown
/// to the parameter where the iso curve across the side's middle, continued as its end
/// piece's polynomial, has run `distance` from the side, and the surface [`extend`]ed to that
/// box. The iso curve of the continued surface is the continued iso curve (both carry on the
/// same end pieces, linear in the rows), so the length is the surface's own. The parameter is
/// found by [`scx_nurbs::NurbsCurve::parameter_at_length`]'s certified bisection, stopping at
/// `1e-9` of the distance ([`ACROSS_STOP`]); the trial extension doubles from the box's own
/// length across. A continued weight that is not positive is refused as [`extend`] refuses it.
///
/// Tangent, Curvature and Ruled: the pin's mirror and ruled constructions
/// ([`scx_nurbs_surface::SideRows::grown`]) past the side, which must be the end of the net,
/// one parameter step per ask, the step solved by the pin's bracket and Illinois steps on the
/// certified length of the grown surface's iso curve across (module `mirror`'s docs). A Ruled
/// span whose rows saturate short of the distance is the ruled surface itself past their reach
/// ([`scx_nurbs_surface::SideRows::ruled_product`]).
///
/// # Errors
///
/// For Tangent, Curvature and Ruled: [`SurfaceError::SideNotAtFormEnd`] where `dom`'s side is
/// not the net's end. For these and Natural at the net's end: [`SurfaceError::BelowLeastStep`] for a distance the side's least step is
/// proved past; [`SurfaceError::WeightVanishes`] and [`SurfaceError::NotExact`], each naming
/// a distance that works where one was found; those of the construction.
/// [`SurfaceError::NotReached`] for a distance not finite and positive, or not reached in
/// [`BRACKET_TRIES`] doublings; [`SurfaceError::NotExtendable`] for a kind other than a
/// NURBS surface, a blend, a revolution or an extrusion (an analytic face is grown by its own
/// closed forms, but Ruled by its B-spline form; an offset by [`extend_offset_by_distance`]); [`SurfaceError::Across`]
/// where the length cannot be enclosed to the stop; those of the iso curve, its continuation
/// and [`extend`].
pub fn extend_by_distance(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<ByDistance> {
    extend_by_distance_at(surface, dom, dom, side, distance, how)
}

/// [`extend_by_distance`] on the caller's budget and stop ([`extend_by_distance_at_paid`]).
pub(crate) fn extend_by_distance_paid(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    extend_by_distance_at_paid(surface, dom, dom, side, distance, how, budget, stop)
}

/// [`extend_by_distance`] with the length across measured at the middle of `at`'s side
/// rather than `dom`'s (the pin's `Surface::extended_by_distance_at`): `at` is one face's box
/// on a surface that several faces are the pieces of, its side on `dom`'s side, so the
/// distance is met at that face, not at the middle of the whole surface's side. `dom`'s side
/// is the one grown; only the place the length is measured moves.
///
/// # Errors
///
/// Those of [`extend_by_distance`]; [`SurfaceError::NotReached`] also where `at`'s side is not
/// on `dom`'s or `at` does not lie within `dom` along the side.
pub fn extend_by_distance_at(
    surface: &Surface,
    dom: Extent2d,
    at: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<ByDistance> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    extend_by_distance_at_paid(surface, dom, at, side, distance, how, &mut budget, &stop)
}

/// [`extend_by_distance_at`] on the caller's budget and stop: each length asked of a blend's spine
/// marches and certifies its net over what it adds ([`extend_paid`]), and the search for the
/// distance makes several asks. The other kinds charge nothing.
///
/// # Errors
///
/// Those of [`extend_by_distance_at`]; [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub fn extend_by_distance_at_paid(
    surface: &Surface,
    dom: Extent2d,
    at: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    let across = match side {
        Boundary::UMin | Boundary::UMax => ParamAxis::U,
        Boundary::VMin | Boundary::VMax => ParamAxis::V,
    };
    if !(distance.is_finite() && distance > 0.0) {
        return Err(SurfaceError::NotReached { distance });
    }
    // `at`'s side is `dom`'s, and `at` runs within `dom` along it.
    let (fixed, inside) = match side {
        Boundary::UMin => (
            at.x_min() == dom.x_min(),
            inside(at.y_interval(), dom.y_interval()),
        ),
        Boundary::UMax => (
            at.x_max() == dom.x_max(),
            inside(at.y_interval(), dom.y_interval()),
        ),
        Boundary::VMin => (
            at.y_min() == dom.y_min(),
            inside(at.x_interval(), dom.x_interval()),
        ),
        Boundary::VMax => (
            at.y_max() == dom.y_max(),
            inside(at.x_interval(), dom.x_interval()),
        ),
    };
    if !(fixed && inside) {
        return Err(SurfaceError::NotReached { distance });
    }
    let form;
    let n = match surface {
        Surface::Nurbs(n) => n,
        Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
            return mirror::blend_by_distance(surface, dom, at, side, distance, budget, stop);
        }
        // A revolution or extrusion by its exact B-spline form, as the pin's
        // `as_b_spline` arm (PF1883): the form over the definition's own range in a bounded
        // direction (so a side inside it is not the form's end, as the pin's), over `dom`'s
        // in a closed one; the result is that form extended, a NURBS surface.
        Surface::Procedural(p)
            if matches!(
                p.definition(),
                Definition::Revolution(_) | Definition::Extrusion(_)
            ) =>
        {
            form = Arc::new(p.to_nurbs(&form_box(p.domain(), dom))?);
            &form
        }
        // An analytic face run off flat, by its exact B-spline form over its box (every other
        // continuation of it is itself, its caller's to grow).
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
            if how == ContinueAs::Ruled =>
        {
            form = Arc::new(surface.to_nurbs(&dom)?);
            &form
        }
        _ => {
            return Err(SurfaceError::NotExtendable {
                axis: across,
                kind: "surface other than a NURBS one, by a distance",
            });
        }
    };
    if how != ContinueAs::Natural {
        return mirror::by_distance(n, dom, at, side, distance, how);
    }
    // Natural keeps each row on its last span's conic, and an ellipse closes: an ask past the
    // turn of a side's edge row is refused, naming the length across at the turn (the pin's,
    // solidcore#3481); where the turn is not proved the ask goes on as before.
    mirror::natural_turn_refused(n, dom, at, side, distance)?;
    // At the net's end, the pin's route: the same solve as a mirror's, on the rows' own
    // continuation (`Local::extended`, Natural). Off it (a face box inside the net, which the
    // pin refuses) the iso row across is continued instead.
    if mirror::at_form_end(n, dom, side) {
        return mirror::by_distance(n, dom, at, side, distance, how);
    }
    let (row, span) = match across {
        ParamAxis::U => (
            n.iso(ParamAxis::V, at.y_interval().mid())?,
            dom.x_interval(),
        ),
        ParamAxis::V => (
            n.iso(ParamAxis::U, at.x_interval().mid())?,
            dom.y_interval(),
        ),
    };
    let high = matches!(side, Boundary::UMax | Boundary::VMax);
    // The first bracket is `at`'s own width across: a joined surface's whole span can reach
    // past where its end piece's continuation stays defined (a rational end's weight).
    let width = match across {
        ParamAxis::U => at.x_interval().length(),
        ParamAxis::V => at.y_interval().length(),
    };
    let RunOn { param, bound } = run_on(
        &row,
        across,
        span,
        high,
        width,
        [distance, ACROSS_STOP * distance],
    )?;
    let grown = if high {
        Extent1d::new(span.min(), param)
    } else {
        Extent1d::new(param, span.max())
    }
    .ok_or(SurfaceError::NotReached { distance })?;
    let to = match across {
        ParamAxis::U => Extent2d::from_intervals(grown, dom.y_interval()),
        ParamAxis::V => Extent2d::from_intervals(dom.x_interval(), grown),
    };
    Ok(ByDistance {
        extended: extend_paid(surface, to, budget, stop)?,
        to,
        bound,
        extension: None,
        source: 0.0,
        retried: None,
    })
}

/// A row across a side run on past it by a distance ([`run_on`]).
struct RunOn {
    /// Where it has run the distance.
    param: f64,
    /// A bound on how far along the row that may lie from the exact place.
    bound: f64,
}

/// The `row` across a side (along `axis`) continued as itself past the high or low end of
/// `span` until it has run `distance` from there, to `accuracy`. `width`: the first trial's
/// parameter length, doubled until the row is long enough.
fn run_on(
    row: &NurbsCurve<3>,
    axis: ParamAxis,
    span: Extent1d,
    high: bool,
    width: f64,
    [distance, accuracy]: [f64; 2],
) -> Result<RunOn> {
    let (b, along) = if high {
        (span.max(), distance)
    } else {
        (span.min(), -distance)
    };
    let have = row.domain();
    let mut e = width;
    for _ in 0..BRACKET_TRIES {
        let reach = if high {
            Extent1d::new(have.min(), (b + e).max(have.max()))
        } else {
            Extent1d::new((b - e).min(have.min()), have.max())
        }
        .ok_or(SurfaceError::NotReached { distance })?;
        let longer = row
            .extended(reach)
            .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
        match longer
            .parameter_at_length(b, along, accuracy)
            .map_err(SurfaceError::Across)?
        {
            AtLength::Reached { param, bound } => {
                return Ok(RunOn { param, bound });
            }
            AtLength::PastEnd { .. } => e *= 2.0,
        }
    }
    Err(SurfaceError::NotReached { distance })
}

/// The box a procedural surface's exact form covers for an extension of face box `dom`: the
/// definition's range in each bounded direction, `dom`'s in a closed (or unbounded) one.
fn form_box(d: scx_num::domain::UvDomain, dom: Extent2d) -> Extent2d {
    let pick = |p: ParamDomain, face: Extent1d| match p {
        ParamDomain::Bounded(e) => e,
        _ => face,
    };
    Extent2d::from_intervals(pick(d.u, dom.x_interval()), pick(d.v, dom.y_interval()))
}

/// Whether `a` lies within `b`.
fn inside(a: Extent1d, b: Extent1d) -> bool {
    a.min() >= b.min() && a.max() <= b.max()
}

/// An offset surface continued past side `side` of its face box `dom` by `distance` (the
/// pin's `offset_extended`): its base continued past the same side by
/// [`extend_by_distance`] (over the base's uv, each direction negated where the offset runs
/// against its base), and offset again by the same distance, its net fitted within the
/// offset's own aim over the grown box. The result is the offset of that base, so it is exact
/// by construction as the pin's is.
///
/// The joints are the base's, in the offset's uv, with the base's continuity across them (the
/// offset's normal and principal curvatures follow the base's, so the offset is as
/// geometrically smooth there; its fitted net is a refit, not continued).
///
/// The bounds are the base's, as the pin's: `bound` holds the length across measured on the
/// base (the offset's own length across differs from it by the offset's curvature term:
/// [`extend_offset_across`] measures that), `extension` and `source` the base's construction bounds. The new net has
/// its own certified bound ([`crate::Offset::bound`]) and proof.
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for a surface that is not an offset; those of
/// [`extend_by_distance`] on the base (a base that is not a NURBS surface among them); and
/// [`SurfaceError::Procedural`] with those of [`crate::Offset::new`] (a fold over the grown
/// box, the fit's budget and stop) and of the placement.
pub fn extend_offset_by_distance(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    let not_offset = || SurfaceError::NotExtendable {
        axis: match side {
            Boundary::UMin | Boundary::UMax => ParamAxis::U,
            Boundary::VMin | Boundary::VMax => ParamAxis::V,
        },
        kind: "surface other than an offset one, by an offset's base",
    };
    let Surface::Procedural(p) = surface else {
        return Err(not_offset());
    };
    let Definition::Offset(o) = p.definition() else {
        return Err(not_offset());
    };
    let flip = o.flip();
    let base_dom = flipped(dom, flip);
    let base_side = offset_side(side, flip);
    let base = extend_by_distance_paid(o.base(), base_dom, base_side, distance, how, budget, stop)?;
    offset_of_grown(o, base, budget, stop)
}

/// Offset `o` over its base as `base` grew it ([`extend_offset_by_distance`], whose bounds it
/// carries).
fn offset_of_grown(
    o: &Offset,
    base: ByDistance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    let flip = o.flip();
    let (surface, to) = offset_over(o, base.extended.surface.clone(), base.to, budget, stop)?;
    Ok(ByDistance {
        extended: Extended {
            surface,
            joints: base
                .extended
                .joints
                .into_iter()
                .map(|j| {
                    let f = match j.axis {
                        ParamAxis::U => flip[0],
                        ParamAxis::V => flip[1],
                    };
                    Joint {
                        at: if f { -j.at } else { j.at },
                        ..j
                    }
                })
                .collect(),
        },
        to,
        bound: base.bound,
        extension: base.extension,
        source: base.source,
        retried: base.retried,
    })
}

/// Offset `o` again over base `base` (grown from `o`'s) over the base's box `base_to`: the same
/// distance and aim, its net fitted over that box, run against the base where `o` runs, and
/// placed as `o`; with the box in the offset's own uv.
///
/// # Errors
///
/// [`SurfaceError::Procedural`] with those of [`crate::Offset::new`] (a fold over the grown
/// box, the fit's budget and stop) and of the placement.
pub(crate) fn offset_over(
    o: &Offset,
    base: Surface,
    base_to: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Surface, Extent2d)> {
    let flip = o.flip();
    let mut grown = Offset::new(base, o.distance(), base_to, o.aim(), budget, stop)
        .map_err(SurfaceError::Procedural)?;
    for (axis, f) in [ParamAxis::U, ParamAxis::V].into_iter().zip(flip) {
        if f {
            grown = grown.reversed(axis);
        }
    }
    let grown = grown.transformed(o.place())?;
    let made = Procedural::new(grown).map_err(SurfaceError::Procedural)?;
    Ok((Surface::Procedural(Arc::new(made)), flipped(base_to, flip)))
}

/// The base's side under side `side` of an offset that runs against it where `flip` says.
const fn offset_side(side: Boundary, flip: [bool; 2]) -> Boundary {
    match (side, flip) {
        (Boundary::UMin, [true, _]) => Boundary::UMax,
        (Boundary::UMax, [true, _]) => Boundary::UMin,
        (Boundary::VMin, [_, true]) => Boundary::VMax,
        (Boundary::VMax, [_, true]) => Boundary::VMin,
        (s, _) => s,
    }
}

/// `b` with each direction negated where `flip` says.
pub(crate) fn flipped(b: Extent2d, flip: [bool; 2]) -> Extent2d {
    let (lo, hi) = (b.min(), b.max());
    let u = if flip[0] {
        [-hi.x, -lo.x]
    } else {
        [lo.x, hi.x]
    };
    let v = if flip[1] {
        [-hi.y, -lo.y]
    } else {
        [lo.y, hi.y]
    };
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap_or(b)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// A flat net far from the origin: `x = 2^26 (u - 1)`, `y = v`, its controls at `-2^26` and
    /// `2^27`. From `u = 1` to `1 + 2^-26` it steps exactly 1. The cuts round each row at the
    /// controls' size, so the estimate is over 1: it is a bound for the rows as stored, never more
    /// than their own step, and off the surface's by no more than the cuts' roundings. A second
    /// ask is sized by it, so the margin of 1 is met to that much.
    #[test]
    fn the_estimate_is_the_stored_rows_not_the_surface() {
        let big = 67_108_864.0_f64; // 2^26
        let (low, high) = (-big, 2.0 * big);
        let points = vec![
            [low, 0.0, 0.0],
            [low, 1.0, 0.0],
            [high, 0.0, 0.0],
            [high, 1.0, 0.0],
        ];
        let n = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let far = 1.0 + 1.0 / big;
        let along = Extent1d::new(0.0, 1.0).unwrap();
        let row = |at: f64| n.iso(ParamAxis::U, at).unwrap().trimmed(along).unwrap();
        let (a, b) = (row(1.0), row(far));
        let stored = (a.points().iter().zip(b.points()))
            .map(|(&p, &q)| (Vec3::from(q) - Vec3::from(p)).length())
            .fold(f64::INFINITY, f64::min);

        let s = Surface::Nurbs(Arc::new(n.clone()));
        let fb = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let to = Extent2d::from_bounds(0.0, 0.0, far, 1.0).unwrap();
        let got = estimated_across(&s, fb, to).unwrap();
        // four roundings at the largest control
        let cuts = 4.0 * 0.5 * f64::EPSILON * high;
        assert!(got > 1.0 + 1e-8, "no bound for the surface: {got}");
        assert!(got <= stored, "{got} over the stored rows' {stored}");
        assert!(got - 1.0 <= cuts, "{got} off by more than {cuts:e}");

        let one = SideMargins {
            u_max: 1.0,
            ..SideMargins::default()
        };
        let (_, over) = extend_by_side_margins(&s, fb, one);
        let reached = big * (over.x_max() - 1.0);
        assert!((reached - 1.0).abs() <= cuts, "{reached}");
    }
}
