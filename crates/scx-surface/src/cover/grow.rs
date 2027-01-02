// Written for solidcorex. Apache-2.0.
//! [`Surface::covers_grown`]: the drop grid of [`Surface::covers`] over the surface grown to
//! its reach, the domain the face's surface must take to hold every foot, and the fold rule
//! over it (the rest of the pin's `cover_coincident_surface_inner`, research 88 `PT64b`).
//!
//! The pin turns its surface's out-of-bounds evaluation on, drops over its
//! `max_analytic_domain`, unites the feet's box with the domain it had, refuses a
//! continuation over that union that folds (`continuation_fold`) and adjusts its domain to
//! the union. Here:
//!
//! 1. **The reach** ([`Surface::reach`], the pin's `max_analytic_domain`): each bounded,
//!    open direction grown by its length times a factor each way: a NURBS direction by its
//!    degree (100 for degree 1, 1 for 2, 0.5 above: the pin's `expand_by_degree`), an
//!    extrusion's sweep by 100, a generator by its curve's (a NURBS generator by its degree,
//!    a line by 100, a conic out to a whole turn). A direction that closes (a NURBS surface
//!    or generator whose ends meet, the pin's `surface_is_closed` and `curve_is_closed`), is
//!    periodic or unbounded is not grown, nor are sweeps, surfaces carried through a volume,
//!    blends, offsets and draft walls.
//! 2. **The drops** over the surface extended exactly to the reach ([`extend`]): a foot
//!    may lie past the domain the surface had. Where the extension is refused (a rational
//!    end whose continued weight is not positive) the drops are over the surface as it is.
//! 3. **The domain**: the feet's box (the drop grid's and the boundary walk's) widened by 2%
//!    of its length each way and cut to the reach in each direction that grows (the pin's
//!    `expand_relative(0.02)` and intersection with its `big_domain`), then the old interval
//!    with that (the pin's union with the domain it had); elsewhere the feet's interval as
//!    it is (a direction that does not grow never has its domain adjusted here).
//! 4. **The fold rule**: a domain past the old one is proved not to fold
//!    ([`NurbsSurface::certify_no_fold`], [`Procedural::certify_no_fold`]; an analytic kind's
//!    continuation stops at its poles and apexes, so it has none) or refused
//!    ([`GrownCover::Folds`]). The pin samples the normal on a 21 x 21 grid and asks the
//!    certificate only of a B-spline; here the certificate decides every kind it has one
//!    for, and a kind it has none for is refused.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `cover_coincident_surface_inner`: `max_analytic_domain`, the plane's growth to the other's box | [`Surface::reach`]; a plane's domain is unbounded already |
//! | `BSplineSurface::max_analytic_domain`'s planar case (100 widths for a planar net of any degree) | not taken: a net is grown by its degrees (a plane is recognised as one before it is merged) |
//! | `Line::max_analytic_domain` (`-1000 .. 1000` of its own parameter) | 100 lengths each way, as an extrusion's sweep |
//! | `new_domain.expand_relative(0.02)`, cut to `big_domain` | the same, in [`Surface::covers_grown`]'s `reached` |
//! | `update_domain = orig.union(new)`, `adjust_step_uv_domain` | [`Surface::grown_over`]: the domain and the surface extended to it |
//! | `continuation_fold` (a sampled grid, then the certificate) | the certificate alone (step 4) |
//!
//! [`extend`]: crate::extend::extend
//! [`NurbsSurface::certify_no_fold`]: scx_nurbs_surface::NurbsSurface::certify_no_fold
//! [`Procedural::certify_no_fold`]: crate::Procedural::certify_no_fold

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{FoldCertificate, NotProvedReason, ParamAxis};

use super::Cover;
use crate::Surface;
use crate::error::SurfaceError;
use crate::extend::{extend, extend_paid};
use crate::procedural::{Definition, Generator};

/// A degree-1 direction's reach, in lengths each way (the pin's `expand_by_degree`).
const LINEAR_REACH: f64 = 100.0;
/// A degree-2 direction's reach (the pin's `expand_by_degree`).
const QUADRATIC_REACH: f64 = 1.0;
/// A direction of degree 3 or more's reach (the pin's `expand_by_degree`).
const HIGHER_REACH: f64 = 0.5;
/// An extrusion's sweep and a line generator's reach (the pin's
/// `SurfOfExtrusion::max_analytic_domain`).
const SWEEP_REACH: f64 = 100.0;
/// How much the feet's box is widened each way, as a fraction of its length: the pin's
/// `new_domain.expand_relative(0.02)` in `cover_coincident_surface_inner` ("since we created
/// the new domain just by dropping points, as opposed to dropping boundary curves, we should
/// expand it a bit").
pub(super) const FEET_MARGIN: f64 = 0.02;
/// The scale of a closed end's gap: `1000 EFF_ZERO (1 + |p|max)` (the pin's default
/// closure tolerance, as [`closes`]'s `Tol::Scaled`).
const CLOSURE_UNITS: f64 = 1000.0;

/// What [`Surface::covers_grown`] found.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GrownCover {
    /// Every point dropped lies within the tolerance on the surface over `domain`.
    Within {
        /// The largest distance found, mm.
        max: f64,
        /// The box of the feet on the grown surface, widened by 2% in each direction that
        /// grows, within the reach (step 3).
        reached: Extent2d,
        /// The domain the surface takes: in each direction that grew the old interval with
        /// the feet's, elsewhere the feet's.
        domain: Extent2d,
        /// The surface over `domain`: itself where nothing grew, else extended exactly
        /// ([`extend`](crate::extend::extend)), proved not to fold past its old domain.
        surface: Surface,
        /// [`Basis::Sampled`], owed [`Owed::SurfaceCover`](scx_num::cert::Owed::SurfaceCover).
        basis: Basis,
    },
    /// A drop failed ([`Cover::Apart`], [`Cover::Outside`] past the reach, or
    /// [`Cover::Opposite`]).
    Not(Cover),
    /// The surface over the domain the feet need folds past its old domain, or that is not
    /// proved.
    Folds {
        /// Why it is not proved.
        reason: NotProvedReason,
        /// Where.
        at: Point2,
    },
}

/// What [`Surface::grown_over`] made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Growth {
    /// The surface over `domain`, proved not to fold past its old domain (itself where
    /// `domain` is inside it).
    Over {
        /// The old domain with the feet's in each direction that can grow, elsewhere the
        /// feet's.
        domain: Extent2d,
        /// The surface over it.
        surface: Surface,
    },
    /// The surface over that domain folds past its old one, or that is not proved.
    Folds {
        /// Why it is not proved.
        reason: NotProvedReason,
        /// Where.
        at: Point2,
    },
}

/// The growth factor of a NURBS direction of `degree`.
const fn by_degree(degree: usize) -> f64 {
    match degree {
        1 => LINEAR_REACH,
        2 => QUADRATIC_REACH,
        _ => HIGHER_REACH,
    }
}

/// Whether a NURBS curve's ends meet to `1000 EFF_ZERO (1 + |p|max)` (the pin's
/// `curve_is_closed` at its default tolerance); an end that cannot be read is not closed.
fn curve_closes(g: &NurbsCurve<3>) -> bool {
    let d = g.domain();
    let (Ok(a), Ok(b)) = (
        g.point(d.min(), Approach::Above),
        g.point(d.max(), Approach::Below),
    ) else {
        return false;
    };
    let size = g
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let gap = a
        .iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()));
    gap <= CLOSURE_UNITS * EFF_ZERO * (1.0 + size)
}

/// A generator's range grown: a NURBS curve by its degree unless it closes, a line by
/// [`SWEEP_REACH`], a conic out to a whole turn about its middle.
fn generator_reach(g: &Generator, range: Extent1d) -> Option<Extent1d> {
    match g {
        Generator::Line { .. } => range.expanded_relative(SWEEP_REACH),
        Generator::Conic { .. } => {
            let room = 0.5 * (core::f64::consts::TAU - range.length());
            (room > 0.0).then(|| range.expanded(room)).flatten()
        }
        Generator::Nurbs(c) if !curve_closes(c) => range.expanded_relative(by_degree(c.degree())),
        // a meridian section is held over its stretch only
        Generator::Nurbs(_) | Generator::Meridian { .. } => None,
    }
}

/// `d`'s interval when it is bounded.
const fn bounded(d: ParamDomain) -> Option<Extent1d> {
    match d {
        ParamDomain::Bounded(b) => Some(b),
        _ => None,
    }
}

impl Surface {
    /// The domain [`Surface::covers_grown`] drops over (the pin's `max_analytic_domain`,
    /// module docs): for each direction, the grown interval and whether it grew; `None`
    /// when no direction grows.
    #[must_use]
    pub fn reach(&self) -> Option<[(Extent1d, bool); 2]> {
        let d = self.domain();
        // the grown interval of each direction, where one grows
        let grown: [Option<Extent1d>; 2] = match self {
            Self::Nurbs(n) => [ParamAxis::U, ParamAxis::V].map(|axis| {
                let b = bounded(n.param_domain(axis))?;
                if closes(n, axis, Tol::Scaled) {
                    return None;
                }
                b.expanded_relative(by_degree(n.degree(axis)))
            }),
            Self::Procedural(p) => match p.definition() {
                Definition::Extrusion(e) => [
                    bounded(d.u).and_then(|b| generator_reach(&e.generator(), b)),
                    bounded(d.v).and_then(|b| b.expanded_relative(SWEEP_REACH)),
                ],
                Definition::Revolution(r) => [
                    None,
                    bounded(d.v).and_then(|b| generator_reach(&r.generator(), b)),
                ],
                Definition::Sweep(_)
                | Definition::InVolume(_)
                | Definition::Blend(_)
                | Definition::Offset(_)
                | Definition::DraftWall(_) => [None, None],
            },
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => [None, None],
        };
        if grown.iter().all(Option::is_none) {
            return None;
        }
        let [gu, gv] = grown;
        let [du, dv] = [d.u, d.v];
        let side = |g: Option<Extent1d>, dom: ParamDomain| match g {
            Some(g) => Some((g, true)),
            // a direction that does not grow keeps its own interval (a periodic one its
            // period from its base); a NURBS or swept direction is one of the two
            None => match dom {
                ParamDomain::Bounded(b) => Some((b, false)),
                ParamDomain::Periodic { period, base, .. } => {
                    Extent1d::new(base, base + period).map(|b| (b, false))
                }
                _ => None,
            },
        };
        Some([side(gu, du)?, side(gv, dv)?])
    }

    /// Whether the `region` of `other` lies on this surface within `tol` mm once the
    /// surface is grown as far as its [reach](Surface::reach), and over what domain, as the
    /// [module](self) says. Where nothing grows it is [`Surface::covers`] and the feet's
    /// domain.
    ///
    /// # Errors
    ///
    /// Those of [`Surface::covers`]; those of
    /// [`NurbsSurface::certify_no_fold`](scx_nurbs_surface::NurbsSurface::certify_no_fold) and
    /// [`Procedural::certify_no_fold`](crate::Procedural::certify_no_fold) (a domain past
    /// the extended surface's, which the feet never give).
    pub fn covers_grown(
        &self,
        other: &Self,
        region: &Extent2d,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<GrownCover, SurfaceError> {
        let reach = self.reach();
        let to = reach
            .and_then(|[(u, _), (v, _)]| Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()));
        let grown = match to.map(|to| extend_paid(self, to, budget, stop)) {
            Some(Err(e @ (SurfaceError::Exhausted(_) | SurfaceError::Stopped))) => return Err(e),
            Some(Ok(on)) => Some(on),
            Some(Err(_)) | None => None,
        };
        let on = grown.as_ref().map_or(self, |g| &g.surface);
        let (max, feet, basis) = match on.covers(other, region, tol, budget, stop)? {
            Cover::Within {
                max,
                reached,
                basis,
            } => (max, reached, basis),
            c => return Ok(GrownCover::Not(c)),
        };
        // The feet were dropped, not the region's sides, so their box is widened a little in
        // each direction that grows, within the reach (step 3).
        let widened = |f: Extent1d, (to, grows): (Extent1d, bool)| {
            grows
                .then(|| f.expanded_relative(FEET_MARGIN)?.intersect(to))
                .flatten()
                .unwrap_or(f)
        };
        let reached = match reach {
            Some([u, v]) => Extent2d::from_intervals(
                widened(feet.x_interval(), u),
                widened(feet.y_interval(), v),
            ),
            None => feet,
        };
        Ok(match self.grown_over(reached)? {
            Growth::Over { domain, surface } => GrownCover::Within {
                max,
                reached,
                domain,
                surface,
                basis,
            },
            Growth::Folds { reason, at } => GrownCover::Folds { reason, at },
        })
    }

    /// The surface over the domain that holds the feet `reached` (steps 3 and 4 of the
    /// [module](self)): in each direction that can grow, the old interval with the feet's,
    /// elsewhere the feet's; the surface itself where that is inside its old domain, else
    /// extended to it and proved not to fold past the old domain.
    ///
    /// # Errors
    ///
    /// Those of [`extend`] (past the [reach](Surface::reach), or a continuation it refuses);
    /// those of
    /// [`NurbsSurface::certify_no_fold`](scx_nurbs_surface::NurbsSurface::certify_no_fold)
    /// and [`Procedural::certify_no_fold`](crate::Procedural::certify_no_fold).
    pub fn grown_over(&self, reached: Extent2d) -> Result<Growth, SurfaceError> {
        self.carried_over(reached)?.proved()
    }

    /// The surface of [`Surface::grown_over`], not yet proved not to fold
    /// ([`Carried::proved`]).
    ///
    /// # Errors
    ///
    /// Those of [`extend`].
    pub(super) fn carried_over(&self, reached: Extent2d) -> Result<Carried, SurfaceError> {
        let d = self.domain();
        let grew = self
            .reach()
            .map_or([false, false], |[(_, a), (_, b)]| [a, b]);
        let old_of = |dom: ParamDomain, feet: Extent1d, grew: bool| match bounded(dom) {
            Some(b) if grew => b,
            _ => feet,
        };
        let (fu, fv) = (reached.x_interval(), reached.y_interval());
        let (ou, ov) = (old_of(d.u, fu, grew[0]), old_of(d.v, fv, grew[1]));
        let (nu, nv) = (ou.union(fu), ov.union(fv));
        let (Some(natural), Some(domain)) = (
            Extent2d::from_bounds(ou.min(), ov.min(), ou.max(), ov.max()),
            Extent2d::from_bounds(nu.min(), nv.min(), nu.max(), nv.max()),
        ) else {
            // a feet's box is finite, so are its unions
            return Err(SurfaceError::EmptyExtent {
                axis: ParamAxis::U,
                at: reached.min().x,
            });
        };
        if domain.is_contained_by(&natural, 0.0) {
            return Ok(Carried {
                natural: None,
                domain,
                surface: self.clone(),
            });
        }
        Ok(Carried {
            natural: Some(natural),
            domain,
            surface: extend(self, domain)?.surface,
        })
    }
}

/// A surface carried over a domain ([`Surface::carried_over`]).
#[derive(Debug)]
pub(super) struct Carried {
    /// The old domain, where the surface was extended past it.
    natural: Option<Extent2d>,
    /// The domain it is carried over.
    domain: Extent2d,
    /// The surface over it.
    pub(super) surface: Surface,
}

impl Carried {
    /// The surface, where it is proved not to fold past its old domain (step 4 of the
    /// [module](self)).
    ///
    /// # Errors
    ///
    /// Those of
    /// [`NurbsSurface::certify_no_fold`](scx_nurbs_surface::NurbsSurface::certify_no_fold)
    /// and [`Procedural::certify_no_fold`](crate::Procedural::certify_no_fold).
    // perf: the normals of hundreds of pieces in Bernstein form, 0.1 s for a rational net of degrees
    // 5 and 12: a caller with a cheaper test of the surface makes that first
    pub(super) fn proved(self) -> Result<Growth, SurfaceError> {
        let Self {
            natural,
            domain,
            surface,
        } = self;
        let fold = match (natural, &surface) {
            (Some(natural), Surface::Nurbs(n)) => n.certify_no_fold(natural, domain)?,
            (Some(natural), Surface::Procedural(p)) => p.certify_no_fold(natural, domain)?,
            _ => FoldCertificate::Proved,
        };
        Ok(match fold {
            FoldCertificate::Proved => Growth::Over { domain, surface },
            FoldCertificate::NotProved { reason, at } => Growth::Folds {
                reason,
                at: Point2::new(at[0], at[1]),
            },
        })
    }
}

#[cfg(test)]
mod tests;
