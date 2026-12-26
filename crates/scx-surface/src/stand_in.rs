// Written for solidcorex. Apache-2.0.
//! The analytic surface a NURBS or procedural surface stands for, with the scope it was proved
//! over ([`StandIn`]): what the exact round's class ([`crate::blend::Blend::exact`]) reads in
//! place of a blend support's own surface (the pin's `BlendQuadric::from_surface`,
//! `fillet_exact/class.rs`).
//!
//! A stand-in is only made with its proof, two ways that prove the same claim:
//!
//! - [`StandIn::of`] finds the surface (a blend plan's reading of a face, within the body's
//!   approximation tolerance over the face's uv box);
//! - [`StandIn::proved`] is given one and proves it again (a record's reader: a stored claim is
//!   never taken as written, row `PF6347`).
//!
//! # What is proved
//!
//! The scope is a uv box of the support ([`StandIn::over`]) and an accuracy
//! ([`StandIn::within`]). Per support kind:
//!
//! - **NURBS.** Every point of the surface over the box lies within the accuracy of the
//!   analytic surface ([`crate::certificate::on_analytic`]'s certificate, the one
//!   [`recognize`] accepts its own candidates by), and its normals take the analytic
//!   surface's side over the whole box ([`crate::normals_oppose`]). A surface tangent to the
//!   support at one station, or at every station of a rail, does not pass. The box may run past
//!   the surface's domain, where a ball rolled past the face's end does: there the surface is its
//!   end pieces' polynomials continued, as [`Surface::point`] reads it, and those are proved
//!   ([`NurbsSurface::extended_bounded`]). The distance is proved on a net cut and continued to the
//!   box, whose rounding is taken off the accuracy; the side is proved of the support itself, its
//!   own pieces' partials enclosed over the box, since a distance says nothing of a normal. A quadric's
//!   exact net goes on round the quadric; a net only near one leaves it, and is refused.
//!   The side has to be proved at every point: a box that reaches a cone's apex, where the cone
//!   has no normal, or an end the net draws to a point by rounding alone, where it may turn within
//!   that rounding, holds no claim. [`StandIn::of`] claims the box short of such an end, by
//!   1/65536 of its size at a point by rounding and 1/64 at an apex; an end drawn to a point exactly is in the claim.
//! - **Offset** of an analytic or NURBS base, not placed by a map and no direction flipped (the
//!   offset keeps its base's uv). An offset of a quadric by `d` is exactly a quadric, so the
//!   claim is the base's: a NURBS base is proved within the accuracy of the analytic surface
//!   `d` back from the claimed one, as above; an analytic base's closed-form offset is the
//!   claimed surface itself. How far the offset's own points lie from the claimed surface also
//!   depends on the angle between the base's normals and the quadric's, which a base within the
//!   accuracy does not bound; it is proved with it, and the two together are within the
//!   accuracy ([`crate::certificate`]'s `offset_excess`, row `PF6442`). The pin bounds neither.
//! - **Revolution** of a straight generator ([`recognize_revolution`], row `PF1766`): the cone or
//!   cylinder is a closed form of the definition, so the claimed one has to be it, to the bit.
//!   Its bound is of the whole generator turned the whole way round, whatever the box, so it
//!   holds everywhere on the surface; only the normals' side is proved over the box alone.
//! - **Blend** (row `PF8757`): the face is the net it carries, so the claim is that net's, as
//!   for a NURBS surface, over a box of its domain: a ball rolled between two flat nets leaves
//!   a cylinder the next blend reads as one.
//!
//! [`NurbsSurface::extended_bounded`]: scx_nurbs_surface::NurbsSurface::extended_bounded
//!
//! Any other support (an analytic one, which is its own quadric, or another procedural kind)
//! has no stand-in.

use std::fmt;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::eft::two_sum;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_nurbs_surface::ParamAxis;

use crate::error::SurfaceError;
use crate::procedural::{Definition, Offset};
use crate::recognize::{
    clear_of_poles, leans_from_quadric, left_over, offset_on_quadric, on_quadric, on_side,
    recognize, recognize_revolution,
};
use crate::surface::Surface;

/// An analytic surface another surface stands for, and the scope the claim was proved over
/// (module docs). Made only with its proof ([`StandIn::of`], [`StandIn::proved`]).
#[derive(Debug, Clone, PartialEq)]
pub struct StandIn {
    surface: Arc<Surface>,
    over: Extent2d,
    within: Accuracy,
}

/// Why a claimed stand-in is not one ([`StandIn::proved`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StandInError {
    /// The claimed surface is no plane, cylinder, cone, sphere or torus.
    NotAnalytic,
    /// The support is of a kind no surface stands in for (module docs).
    NoStandIn,
    /// The scope is not in the domain of a support that is no NURBS surface.
    OutsideDomain,
    /// The support is not proved within the accuracy of the claimed surface over the scope.
    NotWithin {
        /// The accuracy asked: the smaller of the claim's own and the one allowed.
        accuracy: Length,
    },
    /// The support's normals are not proved to take the claimed surface's side.
    Side,
    /// The support is used where the scope does not reach
    /// ([`crate::blend::Blend::stand_ins_hold`]).
    OffScope,
    /// The proof stopped on a surface operation's refusal: its cause.
    Surface(Box<SurfaceError>),
}

impl StandInError {
    /// What the caller does next.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::NotAnalytic
            | Self::NoStandIn
            | Self::OutsideDomain
            | Self::NotWithin { .. }
            | Self::Side
            | Self::OffScope => ErrorKind::Refused,
            Self::Surface(e) => e.kind(),
        }
    }
}

impl fmt::Display for StandInError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAnalytic => f.write_str("the claimed surface is not analytic"),
            Self::NoStandIn => f.write_str("no surface stands in for a support of this kind"),
            Self::OutsideDomain => f.write_str("the claim's scope leaves the support's domain"),
            Self::NotWithin { accuracy } => write!(
                f,
                "the support is not proved within {} of the claimed surface",
                accuracy.mm()
            ),
            Self::Side => {
                f.write_str("the support's normals are not proved on the claimed surface's side")
            }
            Self::OffScope => f.write_str("the support is used outside the claim's scope"),
            Self::Surface(_) => f.write_str("the claim's proof stopped"),
        }
    }
}

impl std::error::Error for StandInError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(&**e),
            _ => None,
        }
    }
}

impl From<SurfaceError> for StandInError {
    fn from(e: SurfaceError) -> Self {
        Self::Surface(Box::new(e))
    }
}

impl StandIn {
    /// The analytic surface `support` stands for over the uv box `over`, proved within
    /// `within` (module docs); `None` where none is proved. Its scope ([`StandIn::over`]) is
    /// `over`, less a strip at an end no claim can reach (a cone's apex, a point by rounding).
    ///
    /// # Errors
    ///
    /// [`recognize`]'s: an `over` the domain does not hold, a Bernstein form that does not
    /// build, the budget's and the stop's.
    pub fn of(
        support: &Surface,
        over: &Extent2d,
        within: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, SurfaceError> {
        // found within what the proof of the claim has left of the accuracy, and its side proved
        // of the surface itself, so the claim is the one a reader proves again
        let mut recognised =
            |s: &Surface| -> Result<Option<(Surface, Extent2d, Length)>, SurfaceError> {
                let least = |a: Accuracy, b: Accuracy| if a.length() < b.length() { a } else { b };
                let short = clear_of_poles(s, over, true);
                let Some(left) = left_over(s, over, within)
                    .zip(left_over(s, &short, within))
                    .map(|(a, b)| least(a, b))
                else {
                    return Ok(None);
                };
                let found = recognize(s, over, left, budget, stop)?
                    .filter(|r| r.deviation <= left.length() && is_analytic(&r.surface));
                let Some(r) = found else { return Ok(None) };
                let on = if matches!(r.surface, Surface::Cone(_)) {
                    short
                } else {
                    clear_of_poles(s, over, false)
                };
                // the distance is proved over `over` already; a shorter box is cut anew, as its reader does
                let proof = if on == *over {
                    on_side(s, &r.surface, over, budget, stop)
                } else {
                    on_quadric(s, &r.surface, &on, within, budget, stop).map(|_| ())
                };
                match proof {
                    Ok(()) => {
                        // the deviation of the surface: the net's, and what was held back for it
                        let held = Ivl::from(within.length().mm()) - Ivl::from(left.length().mm());
                        let bound = (Ivl::from(r.deviation.mm()) + held).hi;
                        Ok(Some((r.surface, on, Length::from_mm(bound))))
                    }
                    Err(StandInError::Surface(e)) => Err(*e),
                    Err(_) => Ok(None),
                }
            };
        let found = match support {
            Surface::Nurbs(_) => recognised(support)?.map(|(s, on, _)| (s, on)),
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(_) => {
                    let on = clear_of_poles(support, over, true);
                    revolved(support, &on, within, within).map(|s| (s, on))
                }
                Definition::Offset(o) if keeps_uv(o) => match o.base() {
                    b @ Surface::Nurbs(_) => match recognised(b)? {
                        Some((s, on, deviation))
                            if offset_on_quadric(
                                b,
                                &s,
                                &on,
                                o.distance(),
                                deviation,
                                within,
                                budget,
                                stop,
                            )? =>
                        {
                            Some((s, on))
                        }
                        _ => None,
                    },
                    Surface::Procedural(_) => None,
                    analytic => Some((analytic.clone(), *over)),
                }
                .and_then(|(b, on)| Some((offset(&b, o.distance())?, on))),
                Definition::Blend(b) => {
                    recognised(&Surface::Nurbs(b.shared_net().clone()))?.map(|(s, on, _)| (s, on))
                }
                _ => None,
            },
            _ => None,
        };
        Ok(found.map(|(surface, over)| Self {
            surface: Arc::new(surface),
            over,
            within,
        }))
    }

    /// The claim that `support` stands for `claimed` over the uv box `over` within `within`,
    /// proved again (module docs), to no more than `allowed`, the accuracy of the model the
    /// answer is used in: a claim made in a coarser model holds here only where the support is
    /// that close. The stand-in keeps the claim's own scope.
    ///
    /// # Errors
    ///
    /// [`StandInError`]: the claim is not proved, or its proof stopped.
    pub fn proved(
        support: &Surface,
        claimed: Surface,
        over: Extent2d,
        within: Accuracy,
        allowed: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, StandInError> {
        if !is_analytic(&claimed) {
            return Err(StandInError::NotAnalytic);
        }
        let accuracy = if allowed.length() < within.length() {
            allowed
        } else {
            within
        };
        let off = StandInError::NotWithin {
            accuracy: accuracy.length(),
        };
        // a NURBS surface goes on past its domain as its end pieces continued
        if !matches!(support, Surface::Nurbs(_)) && !in_domain(support, &over) {
            return Err(StandInError::OutsideDomain);
        }
        match support {
            Surface::Nurbs(_) => {
                on_quadric(support, &claimed, &over, accuracy, budget, stop)?;
            }
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(_) => {
                    // found as the plan found it, at the claim's accuracy
                    if revolved(support, &over, within, accuracy).as_ref() != Some(&claimed) {
                        return Err(off);
                    }
                }
                Definition::Offset(o) if keeps_uv(o) => match o.base() {
                    b @ Surface::Nurbs(_) => {
                        let back = Length::from_mm(-o.distance().mm());
                        let under = offset(&claimed, back).ok_or_else(|| off.clone())?;
                        let bound = on_quadric(b, &under, &over, accuracy, budget, stop)?;
                        if !offset_on_quadric(
                            b,
                            &under,
                            &over,
                            o.distance(),
                            bound,
                            accuracy,
                            budget,
                            stop,
                        )? {
                            return Err(off);
                        }
                    }
                    Surface::Procedural(_) => return Err(StandInError::NoStandIn),
                    analytic => {
                        if offset(analytic, o.distance()).as_ref() != Some(&claimed) {
                            return Err(off);
                        }
                    }
                },
                Definition::Blend(b) => {
                    let net = Surface::Nurbs(b.shared_net().clone());
                    on_quadric(&net, &claimed, &over, accuracy, budget, stop)?;
                }
                _ => return Err(StandInError::NoStandIn),
            },
            _ => return Err(StandInError::NoStandIn),
        }
        Ok(Self {
            surface: Arc::new(claimed),
            over,
            within,
        })
    }

    /// Whether `support` over the uv box `over` is proved to follow this claim's surface within
    /// `within` everywhere, on its side, its normals nowhere more than `lean` radians from the
    /// surface's: a claim of place alone ([`StandIn::proved`]) bounds no direction, and so no
    /// distance along the support. `false` where that is not proved, and for any support but a
    /// NURBS one: an offset's lean at its own foot is not bounded here.
    ///
    /// # Errors
    ///
    /// [`recognize`]'s.
    pub fn follows(
        &self,
        support: &Surface,
        over: Extent2d,
        within: Accuracy,
        lean: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        // an offset's normals are its base's, but not at the same foot of the quadric: a base
        // 1e-8 to a side of a cylinder of radius 10, offset to 0.1, is 1e-7 off in direction
        if !matches!(support, Surface::Nurbs(_)) {
            return Ok(false);
        }
        let claimed = self.surface();
        // the lean is bounded from the place proved, not from the place allowed: a torus's form
        // leans from its normal by a third or so of that distance, more than an exact net leans
        match on_quadric(support, claimed, &over, within, budget, stop) {
            Ok(off) => leans_from_quadric(support, claimed, &over, off, lean, budget, stop),
            Err(StandInError::Surface(e)) => Err(*e),
            Err(_) => Ok(false),
        }
    }

    /// The same claim of `support` over its scope joined with the boxes `more`, proved
    /// ([`StandIn::proved`]) within the same accuracy. In a closed direction a box is taken on the
    /// turn nearest the scope, its ends rounded outward ([`on_turn`]), so the scope that is proved
    /// is one [`StandIn::holds`] finds the box in. One past the end of a bounded direction by no more than `slack`
    /// (its own rounding) is read to that end; further past, a NURBS surface is read as its end
    /// piece continued, and any other to its end.
    ///
    /// # Errors
    ///
    /// [`StandInError`]: the claim is not proved over the joined box, or its proof stopped.
    pub(crate) fn over_too(
        &self,
        support: &Surface,
        more: &[Extent2d],
        slack: f64,
    ) -> Result<Self, StandInError> {
        let d = support.domain();
        let past = if matches!(support, Surface::Nurbs(_)) {
            slack
        } else {
            f64::INFINITY
        };
        let join = |d: ParamDomain, [a, b]: [f64; 2], used: [f64; 2]| {
            let [lo, hi] = match d.period() {
                Some(q) => on_turn(used, turns_to([a, b], used, q), q),
                None => used,
            };
            let (a, b) = (a.min(lo), b.max(hi));
            match d {
                ParamDomain::Bounded(e) => [
                    if e.min() - a <= past {
                        a.max(e.min())
                    } else {
                        a
                    },
                    if b - e.max() <= past {
                        b.min(e.max())
                    } else {
                        b
                    },
                ],
                _ => [a, b],
            }
        };
        let mut u = [self.over.min().x, self.over.max().x];
        let mut v = [self.over.min().y, self.over.max().y];
        for m in more {
            u = join(d.u, u, [m.min().x, m.max().x]);
            v = join(d.v, v, [m.min().y, m.max().y]);
        }
        let over =
            Extent2d::from_bounds(u[0], v[0], u[1], v[1]).ok_or(StandInError::OutsideDomain)?;
        // no budget: the proof is bounded by its own pieces, as a reader's is
        Self::proved(
            support,
            self.surface().clone(),
            over,
            self.within,
            self.within,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// Whether the claim was proved over the whole of `used`, a box of the uv of `support`, the
    /// surface it is a claim of. In a closed direction `used` may be on another turn than the
    /// scope: it is laid on the scope's by whole periods, each end rounded outward
    /// ([`on_turn`]), so a box that rounding cannot tell from one that starts before the scope is
    /// not in it; a scope a whole period long holds every box. At an end the scope shares with
    /// a bounded direction, `used` may pass it by `slack`, its own rounding.
    #[allow(clippy::float_cmp)] // a scope's end that is the surface's is that number itself
    pub(crate) fn holds(&self, support: &Surface, used: &Extent2d, slack: f64) -> bool {
        let d = support.domain();
        let along = |d: ParamDomain, [a, b]: [f64; 2], used: [f64; 2]| {
            let within = |[a, b]: [f64; 2], [lo, hi]: [f64; 2]| a <= lo && hi <= b;
            match (d, d.period()) {
                (_, Some(q)) => {
                    let near = turns_to([a, b], used, q);
                    at_least([a, b], q)
                        || [near, near - 1.0, near + 1.0]
                            .iter()
                            .any(|&k| within([a, b], on_turn(used, k, q)))
                }
                (ParamDomain::Bounded(e), None) => {
                    let a = if a == e.min() { a - slack } else { a };
                    let b = if b == e.max() { b + slack } else { b };
                    within([a, b], used)
                }
                _ => within([a, b], used),
            }
        };
        let (p, q, a, b) = (used.min(), used.max(), self.over.min(), self.over.max());
        along(d.u, [a.x, b.x], [p.x, q.x]) && along(d.v, [a.y, b.y], [p.y, q.y])
    }

    /// The same claim on the support unrolled across its own seam along `axis`: a copy of it,
    /// `[lo, hi]` along `axis`, laid either side of itself, each its exact image a period on. A
    /// scope that holds the whole of `[lo, hi]` holds the copies too; any other stays as it is.
    #[must_use]
    pub fn unrolled(&self, axis: ParamAxis, [lo, hi]: [f64; 2]) -> Self {
        let (a, b) = (self.over.min(), self.over.max());
        let own = match axis {
            ParamAxis::U => [a.x, b.x],
            ParamAxis::V => [a.y, b.y],
        };
        let [first, last] = own;
        if !(first <= lo && hi <= last) {
            return self.clone();
        }
        let l = hi - lo;
        let over = match axis {
            ParamAxis::U => Extent2d::from_bounds(lo - l, a.y, hi + l, b.y),
            ParamAxis::V => Extent2d::from_bounds(a.x, lo - l, b.x, hi + l),
        };
        Self {
            over: over.unwrap_or(self.over),
            ..self.clone()
        }
    }

    /// The analytic surface.
    #[must_use]
    pub fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The uv box of the support the claim was proved over.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The accuracy the claim was proved within.
    #[must_use]
    pub const fn within(&self) -> Accuracy {
        self.within
    }
}

/// The whole turns of period `q` that bring the middle of `[lo, hi]` nearest that of `[a, b]`.
fn turns_to([a, b]: [f64; 2], [lo, hi]: [f64; 2], q: f64) -> f64 {
    (((a + b) - (lo + hi)) / (2.0 * q)).round()
}

/// `[lo, hi]` moved by `turns` whole periods `q`, each end rounded outward; itself for no turn.
fn on_turn([lo, hi]: [f64; 2], turns: f64, q: f64) -> [f64; 2] {
    if turns == 0.0 {
        return [lo, hi];
    }
    let by = Ivl::from(turns) * Ivl::from(q);
    [(Ivl::from(lo) + by).lo, (Ivl::from(hi) + by).hi]
}

/// Whether `b - a`, as a real number, is at least `q`.
#[allow(clippy::float_cmp)] // the exact difference is the pair of its rounded value and its error
fn at_least([a, b]: [f64; 2], q: f64) -> bool {
    let (d, e) = two_sum(b, -a);
    d > q || (d == q && e >= 0.0)
}

const fn is_analytic(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// Whether the offset `o` keeps its base's uv: not placed by a map, no direction flipped.
fn keeps_uv(o: &Offset) -> bool {
    *o.place() == Affine::IDENTITY && o.flip() == [false, false]
}

/// Whether `over` lies in the bounded directions of `s`'s domain.
fn in_domain(s: &Surface, over: &Extent2d) -> bool {
    let d = s.domain();
    let holds = |d: ParamDomain, lo: f64, hi: f64| match d {
        ParamDomain::Bounded(e) => e.min() <= lo && hi <= e.max(),
        _ => true,
    };
    let (a, b) = (over.min(), over.max());
    holds(d.u, a.x, b.x) && holds(d.v, a.y, b.y)
}

/// The cone or cylinder the procedural revolution `s` stands for over `over`, read from its
/// definition at `within` where its generator is a straight line ([`recognize_revolution`], row
/// `PF1766`): its axis is the revolution's own, so a round beside it is coaxial with it as
/// with the analytic cone. The pin reads the revolution's B-spline image with its cone
/// recogniser (`quadric_of_surface`'s `bspline_part`, `Cone::is_nurb_surface_cone_on`); the
/// definition gives the same cone with no fit. `None` for any other generator, where the
/// bound is beyond `accuracy`, or where a piece of the box has no side proved (the apex).
fn revolved(s: &Surface, over: &Extent2d, within: Accuracy, accuracy: Accuracy) -> Option<Surface> {
    recognize_revolution(s, over, within)
        .filter(|r| r.deviation <= accuracy.length() && r.owed.is_empty() && r.short.is_none())
        .map(|r| r.surface)
        .filter(|k| matches!(k, Surface::Cylinder(_) | Surface::Cone(_)))
}

/// The analytic offset of the analytic `s` by `d`, in closed form; `None` where it is no
/// surface of the kind (collapsed, past its apex, a spindle torus).
fn offset(s: &Surface, d: Length) -> Option<Surface> {
    Some(match s {
        Surface::Plane(k) => Surface::Plane(k.offset(d).ok()?.0),
        Surface::Cylinder(k) => Surface::Cylinder(k.offset(d).ok()?.0),
        Surface::Cone(k) => Surface::Cone(k.offset(d).ok()?.0),
        Surface::Sphere(k) => Surface::Sphere(k.offset(d).ok()?.0),
        Surface::Torus(k) => Surface::Torus(k.offset(d).ok()?.0),
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use crate::procedural::Procedural;
    use crate::{Cone, Cylinder, Sphere, Torus};

    const ABOVE: [scx_nurbs::Approach; 2] = [scx_nurbs::Approach::Above; 2];

    fn acc() -> Accuracy {
        Accuracy::new(Length::from_mm(5e-6)).unwrap()
    }

    /// The offset of `base` by `d` over `over`, as its definition.
    fn moved(base: Surface, d: f64, over: Extent2d) -> Surface {
        let def = Offset::new(
            base,
            Length::from_mm(d),
            over,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        Surface::Procedural(Arc::new(Procedural::new(def).unwrap()))
    }

    fn of(s: &Surface, over: &Extent2d) -> Option<StandIn> {
        StandIn::of(s, over, acc(), &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// How far `p` is from the analytic `s`.
    fn distance(s: &Surface, p: Point3) -> f64 {
        let foot = match s {
            Surface::Plane(k) => k.closest(p),
            Surface::Cylinder(k) => k.closest(p),
            Surface::Cone(k) => k.closest(p),
            Surface::Sphere(k) => k.closest(p),
            Surface::Torus(k) => k.closest(p),
            _ => panic!("not analytic: {s:?}"),
        };
        match foot {
            crate::invert::Closest::One(f) => (f.point - p).length(),
            other => panic!("{other:?}"),
        }
    }

    /// The plane `z = 0` over `[0, 10] x [0, 5]` whose last 0.002 of `x` rises 4e-6 along a
    /// parabola: within 4e-6 of the plane everywhere, leaning from it by 4e-3 at the end.
    fn flared() -> (Surface, Extent2d) {
        let (w, h) = (0.002, 4e-6);
        let a = 10.0 - w;
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, a, 10.0, 10.0, 10.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        // the Greville points of `x = u`; the parabola's one free height is the end's
        let pts = [(0.0, 0.0), (a / 2.0, 0.0), (a + w / 2.0, 0.0), (10.0, h)]
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 5.0, z]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), None).unwrap();
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(0.0, 0.0, 10.0, 5.0).unwrap(),
        )
    }

    /// Row `PF6442`: a base within the accuracy of a plane whose end leans from it. The base
    /// stands for the plane; its offset by 100 (the way the end opens) lies `100 (1 - cos
    /// 0.004)` = 8e-4 from the plane's offset there, 160 times the accuracy, and stands for
    /// nothing; before, it stood for the plane's offset. The claim given is refused too. An
    /// offset by 0.1 lies 8e-7 from it, and stands.
    #[test]
    fn an_offset_leaning_from_its_quadric_stands_for_nothing() {
        let (base, over) = flared();
        let plane = of(&base, &over).unwrap();
        assert!(matches!(plane.surface(), Surface::Plane(_)));
        let up = base
            .normal(Point2::new(1.0, 1.0), [scx_nurbs::Approach::Above; 2])
            .unwrap();
        let sign = if up.as_vec().z > 0.0 { -1.0 } else { 1.0 };
        let far = moved(base.clone(), 100.0 * sign, over);
        // the truth: the offset's own point at the end, and at the middle
        let (end, mid) = (
            far.point(Point2::new(10.0, 2.5)).z,
            far.point(Point2::new(5.0, 2.5)).z,
        );
        assert!((mid + 100.0).abs() < 1e-9, "{mid}");
        let lean = scx_num::fmath::atan(0.004);
        let truth = 100.0 * (1.0 - scx_num::fmath::cos(lean));
        assert!((end - mid - truth).abs() < 1e-5, "{end} {mid} {truth}");
        assert!(truth > 100.0 * 5e-6);
        assert_eq!(of(&far, &over), None);
        let claimed = offset(plane.surface(), Length::from_mm(100.0 * sign)).unwrap();
        let again = StandIn::proved(
            &far,
            claimed,
            over,
            acc(),
            acc(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(again, Err(StandInError::NotWithin { .. })),
            "{again:?}"
        );
        assert!(of(&moved(base, 0.1 * sign, over), &over).is_some());
    }

    /// Row `PF9050`: a cylinder written as a net follows it to roundings in place and direction.
    /// One with a point moved by 1e-9 over a span of 0.05 stays that close to it and leans by 4e-8.
    #[test]
    fn a_net_that_leans_from_its_quadric_does_not_follow_it() {
        let k = Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, 6.0, 3.0).unwrap();
        let n = Surface::Cylinder(k).to_nurbs(&whole).unwrap();
        let over = n.domain();
        let axis = ParamAxis::U;
        let mid = 0.3 * over.x_max();
        let n = (0..4).fold(n, |n, i| {
            n.insert_knot(axis, mid + 0.05 * f64::from(i), 1).unwrap()
        });
        let follows = |n: NurbsSurface<3>, within: f64, lean: f64| {
            let s = Surface::Nurbs(Arc::new(n));
            let claim = of(&s, &over).unwrap();
            let within = Accuracy::new(Length::from_mm(within)).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            claim
                .follows(&s, over, within, lean, &mut budget, &stop)
                .unwrap()
        };
        assert!(follows(n.clone(), 1e-11, 1e-9));
        let mut points = n.points().clone();
        let i = points.rows().count() / 2;
        for p in points.row_mut(i).unwrap() {
            *p = p.map(|x| x * (1.0 + 2.5e-10));
        }
        let knots = |a| n.knot_vector(a).clone();
        let (u, v) = (knots(axis), knots(ParamAxis::V));
        let off = NurbsSurface::new(u, v, points, n.weights().cloned()).unwrap();
        assert!(follows(off.clone(), 5e-9, 1e-6));
        assert!(!follows(off, 5e-9, 1e-9));
    }

    /// Row `PF9050`: a groove's torus written as a net follows it as closely as its chamfer asks. Its
    /// lean is read from the place proved: from the place allowed, 3.6e-9, the torus's own form
    /// would lean by 1.25e-9 with the net's roundings still to come. One with a row moved by 1e-9
    /// leans by more, and does not.
    #[test]
    fn a_torus_net_leans_by_its_own_place_not_by_the_place_allowed() {
        let mm = Length::from_mm;
        let k = Torus::new(Frame::WORLD, mm(12.0), mm(5.0), Sense::Forward).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.3, 0.9, 0.7).unwrap();
        let n = Surface::Torus(k).to_nurbs(&whole).unwrap();
        let over = n.domain();
        let mid = 0.3 * over.y_max() + 0.7 * over.y_min();
        let n = (0..4).fold(n, |n, i| {
            n.insert_knot(ParamAxis::V, mid + 0.01 * f64::from(i), 1)
                .unwrap()
        });
        let follows = |n: NurbsSurface<3>| {
            let s = Surface::Nurbs(Arc::new(n));
            let claim = of(&s, &over).unwrap();
            let within = Accuracy::new(mm(3.6e-9)).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            claim
                .follows(&s, over, within, 1.29e-9, &mut budget, &stop)
                .unwrap()
        };
        assert!(follows(n.clone()));
        let mut points = n.points().clone();
        let (rows, across) = (points.rows().count(), points.row(0).unwrap().len());
        for i in 0..rows {
            let p = &mut points.row_mut(i).unwrap()[across / 2];
            p[2] += 1e-9;
        }
        let knots = |a| n.knot_vector(a).clone();
        let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
        assert!(!follows(
            NurbsSurface::new(u, v, points, n.weights().cloned()).unwrap()
        ));
    }

    /// Row `PF9050`: a cylinder of radius 10 as a net, 1e-8 to a side of the axis, offset to a
    /// radius of 0.1. It is within 1e-7 of the one about the axis, and at its first corner its
    /// normal leans from that one's by 1e-7, though the base's leans by 1e-9.
    #[test]
    fn an_offset_near_its_axis_is_not_said_to_follow_a_cylinder_it_leans_from() {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(0.0, 1e-8, 0.0), Vec3::Z, Vec3::X).unwrap();
        let k = Surface::Cylinder(Cylinder::new(at, mm(10.0), Sense::Forward).unwrap());
        let whole = Extent2d::from_bounds(0.0, 0.0, 6.0, 3.0).unwrap();
        let n = k.to_nurbs(&whole).unwrap();
        let over = n.domain();
        let s = moved(Surface::Nurbs(Arc::new(n)), -9.9, over);
        let thin = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(0.1), Sense::Forward).unwrap());
        let within = Accuracy::new(mm(1e-7)).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let claim = StandIn::proved(&s, thin, over, within, within, &mut budget, &stop).unwrap();
        let p = s.point(over.min());
        let lean = Vec3::from(
            s.normal(over.min(), [scx_nurbs::Approach::Above; 2])
                .unwrap(),
        )
        .cross(
            Vec3::new(p.x, p.y, 0.0)
                .normalized()
                .map(Vec3::from)
                .unwrap(),
        )
        .length();
        assert!(lean > 9e-8, "{lean:e}");
        for most in [5e-9, 1e-8, 5e-8] {
            let follows = claim.follows(&s, over, within, most, &mut budget, &stop);
            assert!(!follows.unwrap(), "{most:e}");
        }
    }

    /// Row `PF6442`: the offsets, either way, of a cylinder, a cone, a sphere (a band of
    /// it, and to its poles) and a torus written as NURBS still stand for their quadrics' offsets, and are proved again as given.
    #[test]
    fn an_offset_of_a_quadric_written_as_nurbs_stands_for_its_offset() {
        let mm = Length::from_mm;
        let f = Frame::WORLD;
        for sense in [Sense::Forward, Sense::Reversed] {
            // a cylinder's `u` is its arc, the others' a turn; a sphere's `v` runs from pole (0)
            // to pole (1)
            let sphere = Surface::Sphere(Sphere::new(f, mm(4.0), sense).unwrap());
            let kinds = [
                (
                    Surface::Cylinder(Cylinder::new(f, mm(4.0), sense).unwrap()),
                    [0.0, 0.0, 6.0, 3.0],
                ),
                (
                    Surface::Cone(Cone::new(f, mm(4.0), 0.4, sense).unwrap()),
                    [0.0, 0.0, 0.9, 3.0],
                ),
                (sphere.clone(), [0.0, 0.1, 0.9, 0.9]),
                (sphere.clone(), [0.0, 0.5, 0.9, 1.0]),
                (sphere.clone(), [0.0, 0.0, 0.9, 0.5]),
                (sphere, [0.0, 0.0, 0.9, 1.0]),
                (
                    Surface::Torus(Torus::new(f, mm(9.0), mm(3.0), sense).unwrap()),
                    [0.0, 0.0, 0.9, 0.6],
                ),
            ];
            for (k, [a, b, c, d]) in kinds {
                let whole = Extent2d::from_bounds(a, b, c, d).unwrap();
                let base = Surface::Nurbs(Arc::new(k.to_nurbs(&whole).unwrap()));
                let dom = base.domain();
                let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (dom.u, dom.v) else {
                    panic!("{dom:?}")
                };
                let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
                for by in [1.0, -1.0] {
                    let what = format!("{k:?} by {by}");
                    // making an offset surface to a pole takes most of a minute, so there the
                    // angle's proof alone is read
                    if matches!(k, Surface::Sphere(_)) && (b == 0.0 || d == 1.0) {
                        let holds = offset_on_quadric(
                            &base,
                            &k,
                            &over,
                            mm(by),
                            mm(1e-9),
                            acc(),
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        );
                        assert_eq!(holds, Ok(true), "{what}");
                        continue;
                    }
                    let off = moved(base.clone(), by, over);
                    let found = of(&off, &over).expect(&what);
                    let truth = offset(&k, mm(by)).unwrap();
                    let p: Point3 = off.point(over.mid());
                    assert!(distance(found.surface(), p) < 1e-6, "{what}");
                    assert!(distance(&truth, p) < 1e-6, "{what}");
                    let again = StandIn::proved(
                        &off,
                        found.surface().clone(),
                        over,
                        acc(),
                        acc(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    assert_eq!(again.as_ref(), Ok(&found), "{what}");
                }
            }
        }
    }

    /// The plane `z = 0` over `[0, 10] x [0, 5]` whose last 1 of `x` rises to `h` along a
    /// parabola.
    fn lifted(h: f64) -> Surface {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 9.0, 10.0, 10.0, 10.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        let pts = [(0.0, 0.0), (4.5, 0.0), (9.5, 0.0), (10.0, h)]
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 5.0, z]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// Row `PF6347`: a rail that runs on past the end of a NURBS surface (a ball rolling off a
    /// quarter tube) reads its end piece continued. A quarter cylinder's exact net goes on round
    /// the cylinder: its claim is proved there, over the box the rail takes, and again as a
    /// record's reader is given it.
    #[test]
    fn a_quarter_cylinders_claim_is_proved_past_its_end() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let k = Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap();
        let q = 2.0 * std::f64::consts::PI;
        let own = Extent2d::from_bounds(0.0, 0.0, q, 3.0).unwrap();
        let s = Surface::Nurbs(Arc::new(k.to_nurbs(&own).unwrap()));
        let claim = StandIn::of(&s, &own, acc, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let rail = Extent2d::from_bounds(0.5, 1.0, 2.25 * q, 1.0).unwrap();
        let on = claim.over_too(&s, &[rail], 1e-11).unwrap();
        assert_eq!(on.over().max().x, 2.25 * q);
        assert_eq!(on.surface(), claim.surface());
        for i in 0..=20 {
            let p = s.point(Point2::new(2.25 * q * f64::from(i) / 20.0, 1.0));
            assert!(
                (scx_num::fmath::hypot(p.x, p.y) - 4.0).abs() < 1e-9,
                "{p:?}"
            );
        }
        let again = StandIn::proved(
            &s,
            claim.surface().clone(),
            on.over(),
            acc,
            acc,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(again, Ok(on));

        // an offset of it is read inside its own domain alone
        let one = Length::from_mm(1.0);
        let def = Offset::new(s, one, own, 1e-6, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let off = Surface::Procedural(Arc::new(Procedural::new(def).unwrap()));
        let claim = StandIn::of(&off, &own, acc, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let past = StandIn::proved(
            &off,
            claim.surface().clone(),
            rail.union(own),
            acc,
            acc,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(past, Err(StandInError::OutsideDomain));
    }

    /// Row `PF6347`: a rail that ends where the surface does may pass its end by its own fit's
    /// rounding, more than its extent is read to. The claim is proved there too: the normals are
    /// read off the end piece's own polynomial, not off a net whose last span is so short.
    #[test]
    fn a_claim_is_proved_a_rounding_past_the_end() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let k = Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap();
        let q = 2.0 * std::f64::consts::PI;
        let own = Extent2d::from_bounds(0.0, 0.0, q, 3.0).unwrap();
        let s = Surface::Nurbs(Arc::new(k.to_nurbs(&own).unwrap()));
        let claim = StandIn::of(&s, &own, acc, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        for past in [5e-12, 8e-12, 1e-9, 1e-3] {
            for rail in [[0.5, 1.0, q + past, 1.0], [-past, 1.0, 1.0, 1.0]] {
                let [a, b, c, d] = rail;
                let rail = Extent2d::from_bounds(a, b, c, d).unwrap();
                let on = claim.over_too(&s, &[rail], 1e-12).unwrap();
                assert!(on.over().min().x <= a && on.over().max().x >= c);
                let again = StandIn::proved(
                    &s,
                    claim.surface().clone(),
                    on.over(),
                    acc,
                    acc,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert_eq!(again, Ok(on), "{past}");
            }
        }
    }

    /// Row `PF6347`: a claim proved over a face's box is proved again over it joined with a
    /// rail's that runs on past it, to the surface's own end; where the surface leaves the
    /// plane past the face the wider claim is refused, not taken.
    #[test]
    fn a_claim_is_widened_only_where_it_is_proved() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let face = Extent2d::from_bounds(0.0, 1.0, 8.0, 4.0).unwrap();
        let rail = Extent2d::from_bounds(2.0, 2.0, 10.0 + 1e-9, 2.5).unwrap();
        let of = |s: &Surface| {
            StandIn::of(s, &face, acc, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap()
        };
        let near = lifted(1e-6);
        let wider = of(&near).over_too(&near, &[rail], 1e-8).unwrap();
        assert_eq!(
            wider.over(),
            Extent2d::from_bounds(0.0, 1.0, 10.0, 4.0).unwrap()
        );
        // 0.5 past the surface's own end the end piece's parabola is at 2.25e-6; 2 past, at 9e-6
        let past = |x: f64| Extent2d::from_bounds(2.0, 2.0, x, 2.5).unwrap();
        let on = of(&near).over_too(&near, &[past(10.5)], 1e-8).unwrap();
        assert_eq!(
            on.over(),
            Extent2d::from_bounds(0.0, 1.0, 10.5, 4.0).unwrap()
        );
        assert!(matches!(
            of(&near).over_too(&near, &[past(12.0)], 1e-8),
            Err(StandInError::NotWithin { .. })
        ));
        let far = lifted(1e-3);
        assert!(matches!(
            of(&far).over_too(&far, &[rail], 1e-8),
            Err(StandInError::NotWithin { .. })
        ));
    }

    /// The plane `z = 0` as the strip `x = 2 u - (1 - rise) u^2 + from`, `y = v`: its tangent along
    /// `u` is `2 rise` at the domain's end `u = 1`, nothing at `1 / (1 - rise)` and turned back
    /// past it, while every point stays on the plane.
    fn turning(from: f64, rise: f64) -> Surface {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        let pts = [0.0, 1.0, 1.0 + rise]
            .iter()
            .flat_map(|&x| [[from + x, 0.0, 0.0], [from + x, 5.0, 0.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// Row `PF6347`: the distance does not carry the side. A strip of the plane whose tangent
    /// runs out near its end and turns back lies on the plane exactly wherever it is read; its claim
    /// holds only as far as its own normal is proved, in the plan and in a record's reader, and
    /// is refused for its side past the turn, however little past.
    #[test]
    fn a_claim_stops_where_the_end_piece_turns_back() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let to = |x: f64| Extent2d::from_bounds(0.0, 0.0, x, 5.0).unwrap();
        let of = |s: &Surface, over: &Extent2d| {
            StandIn::of(s, over, acc, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        // the strip's start, the rise, the ends proved, the ends refused
        let cases: [(f64, f64, &[f64], &[f64]); 4] = [
            // it turns at the end itself
            (0.0, 0.0, &[0.5, 0.99], &[1.0, 1.0 + 5e-12, 1.1, 1.5]),
            // regular at the end, turned 1e-3 past it
            (0.0, 1e-3, &[1.0, 1.0 + 5e-12, 1.0009], &[1.0011, 1.5]),
            // the tangent at the end is 2e-12, and turned 1e-12 past it
            (0.0, 1e-12, &[0.99, 1.0], &[1.0 + 5e-12, 1.0 + 8e-12, 1.1]),
            // the same on coordinates whose rounding is near the tangent's
            (100.0, 1e-12, &[0.99], &[1.0 + 5e-12, 1.0 + 8e-12, 1.1]),
        ];
        for (from, rise, good, bad) in cases {
            let s = turning(from, rise);
            let claim = of(&s, &to(0.5)).unwrap();
            assert!(matches!(claim.surface(), Surface::Plane(_)));
            let again = |x: f64| {
                StandIn::proved(
                    &s,
                    claim.surface().clone(),
                    to(x),
                    acc,
                    acc,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .map(|c| c.over())
            };
            for &x in good {
                assert_eq!(again(x), Ok(to(x)), "{from} {rise} {x}");
                // the plan recognises a face's box, which its surface's domain holds
                if x <= 1.0 {
                    assert!(of(&s, &to(x)).is_some(), "{from} {rise} {x}");
                }
            }
            if bad.contains(&1.0) {
                assert_eq!(of(&s, &to(1.0)), None);
            }
            for &x in bad {
                assert_eq!(again(x), Err(StandInError::Side), "{from} {rise} {x}");
                let rail = Extent2d::from_bounds(0.2, 1.0, x, 1.0).unwrap();
                assert_eq!(
                    claim.over_too(&s, &[rail], 1e-12).map(|c| c.over()),
                    Err(StandInError::Side),
                    "{from} {rise} {x}"
                );
            }
        }
    }

    /// The bilinear patch `S(u, v) = (u (v - e), v, 1)` on the unit square: on the plane `z = 1`
    /// exactly, its row `v = 0` as long as `e`.
    fn tapered(e: f64) -> Surface {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [-e, 0.0, 1.0],
            [1.0 - e, 1.0, 1.0],
        ];
        let n = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// Row `PF6347`: a row as short as its rounding is not a pole. With `e = 2^-52` the patch's
    /// normal is `v - e`: turned over on the strip below `e`, so its claim over the whole square is
    /// refused, as the plan's own box is short of it. The triangle, `e = 0`, is claimed whole.
    #[test]
    fn a_row_within_its_rounding_is_not_a_pole() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let of = |s: &Surface| {
            StandIn::of(s, &whole, acc, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap()
        };
        let again = |s: &Surface, k: &StandIn, over: Extent2d| {
            StandIn::proved(
                s,
                k.surface().clone(),
                over,
                acc,
                acc,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let exact = tapered(0.0);
        let claim = of(&exact);
        assert_eq!(claim.over(), whole);
        assert_eq!(again(&exact, &claim, whole), Ok(claim));

        let e = f64::EPSILON;
        let spread = tapered(e);
        let Surface::Nurbs(n) = &spread else { return };
        assert_eq!(
            n.boundary_collapsed(scx_nurbs_surface::Boundary::VMin, 0.0),
            Ok(true)
        );
        let claim = of(&spread);
        let Surface::Plane(k) = claim.surface() else {
            unreachable!("{claim:?}")
        };
        assert!(k.frame().z().as_vec().z > 0.0);
        assert_eq!(again(&spread, &claim, whole), Err(StandInError::Side));
        assert!(claim.over().min().y > e && claim.over().min().y < 1e-4);
        assert_eq!(claim.over().max(), whole.max());
        assert_eq!(again(&spread, &claim, claim.over()), Ok(claim));
    }

    /// Row `PF6347`: the same patch with one more knot before its start, and the row that knot adds
    /// a true point: the surface is not drawn from that row, and `v - e` still turns over below `e`.
    #[test]
    fn a_row_no_point_is_drawn_from_makes_no_pole() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let e = f64::EPSILON;
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![-1.0, 0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 1.0],
            [-e, 0.0, 1.0],
            [1.0 - e, 1.0, 1.0],
        ];
        let n = NurbsSurface::new(ku, kv, Net::new(2, 3, pts).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        assert_eq!(s.point(Point2::new(1.0, 0.0)).x, -e);
        let claim = StandIn::of(&s, &whole, acc, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let again = |over| {
            StandIn::proved(
                &s,
                claim.surface().clone(),
                over,
                acc,
                acc,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        assert_eq!(again(whole), Err(StandInError::Side));
        assert!(claim.over().min().y > e);
        assert_eq!(again(claim.over()).as_ref(), Ok(&claim));
    }

    /// Row `PF6347`: a cone has no normal at its apex, so no claim reaches it: a NURBS cone, or a
    /// revolved line, down to its apex is claimed short of it, and refused over the whole box. The
    /// same cone cut off above the apex is claimed whole.
    #[test]
    fn a_cones_claim_stops_short_of_its_apex() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let k = Cone::new(Frame::WORLD, Length::from_mm(0.0), 0.5, Sense::Forward).unwrap();
        for (from, reaches) in [(0.0, true), (0.5, false)] {
            let part = Extent2d::from_bounds(0.0, from, 0.4, 5.0).unwrap();
            let n = Surface::Cone(k).to_nurbs(&part).unwrap();
            let whole = n.domain();
            let s = Surface::Nurbs(Arc::new(n));
            let claim = StandIn::of(&s, &whole, acc, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap();
            assert!(matches!(claim.surface(), Surface::Cone(_)));
            let again = |over| {
                StandIn::proved(
                    &s,
                    claim.surface().clone(),
                    over,
                    acc,
                    acc,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
            };
            assert_eq!(again(claim.over()).as_ref(), Ok(&claim), "{from}");
            assert_eq!(claim.over() == whole, !reaches, "{from}");
            assert_eq!(again(whole).is_err(), reaches, "{from}");
        }
    }

    /// Row `PF6347`: the copy a box starts on is not guessed. A fan about the origin in the plane
    /// `z = 0`, closed with period 0.1, runs back on its last fifth. A box from 1 starts a rounding before
    /// the cut (`1` is not ten times the number `0.1`), so it holds the end of the part that runs back,
    /// and its claim is refused; one from just past the cut is proved.
    #[test]
    fn a_box_from_the_cut_holds_the_side_before_it() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.1]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = [0.0_f64, 100.0, 200.0, 300.0, 380.0, 0.0]
            .iter()
            .flat_map(|t| {
                let (s, c) = scx_num::fmath::sin_cos(t.to_radians());
                [[c, s, 0.0], [2.0 * c, 2.0 * s, 0.0]]
            })
            .collect();
        let n = NurbsSurface::new(ku, kv, Net::new(6, 2, pts).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let near = Extent2d::from_bounds(0.001, 0.0, 0.019, 1.0).unwrap();
        let claim = StandIn::of(&s, &near, acc, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let again = |a: f64, b: f64| {
            let over = Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap();
            StandIn::proved(
                &s,
                claim.surface().clone(),
                over,
                acc,
                acc,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map(|c| c.over())
        };
        assert_eq!(again(1.0, 1.02), Err(StandInError::Side));
        assert!(again(1.001, 1.019).is_ok());
        assert!(again(0.0, 0.02).is_ok());

        // used on another turn, the scope is not left by the rounding of the period: `1` is on the
        // part that runs back, `1.005` inside the scope; neither is a scope grown over the first
        let over = Extent2d::from_bounds(0.0, 0.0, 0.02, 1.0).unwrap();
        let first = StandIn { over, ..claim };
        let rail = |u: f64| Extent2d::from_bounds(u, 0.0, u, 1.0).unwrap();
        assert!(s.normal(Point2::new(1.0, 0.5), ABOVE).unwrap().as_vec().z > 0.0);
        assert!(s.normal(Point2::new(1.005, 0.5), ABOVE).unwrap().as_vec().z < 0.0);
        assert!(!first.holds(&s, &rail(1.0), 1e-12));
        assert!(first.holds(&s, &rail(1.005), 1e-12));
        assert_eq!(
            first.over_too(&s, &[rail(1.0)], 1e-12),
            Err(StandInError::Side)
        );
        // a scope grown to a box on another turn holds that box
        let wide = rail(1.03);
        let grown = first.over_too(&s, &[wide], 1e-12).unwrap();
        assert!(!first.holds(&s, &wide, 1e-12) && grown.holds(&s, &wide, 1e-12));
    }

    /// Row `PF6347`: a box across the cut of a closed net, or on another copy of it, is proved on the
    /// net's own copy.
    #[test]
    fn a_closed_nets_claim_is_proved_across_its_cut() {
        let acc = Accuracy::new(Length::from_mm(5e-6)).unwrap();
        let k = Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap();
        let turn = 8.0 * std::f64::consts::PI;
        let own = Extent2d::from_bounds(0.0, 0.0, turn, 3.0).unwrap();
        let n = k.to_nurbs(&own).unwrap().with_period(ParamAxis::U).unwrap();
        assert!(n.period(ParamAxis::U).is_some());
        let s = Surface::Nurbs(Arc::new(n));
        let near = Extent2d::from_bounds(1.0, 0.5, 5.0, 2.0).unwrap();
        let claim = StandIn::of(&s, &near, acc, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        for [a, b] in [
            [-2.0, 3.0],
            [turn - 1.0, turn + 1.0],
            [turn + 1.0, turn + 4.0],
            [0.0, turn],
            [-1.0, turn + 1.0],
        ] {
            let over = Extent2d::from_bounds(a, 0.5, b, 2.0).unwrap();
            let on = |surface: Surface| {
                StandIn::proved(
                    &s,
                    surface,
                    over,
                    acc,
                    acc,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .map(|c| c.over())
            };
            assert_eq!(on(claim.surface().clone()), Ok(over), "{a} {b}");
            let (turned, _) = claim.surface().reversed(ParamAxis::V);
            assert_eq!(on(turned), Err(StandInError::Side), "{a} {b}");
        }
    }

    /// A quarter of the disc of radius 10 in the plane `z = 0`, its centre a pole row, whose
    /// first 0.002 of radius rises to `h` at the centre along a parabola: it leans from the
    /// plane by `h / 0.001` there. The radius runs along `v`, or along `u` with `turned`, from
    /// the centre, or toward it with `inward`.
    fn dimpled(h: f64, turned: bool, inward: bool) -> (Surface, Extent2d) {
        let w = 0.002;
        let (inner, outer) = if inward {
            (10.0 - w, [10.0, (10.0 + w) / 2.0, w / 2.0, 0.0])
        } else {
            (w, [0.0, w / 2.0, (10.0 + w) / 2.0, 10.0])
        };
        let radii = KnotVector::new(2, vec![0.0, 0.0, 0.0, inner, 10.0, 10.0, 10.0]).unwrap();
        let turn = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let arc = [
            ([1.0, 0.0], 1.0),
            ([1.0, 1.0], std::f64::consts::FRAC_1_SQRT_2),
            ([0.0, 1.0], 1.0),
        ];
        let at = |([x, y], c): ([f64; 2], f64), r: f64| {
            ([r * x, r * y, if r == 0.0 { h } else { 0.0 }], c)
        };
        let all: Vec<([f64; 3], f64)> = if turned {
            outer.iter().flat_map(|&r| arc.map(|a| at(a, r))).collect()
        } else {
            arc.iter().flat_map(|&a| outer.map(|r| at(a, r))).collect()
        };
        let (points, weights) = all.into_iter().unzip();
        let (nu, nv) = if turned { (4, 3) } else { (3, 4) };
        let (u, v) = if turned { (radii, turn) } else { (turn, radii) };
        let (du, dv) = if turned { (10.0, 1.0) } else { (1.0, 10.0) };
        let n = NurbsSurface::new(
            u,
            v,
            Net::new(nu, nv, points).unwrap(),
            Some(Net::new(nu, nv, weights).unwrap()),
        )
        .unwrap();
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(0.0, 0.0, du, dv).unwrap(),
        )
    }

    /// Row `PF6442`: at a pole the angle is bounded too. A flat disc's offset by 100 is proved
    /// the plane's offset, its centre a pole row on any of the four sides. With its centre
    /// raised 2^-18 (3.8e-6, so that its weighted row is one point as numbers) over the last 0.002 it
    /// leans by 0.004 there, its offset by 100 is 7e-4 off, and is not proved; an offset by 0.1 adds
    /// 7e-7 to the 3.8e-6 and is.
    #[test]
    fn an_offset_leaning_at_a_pole_is_not_proved() {
        let plane = Surface::Plane(crate::Plane::new(Frame::WORLD));
        let lift = 1.0 / 262_144.0;
        let holds = |h: f64, turned: bool, inward: bool, d: f64| {
            let (base, over) = dimpled(h, turned, inward);
            offset_on_quadric(
                &base,
                &plane,
                &over,
                Length::from_mm(d),
                Length::from_mm(h),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        for turned in [false, true] {
            for inward in [false, true] {
                let what = format!("turned {turned} inward {inward}");
                assert!(holds(0.0, turned, inward, 100.0), "{what}");
                assert!(!holds(lift, turned, inward, 100.0), "{what}");
                assert!(holds(lift, turned, inward, 0.1), "{what}");
            }
        }
    }

    /// Row `PF6442`: a row as short as its rounding is not a pole. The patch `(u (v + e), v, 1 + e u)`,
    /// `e = 2^-52`, is within `e` of the plane `z = 1` and its normal `(-e, e u, v + e)` points up
    /// everywhere, but near the row `v = 0` it leans: at `v = 2^-42` the offset by 100 is 5.9e-5
    /// short of `z = 101`, twelve times the accuracy. Over the whole square nothing is proved, by
    /// the bound or by the claim, and no offset surface is made; short of the row the offset stands
    /// for its plane.
    #[test]
    fn an_offset_leaning_at_a_row_within_its_rounding_is_not_proved() {
        let e = f64::EPSILON;
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [e, 0.0, 1.0 + e],
            [1.0 + e, 1.0, 1.0 + e],
        ];
        let n = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
        let base = Surface::Nurbs(Arc::new(n));
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        // the truth, from the normal in closed form
        let v = 1.0 / 4_398_046_511_104.0;
        let z = (v + e) / ((v + e) * (v + e) + e * e * 1.25).sqrt();
        let short = 100.0 * (1.0 - z);
        assert!((short - 5.95e-5).abs() < 1e-7, "{short}");

        let plane = Surface::Plane(crate::Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 1.0),
                Frame::WORLD.z().as_vec(),
                Frame::WORLD.x().as_vec(),
            )
            .unwrap(),
        ));
        let holds = |base: &Surface, over: &Extent2d| {
            offset_on_quadric(
                base,
                &plane,
                over,
                Length::from_mm(100.0),
                Length::from_mm(1e-15),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(!holds(&base, &whole));
        let clear = clear_of_poles(&base, &whole, false);
        assert!(clear.min().y > 0.0 && holds(&base, &clear));

        // no offset surface is made over the row itself: its normal has no bound there
        let made = Offset::new(
            base.clone(),
            Length::from_mm(100.0),
            whole,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(made.is_err());
        let off = moved(base, 100.0, clear);
        let claim = of(&off, &clear).unwrap();
        assert_eq!(claim.over(), clear);
        let again = |over| {
            StandIn::proved(
                &off,
                claim.surface().clone(),
                over,
                acc(),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        assert!(again(whole).is_err());
        assert_eq!(again(clear).as_ref(), Ok(&claim));

        // the same patch with one more knot before its start: the row that knot adds is a true
        // point, but no point of the surface is drawn from it
        let kv = KnotVector::new(1, vec![-1.0, 0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 1.0],
            [e, 0.0, 1.0 + e],
            [1.0 + e, 1.0, 1.0 + e],
        ];
        let n = NurbsSurface::new(k(), kv, Net::new(2, 3, pts).unwrap(), None).unwrap();
        assert!(!n.one_point_exactly(ParamAxis::U, 0.0));
        let base = Surface::Nurbs(Arc::new(n));
        assert!(!holds(&base, &whole));
        assert!(holds(&base, &clear_of_poles(&base, &whole, false)));
    }

    /// Row `PF6442`: a sphere's pole row whose weighted points were rounded is no exact pole: an
    /// offset is proved short of it, not over it.
    #[test]
    fn an_offset_of_a_sphere_with_rounded_poles_is_proved_short_of_them() {
        let k = Surface::Sphere(
            Sphere::new(Frame::WORLD, Length::from_mm(4.1), Sense::Forward).unwrap(),
        );
        let part = Extent2d::from_bounds(0.0, 0.0, 0.9, 1.0).unwrap();
        let n = k.to_nurbs(&part).unwrap();
        let whole = n.domain();
        assert!(!n.one_point_exactly(ParamAxis::U, whole.max().y));
        let base = Surface::Nurbs(Arc::new(n));
        let holds = |over: &Extent2d| {
            offset_on_quadric(
                &base,
                &k,
                over,
                Length::from_mm(1.0),
                Length::from_mm(1e-9),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(!holds(&whole));
        assert!(holds(&clear_of_poles(&base, &whole, false)));
    }

    /// Row `PF6442`: the bound reads at most 4096 pieces, and a net that needs one more is not
    /// proved, though every piece of it settles at once. A flat sheet of `64 x 64` patches, each
    /// its own piece, stands for its plane when offset; one of `65 x 64` does not.
    #[test]
    fn an_offsets_bound_reads_no_more_than_4096_pieces() {
        let knots = |n: u32| {
            let inner = (0..=n).map(f64::from);
            let all = std::iter::once(0.0)
                .chain(inner)
                .chain(std::iter::once(f64::from(n)));
            KnotVector::new(1, all.collect()).unwrap()
        };
        let plane = Surface::Plane(crate::Plane::new(Frame::WORLD));
        let holds = |across: u32| {
            let pts = (0..=across)
                .flat_map(|i| (0..=64).map(move |j| [f64::from(i), f64::from(j), 0.0]))
                .collect();
            let net = Net::new(across as usize + 1, 65, pts).unwrap();
            let n = NurbsSurface::new(knots(across), knots(64), net, None).unwrap();
            let whole = n.domain();
            offset_on_quadric(
                &Surface::Nurbs(Arc::new(n)),
                &plane,
                &whole,
                Length::from_mm(1.0),
                Length::from_mm(1e-9),
                acc(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        assert_eq!(holds(64), Ok(true));
        assert_eq!(holds(65), Ok(false));
    }
}
