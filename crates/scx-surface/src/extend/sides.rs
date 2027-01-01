// Written for solidcorex. Apache-2.0.
//! A NURBS surface extended by a distance past every side of its domain in turn
//! ([`extend_sides`]): the pin's `Surface::extended_sides` (`surface/extend/sides.rs`,
//! `extended_in_turn`) on a B-spline, PF1239.
//!
//! Each side, in the pin's `BoxSide::ALL` order (`u` low, `u` high, `v` low, `v` high), is
//! extended on the domain the sides before it left ([`extend_by_distance_at`]), the length
//! across measured at the source's own domain along the side, as the pin's. A side is left,
//! and said so, where the source closes in its direction ([`closes`] at the pin's scaled
//! tolerance: a full turn, an extension would lap it), where it is one point (a pole), or
//! where the distance is below the side's least step ([`SurfaceError::BelowLeastStep`], the
//! pin's `SideExtension::Unchanged`). Natural round an edge row that closes on an ellipse is
//! asked a quarter of the turn left open at most ([`SideGrown::UpToLimit`]), and a side whose
//! rows make the turn already is closed (solidcore#3481). Every other side is extended or refused with its own
//! error.
//!
//! Against the pin: the pin measures every extended side again at the source's box once all
//! are done, and refuses one short of the distance. Here each extension keeps the net it
//! stands on bit for bit (a mirror or a continuation adds rows past the end only), so a later
//! side changes nothing over the source's extent along an earlier side, where that side was
//! measured: the second measure would read the same length, and is not made. The pin's
//! naming of a shorter distance that works after a `NotExact` refusal (a loop of halvings
//! whose only output is the refusal's message) is not ported: the refusal is the same.
//! Analytic kinds are their callers' (a plane or a cylinder is grown in its own closed form).
//!
//! **Procedural surfaces** ([`extend_sides_over`], the pin's non-B-spline arms of
//! `extended_in_turn`, ledger-surface-5): over a face box, a blend, a revolution, an extrusion
//! or an offset grows side by side as [`extend_by_distance_at`] (or
//! [`extend_offset_by_distance`]) grows each. What a side is (closed, one point, a turn of
//! Natural) is read on the surface's exact NURBS form over the face, as the pin reads it on the
//! source: a NURBS surface itself, a blend's exact net, a revolution's or extrusion's exact
//! form, an offset's base (its sides mapped where the offset runs against it). A revolution's
//! sides round its axis (`u`) are left ([`SideGrown::AroundAxis`], the pin's `AroundAxis`). A
//! blend's spine is always its `u` here, so the pin's order of spine sides first is the order
//! below. An offset is measured at the middle of the grown box's side, not the face's (its
//! extension measures on the base over the box it is given).
//!
//! **A revolution of one circle arc** (the pin's `revolution_turned_on`, ledger-surface-7): a
//! torus but for its label, so its sides round the axis are turned on as a torus's are
//! ([`turned_side`]), the pin's arm before every other side. The pin reads the arc off the
//! generator's NURBS form (`generator_is_circle`) and proves the form on the torus it reads
//! (`lies_on`); here the generator's exact NURBS form ([`Revolution::generator_nurbs`]) is
//! proved one circle ([`scx_curve::Curve::as_arc`]) whose plane holds the axis, within the
//! pin's `1e-9 (1 + size)`. The turn is closed form: the face box's `u` widened by the angle
//! that is `distance` along the parallel through the side's middle (its radius times the
//! angle, as the pin measures it), at most a quarter of the turn the face leaves open (the
//! pin's cap, said so: [`SideGrown::UpToLimit`]). The surface is the same revolution, which
//! is exact past the box at any angle (the pin rebuilds a torus B-spline and proves it; there
//! is nothing to prove here). Against the pin: the pin solves the angle by bisection on its
//! continued net to `1e-12` of the length; here it is `distance / radius` directly. A
//! revolution of any other generator keeps the pin's answer ([`SideGrown::AroundAxis`]),
//! though its turn would be as exact (pin-shape: the gate is the pin's, not a limit here).
//! An offset of a revolution (one level) takes its base's sides round the axis: turned on
//! as above where the base is a circle arc's, measured on the base as the pin measures under
//! its offsets, and offset again over the turned box ([`super::offset_over`], as
//! [`extend_offset_by_distance`] offsets its grown base); left round the axis otherwise, as
//! the pin leaves any other revolution's.

use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{Boundary, ParamAxis, SideRows};

use scx_num::budget::{Budget, Stop};
use scx_nurbs_surface::NurbsSurface;

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::vector2d::Point2;

use super::mirror::{Turn, natural_turn};
use super::{
    ByDistance, ContinueAs, extend_by_distance_at, extend_by_distance_at_paid,
    extend_offset_by_distance,
};
use crate::Size;
use crate::procedural::{Definition, Revolution, TURN};
use crate::{Result, Surface, SurfaceError};

/// The pin's relative tolerance in `generator_is_circle` (`surface/offset_surface.rs`): its
/// spans' legs, centres and radii agree within `1e-9 (1 + size)`.
const PIN_CIRCLE: f64 = 1e-9;

/// The sides in the pin's `BoxSide::ALL` order.
const SIDES: [Boundary; 4] = [
    Boundary::UMin,
    Boundary::UMax,
    Boundary::VMin,
    Boundary::VMax,
];

/// What [`extend_sides`] did at one side of the source's domain (the pin's `SideExtension`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SideGrown {
    /// Extended by the distance.
    Extended,
    /// Left: the surface closes in the side's direction.
    Closed,
    /// Left: the side is one point.
    Collapsed,
    /// Left: the distance is below the side's least step.
    Unchanged,
    /// Extended less than asked (Natural): a quarter of the turn the source's edge rows leave
    /// open before their ellipse closes, where that is shorter than the distance
    /// (solidcore#3481).
    UpToLimit,
    /// Left: a revolution's side round its axis (the pin's `AroundAxis`).
    AroundAxis,
}

/// A NURBS surface extended past its sides ([`extend_sides`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ExtendedSides {
    /// The result, on the source's parameters, the source's net kept inside.
    pub surface: Surface,
    /// Its domain: the source's, grown past each side extended.
    pub to: Extent2d,
    /// What was done at each side, in the pin's `BoxSide::ALL` order.
    pub sides: [SideGrown; 4],
    /// What the result owes, for the caller to note on its operation: the closure test's
    /// [`Owed::SurfaceClosure`] (sampled, as the pin's `base_is_closed`), and any side's
    /// [`ByDistance::retried`].
    pub owed: Vec<Owed>,
}

/// NURBS surface `surface` extended `distance` past each side of its domain in turn, as `how`
/// says (module docs).
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for a surface that is not a NURBS one; those of
/// [`extend_by_distance_at`] at the first side refused, other than
/// [`SurfaceError::BelowLeastStep`] (the side is left).
pub fn extend_sides(surface: &Surface, how: ContinueAs, distance: f64) -> Result<ExtendedSides> {
    let Surface::Nurbs(source) = surface else {
        return Err(SurfaceError::NotExtendable {
            axis: ParamAxis::U,
            kind: "surface other than a NURBS one, on every side",
        });
    };
    in_turn(surface, source.domain(), how, [Some(distance); 4], None)
}

/// `surface` over its face box `face` extended `distance` past each side of the box in turn,
/// as `how` says: a NURBS surface as [`extend_sides`], a blend, a revolution, an extrusion or
/// an offset by its own extension (module docs, procedural surfaces). `budget` and `stop` are
/// an offset's refit's.
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for an analytic kind, a sweep, a surface in a volume map or
/// a drafted wall; those of [`extend_by_distance_at`] and [`extend_offset_by_distance`] at
/// the first side refused, other than [`SurfaceError::BelowLeastStep`] (the side is left).
pub fn extend_sides_over(
    surface: &Surface,
    face: Extent2d,
    how: ContinueAs,
    distance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ExtendedSides> {
    in_turn(
        surface,
        face,
        how,
        [Some(distance); 4],
        Some((budget, stop)),
    )
}

/// [`extend_sides_over`] with a distance of its own past each side, in the pin's
/// `BoxSide::ALL` order: a side whose entry is `None` is left as it is
/// ([`SideGrown::Unchanged`]). The one entry for a caller that grows only some sides (an
/// offset face continued Ruled only past the sides where its neighbours' offsets part from
/// its own, row PF2409).
///
/// # Errors
///
/// Those of [`extend_sides_over`], at the sides asked.
pub fn extend_sides_over_by(
    surface: &Surface,
    face: Extent2d,
    how: ContinueAs,
    distances: [Option<f64>; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ExtendedSides> {
    in_turn(surface, face, how, distances, Some((budget, stop)))
}

/// The exact NURBS form `surface`'s sides are read on over face box `face` (module docs),
/// with the axes along which it runs against the surface (an offset's flipped base); `None`
/// for a kind with no such form.
pub(super) fn form_of(
    surface: &Surface,
    face: Extent2d,
) -> Result<Option<(NurbsSurface<3>, [bool; 2])>> {
    Ok(match surface {
        Surface::Nurbs(n) => Some(((**n).clone(), [false; 2])),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(_) => p.exact_net().map(|n| (n.clone(), [false; 2])),
            Definition::Revolution(_) | Definition::Extrusion(_) => {
                Some((p.to_nurbs(&face)?, [false; 2]))
            }
            Definition::Offset(o) => {
                let flip = o.flip();
                form_of(o.base(), super::flipped(face, flip))?
                    .map(|(n, f)| (n, [f[0] != flip[0], f[1] != flip[1]]))
            }
            _ => None,
        },
        _ => None,
    })
}

/// `side` on a form that runs against its surface along the axes `flip`.
pub(super) const fn side_on(side: Boundary, flip: [bool; 2]) -> Boundary {
    match (side, flip) {
        (Boundary::UMin, [true, _]) => Boundary::UMax,
        (Boundary::UMax, [true, _]) => Boundary::UMin,
        (Boundary::VMin, [_, true]) => Boundary::VMax,
        (Boundary::VMax, [_, true]) => Boundary::VMin,
        (s, _) => s,
    }
}

/// The sides of `surface`'s face box `face` in turn (the pin's `extended_in_turn`).
fn in_turn(
    surface: &Surface,
    face: Extent2d,
    how: ContinueAs,
    distances: [Option<f64>; 4],
    mut refit: Option<(&mut Budget, &Stop)>,
) -> Result<ExtendedSides> {
    let not_kind = || SurfaceError::NotExtendable {
        axis: ParamAxis::U,
        kind: "surface with no exact NURBS form, on every side",
    };
    let (form, flip) = form_of(surface, face)?.ok_or_else(not_kind)?;
    let is_offset = matches!(surface, Surface::Procedural(p)
        if matches!(p.definition(), Definition::Offset(_)));
    let is_revolution = matches!(surface, Surface::Procedural(p)
        if matches!(p.definition(), Definition::Revolution(_)));
    // A revolution of one circle arc: its sides round the axis turn on as a torus's.
    let torus = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) if generator_is_circle(r) => Some(r),
            _ => None,
        },
        _ => None,
    };
    // The face on the form: an offset's base runs on its own parameters.
    let form_face = if is_offset {
        let mut own = surface;
        let mut f = face;
        while let Surface::Procedural(p) = own
            && let Definition::Offset(o) = p.definition()
        {
            f = super::flipped(f, o.flip());
            own = o.base();
        }
        f
    } else {
        face
    };
    // Closure is read once per direction, on the form, as the pin reads it at the face.
    let (closed_u, closed_v) = (
        closes(&form, ParamAxis::U, Tol::Scaled),
        closes(&form, ParamAxis::V, Tol::Scaled),
    );
    let mut owed = vec![Owed::SurfaceClosure];
    let mut current = surface.clone();
    let mut dom = face;
    // An offset (one level) of a revolution, and its base's box once a side round the axis is
    // turned on, offset again before the `v` sides grow (or at the end): one refit for both.
    let offset_turn = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => match o.base() {
                Surface::Procedural(bp) => match bp.definition() {
                    Definition::Revolution(r) => Some((o, r)),
                    _ => None,
                },
                _ => None,
            },
            _ => None,
        },
        _ => None,
    };
    let mut turned: Option<Extent2d> = None;
    let mut sides = [SideGrown::Unchanged; 4];
    for ((done, side), distance) in sides.iter_mut().zip(SIDES).zip(distances) {
        // A side not asked is left as it is.
        let Some(distance) = distance else {
            continue;
        };
        let is_u = matches!(side, Boundary::UMin | Boundary::UMax);
        if (is_u && closed_u) || (!is_u && closed_v) {
            *done = SideGrown::Closed;
            continue;
        }
        let on_form = side_on(side, flip);
        if form.boundary_collapsed(on_form, 0.0).unwrap_or(false) {
            *done = SideGrown::Collapsed;
            continue;
        }
        // An offset of a revolution: its sides round the axis are its base's, turned on as a
        // torus's where the base's generator is a circle arc (measured on the base, as the
        // pin's `revolution_turned_on` under its offsets); the base's turned box is offset
        // again once both are turned (below). Left round the axis otherwise.
        if is_u && let Some((o, r)) = offset_turn {
            *done = if generator_is_circle(r) {
                let at = turned.unwrap_or_else(|| super::flipped(dom, o.flip()));
                let (grown, to) = turned_side(
                    o.base(),
                    r,
                    super::flipped(face, o.flip()),
                    at,
                    side_on(side, o.flip()),
                    distance,
                )?;
                if matches!(grown, SideGrown::Extended | SideGrown::UpToLimit) {
                    turned = Some(to);
                }
                grown
            } else {
                SideGrown::AroundAxis
            };
            continue;
        }
        if let (Some((o, _)), Some(base_to)) = (offset_turn, turned.take()) {
            let Some((budget, stop)) = refit.as_mut() else {
                return Err(not_kind());
            };
            (current, dom) = super::offset_over(o, o.base().clone(), base_to, budget, stop)?;
        }
        // A revolution's `u` turns round its axis: those sides are left, but for one of a
        // circle arc's, turned on as a torus's.
        if is_revolution && is_u {
            *done = match torus {
                Some(r) => {
                    let (grown, to) = turned_side(surface, r, face, dom, side, distance)?;
                    dom = to;
                    grown
                }
                None => SideGrown::AroundAxis,
            };
            continue;
        }
        // Measured at the face: the grown domain with its extent along the side cut back to
        // the source's.
        let at = if is_u {
            Extent2d::from_intervals(dom.x_interval(), face.y_interval())
        } else {
            Extent2d::from_intervals(face.x_interval(), dom.y_interval())
        };
        // Natural round an edge row that closes on an ellipse: up to a quarter of the turn
        // the source leaves open there, and said so; a source proved a full turn there
        // already is closed (the pin's arm, solidcore#3481). Read on the form at the face.
        let mut ask = distance;
        if how == ContinueAs::Natural {
            match natural_turn(&form, form_face, form_face, on_form) {
                Some(Turn::Closed) => {
                    *done = SideGrown::Closed;
                    continue;
                }
                Some(Turn::Across(lower, _)) => ask = ask.min(0.25 * lower),
                None => {}
            }
        }
        // Tangent past straight rows is Ruled, read on the source's form (the pin's
        // `continuity_at`, #30942): a side grown Ruled past the rows' reach before is in the
        // product form, whose rows across are not each straight, though its lines are.
        let by = if how == ContinueAs::Tangent
            && SideRows::of(&form, on_form).is_ok_and(|rows| rows.is_straight())
        {
            ContinueAs::Ruled
        } else {
            how
        };
        let grown = if is_offset {
            let Some((budget, stop)) = refit.as_mut() else {
                return Err(not_kind());
            };
            extend_offset_by_distance(&current, dom, side, ask, by, budget, stop)
        } else {
            match refit.as_mut() {
                Some((budget, stop)) => {
                    extend_by_distance_at_paid(&current, dom, at, side, ask, by, budget, stop)
                }
                None => extend_by_distance_at(&current, dom, at, side, ask, by),
            }
        };
        match grown {
            Ok(ByDistance {
                extended,
                to,
                retried,
                ..
            }) => {
                current = extended.surface;
                dom = to;
                owed.extend(retried);
                *done = if ask < distance {
                    SideGrown::UpToLimit
                } else {
                    SideGrown::Extended
                };
            }
            Err(SurfaceError::BelowLeastStep { .. }) => *done = SideGrown::Unchanged,
            Err(e) => return Err(e),
        }
    }
    if let (Some((o, _)), Some(base_to)) = (offset_turn, turned) {
        let Some((budget, stop)) = refit.as_mut() else {
            return Err(not_kind());
        };
        (current, dom) = super::offset_over(o, o.base().clone(), base_to, budget, stop)?;
    }
    Ok(ExtendedSides {
        surface: current,
        to: dom,
        sides,
        owed,
    })
}

/// Whether revolution `r`'s generator is an arc of one circle in a plane through the axis, so
/// the revolution is a torus but for its label (the pin's `generator_is_circle` and the
/// `lies_on` proof `revolution_turned_on` makes): its exact NURBS form proved within the pin's
/// `1e-9 (1 + size)` of one circle arc ([`Curve::as_arc`]), the circle's normal square to the
/// axis and its centre in the plane through the axis, within the same.
fn generator_is_circle(r: &Revolution) -> bool {
    let Some(n) = r.generator_nurbs() else {
        return false;
    };
    let over = n.domain();
    let size = n
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let tol = PIN_CIRCLE * (1.0 + size);
    let Some((circle, _)) = Curve::Nurbs(n.into()).as_arc(over, tol) else {
        return false;
    };
    let normal = circle.frame().z().as_vec();
    let axis = r.axis().as_vec();
    let rho = circle.radius().mm();
    (normal.dot(axis) * rho).abs() <= tol
        && (circle.frame().origin() - r.origin()).dot(normal).abs() <= tol
}

/// Side `side` (`u` low or high) of revolution `surface` (`r`, a circle arc's), at `dom`'s,
/// turned on round the axis by `distance` along the parallel through the middle of the face
/// box `face`'s side, at most a quarter of the turn `face` leaves open (module docs): what was
/// done and the grown box. The side is [`SideGrown::Closed`] where `face` leaves no turn open,
/// [`SideGrown::Unchanged`] where the turn rounds to no change of `u`.
///
/// # Errors
///
/// [`SurfaceError::Degenerate`] (radius) where the side's middle is on the axis (the pin's
/// `PointOnAxis`), or its distance from the axis is not finite.
fn turned_side(
    surface: &Surface,
    r: &Revolution,
    face: Extent2d,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
) -> Result<(SideGrown, Extent2d)> {
    let low = side == Boundary::UMin;
    let u_face = if low { face.x_min() } else { face.x_max() };
    let x = surface.point(Point2::new(u_face, face.y_interval().mid()));
    let w = x - r.origin();
    let axis = r.axis().as_vec();
    let radius = (w - axis * w.dot(axis)).length();
    if !(radius.is_finite() && radius > 0.0) {
        return Err(SurfaceError::Degenerate {
            size: Size::Radius,
            value: radius,
        });
    }
    // The turn the face leaves open (its `u` is one turn per unit); a quarter of it at most
    // (the pin's cap, so the sheet never laps itself). A turn not proved open (NaN too) is
    // closed.
    let open = TAU * (1.0 - face.x_interval().length());
    if open.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Ok((SideGrown::Closed, dom));
    }
    let quarter = 0.25 * open;
    let wanted = distance / radius;
    let phi = wanted.min(quarter);
    let u0 = if low { dom.x_min() } else { dom.x_max() };
    let a0 = TURN.angle(u0);
    let u1 = TURN.parameter(if low { a0 - phi } else { a0 + phi });
    let moved = if low { u1 < u0 } else { u1 > u0 };
    if !(moved && u1.is_finite()) {
        return Ok((SideGrown::Unchanged, dom));
    }
    let (lo, hi) = if low {
        (u1, dom.x_max())
    } else {
        (dom.x_min(), u1)
    };
    let to = Extent2d::from_bounds(lo, dom.y_min(), hi, dom.y_max()).unwrap_or(dom);
    let grown = if wanted > quarter {
        SideGrown::UpToLimit
    } else {
        SideGrown::Extended
    };
    Ok((grown, to))
}
