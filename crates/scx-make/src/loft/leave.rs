// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-kernel/src/sweep/skin_ends.rs` (`Leave`,
// `leaves_of`, `skin_leaving`, `leave_regular`, `turned_field`, `AngleFrame`, `plane_of`,
// `winding`, `span_swept`, `unit_tangent`, `smooth`) and
// `solidcore-kernel/src/primitive/primitive_creation/p3/construct.rs` (where the loft's skin
// takes them).
// Upstream record (verbatim from the first): Not upstream: a skin that leaves an end section
// along a given direction, each point as far as its own way to the next section asks.
// Changes: the fields go to CN4's skin as edge conditions (derivative polygons on polynomial
// sections, homogeneous derivatives on rational ones) instead of P5's columns; the regularity
// proof is `scx-nurbs-surface`'s (the pin's at distance 0). Errors are typed.

//! A loft's end turned and stretched ([`Leave`]): the skin through the sections conditioned
//! at both ends against the skin with no condition there (today's skin), task `PF123`.
//!
//! An end's field is today's homogeneous slope across the section (the difference of the
//! first or last two control rows of today's skin over its knot step), turned and scaled. With
//! `L` the Euclidean leaving vector (into the loft), `n` the section plane's normal towards
//! the loft, `T` the section's unit tangent and `N` its outward normal in the plane (from the
//! winding for a closed section, `T × n` for an open one), the part of `L` square to `T`,
//! `α N + H n` for `α = L·N`, `H = L·n`, is turned to
//! `(α cos a + H sin a) N + (H cos a − α sin a) n`. On an end of lines and circular arcs this
//! holds at every point of the section ([`along`], which says what the part along `T` is and
//! how the rows are raised to store it); on any other end, and on every end under
//! [`LeaveRule::ControlPoints`], at the control points only, each
//! about the tangent at its Greville parameter with its part along `T` kept, as the pin did up
//! to its 0.71.0. [`LeaveRule::ControlNormals`] is the pin's rule since: the same but where the
//! end's weights differ ([`normal_control`], [`join_turns`]).
//! At a corner (two pieces meeting there with tangents [`smooth`] does not join) the vector
//! is `h n + q`, `h` the mean of the two pieces' turned heights `h_i = H cos a − α_i sin a` and
//! `q` in the plane with `q·N_i = h (α_i cos a + H sin a) / h_i`: both walls' tangent planes
//! there turn by exactly `a`. Near a cusp that direction closes onto the sides; within the
//! surface check's flat-corner angle of one, the wall's partials at the corner are the check's
//! flat corner (no normal) and the end is refused ([`LoftRefusal::LeaveAlongSide`], row
//! `PF6329`; the pin refuses such a skin as not proved regular). The homogeneous derivative is
//! `w L' + P l_w` with `l_w` kept, then scaled by the strength.
//!
//! The skin is cubic across the sections, at today's parameters. At angle 0 and strength 1 on
//! both ends it is today's skin to rounding (today's skin lies in the space of the conditioned
//! one and meets the same conditions); with every leave the default the loft never takes this
//! path, so it is today's bit for bit. A conditioned skin whose normal is not proved to vanish
//! nowhere ([`NurbsSurface::certify_regular`]), or a flat one that folds, is refused ([`LoftRefusal::LeaveFolds`]).
//!
//! A corner's turned derivative is `1 / sin(θ/2)` long in the section's plane, `θ` the corner's
//! angle, and the pin's skin follows it as far out as it goes. So does the loft, unless it is asked
//! to limit its walls' swell ([`Swell::Limited`]; [`near`] draws them back).

use scx_brep::op::{Mm, Rad, Warning, WarningKind};
use scx_brep::{Entity, FaceId, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::fit::End as Held;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::skin::{Skin, Skinned, measured, skin};
use scx_nurbs_surface::{
    Net, NurbsSurface, NurbsSurfaceError, ParamAxis, PlanarFold, Regularity, TrimSide,
};
use scx_surface::partials_flat;

mod along;
mod near;

#[cfg(test)]
mod along_tests;

use super::build::LoftEnd;
use super::error::{End, LoftDefect, LoftError, LoftRefusal};

/// The largest angle a [`Leave`] turns by either way: 85 degrees, in radians.
pub const LEAVE_MOST_ANGLE: f64 = 85.0 * core::f64::consts::PI / 180.0;
/// A [`Leave`]'s strength is below this (and above 0): at 3 on both ends of a two-section
/// skin the derivative across it vanishes half way, past 3 the skin folds back.
pub const LEAVE_STRENGTH_BELOW: f64 = 3.0;

/// How far a section's control points may lie from its plane for an angle (the pin's
/// `MODEL_TOL`).
const PLANE_TOL: f64 = 1.0e-7;

/// The sine of the angle between two pieces' outward normals at a corner below which they
/// turn back on each other and no plane meets both: the pin's literal in `turned_field`
/// (`skin_ends.rs:864`), kept for parity. It is below [`smooth`]'s angle `EFF_ZERO_RAD`
/// (asserted), so the two cannot read one corner two ways: pieces running on the same way
/// within that angle are joined by [`smooth`] before this is asked, and what is left under it
/// runs back.
const TURNED_BACK: f64 = 1e-9;
const _: () = assert!(TURNED_BACK < EFF_ZERO_RAD);

/// The skin's degree across the sections with a leave.
const DEGREE: usize = 3;

/// The highest degree along the sections of rows raised for a turned end ([`along`]): the highest
/// a net may have. The proof that the skin is regular squares its normal twice over, to degree
/// `4 (3 d - 1)`, within the Bernstein forms' wide limit there (asserted). Rows that would pass it
/// keep the sections' degree, their ends turned at the control points and said to be
/// ([`Drift`]): two sections of arcs with a free curve of degree above 10 between them.
const RAISED_MOST: usize = scx_nurbs::MAX_DEGREE;
const _: () = assert!(4 * (3 * RAISED_MOST - 1) <= scx_algo::bernstein::MAX_WIDE_DEGREE);

/// How a loft leaves an end section, measured against the loft with no condition there: its
/// derivative across the section turned by `angle` about the section's tangent and scaled by
/// `strength` ([module](self)). `(0, 1)`, the default, is the loft with no condition.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leave {
    /// The angle (radians, within [`LEAVE_MOST_ANGLE`] either way) the leaving direction turns
    /// by about the section's tangent: positive from the section plane's normal towards the
    /// section's outward normal in its plane. Not 0 only on a section that lies in a plane.
    pub angle: f64,
    /// The derivative's length over the free loft's (above 0, below [`LEAVE_STRENGTH_BELOW`]).
    pub strength: f64,
}

impl Default for Leave {
    fn default() -> Self {
        Self {
            angle: 0.0,
            strength: 1.0,
        }
    }
}

impl Leave {
    /// Whether it leaves as the free loft does: angle 0 and strength 1.
    #[must_use]
    pub fn is_default(&self) -> bool {
        self.angle == 0.0 && self.strength == 1.0
    }

    /// Refused where the strength is not a number above 0 and below
    /// [`LEAVE_STRENGTH_BELOW`], or the angle not a number within [`LEAVE_MOST_ANGLE`].
    pub(super) fn check(self, end: End) -> Result<(), LoftError> {
        if !(self.strength > 0.0 && self.strength < LEAVE_STRENGTH_BELOW) {
            return Err(LoftError::Refused(LoftRefusal::LeaveStrength {
                end,
                value: self.strength,
            }));
        }
        if self.angle.is_nan() || self.angle.abs() > LEAVE_MOST_ANGLE {
            return Err(LoftError::Refused(LoftRefusal::LeaveAngle {
                end,
                value: self.angle,
            }));
        }
        Ok(())
    }
}

/// Where along an end a loft holds the angle of its [`Leave`]. It says nothing where both ends'
/// angles are 0: the loft is then the same bit for bit under either.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LeaveRule {
    /// At every point of an end of lines and circular arcs ([module](self)). On an end with any
    /// other piece, or where the rows would pass the highest degree a net takes, the angle is
    /// held as [`ControlPoints`](Self::ControlPoints) holds it, and the result says how far off
    /// it was seen to be ([`WarningKind::LeaveAngleOff`](scx_brep::op::WarningKind::LeaveAngleOff)).
    #[default]
    AlongEnd,
    /// At the section's control points only, the wall drifting off the angle between them with no
    /// word of it: the pin's loft, and this kernel's before 2026-12-24, kept so that a loft saved
    /// from then is made again as it was.
    ControlPoints,
    /// At the section's control points only, as [`ControlPoints`](Self::ControlPoints), but on an
    /// end whose control points have unequal weights each one that lies off the curve is turned by
    /// how far off it lies, and a smooth joint between two pieces by what its two neighbours are.
    /// The angle still drifts between the control points, with no word of it, but where the free
    /// loft leaves evenly all round a whole circle the turned one does too.
    ///
    /// **Only for a saved loft with an end angle whose saved walls solidcore 0.72.0 or later made**, so
    /// that it comes out again as it was. One whose walls solidcore made before that, or this kernel
    /// before 2026-12-24, asks for [`ControlPoints`](Self::ControlPoints), and a new one for neither. The
    /// two differ on an end with an arc or another curve of unequal weights in it. On an end of
    /// straight lines and splines without weights they are the same bit for bit.
    ControlNormals,
}

/// The [`Leave`]s of a surface loft's two ends and the rule they are held by
/// ([`loft_sheet`](super::loft_sheet)). Two plain leaves are held by [`LeaveRule::AlongEnd`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Leaves {
    /// How the sheet leaves its first section and reaches its last.
    pub ends: [Leave; 2],
    /// Where along each end the angle is held.
    pub rule: LeaveRule,
}

impl Leaves {
    /// The same leaves held by `rule`.
    #[must_use]
    pub fn with_rule(self, rule: LeaveRule) -> Self {
        Self { rule, ..self }
    }
}

impl From<[Leave; 2]> for Leaves {
    fn from(ends: [Leave; 2]) -> Self {
        Self {
            ends,
            rule: LeaveRule::default(),
        }
    }
}

/// How far off its angle a wall was seen to leave an end that is not held to it at every point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Drift {
    /// Which end.
    pub(super) end: End,
    /// The largest angle (radians) seen between the wall's tangent plane and the one asked for.
    pub(super) by: f64,
    /// Where on the section.
    pub(super) at: Vec3,
}

impl Drift {
    /// The warning of it, on the end's face `cap`, or on the body as a whole without one.
    pub(super) fn warning(&self, cap: Option<FaceId>) -> Warning {
        Warning {
            entity: cap.map_or(Entity::Region(RegionId::OUTSIDE), Entity::Face),
            kind: WarningKind::LeaveAngleOff {
                last: self.end == End::End,
                by: Rad::new(self.by),
                at: self.at.to_array().map(Mm::new),
            },
        }
    }
}

/// A skin turned at its ends ([`left`]).
#[derive(Debug)]
pub(super) struct Left {
    pub(super) skin: Skinned<3>,
    /// The limit it was held to, where the swell sets one.
    pub(super) limited: Option<LimitedSwell>,
    /// The ends [`LeaveRule::AlongEnd`] could not hold to their angle at every point.
    pub(super) off: Vec<Drift>,
}

/// How far a loft's [`Leave`]s may swell its walls between the sections. At the end sections
/// themselves the walls leave with the same directions and speeds either way.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Swell {
    /// As far as the leaving derivatives carry a cubic (the pin's loft): beside a corner that
    /// closes to a cusp, without bound.
    #[default]
    AsAsked,
    /// Kept near the free loft (the pin has no such rule). Every point of the walls is proved to
    /// lie within one distance of the free loft's point at the same parameters: a third of the
    /// longest way a control point of the free loft goes from the first section to the last,
    /// times the larger strength (at least 1). A loft the proof already finds that near is the
    /// [`AsAsked`](Self::AsAsked) one, bit for bit. Any other is drawn back towards the free
    /// loft, by one amount for the whole wall: one very narrow corner flattens the ordinary
    /// corners beside it too, soon after the section they leave. It bounds the distance from the
    /// free loft, not how far the walls reach from the sections, and does not say that they clear
    /// each other. The proof is a bound from
    /// above, so a loft a little nearer than the distance may be drawn back as well. The points
    /// of every section are kept ([module](self)).
    Limited,
}

/// What [`Swell::Limited`] did to a loft.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LimitedSwell {
    /// The distance (mm) every point of the walls is proved to be within of the free loft's
    /// point at the same parameters.
    pub within: f64,
    /// Whether the walls were drawn back to keep to it; not, the loft is the
    /// [`Swell::AsAsked`] one.
    pub drawn_back: bool,
}

/// The leaves `ends` ask for, when any is not the default (a free end then leaves as the
/// default); `None` when the skin is not conditioned. Each leave is checked.
///
/// # Errors
///
/// [`LoftRefusal::LeaveBesideSquare`] for a leave beside a square end; those of the checks.
pub(super) fn leaves_of(ends: [LoftEnd; 2]) -> Result<Option<[Leave; 2]>, LoftError> {
    for (end, e) in [End::Start, End::End].into_iter().zip(ends) {
        if let LoftEnd::Leave(l) = e {
            l.check(end)?;
        }
    }
    let asked = ends
        .iter()
        .any(|e| matches!(e, LoftEnd::Leave(l) if !l.is_default()));
    if !asked {
        return Ok(None);
    }
    let mut out = [Leave::default(); 2];
    for (slot, end) in out.iter_mut().zip(ends) {
        match end {
            LoftEnd::Leave(l) => *slot = l,
            LoftEnd::Free => {}
            LoftEnd::Square { .. } | LoftEnd::Drafted { .. } => {
                return Err(LoftError::Refused(LoftRefusal::LeaveBesideSquare));
            }
        }
    }
    Ok(Some(out))
}

/// Whether `ends` ask for nothing a plain loft alone takes: no leave but the default.
pub(super) fn plain_only(ends: [LoftEnd; 2]) -> Result<(), LoftError> {
    if ends
        .iter()
        .any(|e| matches!(e, LoftEnd::Leave(l) if !l.is_default()))
    {
        return Err(LoftError::Refused(LoftRefusal::LeaveNotPlain));
    }
    Ok(())
}

/// The skin through `wires` at `v` that leaves the first and reaches the last as `leaves` say,
/// measured against `free`, the skin through them at `v` with no end condition, and kept as near
/// it as `swell` says; proved regular, and folded back on itself nowhere within `zone`.
///
/// `built`: `free` is the wall the loft has with free ends, whichever way that one was made, and the
/// turned one is that very wall but for its ends ([`super::LoftRules::leave_from_free`]).
///
/// # Errors
///
/// [`LoftRefusal::LeaveOffPlane`], [`LoftRefusal::LeaveTurnedFlat`] for an angle the section
/// cannot take, [`LoftRefusal::LeaveAlongSide`] for one that turns a corner along a side,
/// [`LoftRefusal::LeaveFolds`] for a skin not proved regular (or not proved near); those of
/// the skin.
pub(super) fn left(
    wires: &CompatibleCurves<3>,
    v: &[f64],
    free: &Skinned<3>,
    Leaves { ends: leaves, rule }: Leaves,
    swell: Swell,
    built: bool,
    zone: f64,
    stop: &Stop,
) -> Result<Left, LoftError> {
    let Conditions {
        rows,
        edges: [start, end],
        raised,
        free: on_rows,
        off,
    } = conditions(wires, free, leaves, rule, built.then_some(v))?;
    let [first, last] = leaves.map(|l| !l.is_default());
    let folds = LoftError::Refused(LoftRefusal::LeaveFolds { first, last });
    let mut made = if built && of_cubics(&free.surface) {
        // Another skin through the sections would be another wall between them too.
        let own = on_rows.as_ref().unwrap_or(free);
        let turned = with_ends(&own.surface, [&start, &end]).ok_or(folds)?;
        measured(turned, &rows, v)?
    } else {
        skin(&rows, v, DEGREE, &Skin::Open { start, end })?
    };
    let mut limited = None;
    if swell == Swell::Limited {
        let far = near::allowance(&free.surface, leaves).ok_or(folds)?;
        let again;
        let beside = match &on_rows {
            Some(on_rows) => on_rows,
            None if raised => {
                again = free_on(&rows, v, free)?;
                &again
            }
            None => free,
        };
        let (near, limit) = near::near_free(made, beside, far, stop)
            .map_err(LoftError::Stopped)?
            .ok_or(folds)?;
        (made, limited) = (near, Some(limit));
    }
    if sound(&made.surface, zone, stop)? {
        return Ok(Left {
            skin: made,
            limited,
            off,
        });
    }
    Err(folds)
}

/// What a turned skin is made of ([`conditions`]).
struct Conditions {
    /// The rows it is made through.
    rows: CompatibleCurves<3>,
    /// Its condition at each end.
    edges: [Edge<3>; 2],
    /// Whether the rows are the sections raised ([`along`]) and not the sections themselves.
    raised: bool,
    /// The free skin on the raised rows, where it is to be that very surface.
    free: Option<Skinned<3>>,
    /// The turned ends that [`LeaveRule::AlongEnd`] asks for and that are held at the control
    /// points only.
    off: Vec<Drift>,
}

/// The rows and the end conditions of the skin through `wires` turned as `leaves` say by `rule`, and,
/// where the free skin is the one built, that surface on them, measured at the sections' parameters `built`.
fn conditions(
    wires: &CompatibleCurves<3>,
    free: &Skinned<3>,
    leaves: [Leave; 2],
    rule: LeaveRule,
    built: Option<&[f64]>,
) -> Result<Conditions, LoftError> {
    let defect = || LoftError::Defect(LoftDefect::Matching);
    let count = wires.count();
    let last = count
        .checked_sub(1)
        .filter(|k| *k >= 1)
        .ok_or_else(defect)?;
    let fields = |along: bool| -> Result<[Field; 2], LoftError> {
        let [start, end] = [(End::Start, 0, leaves[0]), (End::End, last, leaves[1])].map(
            |(which, row, leave)| -> Result<Field, LoftError> {
                let section = wires.curve(row).ok_or_else(defect)?;
                let field = across(&free.surface, which).ok_or_else(defect)?;
                if field.len() != section.knot_vector().point_count() {
                    return Err(defect());
                }
                // Into the loft at both ends: the last section's slope points out of it.
                let sign = if which == End::Start { 1.0 } else { -1.0 };
                let into: Vec<Homogeneous> = field.iter().map(|d| d.scale(sign)).collect();
                let back = leave.strength * sign;
                if along
                    && leave.angle != 0.0
                    && let Some(turned) = along::turned(&section, &into, leave.angle, which)?
                {
                    return Ok(Field::Along(turned.scaled(back)));
                }
                let turned = if leave.angle == 0.0 {
                    into
                } else {
                    turned_field(&section, &into, leave.angle, which, rule)?
                };
                Ok(Field::Net(turned.iter().map(|d| d.scale(back)).collect()))
            },
        );
        Ok([start?, end?])
    };
    let at_points = |fields: [Field; 2]| {
        fields.map(|f| match f {
            Field::Net(net) => edge(net.into_iter(), wires.is_rational()),
            Field::Along(_) => Edge::Point,
        })
    };
    // The turned ends of `held` that are held at the control points, and how far off they are.
    let off = |held: &[Field; 2]| -> Result<Vec<Drift>, LoftError> {
        let mut out = Vec::new();
        for ((field, leave), (end, row)) in held
            .iter()
            .zip(leaves)
            .zip([(End::Start, 0), (End::End, last)])
        {
            let Field::Net(net) = field else { continue };
            if leave.angle == 0.0 {
                continue;
            }
            let section = wires.curve(row).ok_or_else(defect)?;
            let sign = if end == End::Start { 1.0 } else { -1.0 };
            let into = |net: &[Homogeneous]| net.iter().map(|d| d.scale(sign)).collect::<Vec<_>>();
            let own = across(&free.surface, end).ok_or_else(defect)?;
            let (by, at) =
                along::drift(&section, &into(&own), &into(net), leave.angle).ok_or_else(defect)?;
            out.push(Drift { end, by, at });
        }
        Ok(out)
    };
    let at_control_points = |held: [Field; 2], off: Vec<Drift>| Conditions {
        rows: wires.clone(),
        edges: at_points(held),
        raised: false,
        free: None,
        off,
    };
    if rule != LeaveRule::AlongEnd {
        return Ok(at_control_points(fields(false)?, Vec::new()));
    }
    let held = fields(true)?;
    if !held.iter().any(|f| matches!(f, Field::Along(_))) {
        let off = off(&held)?;
        return Ok(at_control_points(held, off));
    }
    let lines = along::lines(wires, &held).ok_or_else(defect)?;
    if lines.degree > RAISED_MOST {
        let held = fields(false)?;
        let off = off(&held)?;
        return Ok(at_control_points(held, off));
    }
    let (rows, edges) = along::raised(wires, &lines).ok_or_else(defect)?;
    let free = if let Some(v) = built {
        // Its control columns, the first and the last the end sections, are raised as the rows are.
        let columns = columns(&free.surface).ok_or_else(defect)?;
        let (columns, _) = along::lines(&columns, &held)
            .and_then(|lines| along::raised(&columns, &lines))
            .ok_or_else(defect)?;
        let across = free.surface.knot_vector(ParamAxis::V);
        let surface = of_columns(&columns, across).ok_or_else(defect)?;
        Some(measured(surface, &rows, v)?)
    } else {
        None
    };
    Ok(Conditions {
        rows,
        edges,
        raised: true,
        free,
        off: off(&held)?,
    })
}

/// Whether `s` is a cubic from each section to the next that bends there at once, as a wall made again
/// by the heights is ([`super::stack`]): every inner knot across the sections is a double one. The
/// interpolating skins have single ones, and two sections none.
pub(super) fn of_cubics(s: &NurbsSurface<3>) -> bool {
    let knots = s.knot_vector(ParamAxis::V);
    let times: Vec<usize> = knots.breakpoints().map(|(_, times)| times).collect();
    let [_, inner @ .., _] = times.as_slice() else {
        return false;
    };
    knots.degree() == DEGREE && !inner.is_empty() && inner.iter().all(|&times| times == 2)
}

/// The control columns of `s` across its sections, the first section first, as curves along them.
fn columns(s: &NurbsSurface<3>) -> Option<CompatibleCurves<3>> {
    let knots = s.knot_vector(ParamAxis::U).clone();
    let count = s.points().ncols();
    let turned = |net: &Net<[f64; 3]>| -> Option<Vec<[f64; 3]>> {
        let mut all = Vec::with_capacity(net.points().len());
        for j in 0..count {
            all.extend(net.column(j)?.copied());
        }
        Some(all)
    };
    match s.weighted_points().zip(s.weights()) {
        Some((points, w)) => {
            let mut weights = Vec::with_capacity(w.points().len());
            for j in 0..count {
                weights.extend(w.column(j)?.copied());
            }
            CompatibleCurves::from_homogeneous(knots, count, turned(points)?, weights)
        }
        None => CompatibleCurves::new(knots, count, turned(s.points())?, None),
    }
    .ok()
}

/// The surface whose control columns across its sections are `columns`, on the knots `across` them.
fn of_columns(columns: &CompatibleCurves<3>, across: &KnotVector) -> Option<NurbsSurface<3>> {
    fn net<T: Copy>(all: &[T], width: usize, count: usize) -> Option<Net<T>> {
        let mut turned = Vec::with_capacity(all.len());
        for i in 0..width {
            turned.extend(all.iter().skip(i).step_by(width).copied());
        }
        Net::new(width, count, turned).ok()
    }
    let along = columns.knot_vector().clone();
    let (width, count) = (along.point_count(), columns.count());
    match columns.weighted_points().zip(columns.weights()) {
        Some((points, weights)) => NurbsSurface::from_homogeneous(
            along,
            across.clone(),
            net(points, width, count)?,
            net(weights, width, count)?,
        ),
        None => NurbsSurface::new(
            along,
            across.clone(),
            net(columns.points(), width, count)?,
            None,
        ),
    }
    .ok()
}

/// `s`, a wall [`of_cubics`], with the derivatives `ends` across its first section and its last: of
/// its control columns the one beside each moves and no other. `None` where a weight runs out.
fn with_ends(s: &NurbsSurface<3>, ends: [&Edge<3>; 2]) -> Option<NurbsSurface<3>> {
    let across = s.knot_vector(ParamAxis::V);
    let columns = columns(s)?;
    let (width, count) = (columns.knot_vector().point_count(), columns.count());
    let mut points = (columns.weighted_points())
        .unwrap_or_else(|| columns.points())
        .to_vec();
    let mut weights = columns.weights().map(<[f64]>::to_vec);
    let breaks: Vec<f64> = across.breakpoints().map(|(k, _)| k).collect();
    let (&[a, b, ..], &[.., c, d]) = (breaks.as_slice(), breaks.as_slice()) else {
        return None;
    };
    let last = count.checked_sub(1)?;
    let sides = [
        (0, 1, (b - a) / 3.0),
        (last, last.checked_sub(1)?, (c - d) / 3.0),
    ];
    let d1 = |h: &Held<3>| match h {
        Held::Tangent { d1 } => Some(*d1),
        _ => None,
    };
    for (edge, (from, to, third)) in ends.into_iter().zip(sides) {
        let (moves, rates) = match edge {
            Edge::Held(points) => (points, None),
            Edge::Homogeneous { points, weights } => (points, Some(weights)),
            Edge::Point => return None,
        };
        if moves.len() != width || rates.is_some() != weights.is_some() {
            return None;
        }
        for (i, h) in moves.iter().enumerate() {
            let mut p = *points.get(from * width + i)?;
            for (x, rate) in p.iter_mut().zip(d1(h)?) {
                *x += rate * third;
            }
            *points.get_mut(to * width + i)? = p;
        }
        if let Some((weights, rates)) = weights.as_mut().zip(rates) {
            for (i, h) in rates.iter().enumerate() {
                let Held::Tangent { d1: [rate] } = h else {
                    return None;
                };
                *weights.get_mut(to * width + i)? = weights.get(from * width + i)? + rate * third;
            }
        }
    }
    let knots = columns.knot_vector().clone();
    let turned = match weights {
        Some(w) => CompatibleCurves::from_homogeneous(knots, count, points, w),
        None => CompatibleCurves::new(knots, count, points, None),
    };
    of_columns(&turned.ok()?, across)
}

/// The free skin `free` on the raised rows `rows`: the same surface.
fn free_on(
    rows: &CompatibleCurves<3>,
    v: &[f64],
    free: &Skinned<3>,
) -> Result<Skinned<3>, LoftError> {
    let open = Skin::Open {
        start: Edge::Point,
        end: Edge::Point,
    };
    Ok(skin(rows, v, free.surface.degree(ParamAxis::V), &open)?)
}

/// Whether the skin `s` is proved to turn over nowhere: its normal vanishes nowhere and, where it
/// is planar to `zone`, it does not fold back on itself by more than that. A flat skin that folds
/// has a normal of its own rounding there, which is not zero (row `PF7028`). The proof is of `s` as
/// it stands: held to every net within half the zone it refuses a sound wall beside a near cusp
/// (a corner of 0.34 degrees, `PF6128`).
///
/// # Errors
///
/// Those of [`NurbsSurface::certify_regular`] and [`NurbsSurface::planar_fold`].
pub(super) fn sound(
    s: &NurbsSurface<3>,
    zone: f64,
    stop: &Stop,
) -> Result<bool, NurbsSurfaceError> {
    if s.certify_regular(0.0, stop)? != Regularity::Regular {
        return Ok(false);
    }
    // the search has its own cap
    let whole = &mut |_| TrimSide::Inside;
    let fold = s.planar_fold(zone, whole, stop, &mut Budget::unlimited())?;
    Ok(matches!(fold, PlanarFold::NotPlanar | PlanarFold::Unfolded))
}

/// An end's leaving field: one homogeneous leaving vector per control point of the section, or
/// the field at every point of it ([`along`]).
enum Field {
    Net(Vec<Homogeneous>),
    Along(along::Along),
}

/// The skin's condition for the leaving vectors `out`, one per control point of a row.
fn edge(out: impl Iterator<Item = Homogeneous>, rational: bool) -> Edge<3> {
    if rational {
        let (points, weights) = out
            .map(|d| (Held::Tangent { d1: d.xyz }, Held::Tangent { d1: [d.w] }))
            .unzip();
        Edge::Homogeneous { points, weights }
    } else {
        Edge::Held(out.map(|d| Held::Tangent { d1: d.xyz }).collect())
    }
}

/// A homogeneous derivative across a section at one control point: `(w P)'` and `w'` (0 on a
/// polynomial skin).
#[derive(Debug, Clone, Copy)]
pub(super) struct Homogeneous {
    xyz: [f64; 3],
    w: f64,
}

impl Homogeneous {
    pub(super) fn scale(self, s: f64) -> Self {
        Self {
            xyz: self.xyz.map(|x| x * s),
            w: self.w * s,
        }
    }
}

/// The homogeneous derivative across `today` along `v` at the end `which`, one per control
/// point of its rows (along increasing `v`).
pub(super) fn across(today: &NurbsSurface<3>, which: End) -> Option<Vec<Homogeneous>> {
    let kv = today.knot_vector(ParamAxis::V);
    let (q, t) = (kv.degree(), kv.knots());
    let net = today.weighted_points().unwrap_or_else(|| today.points());
    let weights = today.weights();
    let n = net.ncols().checked_sub(1).filter(|n| *n >= 1)?;
    // The columns differenced and the knot step: Q_0 = q / (t[q+1] − t[1]) (P_1 − P_0),
    // Q_(n−1) = q / (t[n+q] − t[n]) (P_n − P_(n−1)).
    let (a, b, step) = match which {
        End::Start => (0, 1, t.get(q + 1)? - t.get(1)?),
        End::End => (n - 1, n, t.get(n + q)? - t.get(n)?),
    };
    #[allow(clippy::cast_precision_loss)] // a degree, at most 3
    let k = q as f64 / step;
    if !(k.is_finite() && k > 0.0) {
        return None;
    }
    (0..net.nrows())
        .map(|i| {
            let (pa, pb) = (net.get(i, a)?, net.get(i, b)?);
            let w = match weights {
                Some(ws) => k * (ws.get(i, b)? - ws.get(i, a)?),
                None => 0.0,
            };
            Some(Homogeneous {
                xyz: core::array::from_fn(|c| {
                    k * (pb.get(c).copied().unwrap_or(f64::NAN)
                        - pa.get(c).copied().unwrap_or(f64::NAN))
                }),
                w,
            })
        })
        .collect()
}

/// Whether two derivatives meet without a corner: both of some length, turning by no more
/// than the angular zero.
fn smooth(arrives: Vec3, leaves: Vec3) -> bool {
    let (la, ll) = (arrives.length(), leaves.length());
    if !(la > 0.0 && ll > 0.0) {
        return false;
    }
    let cos = arrives.dot(leaves) / (la * ll);
    let sin = arrives.cross(leaves).length() / (la * ll);
    cos > 0.0 && sin <= EFF_ZERO_RAD
}

/// The unit tangent of `c` at `u`, from the span `side` says.
fn unit_tangent(c: &NurbsCurve<3>, u: f64, side: Approach) -> Option<Vec3> {
    let [_, d] = c.derivs::<2>(u, side).ok()?;
    let t = Vec3::from_array(d).normalized()?.as_vec();
    t.is_finite().then_some(t)
}

use scx_num::consts::GAUSS_LEGENDRE_8 as GAUSS_8;

/// Twice the area the closed curve `c` sweeps about `n` (positive counter-clockwise), span by
/// span ([`span_swept`]) over its knot spans.
fn winding(c: &NurbsCurve<3>, n: Vec3) -> Option<f64> {
    let origin = Vec3::from_array(*c.points().first()?);
    let knots = c.knot_vector().knots();
    let mut area = 0.0;
    for pair in knots.windows(2) {
        let (Some(&a), Some(&b)) = (pair.first(), pair.get(1)) else {
            continue;
        };
        if a.is_nan() || b.is_nan() || b <= a {
            continue;
        }
        area += span_swept(origin, n, a, b, |t| {
            let [p, d] = c.derivs::<2>(t, Approach::Above).ok()?;
            Some((Vec3::from_array(p), Vec3::from_array(d)))
        })?;
    }
    area.is_finite().then_some(area)
}

/// Twice the area a curve sweeps about `n`, seen from `origin`, over its span from `a` to `b`
/// (`∫ (p − origin) × p' · n`), from `at`, the curve's point and first derivative at a
/// parameter: the triangle from `origin` over the span's chord, exact, plus the span's bulge
/// from its chord by the eight-point Gauss rule (0 on a straight span however its parameter
/// runs).
fn span_swept(
    origin: Vec3,
    n: Vec3,
    a: f64,
    b: f64,
    at: impl Fn(f64) -> Option<(Vec3, Vec3)>,
) -> Option<f64> {
    let (start, _) = at(a)?;
    let (end, _) = at(b)?;
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut bulge = 0.0;
    for (x, w) in GAUSS_8 {
        let (p, dp) = at(mid + half * x)?;
        bulge += w * half * (p - start).cross(dp).dot(n);
    }
    Some((start - origin).cross(end - start).dot(n) + bulge)
}

/// The plane through `points` (a unit normal, either way round) when they all lie within
/// [`PLANE_TOL`] of it: through their mean, spanned by the farthest point from it and the
/// point that turns farthest from that.
pub(super) fn plane_of(points: &[Vec3]) -> Option<Vec3> {
    let n = points.len();
    if n < 3 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)] // a count of control points
    let mean = points.iter().fold(Vec3::ZERO, |a, p| a + *p) * (1.0 / n as f64);
    let far = points
        .iter()
        .map(|p| *p - mean)
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    let normal = points
        .iter()
        .map(|p| far.cross(*p - mean))
        .max_by(|a, b| a.length().total_cmp(&b.length()))?
        .normalized()?
        .as_vec();
    points
        .iter()
        .all(|p| (*p - mean).dot(normal).abs() <= PLANE_TOL)
        .then_some(normal)
}

/// Why an end section has no frame for an angle ([`AngleFrame::of`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum FrameFailure {
    /// Its control points do not lie in one plane, or a closed section sweeps no area about
    /// its normal.
    OffPlane,
    /// The free loft leaves along the plane, on the whole: no side towards the loft.
    Flat,
}

/// The frame an end's angle turns in: the section plane's unit normal towards the loft and
/// the section's winding about it.
#[derive(Debug, Clone, Copy)]
pub(super) struct AngleFrame {
    /// The plane's unit normal on the side the free loft leaves to.
    pub(super) n: Vec3,
    /// Whether the section winds counter-clockwise about `n` (an open section counts as one).
    pub(super) counter: bool,
}

impl AngleFrame {
    /// The frame of an end section from its control points `points`, the free loft's leaving
    /// derivative at each into the loft (`leaves`, summed for the side), whether it closes,
    /// and `winding`, twice the area it sweeps about a normal.
    pub(super) fn of(
        points: &[Vec3],
        leaves: &[Vec3],
        closed: bool,
        winding: impl Fn(Vec3) -> Option<f64>,
    ) -> Result<Self, FrameFailure> {
        let plane = plane_of(points).ok_or(FrameFailure::OffPlane)?;
        let height: f64 = leaves.iter().map(|l| l.dot(plane)).sum();
        let n = if height > 0.0 {
            plane
        } else if height < 0.0 {
            -plane
        } else {
            return Err(FrameFailure::Flat);
        };
        let counter = if closed {
            winding(n)
                .filter(|a| *a != 0.0)
                .ok_or(FrameFailure::OffPlane)?
                > 0.0
        } else {
            true
        };
        Ok(Self { n, counter })
    }

    /// The frame of the end section `section` that today's homogeneous derivatives `field`
    /// (one per control point, into the loft) leave, and whether the section closes (its
    /// first and last control points within the plane tolerance).
    pub(super) fn of_end(
        section: &NurbsCurve<3>,
        field: &[Homogeneous],
    ) -> Result<(Self, bool), FrameFailure> {
        let points: Vec<Vec3> = section
            .points()
            .iter()
            .map(|p| Vec3::from_array(*p))
            .collect();
        let leaves: Vec<Vec3> = field
            .iter()
            .zip(&points)
            .enumerate()
            .map(|(j, (l, p))| euclid(section, l, j, *p))
            .collect();
        let closed = match (points.first(), points.last()) {
            (Some(a), Some(b)) => (*a - *b).length() < PLANE_TOL,
            _ => false,
        };
        let frame = Self::of(&points, &leaves, closed, |n| winding(section, n))?;
        Ok((frame, closed))
    }

    /// The section's outward normal in its plane at the unit tangent `t`: `t × n`
    /// counter-clockwise (and for an open section), `n × t` otherwise.
    pub(super) fn outward(&self, t: Vec3) -> Vec3 {
        if self.counter {
            t.cross(self.n)
        } else {
            self.n.cross(t)
        }
    }
}

/// The weight of `section`'s control point `j` (1 on a polynomial curve).
fn weight_of(section: &NurbsCurve<3>, j: usize) -> f64 {
    section
        .weights()
        .and_then(|w| w.get(j))
        .copied()
        .unwrap_or(1.0)
}

/// The Euclidean leaving derivative at `section`'s control point `j` (at `at`) of the
/// homogeneous one `l`: `(l_xyz − at l_w) / w`.
fn euclid(section: &NurbsCurve<3>, l: &Homogeneous, j: usize, at: Vec3) -> Vec3 {
    (Vec3::from_array(l.xyz) - at * l.w) * (1.0 / weight_of(section, j))
}

/// The vector [`LeaveRule::ControlNormals`] turns the control point `at` of `section` by, in place
/// of the unit normal `outward` at its Greville parameter `u`: `N + κ (at − X)`, `X` the curve's
/// point at `u` and `κ` its curvature there, positive where it turns away from `N`; in the plane
/// of the unit normal `n`. On an arc about `C` of radius `r` that is `(at − C) / r`, on a straight
/// piece `N`. `None` where it has no length.
fn normal_control(
    section: &NurbsCurve<3>,
    u: f64,
    at: Vec3,
    outward: Vec3,
    n: Vec3,
) -> Option<Vec3> {
    let [x, d1, d2] = section
        .derivs::<3>(u, Approach::Above)
        .ok()?
        .map(Vec3::from_array);
    let curvature = -d2.dot(outward) / d1.dot(d1);
    let m = outward + (at - x) * curvature;
    let m = m - n * m.dot(n);
    let size = m.dot(m);
    (size > 0.0 && size.is_finite()).then_some(m)
}

/// Gives each smooth joint of `joints` (increasing indices into `points`) the change its two
/// neighbours' make there: `s` of the way from one neighbour to the next it takes `1 − s` of the
/// first's and `s` of the second's. `turns` holds each control point's vector before and after its
/// turn. The control points and weights beside a joint stand in the same relation, so the turn adds
/// no crease across it. The first and last points of a closed section are one joint. A joint that
/// does not lie between its neighbours keeps its own turn.
///
/// From degree 2 on no joint's neighbour is a joint. At degree 1 every point is one, and a joint
/// reads what the joint before it was given, as in the lofts this is to make again.
fn join_turns(turns: &mut [(Vec3, Vec3)], joints: &[usize], points: &[Vec3]) {
    let last = points.len().saturating_sub(1);
    for &j in joints {
        let prev = if j == 0 { last } else { j }.saturating_sub(1);
        let next = if j == last { 1 } else { j + 1 };
        let (Some(&a), Some(&p), Some(&b)) = (points.get(prev), points.get(j), points.get(next))
        else {
            continue;
        };
        let chord = b - a;
        let share = (p - a).dot(chord) / chord.dot(chord);
        if !(share > 0.0 && share < 1.0) {
            continue;
        }
        let change = |i: usize| turns.get(i).map(|&(before, after)| after - before);
        let (Some(from), Some(to)) = (change(prev), change(next)) else {
            continue;
        };
        if let Some((before, after)) = turns.get_mut(j) {
            *after = *before + from * (1.0 - share) + to * share;
        }
    }
}

/// The leaving derivatives `field` (one per control point of `section`, into the loft) turned
/// by `angle` about the section's tangent ([module](self)), for the end `end`: by the control
/// vectors of the normal where `rule` is [`LeaveRule::ControlNormals`] and the weights differ, by
/// the unit normals else.
fn turned_field(
    section: &NurbsCurve<3>,
    field: &[Homogeneous],
    angle: f64,
    end: End,
    rule: LeaveRule,
) -> Result<Vec<Homogeneous>, LoftError> {
    let off = || LoftError::Refused(LoftRefusal::LeaveOffPlane { end });
    let flat = || LoftError::Refused(LoftRefusal::LeaveTurnedFlat { end });
    let cpts = section.points();
    if cpts.len() != field.len() {
        return Err(LoftError::Defect(LoftDefect::Matching));
    }
    let weight = |j: usize| weight_of(section, j);
    let euclid = |l: &Homogeneous, j: usize, at: Vec3| euclid(section, l, j, at);
    let points: Vec<Vec3> = cpts.iter().map(|p| Vec3::from_array(*p)).collect();
    let (frame, closed) = AngleFrame::of_end(section, field).map_err(|e| match e {
        FrameFailure::OffPlane => off(),
        FrameFailure::Flat => flat(),
    })?;
    let n = frame.n;
    let outward = |t: Vec3| frame.outward(t);
    let in_plane = |t: Vec3| (t - n * t.dot(n)).normalized().map(UnitVec3::as_vec);
    let (sin, cos) = fmath::sin_cos(angle);
    let inside = |l: Vec3, t: Vec3| {
        let nn = outward(t);
        let (al, h) = (l.dot(nn), l.dot(n));
        t * l.dot(t) + nn * (al * cos + h * sin) + n * (h * cos - al * sin)
    };
    let p = section.degree();
    let knots = section.knot_vector().knots();
    let (Some(&u_min), Some(&u_max)) = (knots.first(), knots.last()) else {
        return Err(off());
    };
    let last = cpts.len().saturating_sub(1);
    #[allow(clippy::float_cmp)] // weights that are equal bit for bit draw a polynomial curve
    let controls = rule == LeaveRule::ControlNormals
        && section
            .weights()
            .is_some_and(|w| w.iter().any(|x| Some(x) != w.first()));
    // `inside` with the normal's control vector `m` for the unit normal.
    let along = |l: Vec3, m: Vec3| {
        let h = l.dot(n);
        let al = (l - n * h).dot(m) / m.dot(m);
        l - n * h + m * (al * (cos - 1.0) + h * sin) + n * (h * cos - al * sin)
    };
    let mut turns = Vec::with_capacity(field.len());
    let mut joints = Vec::new();
    for (j, (l, at)) in field.iter().zip(&points).enumerate() {
        let window = knots.get(j + 1..=j + p).ok_or_else(off)?;
        #[allow(clippy::cast_precision_loss)] // a degree, at most 3
        let greville = window.iter().sum::<f64>() / p.max(1) as f64;
        // A control point the curve passes through (its knot repeated the degree times) can
        // be a corner between two pieces.
        let through = window.first() == window.last();
        let (before, after) = if through {
            let before = if j == 0 {
                closed
                    .then(|| unit_tangent(section, u_max, Approach::Below))
                    .flatten()
            } else {
                unit_tangent(section, greville, Approach::Below)
            };
            let after = if j == last {
                closed
                    .then(|| unit_tangent(section, u_min, Approach::Above))
                    .flatten()
            } else {
                unit_tangent(section, greville, Approach::Above)
            };
            (before.and_then(in_plane), after.and_then(in_plane))
        } else {
            let t = unit_tangent(section, greville, Approach::Above).and_then(in_plane);
            (t, t)
        };
        let ll = euclid(l, j, *at);
        if controls && through && matches!((before, after), (Some(a), Some(b)) if smooth(a, b)) {
            joints.push(j);
        }
        let turned = match (before, after) {
            (Some(a), Some(b)) if !smooth(a, b) => {
                let (n1, n2) = (outward(a), outward(b));
                let m = n.cross(n1);
                let across = m.dot(n2);
                if across.abs() < TURNED_BACK {
                    // Pieces that turn back on each other: no plane meets both.
                    inside(ll, b)
                } else {
                    let h = ll.dot(n);
                    let (a1, a2) = (ll.dot(n1), ll.dot(n2));
                    let (h1, h2) = (h * cos - a1 * sin, h * cos - a2 * sin);
                    let same_side = h1 * h2;
                    if same_side.is_nan() || same_side <= 0.0 {
                        return Err(flat());
                    }
                    let mean = 0.5 * (h1 + h2);
                    let (r1, r2) = (
                        mean * (a1 * cos + h * sin) / h1,
                        mean * (a2 * cos + h * sin) / h2,
                    );
                    let beta = (r2 - r1 * n1.dot(n2)) / across;
                    let shared = n * mean + n1 * r1 + m * beta;
                    // Near a cusp the two turned walls meet along a line that closes onto the
                    // sides (`beta` grows as `1 / across`): within the surface check's
                    // flat-corner angle of either side the wall has no normal at the corner
                    // (`S_u` there is that side's tangent, `S_v` this direction).
                    if partials_flat(a, shared) || partials_flat(b, shared) {
                        return Err(LoftError::Refused(LoftRefusal::LeaveAlongSide { end }));
                    }
                    shared
                }
            }
            (a, b) => {
                let t = b.or(a).ok_or_else(off)?;
                if controls && !through {
                    let m = normal_control(section, greville, *at, outward(t), n);
                    along(ll, m.ok_or_else(off)?)
                } else {
                    inside(ll, t)
                }
            }
        };
        turns.push((ll, turned));
    }
    join_turns(&mut turns, &joints, &points);
    let mut out = Vec::with_capacity(field.len());
    for (j, ((l, at), (_, turned))) in field.iter().zip(&points).zip(turns).enumerate() {
        // One rule for every point: the turned direction leaves into the loft.
        let height = turned.dot(n);
        if height.is_nan() || height <= 0.0 {
            return Err(flat());
        }
        let xyz = turned * weight(j) + *at * l.w;
        let back = Homogeneous {
            xyz: xyz.to_array(),
            w: l.w,
        };
        if !(back.xyz.iter().all(|c| c.is_finite()) && back.w.is_finite()) {
            return Err(flat());
        }
        out.push(back);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// The skin through `curves` at `v` with no end condition, of degree `count − 1` up to 3.
    fn free(wires: &CompatibleCurves<3>, v: &[f64]) -> Skinned<3> {
        let degree = (wires.count() - 1).min(DEGREE);
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        skin(wires, v, degree, &open).unwrap()
    }

    /// `S_v` at `(u, v)`, from the spans `side` picks.
    fn across(s: &NurbsSurface<3>, u: f64, v: f64, side: [Approach; 2]) -> Vec3 {
        Vec3::from_array(s.jet::<1>([u, v], side).unwrap().get(0, 1).unwrap())
    }

    /// The 100 x 100 square in z = `z`, a closed polyline from (50, −50) counter-clockwise.
    fn square(z: f64) -> NurbsCurve<3> {
        let p = [
            (50.0, -50.0),
            (50.0, 50.0),
            (-50.0, 50.0),
            (-50.0, -50.0),
            (50.0, -50.0),
        ];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, p.iter().map(|&(x, y)| [x, y, z]).collect(), None).unwrap()
    }

    /// The circle of radius 30 in z = `z`, four rational quarters from −45 degrees: each
    /// quarter's middle control point at `r √2` on its middle direction, of weight `cos 45`.
    fn circle(z: f64) -> NurbsCurve<3> {
        let (r, c) = (30.0, core::f64::consts::FRAC_1_SQRT_2);
        let rim = |x: f64, y: f64| ([r * x, r * y, z], 1.0);
        let apex = |x: f64, y: f64| ([r * x / c, r * y / c, z], c);
        let all = [
            rim(c, -c),
            apex(1.0, 0.0),
            rim(c, c),
            apex(0.0, 1.0),
            rim(-c, c),
            apex(-1.0, 0.0),
            rim(-c, -c),
            apex(0.0, -1.0),
            rim(c, -c),
        ];
        let knots = KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        NurbsCurve::new(
            knots,
            all.iter().map(|&(p, _)| p).collect(),
            Some(all.iter().map(|&(_, w)| w).collect()),
        )
        .unwrap()
    }

    /// Two circles 75 apart, both ends at -20 degrees and strength 1.2: the walls meet at a
    /// quarter's joint at no angle, on the sections and half way (the pin's turned field
    /// creases them there by about 10 degrees, `bug:loft-leave-creases-circles`, PF980).
    #[test]
    fn a_leave_keeps_a_circles_wall_smooth_at_its_knots() {
        let wires = CompatibleCurves::from_curves(&[circle(0.0), circle(75.0)]).unwrap();
        let v = [0.0, 1.0];
        let today = free(&wires, &v);
        let l = Leave {
            angle: -20f64.to_radians(),
            strength: 1.2,
        };
        let s = left(
            &wires,
            &v,
            &today,
            [l; 2].into(),
            Swell::AsAsked,
            false,
            1e-5,
            &Stop::new(),
        )
        .unwrap()
        .skin
        .surface;
        let crease = |at: f64| {
            let n = |side| {
                let j = s.jet::<1>([0.25, at], [side, Approach::Above]).unwrap();
                let a = Vec3::from_array(j.get(1, 0).unwrap());
                let n = a.cross(Vec3::from_array(j.get(0, 1).unwrap()));
                n / n.length()
            };
            n(Approach::Below).cross(n(Approach::Above)).length()
        };
        assert!(crease(0.0) < 1e-12);
        assert!(crease(0.5) < 1e-12, "{}", crease(0.5));
    }

    /// Circles off one axis, both ends turned at the control points: by the normals of the control
    /// points the wall runs on smoothly across a quarter's joint, on the sections and between them,
    /// and by the unit normals it creases there by degrees.
    #[test]
    fn control_normals_keep_a_leaning_wall_smooth_at_its_knots() {
        let mut far = circle(75.0);
        let moved = |[x, y, z]: [f64; 3]| [0.6 * x + 14.0, 0.6 * y - 5.0, z];
        let points = far.points().iter().map(|&p| moved(p)).collect();
        let weights = far.weights().map(<[f64]>::to_vec);
        far = NurbsCurve::new(far.knot_vector().clone(), points, weights).unwrap();
        let wires = CompatibleCurves::from_curves(&[circle(0.0), far]).unwrap();
        let v = [0.0, 1.0];
        let today = free(&wires, &v);
        let turn = |degrees: f64| Leave {
            angle: degrees.to_radians(),
            strength: 1.1,
        };
        let crease = |rule: LeaveRule| {
            let leaves = Leaves::from([turn(20.0), turn(-15.0)]).with_rule(rule);
            let stop = Stop::new();
            let made = left(
                &wires,
                &v,
                &today,
                leaves,
                Swell::AsAsked,
                false,
                1e-5,
                &stop,
            );
            let s = made.unwrap().skin.surface;
            [0.25, 0.5, 0.75]
                .into_iter()
                .flat_map(|u| [0.0, 0.3, 0.5, 1.0].map(|at| (u, at)))
                .map(|(u, at)| {
                    let way = if at == 1.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    let [a, b] = [Approach::Below, Approach::Above].map(|side| {
                        let j = s.jet::<1>([u, at], [side, way]).unwrap();
                        let n = Vec3::from_array(j.get(1, 0).unwrap())
                            .cross(Vec3::from_array(j.get(0, 1).unwrap()));
                        n / n.length()
                    });
                    a.cross(b).length()
                })
                .fold(0.0, f64::max)
        };
        let [normals, points] = [LeaveRule::ControlNormals, LeaveRule::ControlPoints].map(crease);
        assert!(normals < 1e-12, "{normals}");
        assert!(points > 0.02, "{points}");
    }

    /// At angle 0 and strength 1 on both ends the conditioned skin is the free one to rounding,
    /// through two, three and five quarter circles (the pin's
    /// `default_leaves_give_todays_skin`).
    #[test]
    fn default_leaves_give_the_free_skin() {
        let all = [(0.0, 2.0), (3.0, 2.5), (5.0, 1.5), (9.0, 3.0), (10.0, 2.0)];
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let quarter = |(z, r): (f64, f64)| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            NurbsCurve::new(
                knots,
                vec![[r, 0.0, z], [r, r, z], [0.0, r, z]],
                Some(vec![1.0, c, 1.0]),
            )
            .unwrap()
        };
        for count in [2, 3, 5] {
            let curves: Vec<_> = all[..count].iter().map(|&s| quarter(s)).collect();
            let wires = CompatibleCurves::from_curves(&curves).unwrap();
            let v: Vec<f64> = all[..count]
                .iter()
                .map(|&(z, _)| z / all[count - 1].0)
                .collect();
            let today = free(&wires, &v);
            let s = left(
                &wires,
                &v,
                &today,
                [Leave::default(); 2].into(),
                Swell::AsAsked,
                false,
                1e-5,
                &Stop::new(),
            )
            .unwrap()
            .skin
            .surface;
            assert_eq!(s.degree(ParamAxis::V), 3);
            for i in 0..=10 {
                for j in 0..=10 {
                    let uv = [f64::from(i) / 10.0, f64::from(j) / 10.0];
                    let side = [Approach::Above; 2];
                    let p = Vec3::from_array(s.point(uv, side).unwrap());
                    let q = Vec3::from_array(today.surface.point(uv, side).unwrap());
                    assert!((p - q).length() < 1e-9, "{count} sections at {uv:?}");
                }
            }
        }
    }

    /// The square (z = 0) lofted to the circle (z = 80), the square end at 30 degrees. At the
    /// middle of a side the skin leaves turned by exactly 30 degrees about the side from the
    /// free ruled skin, outward; at a corner the two walls share one derivative across the
    /// section, and each wall's tangent plane is turned by 30 degrees about its own side (the
    /// pin's `an_angle_turns_a_square_end_about_its_sides`).
    #[test]
    fn an_angle_turns_a_square_end_about_its_sides() {
        let wires = CompatibleCurves::from_curves(&[square(0.0), circle(80.0)]).unwrap();
        let v = [0.0, 1.0];
        let today = free(&wires, &v);
        let turn = 30f64.to_radians();
        let leaves = [
            Leave {
                angle: turn,
                strength: 1.0,
            },
            Leave::default(),
        ];
        let s = left(
            &wires,
            &v,
            &today,
            leaves.into(),
            Swell::AsAsked,
            false,
            1e-5,
            &Stop::new(),
        )
        .unwrap()
        .skin
        .surface;
        let tilt = |d: Vec3, out: Vec3| fmath::atan2(d.dot(out), d.dot(UP));
        let (east, north) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let above = [Approach::Above; 2];
        let (now, was) = (
            across(&s, 0.125, 0.0, above),
            across(&today.surface, 0.125, 0.0, above),
        );
        assert!(
            (tilt(now, east) - tilt(was, east) - turn).abs() < 1e-9,
            "{now:?} {was:?}"
        );
        let below = [Approach::Below, Approach::Above];
        let (l, r) = (across(&s, 0.25, 0.0, below), across(&s, 0.25, 0.0, above));
        assert!((l - r).length() < 1e-9 * l.length(), "{l:?} {r:?}");
        let was = across(&today.surface, 0.25, 0.0, below);
        for out in [east, north] {
            assert!(
                (tilt(l, out) - tilt(was, out) - turn).abs() < 1e-9,
                "{out:?}: {l:?} {was:?}"
            );
        }
    }

    /// The mirror at the last section: the circle (z = 0) lofted to the square (z = 80), the
    /// square end at 30 degrees and strength 1.5. At the middle of the side x = 50 the skin
    /// leaves the square into the loft turned by exactly 30 degrees outward from the free
    /// skin's, and its part square to the side is 1.5 times the free one's (the pin's
    /// `a_leave_at_the_last_section_acts_as_at_the_first`).
    #[test]
    fn a_leave_at_the_last_section_acts_as_at_the_first() {
        let wires = CompatibleCurves::from_curves(&[circle(0.0), square(80.0)]).unwrap();
        let v = [0.0, 1.0];
        let today = free(&wires, &v);
        let turn = 30f64.to_radians();
        let leaves = [
            Leave::default(),
            Leave {
                angle: turn,
                strength: 1.5,
            },
        ];
        let s = left(
            &wires,
            &v,
            &today,
            leaves.into(),
            Swell::AsAsked,
            false,
            1e-5,
            &Stop::new(),
        )
        .unwrap()
        .skin
        .surface;
        let side = [Approach::Above, Approach::Below];
        let into = |surface: &NurbsSurface<3>| -across(surface, 0.125, 1.0, side);
        let (now, was) = (into(&s), into(&today.surface));
        let (down, east) = (-UP, Vec3::new(1.0, 0.0, 0.0));
        let tilt = |d: Vec3| fmath::atan2(d.dot(east), d.dot(down));
        assert!(
            (tilt(now) - tilt(was) - turn).abs() < 1e-9,
            "{now:?} {was:?}"
        );
        let square_to = |d: Vec3| Vec3::new(d.x, 0.0, d.z).length();
        assert!(
            (square_to(now) - 1.5 * square_to(was)).abs() < 1e-9 * square_to(was),
            "{now:?} {was:?}"
        );
    }

    /// The winding an end's outward normal is taken from depends on the section, not on how
    /// its parameter runs: a straight-sided loop through (0, 0), (4, 0), (4, 4), (2, 1),
    /// (0, 4) sweeps twice the area 20 about +z whether its control points weigh 1 each or
    /// 0.002, 50, 0.002, 0.002, 50, 0.002 (the pin's
    /// `the_winding_of_a_section_does_not_follow_its_weights`).
    #[test]
    fn the_winding_of_a_section_does_not_follow_its_weights() {
        use scx_nurbs::KnotVector;
        let corners = [
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 4.0, 0.0],
            [2.0, 1.0, 0.0],
            [0.0, 4.0, 0.0],
            [0.0, 0.0, 0.0],
        ];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0]).unwrap();
        for weights in [[1.0; 6], [0.002, 50.0, 0.002, 0.002, 50.0, 0.002]] {
            let c =
                NurbsCurve::new(knots.clone(), corners.to_vec(), Some(weights.to_vec())).unwrap();
            let area = winding(&c, Vec3::new(0.0, 0.0, 1.0)).unwrap();
            assert!((area - 20.0).abs() < 1e-9, "{weights:?}: {area}");
        }
    }

    /// Row PF7028: a flat skin 2 by 3 with an inner control point moved by `(-s, 0, 1e-15)` folds
    /// from `s = 1.5`, its normal nowhere zero: not sound. Before that, and where the point is
    /// 0.02 up and the skin leans over with room under it, it is.
    #[test]
    fn a_flat_skin_that_folds_is_not_sound() {
        let pushed = |s: f64, h: f64| {
            let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let points = (0..4)
                .flat_map(|i| (0..4).map(move |j| (i, j)))
                .map(|(i, j)| {
                    let on = if (i, j) == (1, 1) { 1.0 } else { 0.0 };
                    [
                        2.0 * f64::from(i) / 3.0 - s * on,
                        f64::from(j),
                        1.0 + h * on,
                    ]
                })
                .collect();
            let net = Net::new(4, 4, points).unwrap();
            let skin = NurbsSurface::new(k(), k(), net, None).unwrap();
            sound(&skin, 1e-5, &Stop::new()).unwrap()
        };
        for s in [1.6, 2.0, 3.0] {
            assert!(!pushed(s, 1e-15), "s {s}");
            assert!(pushed(s, 0.02), "s {s}");
        }
        assert!(pushed(1.0, 0.0) && pushed(1.4, 1e-15));
    }
}
