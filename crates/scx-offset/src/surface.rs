// Written for solidcorex. Apache-2.0.
//! One face's surface offset, by kind (research 80 row OF2, §6c.4).
//!
//! | the surface | its offset | [`Route`] |
//! |---|---|---|
//! | any, by zero | the surface itself | [`Route::Unmoved`] |
//! | plane, cylinder, sphere, torus | the closed form of the same kind (80 `OF2a`) | [`Route::Closed`] |
//! | cone | the closed form, the face's radii checked against the new apex; re-placed at the face's wide end where the kind cannot hold `v = 0` | [`Route::Closed`] |
//! | a circular round of constant size, or a chord across a wedge, on analytic supports, rigidly placed | the round of the offset supports, its net built again (80 `OF1`) | [`Route::Identity`] |
//! | NURBS, every other procedural surface and every other blend; a torus whose offset is a spindle | [`Definition::Offset`](scx_surface::Definition::Offset) over the face's box (77 `PK2`) | [`Route::Defined`] |
//! | a procedural revolution (by kind, [`Surface::offset`]'s own route); a NURBS net read as a revolution (over any box), decided before any fit | the revolution of the offset meridian, fitted within the aim (74 `CO22`) | [`Route::Revolved`] |
//!
//! The extension flags of the pin's offset surface (`offset_extension_as_itself`,
//! `offset_extension_from_base`) have one fixed path each, and here they hold by construction:
//! a closed form is the whole surface of its kind, so the offset of a cone, sphere or torus
//! continues as itself; and [`Definition::Offset`](scx_surface::Definition::Offset) evaluates
//! `base(uv) + d n(uv)` at any uv of the base, so it extends exactly where the base extends.
//! No flag, no other path.

use std::sync::Arc;

use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::blend::{NetError, NetFit, OffsetBlendError, Size, StationCache};
use scx_surface::{
    BlendSurface, Coarser, Collapse, Cone, Definition, FaceRegion, Generator, Offset, OffsetError,
    Procedural, ProceduralError, RevolvedError, RevolvedOffset, ScrewedError, Surface, Torus,
    UvMap, WholeBox, offset_revolved, offset_revolved_rimmed, offset_screwed,
};

use crate::error::{OffsetSurfaceError, Part};

/// The axis tolerance within which a blend face's placement is taken as rigid, so that a
/// distance along the face is the same distance along the blend (`Affine::is_rigid`).
const RIGID: f64 = 1e-12;

/// The least `|cos|` between a blend face's normal and the way to the ball's centre that
/// decides which way the face's normal points against the round's.
const CLEAR: f64 = 0.5;

/// How a face's offset surface was made.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Route {
    /// A distance of zero: the surface itself.
    Unmoved,
    /// The analytic kind's closed form (80 `OF2a`): exact by rule, no budget read.
    Closed,
    /// A blend's offset as a blend (80 `OF1`): the round of the offset supports, its net
    /// built and certified again.
    Identity,
    /// The procedural [`Definition::Offset`](scx_surface::Definition::Offset) over the face's
    /// box (77 `PK2`): the exact definition, its net within the aim, folds checked.
    Defined,
    /// A revolution (procedural, or a NURBS net read as one): the revolution of its offset
    /// meridian (research 74 §104, `CO22`), whose normal at a pole is the meridian's, on the
    /// same uv, the meridian's fold checked.
    Revolved,
    /// A screw sweep (procedural, or a NURBS net read as one): the screw sweep of its offset
    /// generator (row PF3907), on the same uv, proved regular.
    Screwed,
}

impl Route {
    /// The route in words.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unmoved => "unmoved",
            Self::Closed => "closed-form",
            Self::Identity => "blend",
            Self::Defined => "procedural",
            Self::Revolved => "revolved",
            Self::Screwed => "screwed",
        }
    }
}

/// A surface's offset: the surface, the map from the source's uv to its own, and how it was
/// made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SurfaceOffset {
    /// The offset surface.
    pub surface: Surface,
    /// The offset's point at `map.apply(uv)` is the source's at `uv` moved along its normal:
    /// a pcurve of the source is a pcurve of the offset under it. The identity but for a
    /// cylinder (its arc length scales) and a re-placed cone (its `v` shifts).
    pub map: UvMap,
    /// How it was made.
    pub route: Route,
    /// `None` where every proof of the offset was run; [`Basis::Deferred`] where one was
    /// skipped under [`Proofs::Defer`]: a revolution's meridian fit ([`Route::Revolved`],
    /// `Owed::FitWithin`, row PF2826), whose distance from the exact offset no record of the
    /// surface carries, so the caller notes it on the face (`Cx::defer_at`).
    pub deferred: Option<Basis>,
}

impl SurfaceOffset {
    const fn new(surface: Surface, map: UvMap, route: Route) -> Self {
        Self {
            surface,
            map,
            route,
            deferred: None,
        }
    }
}

/// The offset of `surface` by `d` along its natural normal (`S_u x S_v`; negative goes
/// against it), for a face whose region lies in `over`, a box of the surface's uv (`None`
/// where the region is unbounded), by kind (module docs).
///
/// A plane, cylinder, sphere or torus is O(1) and reads neither `over` (a cone reads its `v`
/// range), `aim`, the budget nor the stop. A blend on the identity route charges its net's
/// certificates; a [`Definition::Offset`](scx_surface::Definition::Offset) charges its fold
/// check and fit, within `aim` over `over` clamped to the surface's domain.
///
/// Each proof is of the offset as defined. What the definition rests on without proof is said by
/// [`Surface::offset_rests_on`] of `surface`, whatever is made of the result, and by
/// [`Surface::rests_on`] of the result while it is that offset.
///
/// # Errors
///
/// - [`OffsetSurfaceError::NotFinite`] for `d`;
/// - [`OffsetSurfaceError::Collapses`] where a radius reaches zero or less (a cylinder,
///   sphere or torus tube), where a cone face's least radius goes below zero, where a round's
///   radius does, or where the offset folds over the box ([`Part::Fold`]);
/// - [`OffsetSurfaceError::Spindle`] for a torus whose offset is a spindle and a face with no
///   box to define it over; [`OffsetSurfaceError::NoBox`] for a NURBS or procedural surface
///   without a box;
/// - [`OffsetSurfaceError::Stopped`] when the stop is set while a round's net is built;
/// - [`OffsetSurfaceError::Surface`] for the rest of [`Surface::offset`]'s refusals.
pub fn offset_surface(
    surface: &Surface,
    d: Length,
    over: Option<Extent2d>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    offset_over(surface, d, || over, aim, budget, stop)
}

/// [`offset_surface`] with the box read only where the kind needs it, so a face's box (an
/// enclosure of its pcurves) is never made for a plane, cylinder or sphere.
pub(crate) fn offset_over(
    surface: &Surface,
    d: Length,
    over: impl FnOnce() -> Option<Extent2d>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    offset_with(
        surface,
        d,
        (over, None),
        Apex::Carried,
        (aim, None, Proofs::Prove),
        budget,
        stop,
    )
}

/// The part of a face's offset asked to be regular (row `PF1908`): the face's own box, and
/// the face's own part of that box (the pin's `TrimmedFace`, #20961).
#[derive(Clone, Copy)]
pub(crate) struct Regular<'a> {
    /// The face's own box.
    pub(crate) over: Extent2d,
    /// Where the face lies in it.
    pub(crate) region: &'a dyn FaceRegion,
}

/// What the offset of a face to an apex assumes of the face's edges (research 80 `OF10`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Apex {
    /// The face's own region is carried along the normals: a face whose least radius goes
    /// past the new apex is refused ([`Part::Apex`]).
    Carried,
    /// As [`Apex::Carried`], and the caller makes the edge an apex moved off the axis leaves: a
    /// revolution whose apex's offset ends more than this many mm off its axis ends on a rim
    /// there ([`offset_revolved_rimmed`]), refused under the others.
    Rim(f64),
    /// The face's edges are made again by its neighbours (the join's replacement): the cone
    /// is the closed form whatever the face's old radii, and the replacement refuses a
    /// vertex at or past the new apex by name (`ReplaceRefusal::ConePastApex`).
    Remade,
}

/// [`offset_over`] with the cone's [`Apex`] rule named, and the proofs a fitted net is held
/// to: under [`Proofs::Defer`] a [`Route::Defined`] net is the pin's sampled fit (row PF2827,
/// [`scx_surface::OffsetProof::Deferred`]); every other route is the same under both.
pub(crate) fn offset_with(
    surface: &Surface,
    d: Length,
    (over, regular): (impl FnOnce() -> Option<Extent2d>, Option<Regular<'_>>),
    apex: Apex,
    (aim, zone, proofs): (f64, Option<f64>, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    let dd = d.mm();
    if !dd.is_finite() {
        return Err(OffsetSurfaceError::NotFinite { value: dd });
    }
    if dd == 0.0 {
        return Ok(SurfaceOffset::new(
            surface.clone(),
            UvMap::IDENTITY,
            Route::Unmoved,
        ));
    }
    let closed = |made: Result<(Surface, UvMap), OffsetError>| {
        made.map(|(s, m)| SurfaceOffset::new(s, m, Route::Closed))
            .map_err(|e| from_surface(e, dd))
    };
    match surface {
        Surface::Plane(s) => closed(s.offset(d).map(|(k, m)| (Surface::Plane(k), m))),
        Surface::Cylinder(s) => closed(s.offset(d).map(|(k, m)| (Surface::Cylinder(k), m))),
        Surface::Sphere(s) => closed(s.offset(d).map(|(k, m)| (Surface::Sphere(k), m))),
        Surface::Torus(s) => match s.offset(d) {
            Ok((k, m)) => Ok(SurfaceOffset::new(Surface::Torus(k), m, Route::Closed)),
            // A spindle is no kind, but the face may lie clear of the fold: define it.
            Err(e @ OffsetError::Spindle { .. }) => match over() {
                Some(b) => spindle(surface, dd, b, aim, budget, stop),
                None => Err(from_surface(e, dd)),
            },
            Err(e) => Err(from_surface(e, dd)),
        },
        Surface::Cone(c) => cone(c, dd, over(), apex),
        Surface::Procedural(p) => {
            if let Definition::Blend(b) = p.definition()
                && let Some(made) = identity(surface, b, dd, Angles::Defined, aim, budget, stop)?
            {
                return Ok(made);
            }
            defined(
                surface,
                d,
                (over(), regular),
                apex,
                (aim, zone, proofs),
                budget,
                stop,
            )
        }
        _ => defined(
            surface,
            d,
            (over(), regular),
            apex,
            (aim, zone, proofs),
            budget,
            stop,
        ),
    }
}

/// Whether `surface` moved by `d` folds over the face's box `regular`, there on the face's own
/// part of it (`region`), nothing fitted ([`Offset::fold_on`]): the pin's fold test of each
/// face before an offset is built (`refuse_singular_or_folding_offset`, WR-718). A fold proved
/// is [`Part::Fold`] with the largest wall the pin's search reads (sampled,
/// `Owed::FoldWall`); a check stopped undecided at its cap is no refusal here.
// The fold check alone, to name a refusal the sweep made (row `PF2686`).
pub(crate) fn fold_on(
    surface: &Surface,
    d: Length,
    regular: Extent2d,
    region: &dyn FaceRegion,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetSurfaceError> {
    Offset::fold_on(surface, d, (regular, region), budget, stop)
        .map(|_| ())
        .map_err(|e| from_surface(OffsetError::Definition(e), d.mm()))
}

/// How much tighter than the wall, of its thickness, a bend is read before the wall is taken to fold
/// there. Where a surface bends alike every way the reading takes the root of a difference that is
/// nothing but rounding, and comes out tighter by a few 1e-8.
const READ_TO_FOLD: f64 = 1e-6;

/// Whether `surface` is read to bend tighter than `d` somewhere on the face's own part (`region`) of
/// its box `regular`, by more than rounding ([`READ_TO_FOLD`], [`Offset::least_bend_read`]): its offset folds there, which
/// a fold check stopped at its cap doesn't say. Read at samples, so `false` says nothing.
///
/// # Errors
///
/// The budget's and the stop's, and [`Offset::least_bend_read`]'s.
pub(crate) fn read_to_fold(
    surface: &Surface,
    d: Length,
    (regular, region): (Extent2d, &dyn FaceRegion),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetSurfaceError> {
    Offset::least_bend_read(surface, d, (regular, region), budget, stop)
        .map(|least| least < d.mm().abs() * (1.0 - READ_TO_FOLD))
        .map_err(|e| from_surface(OffsetError::Definition(e), d.mm()))
}

/// A surface's refusal in this crate's terms: a collapse or fold named as a collapse.
fn from_surface(e: OffsetError, d: f64) -> OffsetSurfaceError {
    match e {
        OffsetError::NotFinite { value } => OffsetSurfaceError::NotFinite { value },
        OffsetError::Collapses { part, radius, at } => {
            let part = match part {
                Collapse::Radius => Part::Radius,
                Collapse::Tube => Part::Tube,
                Collapse::Apex => Part::Apex,
                _ => return OffsetSurfaceError::Surface(e),
            };
            OffsetSurfaceError::Collapses { part, radius, at }
        }
        OffsetError::Spindle { major, minor } => OffsetSurfaceError::Spindle { major, minor },
        // 77 PK2's fold check: the offset passed the least radius of curvature on its side.
        OffsetError::Definition(ProceduralError::SelfIntersecting { at, radius, .. }) => {
            OffsetSurfaceError::Collapses {
                part: Part::Fold { at },
                radius: radius - d.abs(),
                at: radius.copysign(d),
            }
        }
        OffsetError::Revolved(e) => refused(e, d),
        e => OffsetSurfaceError::Surface(e),
    }
}

/// A revolution's fold, collapse or stop as this crate's own cause; `None` for the rest.
fn from_revolved(e: RevolvedError, d: f64) -> Option<OffsetSurfaceError> {
    Some(match e {
        RevolvedError::Fold { at, radius } => OffsetSurfaceError::Collapses {
            part: Part::Fold {
                at: Point2::new(0.0, at),
            },
            radius: radius - d.abs(),
            at: radius.copysign(d),
        },
        RevolvedError::Collapses { radius } => OffsetSurfaceError::Collapses {
            part: Part::Everywhere,
            radius: radius - d.abs(),
            at: radius.copysign(d),
        },
        RevolvedError::Stopped => OffsetSurfaceError::Stopped,
        _ => return None,
    })
}

// ---------------------------------------------------------------------- cone

/// A cone face's offset: its radii over the face's `v` range checked against the new apex,
/// then the closed form, re-placed at the face's wide end where the kind's radius at `v = 0`
/// would be negative (80 `OF2a` as built: the cone is not truncated; the face decides).
///
/// Under [`Apex::Remade`] the face's least radius is not checked: the face's edges are made
/// again where the new cone meets its neighbours, which may lie clear of the apex though the
/// old edges carried along the normals would not (a countersink's cone moved past its narrow
/// rim's radius, the hole's wall meeting it further down).
fn cone(
    c: &Cone,
    d: f64,
    over: Option<Extent2d>,
    apex: Apex,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    let h = c.half_angle();
    let (k, cos) = (fmath::tan(h), fmath::cos(h));
    let s = c.sense().sign();
    let r = c.radius().mm();
    // The radius at height `v`: zero or more on the nappe the domain holds (a box's
    // enclosure may pass the apex by a rounding).
    let rho = |v: f64| (r + k * v).max(0.0);
    // The face's least radius, and its widest radius with the height it is at.
    let (least, wide) = over.map_or((0.0, None), |b| {
        let (a, e) = (b.y_min(), b.y_max());
        let (ra, re) = (rho(a), rho(e));
        if ra <= re {
            (ra, Some((re, e)))
        } else {
            (re, Some((ra, a)))
        }
    });
    let moved = least + s * d * cos;
    // A face that reaches its apex has none of its radii to lose: the offset is the cone
    // whose apex has moved along the axis, and the face runs to the new apex.
    if apex != Apex::Remade && moved < 0.0 && least > 0.0 {
        return Err(OffsetSurfaceError::Collapses {
            part: Part::Apex,
            radius: moved,
            at: -least / (s * cos),
        });
    }
    match c.offset(Length::from_mm(d)) {
        Ok((k, m)) => Ok(SurfaceOffset::new(Surface::Cone(k), m, Route::Closed)),
        Err(e @ OffsetError::Collapses { .. }) => match wide {
            Some((rho0, v0)) => replaced(c, d, rho0, v0),
            None => Err(from_surface(e, d)),
        },
        Err(e) => Err(from_surface(e, d)),
    }
}

/// The cone re-placed with its frame at height `v0` (radius `rho0` there), offset: the same
/// points, `v` shifted by `-v0`.
fn replaced(c: &Cone, d: f64, rho0: f64, v0: f64) -> Result<SurfaceOffset, OffsetSurfaceError> {
    let overflow = OffsetSurfaceError::Surface(OffsetError::Overflow);
    let f = c.frame();
    let z: Vec3 = *f.z();
    let origin = f.origin() + z * (c.sense().sign() * v0);
    let frame = Frame::from_axes(origin, *f.x(), z).map_err(|_| overflow)?;
    let placed =
        Cone::new(frame, Length::from_mm(rho0), c.half_angle(), c.sense()).map_err(|_| overflow)?;
    // A cone's own map is the identity; the shift is the re-placement's.
    let (k, _) = placed
        .offset(Length::from_mm(d))
        .map_err(|e| from_surface(e, d))?;
    Ok(SurfaceOffset::new(
        Surface::Cone(k),
        UvMap::shifting(0.0, -v0),
        Route::Closed,
    ))
}

// --------------------------------------------------------------------- blend

/// What [`identity`] does with a blend that has an angle-line rail on a cylinder.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Angles {
    /// Its offset is left to [`Definition::Offset`](scx_surface::Definition::Offset).
    Defined,
    /// The rail is carried to the moved cylinder ([`UvMap::carried`]).
    Carried,
}

/// A blend face's offset as a blend (80 `OF1`), or `None` where the identity does not hold
/// here and the face takes [`Definition::Offset`](scx_surface::Definition::Offset): a
/// placement that is not rigid, a support that is not analytic (its offset would be a fit
/// over its whole box, where the face's own definition is one fit over the face), a section
/// or size with no identity, a support whose offset collapses or moves a rail it cannot map,
/// a face past its section's feet ([`BlendSurface::across`]), a cylinder's
/// angle-line rail where `angles` leaves it to the definition, or a net that cannot be built
/// again.
fn identity(
    face: &Surface,
    b: &BlendSurface,
    d: f64,
    angles: Angles,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SurfaceOffset>, OffsetSurfaceError> {
    if !b.place().is_rigid(RIGID) {
        return Ok(None);
    }
    // a face past its section's feet (PF1203): the moved blend's net is rebuilt on the
    // section only, so the face takes Definition::Offset of itself whole, decided up front
    if b.across().is_some() {
        return Ok(None);
    }
    let net = b.base();
    let blend = net.blend();
    let [first, second] = blend.supports();
    if !first.surface().is_analytic() || !second.surface().is_analytic() {
        return Ok(None);
    }
    let Some(side) = towards_centre(face, b, 1.0) else {
        return Ok(None);
    };
    // `d` along the face's normal is `sigma d` along the round's, which is `s0 (c - p) / r`
    // (support 0's at its foot).
    let sigma = side * first.side().sign();
    // A cylinder's offset scales the arc length its angle-line rails run in. The sheets such a face
    // is thickened from are met on the definition's offset, and a rim of the moved blend is
    // refused there (`thicken`), so only a caller that puts the face on a net takes it.
    let angled = |s: &scx_surface::blend::Support| {
        matches!(s.surface(), Surface::Cylinder(_))
            && matches!(s.rail(), scx_curve::Curve2::AngleLine(_))
    };
    if angles == Angles::Defined && (angled(first) || angled(second)) {
        return Ok(None);
    }
    let moved = match blend.offset(Length::from_mm(sigma * d), aim, budget, stop) {
        Ok(m) => m,
        Err(OffsetBlendError::Collapses { radius, at }) => {
            return Err(OffsetSurfaceError::Collapses {
                part: Part::Round,
                radius,
                at: sigma * at,
            });
        }
        Err(_) => return Ok(None),
    };
    // f and f' share the uv only where both nets are led alike: the moved blend is the
    // revolution net's class exactly when this one is (the same spine, a constant radius,
    // the supports' offsets coaxial), but a sampled or fitted net here is the Hermite net
    // while the moved one's certified exact net may be the revolution's; decided up front
    let led = net.leader() != scx_surface::blend::Leader::Spine;
    if led != (net.fit() == NetFit::Exact && moved.revolves(net.along())) {
        return Ok(None);
    }
    let made = match moved.to_nurbs(net.along(), net.tolerance(), net.fit(), budget, stop) {
        Ok(m) => m,
        Err(NetError::Stopped) => return Err(OffsetSurfaceError::Stopped),
        Err(_) => return Ok(None),
    };
    let Ok(placed) = BlendSurface::placed(made, b.place(), b.flip()) else {
        return Ok(None);
    };
    let Ok(procedural) = Procedural::new(Definition::Blend(placed)) else {
        return Ok(None);
    };
    Ok(Some(SurfaceOffset::new(
        Surface::Procedural(Arc::new(procedural)),
        UvMap::IDENTITY,
        Route::Identity,
    )))
}

/// The exact net of the round `face` moved by `d` along its normal where the round is its section
/// turned about its supports' common axis ([`scx_surface::blend::Blend::revolves`]): the moved
/// round is the moved section turned about the same axis, a ring, horn or spindle torus alike, at
/// the same `uv`, the net proved within its rounding of that revolution. `None` for every
/// other round, and for one the move takes to the axis or past it: decided from its definition
/// before anything is built.
pub(crate) fn revolved_round(
    face: &Surface,
    d: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<scx_nurbs_surface::NurbsSurface<3>>>, OffsetSurfaceError> {
    let Surface::Procedural(p) = face else {
        return Ok(None);
    };
    let Definition::Blend(b) = p.definition() else {
        return Ok(None);
    };
    let net = b.base();
    let blend = net.blend();
    let (scx_surface::blend::Leader::Arcs(_), Size::Constant(r)) = (net.leader(), blend.size())
    else {
        return Ok(None);
    };
    let Some(side) = towards_centre(face, b, 1.0) else {
        return Ok(None);
    };
    // the round folds where its section passes the axis: told from the definition, before a net
    // is made (a radius not above zero is no round, and keeps off nothing)
    if !blend.keeps_off_axis(Length::from_mm(r.mm() - side * d)) {
        return Ok(None);
    }
    let made = identity(face, b, d, Angles::Carried, aim, budget, stop)?.map(|m| m.surface);
    Ok(match made {
        Some(Surface::Procedural(q)) => Some(Arc::clone(q.shared_net())),
        _ => None,
    })
}

/// Which way the normal of `face`, the blend face `b`, points: to the centre of its ball (`1`)
/// or away from it (`-1`), read once at the middle of the face's run where it stands. `None`
/// where it is not told. `k` is what the placement scales by ([`BlendSurface::scale`]).
pub(crate) fn towards_centre(face: &Surface, b: &BlendSurface, k: f64) -> Option<f64> {
    let net = b.base();
    let t = net.along().mid();
    let station = net.blend().station_in(t, &mut StationCache::new()).ok()?;
    // the net's `u` at the spine parameter (a revolution net's is the arcs map's), and the
    // middle of the section the face keeps, which may be a part of the blend's
    let u = net.leader().u(t);
    let v = b.net().domain().y_interval().mid();
    let uv = Point2::new(if b.flip()[0] { -u } else { u }, v);
    let n = face.normal(uv, [Approach::Above; 2])?;
    let towards = b.place().apply(station.centre()) - face.point(uv);
    let cos = Vec3::from(n).dot(towards) / (k * station.radius());
    (cos.abs() > CLEAR).then(|| cos.signum())
}

// ------------------------------------------------------------------ defined

/// [`Definition::Offset`](scx_surface::Definition::Offset) over the face's box clamped to the
/// surface's domain ([`Surface::offset`]: folded into an offset's base where it can be);
/// where `regular` is given (the face's own box, `over` grown by its margin), the fold check
/// reads that box alone, and there the face's own part of it ([`Surface::offset_regular_on`],
/// row `PF1908`).
fn defined(
    surface: &Surface,
    d: Length,
    (over, regular): (Option<Extent2d>, Option<Regular<'_>>),
    apex: Apex,
    (aim, zone, proofs): (f64, Option<f64>, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    // A procedural revolution's route is decided by its kind: [`Surface::offset`] makes it
    // the revolution of its offset meridian, over the whole generator but for a pole the
    // face's box (`over`'s `v`) stops short of ([`generator_span`], row PF5319).
    if surface.offsets_as_revolution() {
        let spanned = match over.and_then(|b| clamped(b, surface)) {
            Some(b) => generator_span(surface, b.y_interval()).map_err(|e| {
                from_surface(OffsetError::Revolved(RevolvedError::Built(e)), d.mm())
            })?,
            None => None,
        };
        let surface = spanned.as_ref().unwrap_or(surface);
        // [`Surface::offset`]'s own call for the kind, with the apex's rule
        if let Some(made) = turned(surface, d, apex, (aim, Proofs::Prove), budget, stop)
            .map_err(|e| refused(e, d.mm()))?
        {
            return Ok(SurfaceOffset::new(
                made.surface,
                UvMap::IDENTITY,
                Route::Revolved,
            ));
        }
    }
    let over = over
        .and_then(|b| clamped(b, surface))
        .ok_or(OffsetSurfaceError::NoBox)?;
    // The route is decided before any fit, never retried: a net read as a revolution takes
    // the revolution of its offset meridian, whose normal at a pole is the meridian's (where
    // the net has none of its own, or only rounding's), over the whole domain on the same uv.
    // Every other net takes the definition, and where that finds no normal (a pole of a net
    // that is no revolution) it is refused by name.
    // The public offset holds no record for the fit's distance from the exact offset: only
    // the join's caller reads it ([`crate::meets::meet_surface`], row PF2849).
    let read = turned(surface, d, apex, (aim, Proofs::Prove), budget, stop);
    if let Some((made, ..)) = as_route(read, d)? {
        return Ok(made);
    }
    fitted(
        surface,
        d,
        (over, regular),
        (aim, zone, proofs),
        budget,
        stop,
    )
}

/// The fit of [`Definition::Offset`](scx_surface::Definition::Offset) over `over` (clamped to
/// the surface's domain by the caller), its fold check over `regular` alone where given
/// ([`defined`]'s last step): the route [`Route::Defined`], decided by the caller.
///
/// # Errors
///
/// The fit's and the fold check's refusals ([`Surface::offset_regular_within`]).
pub(crate) fn fitted(
    surface: &Surface,
    d: Length,
    (over, regular): (Extent2d, Option<Regular<'_>>),
    (aim, zone, proofs): (f64, Option<f64>, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    let (regular, region) = regular
        .and_then(|r| Some((clamped(r.over, surface)?, r.region)))
        .unwrap_or((over, &WholeBox));
    // An operation on a body of tolerance `zone` lets a runaway fit be fitted again at its
    // floor (the pin's retry, #33805); an explicit ask (no zone) keeps its aim.
    // When it is given up goes by the wall's size over that tolerance; a wall with no box counts
    // as past every size.
    let coarser = zone.map_or_else(
        || Coarser::none(aim),
        |zone| {
            let size = surface
                .box_over(over)
                .map_or(f64::INFINITY, |b| b.size().length());
            Coarser::allowed(aim, d.mm(), (size, zone))
        },
    );
    let (made, map) = surface
        .offset_regular_within(
            d,
            [over, regular],
            region,
            (aim, coarser, proofs),
            budget,
            stop,
        )
        .map_err(|e| from_surface(e, d.mm()))?;
    Ok(SurfaceOffset::new(made, map, Route::Defined))
}

/// Whether `offset` is a net base's offset whose net is held to the coarsest aim, past `aim`:
/// fitted again at it after its fit at `aim` was given up, or the last fit of a search that
/// ended at its cap, where that is within it (issue #4013; the pin's retry in
/// `sampled_offset_within` / `certified_offset_within`, #33805, [`scx_surface::fit_floor`]):
/// the caller notes `Owed::PinRetry` on the face (RD row of PF5835).
pub(crate) fn refit_coarse(offset: &Surface, aim: f64) -> bool {
    refit_aim(offset, aim).is_some()
}

/// The aim a refitted net was fitted to ([`refit_coarse`]), past `aim`; `None` for any other.
pub(crate) fn refit_aim(offset: &Surface, aim: f64) -> Option<f64> {
    match offset {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => (o.aim() > aim).then_some(o.aim()),
            _ => None,
        },
        _ => None,
    }
}

/// Whether the offset of the net `surface` by `d` is defined over `over` past the face's box
/// `regular` ([`Offset::defined_over`], row PF3139): checked before the creases are met on the
/// implicit offset (row PF5792), so an offset that does not exist past the face is refused
/// `ContinuationUndefined` as the fit would refuse it, not at a crease met on it.
///
/// **Cost.** One normal-cone pass over `over` past `regular`; the fit repeats it over its own
/// box, a part of `over`.
///
/// # Errors
///
/// As [`Offset::defined_over`], through the offset's own error.
pub(crate) fn defined_past(
    surface: &Surface,
    d: Length,
    (over, regular): (Extent2d, Extent2d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetSurfaceError> {
    Offset::defined_over(surface, over, regular, budget, stop)
        .map_err(|e| from_surface(OffsetError::Definition(e), d.mm()))
}

/// The pin's implicit offset of a NURBS `surface` by `d` over `over` (clamped to its domain by
/// the caller): [`Offset::implicit`], `create_offset_surface`, nothing fitted and no fold
/// checked. A join decides its crease meets on it before any face's net is fitted ([`fitted`],
/// row PF5792; the pin's order, `close_loop_gap` deciding the loop's gap on the implicit
/// offsets).
///
/// # Errors
///
/// [`Offset::implicit`]'s refusals: a distance not finite, a box not wide, no net.
pub(crate) fn implicit(
    surface: &Surface,
    d: Length,
    over: Extent2d,
) -> Result<Surface, OffsetSurfaceError> {
    Offset::implicit(surface.clone(), d, over)
        .and_then(Procedural::new)
        .map(|p| Surface::Procedural(Arc::new(p)))
        .map_err(|e| from_surface(OffsetError::Definition(e), d.mm()))
}

/// The procedural revolution `surface` with each pole of its generator (an end on the axis,
/// [`Revolution::poles`](scx_surface::Revolution::poles)) that the face's span `v` stops
/// short of cut off at the span, on the same `uv`: `None` where the span reaches every pole
/// (the surface as it is), or `surface` is no procedural revolution. The offset of a face
/// that stops short of an apex is then the revolution of the offset of its part of the
/// meridian, so the apex's offset (which may leave the axis, a ball's cap no meridian's
/// revolution makes, or cross it) is never built for a face that does not reach it (row
/// PF5319; the pin offsets a revolution over its whole generator, the offset's end off the
/// axis where an apex's offset leaves it, `SurfOfRevolution::create_offset_surface`). An end
/// off the axis is kept whole, so a join can still reach past the face toward it.
///
/// # Errors
///
/// [`ProceduralError::Range`] where a NURBS generator cannot be cut to the span;
/// [`Revolution::from_generator`](scx_surface::Revolution::from_generator)'s and
/// [`Procedural::new`]'s refusals of the cut revolution.
fn generator_span(surface: &Surface, v: Extent1d) -> Result<Option<Surface>, ProceduralError> {
    let Surface::Procedural(p) = surface else {
        return Ok(None);
    };
    let Definition::Revolution(r) = p.definition() else {
        return Ok(None);
    };
    let range = r.range();
    let poles = r.poles();
    let pole_at = |end: f64| poles.iter().any(|q| q.v == end);
    let lo = if pole_at(range.min()) && v.min() > range.min() {
        v.min()
    } else {
        range.min()
    };
    let hi = if pole_at(range.max()) && v.max() < range.max() {
        v.max()
    } else {
        range.max()
    };
    if lo <= range.min() && hi >= range.max() {
        return Ok(None);
    }
    let Some(span) = Extent1d::new(lo, hi) else {
        return Ok(None);
    };
    // a NURBS generator's range is its domain: the curve itself is cut to the span, on the
    // same parameter; a line's or a conic's takes the span as its range
    let generator = match r.generator() {
        Generator::Nurbs(n) => Generator::Nurbs(Arc::new(n.trimmed(span).map_err(|_| {
            ProceduralError::Range {
                min: span.min(),
                max: span.max(),
            }
        })?)),
        g => g,
    };
    let cut = scx_surface::Revolution::from_generator(&generator, span, r.origin(), r.axis())?;
    let made = Procedural::new(Definition::Revolution(cut))?;
    Ok(Some(Surface::Procedural(Arc::new(made))))
}

/// A revolution's offset as its offset meridian's revolution, whose normal at a pole is the
/// meridian's (research 74 §104, `CO22`); `None` where `surface` is no revolution this offsets.
/// Under [`Proofs::Defer`] the meridian's fit is deferred ([`SurfaceOffset::deferred`], row
/// PF2826); every check before it is proved in both modes. With the offset, the bound of its
/// gap from the exact offset at the same `uv` ([`scx_surface::RevolvedOffset::bound`]: the
/// meridian's fit, its cut gap, and a net's off-plane and slack; the fit's part its sampled
/// estimate under Defer), and the torus the offset is where the generator is a circle's arcs
/// ([`scx_surface::RevolvedOffset::torus`]), for a caller that writes the face's pcurves
/// again.
pub(crate) fn revolved(
    surface: &Surface,
    d: Length,
    (aim, proofs): (f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(SurfaceOffset, f64, Option<Torus>)>, OffsetSurfaceError> {
    as_route(
        offset_revolved(surface, d.mm(), aim, proofs, budget, stop),
        d,
    )
}

/// A revolution's offset by `d` as [`revolved`] gives it.
fn as_route(
    read: Result<Option<RevolvedOffset>, RevolvedError>,
    d: Length,
) -> Result<Option<(SurfaceOffset, f64, Option<Torus>)>, OffsetSurfaceError> {
    match read {
        Ok(Some(o)) => Ok(Some((
            SurfaceOffset {
                deferred: o.deferred,
                ..SurfaceOffset::new(o.surface, UvMap::IDENTITY, Route::Revolved)
            },
            o.bound,
            o.torus,
        ))),
        Err(e) => from_revolved(e, d.mm()).map_or(Ok(None), Err),
        Ok(None) => Ok(None),
    }
}

/// [`offset_revolved`], or under [`Apex::Rim`] [`offset_revolved_rimmed`].
fn turned(
    surface: &Surface,
    d: Length,
    apex: Apex,
    (aim, proofs): (f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RevolvedOffset>, RevolvedError> {
    match apex {
        Apex::Rim(least) => {
            offset_revolved_rimmed(surface, d.mm(), (aim, least), proofs, budget, stop)
        }
        Apex::Carried | Apex::Remade => offset_revolved(surface, d.mm(), aim, proofs, budget, stop),
    }
}

/// A net read as a revolution, continued along its meridian for its offset to be made of, with
/// the margins left for the offset itself and what the continuation owes
/// ([`scx_surface::continued_along_meridian`], row PF5863), straight past the meridian's sides
/// `ruled` holds (row PF9013); `None` for any other net.
///
/// # Errors
///
/// Every refusal of the continuation ([`refused`]): without it the offset would be continued
/// past its fit, with nothing said of how far off it runs.
pub(crate) fn continued(
    n: &Arc<scx_nurbs_surface::NurbsSurface<3>>,
    d: Length,
    (fb, margins, ruled): (Extent2d, scx_surface::SideMargins, [bool; 4]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, scx_surface::SideMargins, Vec<Owed>)>, OffsetSurfaceError> {
    match scx_surface::continued_along_meridian(n, fb, (margins, ruled), d.mm(), budget, stop) {
        Ok(made) => Ok(made),
        Err(e) => Err(refused(e, d.mm())),
    }
}

/// A screw sweep continued along its profile for its offset to be made of, with the margins
/// left for the offset itself ([`scx_surface::continued_along_profile`], row PF6863), straight
/// past the profile's ends (low, high) `ruled` holds (row PF9013); `None`
/// for any other surface.
///
/// # Errors
///
/// Every refusal of the continuation, as [`screwed`] gives them.
pub(crate) fn continued_screw(
    surface: &Surface,
    d: Length,
    (fb, margins, ruled): (Extent2d, scx_surface::SideMargins, [bool; 2]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, scx_surface::SideMargins)>, OffsetSurfaceError> {
    scx_surface::continued_along_profile(surface, fb, (margins, ruled), d.mm(), budget, stop)
        .map_err(screw_refused)
}

/// A screw's refusal as this crate's own cause.
fn screw_refused(e: ScrewedError) -> OffsetSurfaceError {
    match e {
        ScrewedError::Stopped => OffsetSurfaceError::Stopped,
        e => OffsetSurfaceError::Surface(OffsetError::Screwed(e)),
    }
}

/// A revolution's refusal as this crate's own cause, or as it is.
fn refused(e: RevolvedError, d: f64) -> OffsetSurfaceError {
    from_revolved(e, d).unwrap_or(OffsetSurfaceError::Surface(OffsetError::Revolved(e)))
}

/// A screw sweep's offset as the screw of its offset generator, on the source's stations and
/// `uv` (`scx_surface::offset_screwed`, the pin's `ScrewOffsetSection`, row PF3907): a
/// procedural screw sweep as it is, a NURBS net where it reads as one (the gap between the net
/// and its screw left with the input); `None` for any other surface. With the offset, the
/// bound of its gap from the exact offset of the screw at the same `uv` (the generator's fit;
/// its sampled estimate under [`Proofs::Defer`]).
///
/// # Errors
///
/// [`OffsetSurfaceError::Surface`] with [`OffsetError::Screwed`]: a focal fold, regularity
/// not proved, the fit; the stop.
pub(crate) fn screwed(
    surface: &Surface,
    d: Length,
    (aim, proofs): (f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(SurfaceOffset, f64)>, OffsetSurfaceError> {
    match offset_screwed(surface, d.mm(), aim, proofs, budget, stop) {
        Ok(Some(o)) => Ok(Some((
            SurfaceOffset {
                deferred: o.deferred,
                ..SurfaceOffset::new(o.surface, UvMap::IDENTITY, Route::Screwed)
            },
            o.bound,
        ))),
        Ok(None) => Ok(None),
        Err(e) => Err(screw_refused(e)),
    }
}

/// A torus whose offset is a spindle: [`Offset`] of the torus itself over the face's box
/// ([`Surface::offset`] gives an analytic kind only its closed form), the fold check
/// deciding whether the face reaches the fold.
fn spindle(
    surface: &Surface,
    d: f64,
    over: Extent2d,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    let over = clamped(over, surface).ok_or(OffsetSurfaceError::NoBox)?;
    let made = Offset::new(surface.clone(), Length::from_mm(d), over, aim, budget, stop)
        .and_then(|o| Procedural::new(Definition::Offset(o)))
        .map_err(|e| from_surface(OffsetError::Definition(e), d))?;
    Ok(SurfaceOffset::new(
        Surface::Procedural(Arc::new(made)),
        UvMap::IDENTITY,
        Route::Defined,
    ))
}

/// `b` within the ends of `s`'s domain (a face's box is an enclosure of its pcurves, and may pass a
/// knot domain's end by a rounding); `None` where nothing is left. Along a period only such a
/// rounding is taken off ([`scx_surface::up_to_cut`]): a face across the cut keeps its box.
pub(crate) fn clamped(b: Extent2d, s: &Surface) -> Option<Extent2d> {
    let side = |e: Extent1d, p: ParamDomain| match p {
        ParamDomain::Bounded(k) => Extent1d::new(e.min().max(k.min()), e.max().min(k.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(e.min().max(from), e.max()),
        ParamDomain::AtMost { to, .. } => Extent1d::new(e.min(), e.max().min(to)),
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => Some(e),
    };
    let (b, domain) = (scx_surface::up_to_cut(s, b)?, s.domain());
    Some(Extent2d::from_intervals(
        side(b.x_interval(), domain.u)?,
        side(b.y_interval(), domain.v)?,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Sense;
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::{Cylinder, SideMargins};
    use scx_testkit::bodies::{ROUNDED_LATE, ROUNDED_SHORT, quarter_arcs, round_net};

    /// Row PF5863: where a revolution's meridian cannot be continued, for want of budget, for a
    /// stop or for a net refused, the face has no offset: it is never the fitted offset that is
    /// continued in its place.
    #[test]
    fn a_meridian_not_continued_is_refused() {
        let wall = Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
        let quarter = Extent2d::from_bounds(0.0, 0.0, 0.5 * core::f64::consts::PI, 10.0).unwrap();
        let n = Arc::new(wall.to_nurbs(&quarter).unwrap());
        let run = |budget: &mut Budget, stop: &Stop| {
            let over = (n.domain(), SideMargins::all(1.0));
            continued(
                &n,
                Length::from_mm(-1.0),
                (over.0, over.1, [false; 4]),
                budget,
                stop,
            )
        };
        let (_, rest, _) = run(&mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!((rest.v_min, rest.v_max), (0.0, 0.0));
        let r = run(&mut Budget::new(0), &Stop::new());
        let spent = OffsetSurfaceError::Surface(OffsetError::Revolved(RevolvedError::Exhausted));
        assert_eq!(r.unwrap_err(), spent);
        let stop = Stop::new();
        stop.set();
        let r = run(&mut Budget::unlimited(), &stop);
        assert_eq!(r.unwrap_err(), OffsetSurfaceError::Stopped);
        let net = RevolvedError::Net(scx_nurbs_surface::NurbsSurfaceError::BadNet(
            scx_nurbs_surface::NetCause::Size {
                len: 0,
                rows: 1,
                cols: 1,
            },
        ));
        assert_eq!(
            refused(net, -1.0),
            OffsetSurfaceError::Surface(OffsetError::Revolved(net))
        );
    }

    /// A box on a closed net is taken back to the last knot where it runs a rounding past it, and is
    /// kept up to there where the first knot and the period, rounded, end before it. At the first knot
    /// the same: what is before it by a rounding goes, and nothing after it, also where the last knot
    /// less the period rounds to a place past it.
    #[test]
    fn a_box_on_a_closed_net_keeps_its_last_spans() {
        let rows = [0.0, 1.0].map(|z| quarter_arcs(5.0, 0).map(|[x, y]| [x, y, z]));
        let [far, .., third, rounded, last] = ROUNDED_SHORT;
        let [first, after, next, ..] = ROUNDED_LATE;
        for axis in [ParamAxis::U, ParamAxis::V] {
            let over = |[from, to]: [f64; 2]| match axis {
                ParamAxis::U => Extent2d::from_bounds(from, 0.0, to, 1.0),
                ParamAxis::V => Extent2d::from_bounds(0.0, from, 1.0, to),
            };
            for (corners, given, kept) in [
                (ROUNDED_SHORT, [third, last], [third, last]),
                (ROUNDED_SHORT, [third, 1.5 * last], [third, last]),
                (ROUNDED_SHORT, [third, rounded], [third, rounded]),
                (ROUNDED_SHORT, [far, third], [far, third]),
                (ROUNDED_SHORT, [far - 0.5, third], [far, third]),
                (ROUNDED_LATE, [first, next], [first, next]),
                (ROUNDED_LATE, [1.5 * first, next], [first, next]),
                (ROUNDED_LATE, [after, next], [after, next]),
                (ROUNDED_LATE, [-9.0, next], [-9.0, next]),
            ] {
                let on = Surface::Nurbs(Arc::new(round_net(axis, corners, &rows).unwrap()));
                let got = clamped(over(given).unwrap(), &on);
                assert_eq!(got, over(kept), "{axis:?} {corners:?}: {given:?}");
            }
        }
    }

    /// A wall as thick as the radius a surface bends with every way at its tightest, 0.5 for `z = x^2 + y^2`,
    /// isn't read to fold by the rounding of that reading (2e-8 there); one a little thicker is.
    #[test]
    fn a_wall_as_thick_as_the_least_bend_is_not_read_to_fold() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let c = [1.0, -1.0, 1.0];
        let at = |i: usize| i as f64 - 1.0;
        let points = (0..9)
            .map(|n| [at(n / 3), at(n % 3), c[n / 3] + c[n % 3]])
            .collect();
        let net = NurbsSurface::new(k(), k(), Net::new(3, 3, points).unwrap(), None).unwrap();
        let (s, whole) = (
            Surface::from(net),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        );
        let folds = |d: f64| {
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let region = &WholeBox;
            read_to_fold(&s, Length::from_mm(d), (whole, region), budget, &stop).unwrap()
        };
        assert!(!folds(0.5));
        assert!(folds(0.5 + 1e-5));
        assert!(!folds(-0.5 - 1e-5));
    }
}
