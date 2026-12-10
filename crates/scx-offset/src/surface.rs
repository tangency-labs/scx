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
use scx_num::cert::Basis;
use scx_num::domain::{Clamp, ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::blend::{NetError, NetFit, OffsetBlendError, StationCache};
use scx_surface::{
    BlendSurface, Collapse, Cone, Definition, FaceRegion, Offset, OffsetError, Procedural,
    ProceduralError, RevolvedError, Surface, UvMap, WholeBox, offset_revolved,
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
        (aim, Proofs::Prove),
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

/// What a cone face's offset assumes of the face's edges (research 80 `OF10`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Apex {
    /// The face's own region is carried along the normals: a face whose least radius goes
    /// past the new apex is refused ([`Part::Apex`]).
    Carried,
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
    (aim, proofs): (f64, Proofs),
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
                && let Some(made) = identity(surface, b, dd, aim, budget, stop)?
            {
                return Ok(made);
            }
            defined(surface, d, (over(), regular), (aim, proofs), budget, stop)
        }
        _ => defined(surface, d, (over(), regular), (aim, proofs), budget, stop),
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
        OffsetError::Revolved(e) => {
            from_revolved(e, d).unwrap_or(OffsetSurfaceError::Surface(OffsetError::Revolved(e)))
        }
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
    if apex == Apex::Carried && moved < 0.0 && least > 0.0 {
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

/// A blend face's offset as a blend (80 `OF1`), or `None` where the identity does not hold
/// here and the face takes [`Definition::Offset`](scx_surface::Definition::Offset): a
/// placement that is not rigid, a support that is not analytic (its offset would be a fit
/// over its whole box, where the face's own definition is one fit over the face), a section
/// or size with no identity, a support whose offset collapses or moves a rail it cannot map,
/// a face past its section's feet ([`BlendSurface::across`]), or a net that cannot be built
/// again.
fn identity(
    face: &Surface,
    b: &BlendSurface,
    d: f64,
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
    if !analytic(first.surface()) || !analytic(second.surface()) {
        return Ok(None);
    }
    // Which way the face's normal points against the round's: the round's is `s0 (c - p) /
    // r` (support 0's at its foot), read once at the middle of the face's run.
    let t = net.along().mid();
    let mut cache = StationCache::new();
    let Ok(station) = blend.station_in(t, &mut cache) else {
        return Ok(None);
    };
    let [fu, fv] = b.flip();
    // the net's `u` at the spine parameter (a revolution net's is the arcs map's)
    let u = net.leader().u(t);
    let uv = Point2::new(if fu { -u } else { u }, if fv { -0.5 } else { 0.5 });
    let Some(n) = face.normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let towards = b.place().apply(station.centre()) - face.point(uv);
    let cos = Vec3::from(n).dot(towards) / station.radius();
    if cos.is_nan() || cos.abs() <= CLEAR {
        return Ok(None);
    }
    // `d` along the face's normal is `sigma d` along the round's.
    let sigma = cos.signum() * first.side().sign();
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

const fn analytic(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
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
    (aim, proofs): (f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceOffset, OffsetSurfaceError> {
    // A procedural revolution's route is decided by its kind: [`Surface::offset`] makes it
    // the revolution of its offset meridian, over the whole surface (no box needed).
    if surface.offsets_as_revolution() {
        // `over` is not read on this route: the domain stands in for it.
        let whole = surface.domain().working(Clamp::Sample, Clamp::Sample);
        let (made, map) = surface
            .offset(d, whole, aim, budget, stop)
            .map_err(|e| from_surface(e, d.mm()))?;
        return Ok(SurfaceOffset::new(made, map, Route::Revolved));
    }
    let over = over
        .and_then(|b| clamped(b, &surface.domain()))
        .ok_or(OffsetSurfaceError::NoBox)?;
    // The route is decided before any fit, never retried: a net read as a revolution takes
    // the revolution of its offset meridian, whose normal at a pole is the meridian's (where
    // the net has none of its own, or only rounding's), over the whole domain on the same uv.
    // Every other net takes the definition, and where that finds no normal (a pole of a net
    // that is no revolution) it is refused by name.
    // The public offset holds no record for the fit's distance from the exact offset: only
    // the join's caller reads it ([`crate::meets::meet_surface`], row PF2849).
    if let Some((made, _)) = revolved(surface, d, (aim, Proofs::Prove), budget, stop)? {
        return Ok(made);
    }
    let (regular, region) = regular
        .and_then(|r| Some((clamped(r.over, &surface.domain())?, r.region)))
        .unwrap_or((over, &WholeBox));
    let (made, map) = surface
        .offset_regular_on(d, [over, regular], region, (aim, proofs), budget, stop)
        .map_err(|e| from_surface(e, d.mm()))?;
    Ok(SurfaceOffset::new(made, map, Route::Defined))
}

/// A revolution's offset as its offset meridian's revolution, whose normal at a pole is the
/// meridian's (research 74 §104, `CO22`); `None` where `surface` is no revolution this offsets.
/// Under [`Proofs::Defer`] the meridian's fit is deferred ([`SurfaceOffset::deferred`], row
/// PF2826); every check before it is proved in both modes. With the offset, the bound of its
/// gap from the exact offset at the same `uv` ([`scx_surface::RevolvedOffset::bound`]: the
/// meridian's fit, its cut gap, and a net's off-plane and slack; the fit's part its sampled
/// estimate under Defer).
pub(crate) fn revolved(
    surface: &Surface,
    d: Length,
    (aim, proofs): (f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(SurfaceOffset, f64)>, OffsetSurfaceError> {
    match offset_revolved(surface, d.mm(), aim, proofs, budget, stop) {
        Ok(Some(o)) => Ok(Some((
            SurfaceOffset {
                deferred: o.deferred,
                ..SurfaceOffset::new(o.surface, UvMap::IDENTITY, Route::Revolved)
            },
            o.bound,
        ))),
        Err(e) => from_revolved(e, d.mm()).map_or(Ok(None), Err),
        Ok(None) => Ok(None),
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
    let over = clamped(over, &surface.domain()).ok_or(OffsetSurfaceError::NoBox)?;
    let made = Offset::new(surface.clone(), Length::from_mm(d), over, aim, budget, stop)
        .and_then(|o| Procedural::new(Definition::Offset(o)))
        .map_err(|e| from_surface(OffsetError::Definition(e), d))?;
    Ok(SurfaceOffset::new(
        Surface::Procedural(Arc::new(made)),
        UvMap::IDENTITY,
        Route::Defined,
    ))
}

/// `b` within the domain's ends (a face's box is an enclosure of its pcurves, and may pass a
/// knot domain's end by a rounding); `None` where nothing is left. Along a period only such a
/// rounding is taken off: a face across the cut keeps its box.
pub(crate) fn clamped(b: Extent2d, domain: &UvDomain) -> Option<Extent2d> {
    let side = |e: Extent1d, p: &ParamDomain| match *p {
        ParamDomain::Bounded(k) => Extent1d::new(e.min().max(k.min()), e.max().min(k.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(e.min().max(from), e.max()),
        ParamDomain::AtMost { to, .. } => Extent1d::new(e.min(), e.max().min(to)),
        ParamDomain::Periodic { .. } => {
            let (lo, hi) = p.up_to_cut(e.min(), e.max());
            Extent1d::new(lo, hi)
        }
        ParamDomain::Unbounded => Some(e),
    };
    Some(Extent2d::from_intervals(
        side(b.x_interval(), &domain.u)?,
        side(b.y_interval(), &domain.v)?,
    ))
}
