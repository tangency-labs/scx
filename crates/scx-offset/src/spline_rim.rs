// Written for solidcorex. Apache-2.0.
//! The edges of a thickened sheet's spline faces (research 88 rows `PF655`, `PF509`): an
//! edge's image on a face whose offset has no closed form, and the wall on such a rim.
//!
//! - **The face is its offset's net**, as `crate::meets` puts a moved NURBS face on it: the
//!   certified net within the resolution's approximation tolerance, on the source's own uv.
//! - **An edge on an iso line** of the face has the net's iso curve there as its image,
//!   exactly on the face and at the edge's own parameter ([`Iso::image`]). This is the pin's
//!   `seam_iso_curve` for a seam, and its ruled wall's far side for a rim. Both edges of a
//!   pair at one parameter are a normal apart, so every use's pcurve on the offset face is
//!   the source's, unchanged.
//! - **An edge off the iso lines** has `t -> N(p(t))` as its image, the net at the edge's
//!   pcurve on the edge's own parameter: exact where the pcurve is a line on a polynomial net,
//!   else a certified fit ([`image`], row `PF718`), its use's pcurve again the source's.
//! - **The wall** is the surface the normals sweep along the rim: a plane where the rim and
//!   the normals lie in one ([`plane`]), else ruled between the rim's two images, which are
//!   at one parameter ([`ruled`]; the pin's `create_edge_edge_blend`). A circle or an ellipse
//!   on a face whose offset is a net (a patch trimmed round, row `PF12208`) has its angle as
//!   that parameter: its image runs on it, and its own side is fitted on it
//!   ([`on_own_parameter`]), as a rational form runs on another.

use std::sync::Arc;

use scx_brep::{Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, Use, UseGeom};
use scx_curve::nurbs_form::FormMap;
use scx_curve::{AngleAxis, AngleLine2, Curve, Curve2, Line2};
use scx_local::LocalError;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::deviation::distance_by_weight;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::no_width::partial_bounds_continued;
use scx_surface::{Definition, Plane, Surface};

use crate::error::{OffsetError, halt_of_definition};
use crate::net::{OffsetNetError, certified_offset_net};

mod image;

use image::image_on;
pub(crate) use image::{Fitted, Why, also_holds, image};

/// Whether a face on `s` is offset onto a net (module docs): a NURBS surface, or a
/// procedural one that is not a blend of two tangent supports (whose offset is a blend).
pub(crate) fn is_spline(s: &Surface) -> bool {
    match s {
        Surface::Nurbs(_) => true,
        Surface::Procedural(p) => {
            !matches!(p.definition(), Definition::Blend(b) if b.base().blend().two_sided())
        }
        _ => false,
    }
}

/// The certified net of the offset `s`, within `aim` as it stands; `None` where it has none.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], the refit's.
pub(crate) fn net_of(
    s: &Surface,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, OffsetError> {
    match certified_offset_net(s, aim, budget, stop) {
        Ok(net) => Ok(net.map(|n| n.net)),
        Err(OffsetNetError::Refit(e)) => halt_of_definition(&e).map_or(Ok(None), Err),
        Err(_) => Ok(None),
    }
}

/// An edge's place on its face: the iso line at `at` of `axis`, the other parameter being
/// `from + rate t` at the edge's `t`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Iso {
    axis: ParamAxis,
    at: f64,
    from: f64,
    rate: f64,
}

impl Iso {
    /// The iso line `geom` runs along, if it is one at an affine parameter.
    fn of(geom: &UseGeom) -> Option<Self> {
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            ..
        } = geom
        else {
            return None;
        };
        let (o, d) = (l.origin(), l.direction());
        let (axis, at, from, rate) = if d.x == 0.0 {
            (ParamAxis::U, o.x, o.y, d.y)
        } else if d.y == 0.0 {
            (ParamAxis::V, o.y, o.x, d.x)
        } else {
            return None;
        };
        Some(Self {
            axis,
            at,
            from,
            rate,
        })
    }

    /// The edge's uv at `t`.
    pub(crate) fn uv(&self, t: f64) -> Point2 {
        let along = self.from + self.rate * t;
        match self.axis {
            ParamAxis::U => Point2::new(self.at, along),
            ParamAxis::V => Point2::new(along, self.at),
        }
    }

    /// The iso curve of `net` here, on the edge's own parameter over `interval`.
    pub(crate) fn image(&self, net: &NurbsSurface<3>, interval: Extent1d) -> Option<Curve> {
        let iso = net.iso(self.axis, self.at).ok()?;
        // `c(from + rate t)`: a curve run backwards is first negated, exactly.
        let (iso, from, rate) = if self.rate < 0.0 {
            (iso.reversed(), -self.from, -self.rate)
        } else {
            (iso, self.from, self.rate)
        };
        let iso = if from == 0.0 && rate == 1.0 {
            iso
        } else {
            let ends = [interval.min(), interval.max()];
            let near = 8.0 * f64::EPSILON * (ends[0].abs().max(ends[1].abs()) + from.abs() / rate);
            let knots = iso
                .knots()
                .iter()
                .map(|k| {
                    let t = (k - from) / rate;
                    // The map's rounding must not leave the interval's end off the domain.
                    ends.into_iter()
                        .find(|e| (e - t).abs() <= near)
                        .unwrap_or(t)
                })
                .collect();
            NurbsCurve::new(
                KnotVector::new(iso.degree(), knots).ok()?,
                iso.points().to_vec(),
                iso.weights().map(<[f64]>::to_vec),
            )
            .ok()?
        };
        let d = iso.domain();
        (d.min() <= interval.min() && interval.max() <= d.max())
            .then(|| Curve::Nurbs(Arc::new(iso)))
    }
}

/// An edge's place on its spline face: an iso line, or any pcurve on the edge's parameter.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Place {
    /// On an iso line at an affine parameter.
    Iso(Iso),
    /// Along this pcurve, on the edge's own parameter (row `PF718`).
    Pcurve(Curve2),
}

impl Place {
    /// The place `geom` gives: its iso line where it is one, else its pcurve.
    fn of(geom: &UseGeom) -> Option<Self> {
        if let Some(iso) = Iso::of(geom) {
            return Some(Self::Iso(iso));
        }
        match geom {
            UseGeom::Pcurve { curve, .. } => Some(Self::Pcurve(curve.clone())),
            UseGeom::Point(_) => None,
        }
    }

    /// The edge's uv at `t`.
    pub(crate) fn uv(&self, t: f64) -> Point2 {
        match self {
            Self::Iso(iso) => iso.uv(t),
            Self::Pcurve(c) => c.point(t),
        }
    }

    /// The edge's image on `net` over `interval`: the net's iso curve, exact, or `N(p(t))`
    /// ([`image`]), within `aim` of the net and its gap recorded where it is fitted; `None`
    /// where it has none.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], the fit's.
    pub(crate) fn image(
        &self,
        net: &Arc<NurbsSurface<3>>,
        interval: Extent1d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Fitted>, OffsetError> {
        let on = Surface::Nurbs(Arc::clone(net));
        self.image_on((net, &on), interval, aim, budget, stop)
    }

    /// [`Self::image`] on `surface`, whose exact form in the same uv `net` is.
    fn image_on(
        &self,
        (net, surface): (&Arc<NurbsSurface<3>>, &Surface),
        interval: Extent1d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Fitted>, OffsetError> {
        let pcurve = match self {
            Self::Iso(iso) => {
                let exact = iso.image(net, interval);
                return Ok(exact.map(|curve| Fitted { curve, bound: None }));
            }
            Self::Pcurve(p) => p,
        };
        match image_on((net, surface), pcurve, interval, aim, budget, stop) {
            Ok(fit) => Ok(Some(fit)),
            Err(Why::Spent(e)) => Err(e),
            Err(_) => Ok(None),
        }
    }

    /// Whether the place is an iso line.
    pub(crate) const fn is_iso(&self) -> bool {
        matches!(self, Self::Iso(_))
    }
}

/// An edge carried with its faces: its new shape, and its record: that of the image made anew
/// ([`kept_image`]), its own where the image is in closed form.
pub(crate) struct CarriedEdge {
    pub(crate) shape: EdgeShape,
    pub(crate) held: Option<Arc<Recorded>>,
}

impl CarriedEdge {
    /// Writes the edge into its record.
    pub(crate) fn put(self, rec: &mut EdgeGeom) {
        rec.shape = self.shape;
        rec.accuracy = self.held;
    }
}

/// How near its extremes a pcurve's box is searched for the net it runs on ([`kept_image`]), in `uv`.
const REACH: f64 = 1e-9;

/// One use of an edge that keeps its place on its face's new surface ([`kept_image`]): that surface, and
/// the edge's pcurve on it.
pub(crate) type Kept<'a> = (&'a Surface, Curve2);

/// Whether the two are one surface: equal analytic ones, or one net held twice.
fn same(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(a), Surface::Nurbs(b)) => Arc::ptr_eq(a, b),
        _ => a.is_analytic() && a == b,
    }
}

/// How far to one side of an iso line the net it is read on reaches ([`net_about`]), in `uv`: within half of
/// every analytic surface's range, so that one of the two sides is on the surface.
const BESIDE: f64 = 0.125;

/// The net of the analytic `s` over `on`. A box of one value along a direction, an iso line's, has no net
/// ([`Surface::to_nurbs`]): it is widened by [`BESIDE`] to the side that is on the surface, the line staying an
/// edge of the net.
fn net_about(s: &Surface, on: &Extent2d) -> Option<NurbsSurface<3>> {
    let wide = |e: Extent1d, by: f64| {
        let at = e.min();
        if at < e.max() {
            return Some(e);
        }
        Extent1d::new(at.min(at + by), at.max(at + by))
    };
    [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
        .into_iter()
        .find_map(|(u, v)| {
            let (x, y) = (
                wide(on.x_interval(), u * BESIDE)?,
                wide(on.y_interval(), v * BESIDE)?,
            );
            s.to_nurbs(&Extent2d::from_bounds(x.min(), y.min(), x.max(), y.max())?)
                .ok()
        })
}

/// The control points a comparison of `pcurve` with another reads, at least one.
fn points_of(pcurve: &Curve2) -> u64 {
    let points = match pcurve {
        Curve2::Nurbs(n) => n.points().len(),
        Curve2::OnChart(on) => match on.curve() {
            Curve::Nurbs(n) => n.points().len(),
            _ => 1,
        },
        _ => 1,
    };
    points as u64
}

/// The image over `over` of an edge between faces that keep their parameters: that of its first use on that
/// face's net, or its exact net ([`Place::image`]) within `aim` of the surface itself, proved within `zone` on
/// the surface of every other use ([`also_holds`]): two nets are each only within their own fits of one surface.
/// A use on the same pcurve and the same surface as the first is the one proved already. `None` where it
/// has none, or where two uses part by more.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn kept_image(
    uses: &[Kept<'_>],
    over: Extent1d,
    (aim, zone): (f64, f64),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Fitted>, OffsetError> {
    let Some((&(surface, ref pcurve), others)) = uses.split_first() else {
        return Ok(None);
    };
    let net = match surface {
        Surface::Nurbs(net) => Arc::clone(net),
        s if s.is_analytic() => {
            // The net runs on past its ends on the surface, so that much short of the extremes is no matter.
            let on = match pcurve.extent_over_within(over.min(), over.max(), REACH, budget, stop) {
                Ok(on) => on,
                Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
            };
            let Some(net) = on.and_then(|on| net_about(s, &on)) else {
                return Ok(None);
            };
            Arc::new(net)
        }
        _ => return Ok(None),
    };
    let geom = UseGeom::Pcurve {
        curve: pcurve.clone(),
        interval: over,
    };
    let Some(place) = Place::of(&geom) else {
        return Ok(None);
    };
    let Some(mut made) = place.image_on((&net, surface), over, aim, budget, stop)? else {
        return Ok(None);
    };
    let proved = made.bound.as_ref().map(|b| b.acc.length().mm());
    let (first, along) = (surface, pcurve);
    for (surface, pcurve) in others {
        if same(first, surface) && proved.is_some_and(|b| b <= zone) {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let paid = budget.charge(points_of(pcurve));
            paid.map_err(|_| OffsetError::Exhausted)?;
            if pcurve == along {
                continue;
            }
        }
        let on = (*surface, pcurve, &made.curve);
        let Some(held) = also_holds(made.bound.as_ref(), on, over, zone, budget, stop)? else {
            return Ok(None);
        };
        made.bound = Some(held);
    }
    Ok(Some(made))
}

/// How the image of an edge of a sheet is made.
pub(crate) enum Image {
    /// In closed form on this face, which is not a spline.
    Closed(FaceId),
    /// On this face's net at this place.
    Net(FaceId, Place),
}

/// The image of `e`, an edge with a use on a spline face, read off its recorded uses;
/// `Ok(None)` for an edge with none, and `Err(())` where it has no image here: an edge with no
/// pcurve, or one of two faces recorded, or with a pcurve recorded, with a gap past the
/// resolution's `zone`. A rim of a NURBS face may have a gap short of [`MAX_ACCURACY_RATIO`] zones,
/// where the full check calls an edge too wide, if it ends at its vertices ([`ends_met`]): its image
/// is made on the offset's net from its pcurve. Where the solid has the sheet's own edge, `wall` thick
/// from it, that keeps its curve and its gap, and the gap must leave a zone or more of `wall`: a curve
/// farther off the sheet may lie within a zone of the other side's, or past it. An
/// edge shared with any analytic face, plane or curved, takes the spline's net image.
pub(crate) fn image_of(e: Edge<'_>, zone: Length, wall: Option<f64>) -> Result<Option<Image>, ()> {
    let mut spline = None;
    let mut iso = None;
    let mut other = None;
    let mut uses = e.uses();
    let rim = match (uses.next(), uses.next()) {
        (Some(u), None) => matches!(u.face().surface(), Surface::Nurbs(_)) && ends_met(e, u, zone),
        _ => false,
    };
    let holds = |gap: f64| {
        gap < zone.mm() * MAX_ACCURACY_RATIO && wall.is_none_or(|wall| gap + zone.mm() <= wall)
    };
    let past = |r: Option<&Recorded>| {
        r.is_some_and(|r| {
            let gap = r.acc.length();
            gap > zone && !(rim && holds(gap.mm()))
        })
    };
    let mut gap = past(e.accuracy());
    for u in e.uses() {
        let face = u.face();
        gap |= past(u.bound());
        if is_spline(face.surface()) {
            spline = Some(());
            // An iso line on any use is taken over a pcurve off them.
            let better = match &iso {
                None => true,
                Some(Image::Net(_, held)) => !held.is_iso(),
                Some(Image::Closed(_)) => false,
            };
            if better
                && let Some(p) = Place::of(u.geom())
                && (iso.is_none() || p.is_iso())
            {
                iso = Some(Image::Net(face.id(), p));
            }
        } else {
            other = Some(face);
        }
    }
    if spline.is_none() {
        return Ok(None);
    }
    if gap {
        return Err(());
    }
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        return Ok(None);
    };
    match other {
        Some(f) if matches!(curve, Curve::Line(_) | Curve::Circle(_)) => {
            Ok(Some(Image::Closed(f.id())))
        }
        // on a curved analytic face too (a net bend read as its cylinder beside a spline
        // wall, row `PF5878`): the spline's net carries it
        _ => iso.map(Some).ok_or(()),
    }
}

/// Whether the curve of `e` and its pcurve in the use `u` both end within `zone` of its vertices. The
/// walls on two rims share the edge over the vertex between them: a wall ruled from the one to the
/// offset of the other would be off that edge where either ends off it.
fn ends_met(e: Edge<'_>, u: Use<'_>, zone: Length) -> bool {
    let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: on, .. }) =
        (e.shape(), u.geom())
    else {
        return true;
    };
    let face = u.face().surface();
    [(e.start(), interval.min()), (e.end(), interval.max())]
        .into_iter()
        .all(|(v, t)| {
            let near = |p: Point3| v.point().distance(p) <= zone.mm();
            near(curve.point(t)) && near(face.point(on.point(t)))
        })
}

/// What the pcurve of a loose rim may reach on its NURBS face: a rim recorded farther off it than the
/// resolution, whose pcurve the sheet's own record lets run past the net's domain.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Reach {
    pub(crate) face: FaceId,
    /// A box round the whole pcurve; `None` where there is none.
    uv: Option<Extent2d>,
}

/// The [`Reach`] of `e`. `None` for an edge that is no loose rim of a NURBS face, or whose pcurve is used
/// on its own knots alone and held within the domain by its control points.
///
/// # Errors
///
/// What the search of the pcurve's box ended on: the stop and the budget as themselves, a fault as one.
pub(crate) fn reach_of(
    e: Edge<'_>,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reach>, OffsetError> {
    let mut uses = e.uses();
    let (Some(u), None) = (uses.next(), uses.next()) else {
        return Ok(None);
    };
    let past = |r: Option<&Recorded>| r.is_some_and(|r| r.acc.length() > zone);
    let (Surface::Nurbs(net), UseGeom::Pcurve { curve, interval }) = (u.face().surface(), u.geom())
    else {
        return Ok(None);
    };
    if !(past(e.accuracy()) || past(u.bound())) {
        return Ok(None);
    }
    let d = net.domain();
    if let Curve2::Nurbs(c) = curve {
        pay((c.points().len() as u64).div_ceil(16), budget, stop)?;
        let within = |p: &[f64; 2]| d.contains_point(Point2::new(p[0], p[1]), 0.0);
        // the points hold the curve on its own knots only, and a use may run on past them
        let knots = c.domain();
        let on_them = knots.min() <= interval.min() && interval.max() <= knots.max();
        if on_them && c.weights().is_none() && c.points().iter().all(within) {
            return Ok(None);
        }
    }
    // the search gives points of the curve, so its box may fall short by its tolerance
    let tol = 1e-12 * (d.x_max() - d.x_min()).max(d.y_max() - d.y_min());
    let (lo, hi) = (interval.min(), interval.max());
    let uv = curve
        .extent_over_within(lo, hi, tol, budget, stop)
        .map_err(|e| OffsetError::of_read(LocalError::from(e)))?
        .and_then(|b| {
            Extent2d::from_bounds(
                b.x_min() - tol,
                b.y_min() - tol,
                b.x_max() + tol,
                b.y_max() + tol,
            )
        });
    Ok(Some(Reach {
        face: u.face().id(),
        uv,
    }))
}

impl Reach {
    /// Whether every point the pcurve may reach past the domain of `surface`, its face's offset, is shown
    /// within `zone` of the offset at the nearest point of the domain. The offset's edge keeps the pcurve and
    /// has no record of a gap, so the layer's finish holds it to that; it does by each direction's run
    /// past the domain times the speed there, which is what is bounded here, over all of the strip past
    /// each side.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], before the bounds are read.
    pub(crate) fn held_on(
        &self,
        surface: &Surface,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let Some(uv) = self.uv else {
            return Ok(false);
        };
        let domain = surface.domain();
        let ends = |d: &ParamDomain| match *d {
            ParamDomain::Bounded(e) => [e.min(), e.max()],
            ParamDomain::AtLeast { from, .. } => [from, f64::INFINITY],
            ParamDomain::AtMost { to, .. } => [f64::NEG_INFINITY, to],
            _ => [f64::NEG_INFINITY, f64::INFINITY],
        };
        let ([u0, u1], [v0, v1]) = (ends(&domain.u), ends(&domain.v));
        let past_u = [u0 - uv.x_min(), uv.x_max() - u1].map(|e| e.max(0.0));
        let past_v = [v0 - uv.y_min(), uv.y_max() - v1].map(|e| e.max(0.0));
        let off = past_u[0].max(past_u[1]) + past_v[0].max(past_v[1]);
        if off == 0.0 {
            return Ok(true);
        }
        let Surface::Nurbs(net) = surface else {
            return Ok(false);
        };
        // each strip over all the pcurve may reach of the other direction, the domain's nearest
        // points included; round a closed direction, over all of it
        let d = net.domain();
        let over = |axis, lo: f64, hi: f64, [a, b]: [f64; 2]| {
            if net.period(axis).is_some() {
                [a, b]
            } else {
                [lo.min(lo.clamp(a, b)), hi.max(hi.clamp(a, b))]
            }
        };
        let us = over(ParamAxis::U, uv.x_min(), uv.x_max(), [d.x_min(), d.x_max()]);
        let vs = over(ParamAxis::V, uv.y_min(), uv.y_max(), [d.y_min(), d.y_max()]);
        let strips = [
            (past_u[0] > 0.0).then_some([[us[0], u0], vs]),
            (past_u[1] > 0.0).then_some([[u1, us[1]], vs]),
            (past_v[0] > 0.0).then_some([us, [vs[0], v0]]),
            (past_v[1] > 0.0).then_some([us, [v1, vs[1]]]),
        ];
        let mut speed: f64 = 0.0;
        for [[a, b], [c, e]] in strips.into_iter().flatten() {
            pay(net.points().points().len() as u64, budget, stop)?;
            let Some(([su, sv], _)) = Extent2d::from_bounds(a, c, b, e)
                .and_then(|strip| partial_bounds_continued(net, &strip))
            else {
                return Ok(false);
            };
            speed = speed.max(su).max(sv);
        }
        // a hair under the zone: the finish works out the same product in plain numbers
        Ok((Ivl::from(off) * Ivl::from(speed)).hi <= zone * (1.0 - 1e-9))
    }
}

/// Charges `units`, after asking for a stop.
fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    if stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    budget.charge(units).map_err(|_| OffsetError::Exhausted)
}

/// The parameter of its spline faces' one surface that `e` closes: `e` is used on two iso
/// lines of it. A joint's pcurve may be a line as a NURBS curve, whose control points are
/// then all on the iso line.
pub(crate) fn closes(e: Edge<'_>) -> Option<ParamAxis> {
    let mut lines = e.uses().filter_map(|u| iso_line(u.geom()));
    let ((axis, a), (other, b)) = (lines.next()?, lines.next()?);
    (axis == other && a != b).then_some(axis)
}

/// The iso line `geom` runs on, exactly: the parameter it holds and its value.
fn iso_line(geom: &UseGeom) -> Option<(ParamAxis, f64)> {
    if let Some(iso) = Iso::of(geom) {
        return Some((iso.axis, iso.at));
    }
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(c),
        ..
    } = geom
    else {
        return None;
    };
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        let mut held = c.points().iter().map(|&[u, v]| match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        });
        let at = held.next()?;
        held.all(|x| x == at).then_some((axis, at))
    })
}

/// The unit tangent of `curve` at `t`.
fn tangent(curve: &Curve, t: f64) -> Option<Vec3> {
    let d = *curve.jet::<1>(t, Approach::Above).d.first()?;
    Vec3::from(d.to_array())
        .normalized()
        .map(scx_num::vector3d::UnitVec3::as_vec)
}

/// The greatest distance of `curve` from `plane`: of its control points for a NURBS curve,
/// else of five points (a line or conic through them is in the plane).
pub(crate) fn off_plane(curve: &Curve, interval: Extent1d, plane: &Plane) -> f64 {
    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let off = |p: Point3| (p - o).dot(n).abs();
    match curve {
        Curve::Nurbs(c) => c
            .points()
            .iter()
            .map(|&p| off(Point3::from(p)))
            .fold(0.0, f64::max),
        _ => (0..5)
            .map(|k| off(curve.point(interval.min() + interval.length() * f64::from(k) / 4.0)))
            .fold(0.0, f64::max),
    }
}

/// The plane of a rim `curve` through `from` and of the up directions `ups` at `ts`, its
/// front away from the material when the rim runs by `sign`; `None` where they are in none.
/// `same` is the greatest difference of two unit vectors taken as one.
pub(crate) fn plane(
    curve: &Curve,
    interval: Extent1d,
    from: Point3,
    sign: f64,
    at: impl Iterator<Item = (f64, Vec3)>,
    same: f64,
) -> Option<Plane> {
    let mut normal: Option<(Vec3, Vec3)> = None;
    for (t, up) in at {
        let d = tangent(curve, t)? * sign;
        let n = d.cross(up).normalized()?.as_vec();
        match normal {
            Some((first, _)) if (first - n).length() > same => return None,
            Some(_) => {}
            None => normal = Some((n, d)),
        }
    }
    let (n, d) = normal?;
    let plane = Plane::new(Frame::new(from, n, d)?);
    let size = from.max_dimension().max(1.0);
    (off_plane(curve, interval, &plane) <= same * size).then_some(plane)
}

/// Whether a ruled wall can stand on a rim `curve`: a line, a NURBS curve whose weights are
/// normal numbers as parts of the first ([`from_one`]; the wall's two sides are brought to the same
/// weights at their ends, [`level`]), or an
/// ellipse or a circle, by its exact form ([`Curve::nurbs_form`]: a plane's tilted section of a
/// cylinder, row `PF5880`) or a fit on its angle ([`on_own_parameter`]: a net's round rim, row
/// `PF12208`).
pub(crate) fn rules(curve: &Curve, interval: Extent1d) -> bool {
    match curve {
        Curve::Line(_) | Curve::Ellipse(_) | Curve::Circle(_) => true,
        Curve::Nurbs(c) => !c.is_rational() || side(curve, interval).is_some(),
        _ => false,
    }
}

/// A side of a ruled wall: `curve` over an interval as a NURBS curve, its first weight 1, and
/// the map from the curve's parameter to the form's (the same parameter but for an ellipse or a
/// circle, whose form runs on its angle's quarter-arc parameter), and how far the form is from
/// the curve where it is a fit ([`on_own_parameter`]).
struct Side {
    nurbs: NurbsCurve<3>,
    map: FormMap,
    bound: Option<Arc<Recorded>>,
}

/// `curve` over `interval` as a ruled wall's side ([`Side`]); `None` where it has no form, or where a
/// spline's numbers are not [`normal`]: as given, cut to `interval`, or scaled ([`from_one`]). They are
/// asked as given too, since scaling writes lost digits out as if they were whole.
fn side(curve: &Curve, interval: Extent1d) -> Option<Side> {
    let (a, b) = (interval.min(), interval.max());
    let same = |nurbs| {
        Some(Side {
            nurbs,
            map: FormMap::Same,
            bound: None,
        })
    };
    match curve {
        Curve::Line(_) => same(
            NurbsCurve::new(
                KnotVector::new(1, vec![a, a, b, b]).ok()?,
                vec![curve.point(a).to_array(), curve.point(b).to_array()],
                None,
            )
            .ok()?,
        ),
        Curve::Nurbs(c) => {
            if !normal(c) {
                return None;
            }
            // with the direct factors: beside a heavy weight the cut a few roundings from a knot
            // lost its share of the point (2.9 mm at weights 1, 2^52, 1)
            same(from_one(c.trimmed_direct(interval).ok()?.clamped().ok()?)?)
        }
        Curve::Ellipse(_) | Curve::Circle(_) => {
            let form = curve.nurbs_form(interval).ok()?;
            Some(Side {
                nurbs: from_one(Arc::unwrap_or_clone(form.curve))?,
                map: form.map,
                bound: None,
            })
        }
        _ => None,
    }
}

/// `curve` over `interval` as a ruled wall's side on its own parameter, a fit `within` of it at
/// every parameter, its distance recorded; `None` where the fit is not proved so. Errors:
/// [`image::own`]'s.
fn on_own_parameter(
    curve: &Curve,
    interval: Extent1d,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Side>, OffsetError> {
    let fitted = image::own(curve, interval, within, budget, stop)?;
    Ok(fitted.map(|(nurbs, bound)| Side {
        nurbs,
        map: FormMap::Same,
        bound: Some(bound),
    }))
}

/// `c` with its weights scaled to make the first of them 1: the same curve at every parameter.
/// `None` where `c` is not [`normal`], or the scaled curve is not: weights that part by more than about
/// `1e308`. `c` is asked first: the scaled points are made from its points, not its weighted points, so a
/// curve of weights near `1e-320` comes out normal and off the curve that was given.
fn from_one(c: NurbsCurve<3>) -> Option<NurbsCurve<3>> {
    let Some(w) = c.weights() else {
        return Some(c);
    };
    if !normal(&c) {
        return None;
    }
    let first = *w.first()?;
    let w = w.iter().map(|x| x / first).collect();
    let c = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), Some(w)).ok()?;
    normal(&c).then_some(c)
}

/// Whether the weights of `c` and the coordinates of its weighted points are normal numbers, or 0
/// for a coordinate that is 0. A number below that range has lost digits, and the point it is
/// divided back to is off by more than a rounding.
fn normal(c: &NurbsCurve<3>) -> bool {
    let (Some(w), Some(weighted)) = (c.weights(), c.weighted_points()) else {
        return true;
    };
    let whole = |(p, q): (&f64, &f64)| q.is_normal() || (*p == 0.0 && *q == 0.0);
    w.iter().all(|w| w.is_normal())
        && (c.points().iter().zip(weighted)).all(|(p, q)| p.iter().zip(q).all(whole))
}

/// Whether two end weights are one but for the few roundings that scaling them took.
fn alike(a: f64, b: f64) -> bool {
    (a - b).abs() <= 8.0 * f64::EPSILON * a
}

/// The weight at the end of `c`, whose first is 1 ([`from_one`]).
fn last_weight(c: &NurbsCurve<3>) -> Option<f64> {
    c.weights().map_or(Some(1.0), |w| w.last().copied())
}

/// The two sides of a wall with one weight at their ends, so that the wall runs from one to the
/// other at even speed along its up edges; `None` where it is not made (below).
///
/// A rim and its image under an affine map have the same weights, whatever they are, and stay as
/// they are. A fitted image has none, and beside it a rim whose end weights differ is brought to
/// its side's: the weights and the weighted points of one side times a linear function, 1 at the
/// start and the quotient of the two end weights at the end. That moves no point and no
/// parameter, so the rim's pcurve on the wall stays as it is. It raises the degree by one, and so
/// is done to the side of the lower degree.
///
/// Not made, and the wall refused, where the quotient is no normal number, where the product is not
/// [`normal`], or where the degree would pass [`MAX_DEGREE`](scx_nurbs::MAX_DEGREE) (both sides of
/// that degree). What the product's rounding moves is bounded in [`ruled`], and not recorded.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn level(
    [mut low, mut high]: [Side; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Side; 2]>, OffsetError> {
    let ends = (last_weight(&low.nurbs), last_weight(&high.nurbs));
    let (Some(a), Some(b)) = ends else {
        return Ok(None);
    };
    if alike(a, b) {
        return Ok(Some([low, high]));
    }
    let (side, rate) = if low.nurbs.degree() <= high.nurbs.degree() {
        (&mut low, b / a)
    } else {
        (&mut high, a / b)
    };
    if !rate.is_normal() {
        return Ok(None);
    }
    let c = &side.nurbs;
    stop.check().map_err(|_| OffsetError::Stopped)?;
    // The product puts each of the curve's knots into the linear function, past those there.
    let n = c.points().len() as u64;
    budget
        .charge(n.saturating_mul(n))
        .map_err(|_| OffsetError::Exhausted)?;
    let (from, to) = (c.domain().min(), c.domain().max());
    let product = KnotVector::new(1, vec![from, from, to, to])
        .and_then(|k| NurbsCurve::new(k, vec![[1.0], [rate]], None))
        .and_then(|f| c.reweighted(&f));
    match product {
        Ok(product) if normal(&product) => side.nurbs = product,
        _ => return Ok(None),
    }
    Ok(Some([low, high]))
}

/// A ruled wall's edges: the rim's on the low and high layers, and the up edges at the run's
/// start and end (one edge where the rim is closed), each on `[0, 1]` from low to high. Where
/// one layer's side is an apex ([`Ruled::Apex`]), its edge is the collapsed edge there.
pub(crate) struct WallEdges {
    pub(crate) low: EdgeId,
    pub(crate) high: EdgeId,
    pub(crate) start: EdgeId,
    pub(crate) end: EdgeId,
}

/// What a ruled wall runs between on one layer.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Ruled<'a> {
    /// The rim's image there, at the rim's parameter.
    Rim(&'a Curve),
    /// The point the rim's wall closes on there: a collapsed face's open edge, whose wall is
    /// the cone over the rim to the apex (row `PF5880`, the pin's `build_side_wall_to_apex`,
    /// p1.rs: the rail collapsed onto the apex keeps the rim's degree, knots and weights).
    Apex(Point3),
}

/// Two knots of a rim's two images no further apart than this, as a share of the rim's interval, are
/// one place: the curves are made from one another, each with its own rounding. That moves a
/// point of the wall along a rim 100 long, run at even speed, by no more than 1e-10.
const SAME_PLACE: f64 = 1e-12;
/// Numbers read for a unit of the budget where a wall's knots are walked.
const READS_A_UNIT: usize = 32;

/// The wall ruled between `low` and `high`, a rim's images at the rim's parameter over
/// `interval` (one of them may be the apex its wall closes on), and its loop: the rim along
/// `travel`, up, back along the high image and down; an apex's side is the collapsed edge
/// there, along the pole from where the loop arrives to where it leaves. Its front is away
/// from the material.
///
/// The surface's `u` is the rim's form's parameter (the rim's own but for an ellipse's or a
/// circle's, the quarter-arc parameter of its angle, where the rim's pcurve is an
/// [`AngleLine2`]; and the rim's own again where the other side's image runs on the angle
/// itself, the conic's side fitted on it `within`, [`on_own_parameter`]) and its
/// `v` runs over `[0, 1]`: up where `travel` is forward and down where it is reversed, which
/// keeps the front out. The two rows weigh the same at each end ([`level`]), so the wall is linear
/// in `v` along its up edges, and all along where one side is an apex: `(1 - v) rim(u) + v apex`.
/// `None` where a side has no form, or its numbers leave the range a wall can be stated in
/// ([`from_one`], [`level`]), or where a row of the wall is not shown to run `within` the rim it was
/// made from, at every parameter ([`distance_by_weight`]): the cut, the product, a raised degree and
/// inserted knots each round, and weights far apart can make much of it. A conic's row is compared
/// with its form or fit.
///
/// Knots of the two images that are one place are made one ([`SAME_PLACE`]): kept as two, the wall had
/// spans 1e-14 long, in which the full check read a crease (#2769).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], from a conic's fit, from [`level`] and from
/// the comparison of the rows.
pub(crate) fn ruled(
    [low, high]: [Ruled<'_>; 2],
    interval: Extent1d,
    travel: Sense,
    edges: &WallEdges,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, LoopRecord)>, OffsetError> {
    // on the rim's own parameter, a conic's side fitted on it
    let mut own = |r: Ruled<'_>| match r {
        Ruled::Rim(c @ (Curve::Ellipse(_) | Curve::Circle(_))) => {
            on_own_parameter(c, interval, within, budget, stop)
        }
        Ruled::Rim(c) => Ok(side(c, interval)),
        Ruled::Apex(_) => Ok(None),
    };
    let exact = |r: Ruled<'_>| match r {
        Ruled::Rim(c) => side(c, interval),
        Ruled::Apex(_) => None,
    };
    let (l, h) = match (low, high, exact(low), exact(high)) {
        (_, _, Some(l), Some(h)) if l.map == h.map => (Some(l), Some(h)),
        // a conic beside an image that runs on its angle
        (Ruled::Rim(_), Ruled::Rim(_), ..) => (own(low)?, own(high)?),
        (_, Ruled::Apex(p), l, _) => {
            let l = if l.is_some() { l } else { own(low)? };
            let h = l.as_ref().and_then(|l| collapsed(l, p));
            (l, h)
        }
        (Ruled::Apex(p), _, _, h) => {
            let h = if h.is_some() { h } else { own(high)? };
            (h.as_ref().and_then(|h| collapsed(h, p)), h)
        }
    };
    let (Some(l), Some(h)) = (l, h) else {
        return Ok(None);
    };
    let (mut l, mut h) = (l, h);
    // what the rows have to run on: a spline rim as it was given, before its cut
    let given = [(low, &l), (high, &h)].map(|(r, side)| match r {
        Ruled::Rim(Curve::Nurbs(c)) => Arc::clone(c),
        _ => Arc::new(side.nurbs.clone()),
    });
    // a side that is a proved fit keeps the knots it was proved on
    if l.bound.is_none() && h.bound.is_none() {
        let near = SAME_PLACE * (interval.max() - interval.min());
        scx_nurbs::one_knot_for_one_place(&mut [&mut l.nurbs, &mut h.nurbs], near, &mut |reads| {
            pay(reads.div_ceil(READS_A_UNIT) as u64, budget, stop)
        })?;
    }
    let Some([l, h]) = level([l, h], budget, stop)? else {
        return Ok(None);
    };
    let Some(rows) = compatible([&l.nurbs, &h.nurbs]) else {
        return Ok(None);
    };
    for (row, given) in rows.iter().zip(&given) {
        let off = distance_by_weight(row, given, &mut |reads| {
            pay(reads.div_ceil(READS_A_UNIT) as u64, budget, stop)
        })?;
        if off.is_none_or(|off| off > within) {
            return Ok(None);
        }
    }
    let map = l.map;
    let sides = [(low, l.bound), (high, h.bound)];
    Ok(ruled_between(sides, map, rows, interval, travel, edges))
}

/// The two sides' splines on one knot vector and one degree; `None` where as stored they do not
/// weigh the same at their ends, or are not [`normal`].
fn compatible([low, high]: [&NurbsCurve<3>; 2]) -> Option<[NurbsCurve<3>; 2]> {
    let both = CompatibleCurves::from_curves(&[low.clone(), high.clone()]).ok()?;
    let (a, b) = (both.curve(0)?, both.curve(1)?);
    if let (Some(x), Some(y)) = (a.weights(), b.weights()) {
        let ends = [(x.first()?, y.first()?), (x.last()?, y.last()?)];
        if !(ends.iter().all(|(x, y)| alike(**x, **y)) && normal(&a) && normal(&b)) {
            return None;
        }
    }
    Some([a, b])
}

/// The wall and its loop between two sides, each with the bound of its fit, whose forms run on one
/// parameter ([`ruled`]) as `rows` ([`compatible`]): the up edges' straight, even pcurves rest on
/// their weights being alike at the ends.
fn ruled_between(
    [(low, low_bound), (high, high_bound)]: [(Ruled<'_>, Option<Arc<Recorded>>); 2],
    map: FormMap,
    [l, h]: [NurbsCurve<3>; 2],
    interval: Extent1d,
    travel: Sense,
    edges: &WallEdges,
) -> Option<(Surface, LoopRecord)> {
    let forward = travel == Sense::Forward;
    let (a, b, v_low, v_high) = if forward {
        (l, h, 0.0, 1.0)
    } else {
        (h, l, 1.0, 0.0)
    };
    let n = a.points().len();
    let points = a
        .points()
        .iter()
        .zip(b.points())
        .flat_map(|(p, q)| [*p, *q])
        .collect();
    let weights = match (a.weights(), b.weights()) {
        (Some(x), Some(y)) => {
            let w = x.iter().zip(y).flat_map(|(p, q)| [*p, *q]).collect();
            Some(Net::new(n, 2, w).ok()?)
        }
        _ => None,
    };
    let surface = NurbsSurface::new(
        a.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?,
        Net::new(n, 2, points).ok()?,
        weights,
    )
    .ok()?;
    let unit = Extent1d::new(0.0, 1.0)?;
    let (t_start, t_end) = if forward {
        (interval.min(), interval.max())
    } else {
        (interval.max(), interval.min())
    };
    let (u_start, u_end) = (map.to_form(t_start), map.to_form(t_end));
    let line = |origin, along, interval| {
        Some(UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(origin, along).ok()?),
            interval,
        })
    };
    let rim = |edge, sense, (side, bound): (Ruled<'_>, _), v, [arrive, leave]: [f64; 2]| {
        let geom = match (side, map) {
            // the pole's segment from where the loop arrives to where it leaves
            (Ruled::Apex(_), _) => {
                let way = Vec2::new((leave - arrive).signum(), 0.0);
                return Some(EdgeUse::new(
                    edge,
                    Sense::Forward,
                    line(
                        Point2::new(arrive, v),
                        way,
                        Extent1d::new(0.0, (leave - arrive).abs())?,
                    )?,
                ));
            }
            (Ruled::Rim(_), FormMap::Arcs(arcs)) => UseGeom::Pcurve {
                curve: Curve2::AngleLine(
                    AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, v, 0.0).ok()?,
                ),
                interval,
            },
            (Ruled::Rim(_), FormMap::Same) => {
                line(Point2::new(0.0, v), Vec2::new(1.0, 0.0), interval)?
            }
            (Ruled::Rim(_), _) => return None,
        };
        let mut used = EdgeUse::new(edge, sense, geom);
        used.bound = bound;
        Some(used)
    };
    let up = |edge, sense, u| {
        let along = Vec2::new(0.0, v_high - v_low);
        Some(EdgeUse::new(
            edge,
            sense,
            line(Point2::new(u, v_low), along, unit)?,
        ))
    };
    let uses = vec![
        rim(edges.low, travel, (low, low_bound), v_low, [u_start, u_end])?,
        up(edges.end, Sense::Forward, u_end)?,
        rim(
            edges.high,
            travel.reversed(),
            (high, high_bound),
            v_high,
            [u_end, u_start],
        )?,
        up(edges.start, Sense::Reversed, u_start)?,
    ];
    Some((Surface::Nurbs(Arc::new(surface)), LoopRecord::new(uses)))
}

/// `rail` collapsed onto `apex`: every control point there, its knots and weights kept.
fn collapsed(rail: &Side, apex: Point3) -> Option<Side> {
    let c = &rail.nurbs;
    let points = vec![apex.to_array(); c.points().len()];
    let weights = c.weights().map(<[f64]>::to_vec);
    Some(Side {
        nurbs: NurbsCurve::new(c.knot_vector().clone(), points, weights).ok()?,
        map: rail.map,
        bound: None,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// The image of a bent pcurve on a twisted net, and the proof that it holds for another use's pcurve: a stop and a
    /// spent budget are told by both, and only a pcurve that runs elsewhere has no record.
    #[test]
    fn a_stopped_or_spent_fit_is_not_a_missing_image() {
        let unit = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 5.0],
        ];
        let net = Net::new(2, 2, points).unwrap();
        let net = Arc::new(NurbsSurface::new(unit(), unit(), net, None).unwrap());
        let bent = |y: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.0], [0.5, y], [1.0, 1.0]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let (own, over, aim) = (bent(0.8), Extent1d::new(0.0, 1.0).unwrap(), 1e-6);
        let straight = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 1.0)).unwrap();
        let straight = Curve2::Line(straight);
        let image = |p: &Curve2, budget: u64, stop: &Stop| {
            let place = Place::Pcurve(p.clone());
            place.image(&net, over, aim, &mut Budget::new(budget), stop)
        };
        let made = |budget: u64, stop: &Stop| image(&own, budget, stop);
        let clear = Stop::new();
        let fitted = made(u64::MAX, &clear).unwrap().unwrap();
        let surface = Surface::Nurbs(Arc::clone(&net));
        let holds = |other: &Curve2, budget: u64, stop: &Stop| {
            let held = fitted.bound.as_ref();
            let of = (&surface, other, &fitted.curve);
            also_holds(held, of, over, 2.0 * aim, &mut Budget::new(budget), stop)
        };
        assert!(holds(&own, u64::MAX, &clear).unwrap().is_some());
        assert!(holds(&bent(0.2), u64::MAX, &clear).unwrap().is_none());

        // the net restricted to a line, exactly
        let exact = image(&straight, u64::MAX, &clear).unwrap().unwrap();
        assert!(exact.bound.is_none());
        let short = image(&straight, 0, &clear);
        assert!(matches!(short, Err(OffsetError::Exhausted)));

        assert!(matches!(made(0, &clear), Err(OffsetError::Exhausted)));
        assert!(matches!(
            holds(&own, 0, &clear),
            Err(OffsetError::Exhausted)
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(made(u64::MAX, &stop), Err(OffsetError::Stopped)));
        assert!(matches!(
            holds(&own, u64::MAX, &stop),
            Err(OffsetError::Stopped)
        ));
    }

    /// Two uses on one pcurve of one torus cost one proof and the comparison, and give the one's image and
    /// bound; a use elsewhere on the torus has none, whichever comes first.
    #[test]
    fn a_use_on_the_same_torus_is_proved_once() {
        let frame = Frame::new(Point3::new(3.0, -2.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let (major, minor) = (Length::from_mm(10.0), Length::from_mm(3.0));
        let torus = scx_surface::Torus::new(frame, major, minor, Sense::Forward).unwrap();
        let surface = Surface::Torus(torus);
        let bent = |y: f64| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            let points = vec![[0.05, 0.05], [0.1, y], [0.15, 0.1], [0.2, 0.2]];
            let knots = KnotVector::new(3, knots).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (own, other) = (bent(0.15), bent(0.05));
        let made = |uses: &[&Curve2], grant: u64, stop: &Stop| {
            let kept: Vec<Kept<'_>> = uses.iter().map(|&p| (&surface, p.clone())).collect();
            let mut budget = Budget::new(grant);
            let made = kept_image(&kept, over, (1e-6, 1e-5), (&mut budget, stop));
            made.map(|m| (m, budget.used()))
        };
        let clear = Stop::new();
        let (one, alone) = made(&[&own], u64::MAX, &clear).unwrap();
        let (two, both) = made(&[&own, &own], u64::MAX, &clear).unwrap();
        let (one, two) = (one.unwrap(), two.unwrap());
        assert_eq!(both, alone + 4);
        assert_eq!(one.curve, two.curve);
        let bound = |f: &Fitted| f.bound.as_ref().unwrap().acc.length().mm();
        assert!(bound(&one) > 0.0 && bound(&one) <= 1e-6);
        assert_eq!(bound(&one).to_bits(), bound(&two).to_bits());
        for uses in [[&own, &other], [&other, &own]] {
            assert!(made(&uses, u64::MAX, &clear).unwrap().0.is_none());
        }
        assert!(made(&[&own, &own], both, &clear).is_ok());
        let short = made(&[&own, &own], both - 1, &clear);
        assert!(matches!(short, Err(OffsetError::Exhausted)));
        let stop = Stop::new();
        stop.set();
        let stopped = made(&[&own, &own], u64::MAX, &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    /// A spline of `degree` with `n` control points on `[2, 5]`, its weights running evenly from 1
    /// to `last`, or with none.
    fn row(degree: usize, n: u32, z: f64, last: Option<f64>) -> Side {
        let inner = n as usize - degree;
        let at = |i: usize| 2.0 + 3.0 * i as f64 / inner as f64;
        let mut knots = vec![2.0; degree];
        knots.extend((0..=inner).map(at));
        knots.extend(vec![5.0; degree]);
        let along = |i: u32| f64::from(i) / f64::from(n - 1);
        let points = (0..n).map(|i| [9.0 * along(i), (f64::from(i) * 1.3) % 4.0, z]);
        let weights = last.map(|k| (0..n).map(|i| 1.0 + (k - 1.0) * along(i)).collect());
        let knots = KnotVector::new(degree, knots).unwrap();
        Side {
            nurbs: NurbsCurve::new(knots, points.collect(), weights).unwrap(),
            map: FormMap::Same,
            bound: None,
        }
    }

    /// Two sides whose end weights differ weigh the same at their ends after [`level`], and each
    /// runs through the same point at every parameter; two whose end weights are alike, whatever
    /// they are, are left as they are.
    #[test]
    fn leveled_sides_keep_every_point_at_its_parameter() {
        let clear = Stop::new();
        let level = |two: [Side; 2]| {
            let made = level(two, &mut Budget::unlimited(), &clear);
            made.unwrap().unwrap().map(|s| s.nurbs)
        };
        for k in [0.01, 0.25, 1.001, 4.0, 100.0] {
            // the lower degree on either side, and alike
            for (p, q) in [(2, 3), (3, 2), (3, 3)] {
                for (a, b) in [(Some(k), None), (None, Some(k)), (Some(k), Some(3.0))] {
                    let two = || [row(p, 7, 0.0, a), row(q, 9, 2.0, b)];
                    let [l, h] = level(two());
                    let (x, y) = (last_weight(&l).unwrap(), last_weight(&h).unwrap());
                    assert!((x - y).abs() <= 1e-14 * x, "{k} {p} {q}: {x} {y}");
                    for (was, is) in two().iter().zip([l, h]) {
                        assert!(is.degree() <= was.nurbs.degree() + 1);
                        for i in 0..=60 {
                            let t = 2.0 + 0.05 * f64::from(i);
                            let gap = Curve::Nurbs(Arc::new(was.nurbs.clone())).point(t)
                                - Curve::Nurbs(Arc::new(is.clone())).point(t);
                            assert!(gap.length() < 1e-12, "{k} {p} {q} at {t}: {gap:?}");
                        }
                    }
                }
            }
            let alike = || [row(2, 7, 0.0, Some(k)), row(2, 7, 2.0, Some(k))];
            let [l, h] = level(alike());
            let [a, b] = alike();
            assert!(l == a.nurbs && h == b.nurbs, "{k}");
        }
    }

    /// The product is paid before it is made, by the square of its side's points, and a stop comes
    /// before both; sides with like ends ask for neither.
    #[test]
    fn leveling_is_paid_and_stopped_before_it_runs() {
        let clear = Stop::new();
        for n in [5_u32, 20] {
            let two = || [row(2, n, 0.0, Some(2.0)), row(3, 2 * n, 2.0, None)];
            let price = u64::from(n * n);
            let mut exact = Budget::new(price);
            assert!(level(two(), &mut exact, &clear).unwrap().is_some());
            assert_eq!(exact.used(), price);
            let short = level(two(), &mut Budget::new(price - 1), &clear);
            assert!(matches!(short, Err(OffsetError::Exhausted)));
            let stop = Stop::new();
            stop.set();
            let mut budget = Budget::new(0);
            let stopped = level(two(), &mut budget, &stop);
            assert!(matches!(stopped, Err(OffsetError::Stopped)));
            let alike = [row(2, n, 0.0, Some(2.0)), row(2, n, 2.0, Some(2.0))];
            assert!(level(alike, &mut budget, &stop).unwrap().is_some());
        }
    }

    /// The wall [`ruled`] makes between two rims on `[0, 1]`.
    fn wall_of(low: &NurbsCurve<3>, high: &NurbsCurve<3>, travel: Sense) -> Option<Surface> {
        wall_over(low, high, travel, 1.0)
    }

    /// [`wall_of`] on `[0, end]`.
    fn wall_over(
        low: &NurbsCurve<3>,
        high: &NurbsCurve<3>,
        travel: Sense,
        end: f64,
    ) -> Option<Surface> {
        let curve = |c: &NurbsCurve<3>| Curve::Nurbs(Arc::new(c.clone()));
        let (low, high) = (curve(low), curve(high));
        let id = EdgeId::from_raw;
        let edges = WallEdges {
            low: id(0),
            high: id(1),
            start: id(2),
            end: id(3),
        };
        let over = Extent1d::new(0.0, end).unwrap();
        let (rims, clear) = ([Ruled::Rim(&low), Ruled::Rim(&high)], Stop::new());
        let mut budget = Budget::unlimited();
        let made = ruled(rims, over, travel, &edges, 1e-6, &mut budget, &clear);
        made.unwrap().map(|(s, _)| s)
    }

    /// The greatest distance of `wall` from the lines between `low` and `high` at the same
    /// parameter: on both rims all along, and at the two ends a quarter, half and all but a quarter
    /// of the way up.
    fn off_lines(wall: &Surface, [low, high]: [&NurbsCurve<3>; 2], travel: Sense) -> f64 {
        let at = |c: &NurbsCurve<3>, t: f64| Curve::Nurbs(Arc::new(c.clone())).point(t);
        let mut worst = 0.0_f64;
        for i in 0..=40 {
            let t = f64::from(i) / 40.0;
            let (a, b) = (at(low, t), at(high, t));
            for j in 0..=4 {
                if (1..4).contains(&j) && (1..40).contains(&i) {
                    continue;
                }
                let up = f64::from(j) / 4.0;
                let v = if travel == Sense::Forward {
                    up
                } else {
                    1.0 - up
                };
                worst = worst.max((wall.point(Point2::new(t, v)) - (a + (b - a) * up)).length());
            }
        }
        worst
    }

    /// Two copies of one quadratic row with the weights `1/s, 1, s`: a wall on the curve as given,
    /// or none where the last weight as a part of the first is no normal number. The
    /// scaled weight had 1e-320 left for it at 1e-160, and the wall's end was off by 0.0002.
    #[test]
    fn weights_too_far_apart_to_scale_have_no_wall() {
        let row = |s: f64, z: f64, back: bool| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let mut points = vec![[1.0, 0.0, z], [1.0, 2.0, z], [10.123456, 2.4, z]];
            let mut weights = vec![1.0 / s, 1.0, s];
            if back {
                points.reverse();
                weights.reverse();
            }
            NurbsCurve::new(knots, points, Some(weights)).unwrap()
        };
        for (s, stands) in [
            (1e-100, true),
            (1e-150, true),
            (1e-159, false),
            (1e-160, false),
            (1e-161, false),
        ] {
            for back in [false, true] {
                let (low, high) = (row(s, 0.0, back), row(s, 1.8, back));
                for travel in [Sense::Forward, Sense::Reversed] {
                    let wall = wall_of(&low, &high, travel);
                    assert_eq!(wall.is_some(), stands, "{s:e} {back} {travel:?}");
                    if let Some(wall) = wall {
                        let off = off_lines(&wall, [&low, &high], travel);
                        assert!(off < 1e-13, "{s:e} {back} {travel:?}: {off:e}");
                    }
                }
                let over = low.domain();
                let rim = Curve::Nurbs(Arc::new(low));
                assert_eq!(rules(&rim, over), stands, "{s:e} {back}");
            }
        }
    }

    /// Two copies of one quadratic row with the weights `s, 2s, 3s`, or `s, 2s, s`, used whole or cut in
    /// half: a wall on the curve as given, or none where `s` is below the normal numbers, though the
    /// weights as parts of the first are 1, 2, 3. At 1e-320 the row's own end is 0.00007 off its last
    /// control point, and a wall on the scaled weights was 0.0014 off the row.
    #[test]
    fn weights_all_too_small_have_no_wall() {
        let row = |s: f64, last: f64, z: f64, top: f64, back: bool| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, top, top, top]).unwrap();
            let mut points = vec![[1.0, 0.0, z], [1.0, 2.0, z], [10.123456, 2.4, z]];
            let mut weights = vec![s, 2.0 * s, last * s];
            if back {
                points.reverse();
                weights.reverse();
            }
            NurbsCurve::new(knots, points, Some(weights)).unwrap()
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for (s, stands) in [
            (1e-100, true),
            (1e-303, true),
            (1e-318, false),
            (1e-320, false),
        ] {
            for (last, top, back) in [
                (3.0, 1.0, false),
                (3.0, 1.0, true),
                (1.0, 1.0, false),
                (1.0, 1.0, true),
                (3.0, 2.0, false),
                (3.0, 2.0, true),
            ] {
                let case = format!("{s:e} {last} {top} {back}");
                let [low, high] = [0.0, 1.8].map(|z| row(s, last, z, top, back));
                for travel in [Sense::Forward, Sense::Reversed] {
                    let wall = wall_of(&low, &high, travel);
                    assert_eq!(wall.is_some(), stands, "{case} {travel:?}");
                    if let Some(wall) = wall {
                        let off = off_lines(&wall, [&low, &high], travel);
                        assert!(off < 1e-13, "{case} {travel:?}: {off:e}");
                    }
                }
                let rim = Curve::Nurbs(Arc::new(low));
                assert_eq!(rules(&rim, over), stands, "{case}");
            }
        }
    }

    /// Two copies of one line with a heavy middle point, weighted `s, s/e, s`, whose last knot is `e`
    /// past the cut: the cut's end takes a share of about `e` of the heavy point, 1.33 to the 1 of its
    /// own. The factor as 1 less the other lost it, and the wall's end was 2.86 mm off at `e = 2^-52`
    /// and 0.0007 mm at 1e-12. Cut at its end and, run backwards, at its start.
    #[test]
    fn a_cut_a_few_roundings_from_a_knot_keeps_a_heavy_points_share() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for e in [f64::EPSILON, 1e-12] {
            for s in [1.0, 1e-290] {
                for back in [false, true] {
                    let row = |z: f64| {
                        let knots = vec![0.0, 0.0, 0.25, 1.0 + e, 1.0 + e];
                        let knots = KnotVector::new(1, knots).unwrap();
                        let points = vec![[1.0, 0.0, z], [1.0, 2.0, z], [101.0, 2.4, z]];
                        let weights = Some(vec![s, s / e, s]);
                        let row = NurbsCurve::new(knots, points, weights).unwrap();
                        if !back {
                            return row;
                        }
                        // on [-e, 1], the long line first
                        let row = row.reversed();
                        let knots = row.knots().iter().map(|k| k + 1.0).collect();
                        let knots = KnotVector::new(1, knots).unwrap();
                        let weights = row.weights().map(<[f64]>::to_vec);
                        NurbsCurve::new(knots, row.points().to_vec(), weights).unwrap()
                    };
                    let (low, high) = (row(0.0), row(1.8));
                    let case = format!("{e:e} {s:e} {back}");
                    assert!(low.domain().length() > 1.0, "{case}");
                    let cut = side(&Curve::Nurbs(Arc::new(low.clone())), over).unwrap();
                    let free = &mut |_| Ok::<_, OffsetError>(());
                    let off = distance_by_weight(&cut.nurbs, &low, free).unwrap();
                    assert!(off.unwrap() < 1e-10, "{case}: {off:?}");
                    for travel in [Sense::Forward, Sense::Reversed] {
                        let wall = wall_of(&low, &high, travel).unwrap();
                        let off = off_lines(&wall, [&low, &high], travel);
                        assert!(off < 1e-10, "{case} {travel:?}: {off:e}");
                    }
                }
            }
        }
    }

    /// Rims whose cut needs a factor below the normal numbers beside a large weight: the cut ends 0.69
    /// and 0.5 off the rim (`a_factor_below_the_normal_numbers_has_no_bound` in scx-nurbs), and there is
    /// no wall.
    #[test]
    fn a_cut_that_needs_a_lost_factor_has_no_wall() {
        let far = (
            vec![0.0, 0.0, 1.0, 1e308, 1e308],
            vec![1e-300, 1e-300, 1e24],
        );
        let one = (vec![0.0, 0.0, 1e100, 1e100], vec![1e-100, 1e250]);
        for ((knots, weights), end) in [(far, 1.0 + f64::EPSILON), (one, 1e-250)] {
            let row = |z: f64| {
                let knots = KnotVector::new(1, knots.clone()).unwrap();
                let points = (0..weights.len()).map(|i| [i as f64, 0.0, z]).collect();
                NurbsCurve::new(knots, points, Some(weights.clone())).unwrap()
            };
            for travel in [Sense::Forward, Sense::Reversed] {
                let wall = wall_over(&row(0.0), &row(1.8), travel, end);
                assert!(wall.is_none(), "{end:e} {travel:?}");
            }
        }
    }

    /// Two rows of unlike end weights, one with a heavy point and a knot close to an end, which the
    /// product and the raised degree have to round: each has its wall, on both rows.
    #[test]
    fn walls_beside_a_heavy_point_and_a_close_knot_are_on_their_rows() {
        for e in [1e-3, 1e-6, 1e-9, 1e-11, 1e-13, 1e-15] {
            for heavy in [1.0, 1e4, 1e8, 1e12, 1e15] {
                for (at, near_end) in [0, 1, 2, 3].map(|i| [(i, true), (i, false)]).as_flattened() {
                    let row = |degree: usize, z: f64, weights: Option<Vec<f64>>| {
                        let mut knots = vec![0.0; degree + 1];
                        knots.push(if *near_end { 1.0 - e } else { e });
                        knots.extend(vec![1.0; degree + 1]);
                        let knots = KnotVector::new(degree, knots).unwrap();
                        let points = (0..degree + 2).map(|i| [10.0 * i as f64, (i % 2) as f64, z]);
                        NurbsCurve::new(knots, points.collect(), weights).unwrap()
                    };
                    let mut weights = vec![1.0, 1.0, 1.0, 2.0];
                    weights[*at] *= heavy;
                    let low = row(2, 0.0, Some(weights));
                    for high in [row(2, 5.0, None), row(3, 5.0, None)] {
                        for (low, high) in [(&low, &high), (&high, &low)] {
                            for travel in [Sense::Forward, Sense::Reversed] {
                                let wall = wall_of(low, high, travel).unwrap();
                                let off = off_lines(&wall, [low, high], travel);
                                assert!(off < 1e-12, "{e:e} {heavy:e} {at} {near_end}: {off:e}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// The rows are compared with the rims as given: a wall `within` 1e-6 of them is made, and none
    /// where nothing but the same numbers will do, since the cut rounds. The comparison is paid, and a
    /// stop ends it.
    #[test]
    fn a_wall_is_held_to_the_rims_given() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.5, 1.5, 1.5]).unwrap();
        let points = |z: f64| vec![[1.0, 0.0, z], [1.0, 2.0, z], [10.123456, 2.4, z]];
        let rim = |z: f64| {
            let c = NurbsCurve::new(knots.clone(), points(z), Some(vec![1.0, 3.0, 2.0]));
            Curve::Nurbs(Arc::new(c.unwrap()))
        };
        let (low, high) = (rim(0.0), rim(1.8));
        let id = EdgeId::from_raw;
        let edges = WallEdges {
            low: id(0),
            high: id(1),
            start: id(2),
            end: id(3),
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let made = |within: f64, grant: u64, stop: &Stop| {
            let rims = [Ruled::Rim(&low), Ruled::Rim(&high)];
            let mut budget = Budget::new(grant);
            let made = ruled(
                rims,
                over,
                Sense::Forward,
                &edges,
                within,
                &mut budget,
                stop,
            );
            made.map(|m| (m.is_some(), budget.used()))
        };
        let clear = Stop::new();
        let (stands, price) = made(1e-6, u64::MAX, &clear).unwrap();
        assert!(stands && price > 2, "{price}");
        assert!(!made(0.0, u64::MAX, &clear).unwrap().0);
        assert!(made(1e-6, price, &clear).unwrap().0);
        let short = made(1e-6, price - 1, &clear);
        assert!(matches!(short, Err(OffsetError::Exhausted)));
        let stop = Stop::new();
        stop.set();
        let stopped = made(1e-6, u64::MAX, &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    /// Rows of degree 2 and 3 whose weights run evenly in powers from 1 to unlike ends: a wall on
    /// both and straight up at its ends, or none where the quotient of the ends is below the normal
    /// numbers, or above all.
    #[test]
    fn a_quotient_of_end_weights_out_of_range_has_no_wall() {
        let row = |degree: usize, n: u32, z: f64, power: f64| {
            let Side { nurbs, .. } = row(degree, n, z, None);
            let knots = nurbs.knots().iter().map(|k| (k - 2.0) / 3.0).collect();
            let knots = KnotVector::new(degree, knots).unwrap();
            let part = |i: u32| power * f64::from(i) / f64::from(n - 1);
            let weights = (0..n).map(|i| scx_num::fmath::powf(10.0, part(i)));
            NurbsCurve::new(knots, nurbs.points().to_vec(), Some(weights.collect())).unwrap()
        };
        for (a, b, stands) in [
            (60.0, -60.0, true),
            (100.0, 0.0, true),
            (-100.0, 0.0, true),
            (160.0, -160.0, false),
            (-160.0, 160.0, false),
        ] {
            for (low, high) in [
                (row(2, 7, 0.0, a), row(3, 9, 10.0, b)),
                (row(3, 9, 0.0, a), row(2, 7, 10.0, b)),
            ] {
                for travel in [Sense::Forward, Sense::Reversed] {
                    let wall = wall_of(&low, &high, travel);
                    assert_eq!(wall.is_some(), stands, "{a} {b} {travel:?}");
                    if let Some(wall) = wall {
                        let off = off_lines(&wall, [&low, &high], travel);
                        assert!(off < 1e-11, "{a} {b} {travel:?}: {off}");
                    }
                }
            }
        }
    }

    /// Two sides of the greatest degree and unlike end weights have no product, and no wall; one of
    /// them beside a lower degree has.
    #[test]
    fn sides_of_the_greatest_degree_are_not_leveled() {
        let top = scx_nurbs::MAX_DEGREE;
        let n = u32::try_from(top + 1).unwrap();
        for (degree, points, made) in [(top, n, false), (2, 7, true)] {
            let two = [row(top, n, 0.0, Some(2.0)), row(degree, points, 2.0, None)];
            let level = level(two, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(level.is_some(), made, "{degree}");
        }
    }
}
