// Written for solidcorex. Apache-2.0.
//! [`InVolume`]: a surface carried through a volume map with no exact image by rule, held
//! as its definition `S(u, v) = place(map(base(±u, ±v)))` and a net fitted to it once by
//! [`approximate`] (research 77 PK4, 75 §13.63).
//!
//! The definition is the surface. Its `uv` is the base's (each direction negated where the
//! surface was reversed), so a face's pcurves carry over unchanged from the base. A point,
//! a jet and an enclosure read the base, the map's closed form ([`VolumeMap::map`]) and the
//! placement in one scalar: [`InVolume::eval`] cuts each direction of a box at the base's
//! breaks itself (the quarter arcs of an analytic kind, a procedural base's cuts; a NURBS
//! base cuts at its knots in its own `point_over`), so no caller's cuts are needed, and the
//! partials come from the same code in a truncated Taylor series ([`Ser`]).
//!
//! The net is FT7's certified fit over the box the caller names (the face's uv box): every
//! point of the net over that box is within [`InVolume::bound`] of the definition at the same
//! `uv`, every rounding included. Reversing the surface reverses the net exactly; an affine
//! map applies to the net's control points and grows the bound by the map's norm and the
//! rounding of the mapped points, so neither refits.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::UvDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::Affine;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::base::{
    Depth, Top, base_eval, breaks, check_nesting, flipped, mapped_net, negated, placed,
    through_flip,
};
use super::series::{Ser, SeriesPoint};
use super::{Procedural, ProceduralError};
use crate::Surface;
use crate::approximate::{ApproximateError, Ended, SurfaceAim, SurfaceFn, approximate};
use crate::error::SurfaceError;
use crate::volume_map::{Image, NotExact, Uv, VolumeMap};

/// A surface carried through a volume map: its definition and the net fitted to it (module
/// docs).
#[derive(Debug, Clone, PartialEq)]
pub struct InVolume {
    base: Surface,
    map: VolumeMap,
    place: Affine,
    flip: [bool; 2],
    over: Extent2d,
    aim: f64,
    net: Arc<NurbsSurface<3>>,
    bound: f64,
}

impl InVolume {
    /// The image of `base` under `map`, its net fitted within `aim` (in the model's units)
    /// over `over`, a box of the base's uv: a cubic B-spline net, its bound certified
    /// ([`approximate`]).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Fit`] over the fit's refusals (an aim not finite and positive, a
    /// box not finite or with no width, a definition not finite on the box), the budget (one
    /// unit per evaluation of the definition) and the stop flag; and
    /// [`ProceduralError::NotWithin`] (`Exhausted`) when the fit's search ends past the aim.
    pub fn new(
        base: Surface,
        map: VolumeMap,
        over: Extent2d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        check_nesting(&base, 0)?;
        let def = Def {
            base: &base,
            map: &map,
            place: &Affine::IDENTITY,
            flip: [false, false],
        };
        let source = Source::new(def, over).map_err(ProceduralError::Fit)?;
        let fit = approximate(
            &source,
            &SurfaceAim {
                within: aim,
                degrees: (3, 3),
            },
            budget,
            stop,
        )
        .map_err(ProceduralError::Fit)?;
        let bound = fit.bound.value();
        if fit.ended != Ended::Within {
            return Err(ProceduralError::NotWithin {
                bound,
                ended: fit.ended,
            });
        }
        Ok(Self {
            base,
            map,
            place: Affine::IDENTITY,
            flip: [false, false],
            over,
            aim,
            net: Arc::new(fit.surface),
            bound,
        })
    }

    /// The point and partials to order 2 over every `(u, v)` in `uv`, certified, from the
    /// definition cut at its base's breaks (the fit's own enclosures,
    /// [`crate::approximate::jet_of`]); `None` where a part is not enclosed.
    pub(crate) fn defining_jet(&self, uv: Extent2d) -> Option<crate::patch::Jet> {
        crate::approximate::jet_of(&Source::new(self.def(), uv).ok()?, uv)
    }

    /// A net of the definition over `over` alone (a box of this surface's uv inside
    /// [`InVolume::over`]) fitted within `within`, its certified bound and why the search
    /// stopped: the same fit as [`InVolume::new`]'s, the base's breaks inside the box its
    /// breaks, through the surface's flips (row `PF2045`: a corner patch on the surface reads
    /// its partials along a side, which the whole net, aimed at the resolution, holds only to
    /// its bound over its cells' size). The cap bounds the work; nothing else stops the fit.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Fit`] over the fit's refusals (a box not finite or with no width, a
    /// definition not finite on it).
    pub(crate) fn fit_over(
        &self,
        over: Extent2d,
        within: f64,
    ) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
        let fit = approximate(
            &Source::new(self.def(), over).map_err(ProceduralError::Fit)?,
            &SurfaceAim {
                within,
                degrees: (3, 3),
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map_err(ProceduralError::Fit)?;
        Ok((fit.surface, fit.bound.value(), fit.ended))
    }

    /// The surface the map carries.
    #[must_use]
    pub const fn base(&self) -> &Surface {
        &self.base
    }

    /// The volume map.
    #[must_use]
    pub const fn map(&self) -> &VolumeMap {
        &self.map
    }

    /// The affine map applied after the volume map ([`Affine::IDENTITY`] until the surface
    /// is transformed).
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// Whether each direction `[u, v]` runs against the base's: the surface's `u` is the
    /// base's `-u` where `flip[0]`.
    #[must_use]
    pub const fn flip(&self) -> [bool; 2] {
        self.flip
    }

    /// The box the net covers, in this surface's uv.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The aim the net was fitted within.
    #[must_use]
    pub const fn aim(&self) -> f64 {
        self.aim
    }

    /// The fitted net, over [`InVolume::over`].
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// [`Self::net`] as the shared value held: the procedural surface over this definition
    /// holds the same `Arc` (AR-6).
    #[must_use]
    pub const fn shared_net(&self) -> &Arc<NurbsSurface<3>> {
        &self.net
    }

    /// The bound of the net's gap from the definition at the same `uv`, over the net's box:
    /// certified, every rounding included.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    const fn def(&self) -> Def<'_> {
        Def {
            base: &self.base,
            map: &self.map,
            place: &self.place,
            flip: self.flip,
        }
    }

    /// `S(u, v)` in any [`Trig`] scalar: a point in `f64`, an enclosure over a box in
    /// [`Ivl`](scx_num::interval::Ivl) (each direction cut at the base's breaks), a
    /// procedural base read at depth `N` ([`Depth`]).
    pub(crate) fn eval_at<T: Trig, N: Depth>(&self, u: T, v: T) -> Point3<T> {
        self.def().eval::<T, N>(u, v, [Approach::Above; 2])
    }

    /// The partials `S^(i,j)`, `i + j <= D`, from the definition, on the pieces `side` picks
    /// at a break; NaN past order [`MAX`](super::series::MAX).
    pub(crate) fn jet<const D: usize>(
        &self,
        uv: Point2,
        side: [Approach; 2],
    ) -> SurfaceJet<Vec3, D> {
        super::series::jet::<D>(&(self.def(), side), uv)
    }

    /// The base's domain, each flipped direction negated.
    pub(crate) fn domain(&self) -> UvDomain {
        let d = self.base.domain();
        let [fu, fv] = self.flip;
        UvDomain::new(
            if fu { negated(d.u) } else { d.u },
            if fv { negated(d.v) } else { d.v },
        )
    }

    /// The same surface run the other way along `axis`, `S'(-u, v) = S(u, v)`: the direction
    /// flipped, the net reversed exactly, its box negated, the bound kept.
    pub(crate) fn reversed(&self, axis: ParamAxis) -> Self {
        let mut flip = self.flip;
        let (lo, hi) = (self.over.min(), self.over.max());
        let over = match axis {
            ParamAxis::U => {
                flip[0] = !flip[0];
                Extent2d::from_bounds(-hi.x, lo.y, -lo.x, hi.y)
            }
            ParamAxis::V => {
                flip[1] = !flip[1];
                Extent2d::from_bounds(lo.x, -hi.y, hi.x, -lo.y)
            }
        };
        Self {
            flip,
            over: over.unwrap_or(self.over),
            net: Arc::new(self.net.reversed(axis)),
            ..self.clone()
        }
    }

    /// The image under `a`, on the same uv: the placement composed, the net's control
    /// points mapped, the bound grown to `|A| b + delta` for `|A|` the Frobenius norm of the
    /// linear part and `delta` the largest gap between a mapped control point and its exact
    /// image (outward intervals).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point
    /// overflows; [`SurfaceError::Procedural`] with [`ProceduralError::NotFinite`] where the
    /// grown bound is not finite.
    pub(crate) fn transformed(&self, a: &Affine) -> Result<Self, SurfaceError> {
        let (net, bound) = mapped_net(&self.net, self.bound, a)?;
        Ok(Self {
            place: *a * self.place,
            net: Arc::new(net),
            bound,
            ..self.clone()
        })
    }
}

/// The volume map read on the pieces `side` picks, for [`InVolume::jet`].
impl SeriesPoint for (Def<'_>, [Approach; 2]) {
    fn point<const W: usize>(&self, u: Ser<f64, W>, v: Ser<f64, W>) -> Point3<Ser<f64, W>> {
        self.0.eval::<Ser<f64, W>, Top>(u, v, self.1)
    }
}

/// The definition alone, borrowed: what a fit reads before the value is built.
#[derive(Clone, Copy)]
struct Def<'a> {
    base: &'a Surface,
    map: &'a VolumeMap,
    place: &'a Affine,
    flip: [bool; 2],
}

impl Def<'_> {
    /// `place(map(base(±u, ±v)))`, the base read on the pieces `side` picks at a break.
    fn eval<T: Trig, N: Depth>(&self, u: T, v: T, side: [Approach; 2]) -> Point3<T> {
        let [fu, fv] = self.flip;
        let (bu, su) = flipped(u, side[0], fu);
        let (bv, sv) = flipped(v, side[1], fv);
        let p = self.map.map(base_eval::<T, N>(self.base, bu, bv, [su, sv]));
        if *self.place == Affine::IDENTITY {
            p
        } else {
            placed(self.place, p)
        }
    }
}

/// The definition over the box, for [`approximate`].
struct Source<'a> {
    def: Def<'a>,
    over: Extent2d,
    breaks: [Vec<f64>; 2],
}

impl<'a> Source<'a> {
    /// The definition over `over`, a box of the surface's uv: the base's breaks inside it,
    /// read through the flips.
    ///
    /// # Errors
    ///
    /// [`ApproximateError::Domain`] where they cannot be told.
    fn new(def: Def<'a>, over: Extent2d) -> Result<Self, ApproximateError> {
        let [fu, fv] = def.flip;
        let cut = |axis, along, flip| {
            through_flip(along, flip, |o| breaks(def.base, axis, o)).ok_or(ApproximateError::Domain)
        };
        Ok(Self {
            def,
            over,
            breaks: [
                cut(ParamAxis::U, over.x_interval(), fu)?,
                cut(ParamAxis::V, over.y_interval(), fv)?,
            ],
        })
    }
}

impl SurfaceFn<3> for Source<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn breaks(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.breaks;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let p = self.def.eval::<T, Top>(u, v, [Approach::Above; 2]);
        [p.x, p.y, p.z]
    }

    fn partials_over_deep(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        deep_over(&self.def, u, v)
    }
}

/// FT7's deeper enclosures over `u x v` ([`SurfaceFn::partials_over_deep`]): the
/// definition's series over the box to total order 4, each coefficient `(i, j)` times
/// `i! j!`. The certificate takes the order-4 ones as the remainder of its Taylor form about
/// the box's centre, where the series repeats the box in every step of the definition only in
/// the last terms (research 75 §13.79 and §13.79b). `None` where the box is not finite or
/// the series is cut short.
fn deep_over(def: &Def<'_>, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    let over = series::<5>(def, u, v);
    if over.iter().any(|s| s.order() < 4) {
        return None;
    }
    Some(SurfaceJet::from_fn(|i, j| {
        let f = Ivl::from(falling(i, i) * falling(j, j));
        over.map(|q| q.at(i, j) * f)
    }))
}

/// The definition's series over `u x v` in intervals, to total order `W - 1`.
fn series<const W: usize>(def: &Def<'_>, u: Ivl, v: Ivl) -> [Ser<Ivl, W>; 3] {
    let one = Ivl::from(1.0);
    let p = def.eval::<Ser<Ivl, W>, Top>(
        Ser::variable(u, one, 0, W - 1),
        Ser::variable(v, one, 1, W - 1),
        [Approach::Above; 2],
    );
    [p.x, p.y, p.z]
}

/// `i! / (i - a)!`, exact for the small orders here.
fn falling(i: usize, a: usize) -> f64 {
    (i + 1 - a..=i).fold(1.0, |acc, k| acc * k as f64)
}

impl VolumeMap {
    /// The image of `s` over `over` (a box of its uv, the face's): the rule's exact image
    /// where one names it ([`VolumeMap::image`]), and where none does
    /// ([`NotExact::NoRule`]) the in-volume surface ([`InVolume`]), exact by definition and
    /// in the same uv, its net fitted within `aim`. A rule that finds the image broken
    /// ([`NotExact::MeetsAxis`], [`NotExact::OnCut`], [`NotExact::OutsideDomain`]) is
    /// returned as it is: the in-volume kind does not mend a broken image.
    ///
    /// # Errors
    ///
    /// As [`InVolume::new`].
    pub fn image_over(
        &self,
        s: &Surface,
        near: Point3,
        over: Extent2d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Image, ProceduralError> {
        match self.image(s, near) {
            Image::NotExact(NotExact::NoRule) => {
                let v = InVolume::new(s.clone(), self.clone(), over, aim, budget, stop)?;
                Ok(Image::Exact {
                    surface: Surface::Procedural(Arc::new(Procedural::new(v)?)),
                    uv: Uv::Same,
                })
            }
            image => Ok(image),
        }
    }
}

#[cfg(test)]
mod tests;
