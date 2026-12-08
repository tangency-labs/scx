// Written for solidcorex. Apache-2.0.
//! [`BlendSurface`]: a blend's face, carrying the certified net as its surface and the
//! blend's definition as its record (row BL3).
//!
//! The surface is `place(N(±u, ±v))`, `N` the blend's net over its run of spine parameters
//! ([`BlendNet`]): a point, a jet and an enclosure read the net, so they are exact on the
//! surface the face carries; the definition (the blend, the run, the tolerance) says what
//! the net stands for, and [`BlendSurface::bound`] how far it is from it. Reversing reverses
//! the net exactly; an affine map joins the placement, which is applied to the blend's net
//! once, however many maps made it, and grows the bound by its norm and the mapped points'
//! rounding (as [`super::InVolume`]), so the face is a function of the net, the placement
//! and the flips and a record of those reads back as the same face; continuing it along
//! `u` is an edit of the net, which certifies only the spans it adds.
//!
//! **Across** (the pin's `surface::extend::blend::blend_extended`, its across-`t` branch,
//! PF1203). A face may run past the section's feet: [`BlendSurface::across`] is the section's
//! `t` range then, past `[0, 1]`, and the net is the base net continued Natural past each
//! foot it reaches over ([`SideRows::grown`], the same polynomial on the homogeneous rows),
//! in the blend's own frame, before the flips and the placement. [`BlendNet`] is unchanged:
//! it keeps the certified section. The bound past a foot is the pin's
//! `max(eps, eps G + rounding) (1 + gamma_2)`, `eps` the section's certified bound,
//! `rounding` the continuation's ([`scx_nurbs_surface::SideExtension::extension`]) and
//! `G = T_m(x) (max W max V) / (min W min V)` ([`growth`]), `x = |2 te - t0 - t1| / (t1 - t0)`
//! for the end `te` over the source's `[t0, t1]`.
//!
//! Why `G` encloses the gap. At a fixed `s` the map `(s, t)` is separable, so with `W` the
//! section's weight and `V` the net's, `E = V (W S) - W (V B)` is one polynomial in `t` of
//! degree `m = d_S + d_B` (the section's degree in `t`, chord 1, circle 2, plus the net's
//! degree in `v`). On the source's range `|E| <= max W max V eps` by its certified bound;
//! past it, by Chebyshev's extremal property, any polynomial of degree `m` is at most its
//! largest value there times `T_m(x)`; and `|S - B| = |E| / (W V)` with every weight
//! positive (the continued net's least weight is checked, its convex hull bounds `V` from
//! below; `W` is 1 for the chord, `1 - 2 t (1 - t) (1 - c)` for the circle, at least 1 off
//! `(0, 1)`; a Gⁿ section's `A(t) B(t)^n C(t)^n`, bounded over the thumbweight's proved
//! interval by [`gn_weight_range`]). So `G` rests on three things: `eps` certified (an
//! unproven net's bound stays infinite), `S` and `B` single polynomials in `t` of those
//! degrees over the source (an exact chord, single circular arc or Gⁿ section of degree
//! `3 n + 1`, a net of one span down `v`), and the weights positive. A Gⁿ section's
//! thumbweight is the equal-area weight, enclosed over the face from the series its
//! certificate reads ([`BlendNet::thumbweight`], the pin's `recertify_with_thumbweight`); a
//! section whose weight is not enclosed (a middle-radius fullness, a net with joints or a
//! span not certified), a two-arc circle and a conic are refused by name.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::Affine;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use scx_num::certified::gamma;
use scx_nurbs_surface::{Boundary, ExactContinuity, Growth, SideRows};

use super::ProceduralError;
use super::base::mapped_net;

use crate::blend::{BlendNet, Section, order_of};
use crate::error::SurfaceError;

/// A blend's face: its net, placed (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct BlendSurface {
    base: Arc<BlendNet>,
    place: Affine,
    flip: [bool; 2],
    /// The section's `t` range past its feet (`[0, 1]` and more), in the base net's `v`;
    /// `None` on the section itself (module docs, "Across"). Everything that rebuilds a face
    /// from [`BlendSurface::base`], [`BlendSurface::place`] and [`BlendSurface::flip`]
    /// carries it or declines the face up front (PF1203):
    /// - the record (`scx_record::blend`) writes and reads it;
    /// - scx-offset `surface::identity` (a blend's offset as a blend) declines a face with it
    ///   up front, so the face's offset is [`crate::Definition::Offset`] of the whole face;
    /// - scx-offset `net::offset_net`, scx-blend `stand_in::surface_stands_for` and
    ///   `offset::folded` here read an offset's placement and flips, not a blend's: they keep
    ///   the offset's base surface whole, this field with it;
    /// - [`BlendSurface::extended`] along the spine refuses a face with it.
    across: Option<Extent1d>,
    net: Arc<NurbsSurface<3>>,
    bound: f64,
}

impl From<BlendNet> for BlendSurface {
    fn from(base: BlendNet) -> Self {
        Self::unplaced(Arc::new(base))
    }
}

impl BlendSurface {
    /// The blend's net under `place`, each direction negated where `flip` says, as a face
    /// stores it: the placement applied to the net once.
    ///
    /// # Errors
    ///
    /// Those of [`BlendSurface::transformed`].
    pub fn placed(base: BlendNet, place: &Affine, flip: [bool; 2]) -> Result<Self, SurfaceError> {
        Self::of(Arc::new(base), place, flip)
    }

    fn unplaced(base: Arc<BlendNet>) -> Self {
        Self {
            place: Affine::IDENTITY,
            flip: [false, false],
            net: Arc::new(base.net().clone()),
            bound: base.bound().unwrap_or(f64::INFINITY),
            across: None,
            base,
        }
    }

    /// [`BlendSurface::placed`] past the section's feet to `across` (module docs, "Across"),
    /// or on the section itself where `across` is `None`.
    ///
    /// # Errors
    ///
    /// Those of [`BlendSurface::placed`] and of [`BlendSurface::across_to`];
    /// [`SurfaceError::WeightVanishes`] where a weight of the continued net is not positive.
    pub fn placed_across(
        base: BlendNet,
        place: &Affine,
        flip: [bool; 2],
        across: Option<Extent1d>,
    ) -> Result<Self, SurfaceError> {
        let base = Arc::new(base);
        match across {
            None => Self::of(base, place, flip),
            Some(r) => Self::across_of(base, place, flip, r)?
                .map(|(s, _)| s)
                .ok_or(SurfaceError::WeightVanishes { workable: None }),
        }
    }

    /// The face of `base` placed by `place` and `flip`, past the feet to `across`, and the
    /// rounding bound of the rows made past them; `None` where a weight of the continued net
    /// is not positive. The net is continued in the blend's own frame, before the flips and
    /// the placement, so a face read back from its record is the face written, bit for bit.
    fn across_of(
        base: Arc<BlendNet>,
        place: &Affine,
        flip: [bool; 2],
        across: Extent1d,
    ) -> Result<Option<(Self, f64)>, SurfaceError> {
        let Some((grown, extension)) = Self::unplaced(base).across_to(across)? else {
            return Ok(None);
        };
        Ok(Some((grown.placed_as(place, flip)?, extension)))
    }

    /// This unplaced face continued past the feet to `across` (module docs, "Across"), and
    /// the largest rounding bound of the rows made past a foot; `None` where a weight of the
    /// continued net is not positive.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotExtendable`] across `v` for a range short of the feet, and for a
    /// section the bound does not cover (a Gⁿ, conic or two-arc one, or a net of more than
    /// one span down `v`); [`SurfaceError::NotExact`] where the continued net overflows;
    /// those of [`SideRows::of`] and [`SideRows::grown`].
    fn across_to(self, across: Extent1d) -> Result<Option<(Self, f64)>, SurfaceError> {
        let refuse = |kind| SurfaceError::NotExtendable {
            axis: ParamAxis::V,
            kind,
        };
        let source = &*self.net;
        let v = source.domain().y_interval();
        let (t0, t1) = (v.min(), v.max());
        if !(across.min() <= t0 && t1 <= across.max()) {
            return Err(refuse("blend section, to a range short of its feet"));
        }
        let kv = source.knot_vector(ParamAxis::V);
        let mut ends = kv.knots().to_vec();
        ends.dedup();
        if ends.len() != 2 {
            return Err(refuse(
                "blend section past its feet, a net of more than one span down v",
            ));
        }
        // the section's order (the pin's) and degree in t
        let (order, section_degree) = match self.base.blend().section() {
            Section::Chord => (0, 1),
            Section::Circle => (1, 2),
            Section::Smooth { order, .. } => {
                let n = order_of(order);
                (n, 3 * n + 1)
            }
            Section::Conic(_) => {
                return Err(refuse("blend section past its feet, a conic one"));
            }
        };
        let m = section_degree + kv.degree();
        // a Gⁿ section's thumbweight, enclosed over the face (worked out once per ask)
        let thumbweight = if order >= 2 {
            Some(self.base.thumbweight().ok_or_else(|| {
                refuse("blend section past its feet, a G^n one whose thumbweight is not enclosed")
            })?)
        } else {
            None
        };
        let eps = self.bound;
        let (v_hi, _) = net_weights(source);
        let mut net = source.clone();
        let (mut rounding, mut grown) = (0.0_f64, Vec::with_capacity(2));
        for (side, te) in [
            (Boundary::VMin, across.min()),
            (Boundary::VMax, across.max()),
        ] {
            let e = if side == Boundary::VMin {
                t0 - te
            } else {
                te - t1
            };
            if e <= 0.0 {
                continue;
            }
            let x = match SideRows::of(&net, side)?.grown(ExactContinuity::Natural, e)? {
                Growth::Grown(x) => *x,
                Growth::WeightNotPositive => return Ok(None),
                Growth::Unproved => return Err(SurfaceError::NotExact { workable: None }),
            };
            net = x.surface;
            rounding = rounding.max(x.extension);
            grown.push((te, x.extension));
        }
        let (_, v_lo) = net_weights(&net);
        if !(v_lo > 0.0 && v_hi.is_finite()) {
            return Ok(None);
        }
        let mut bound = eps;
        for (te, extension) in grown {
            let x = (2.0 * te - t0 - t1).abs() / (t1 - t0);
            let ext = if te < t0 { [te, t0] } else { [t1, te] };
            let w = match section_weight_range(order, [t0, t1], ext, thumbweight) {
                Ok(w) => w,
                Err(SectionWeight::Vanishes) => return Ok(None),
                Err(SectionWeight::NotProved) => {
                    return Err(SurfaceError::NotExact { workable: None });
                }
            };
            let g = growth(m, x, w, (v_hi, v_lo));
            bound = bound.max(eps.max(eps * g + extension) * (1.0 + gamma(2)));
        }
        Ok(Some((
            Self {
                net: Arc::new(net),
                bound,
                across: Some(across),
                ..self
            },
            rounding,
        )))
    }

    /// This face continued past the feet to `across` instead (its placement and flips kept),
    /// and the rounding bound of the rows made past a foot; `None` where a weight of the
    /// continued net is not positive.
    ///
    /// # Errors
    ///
    /// Those of [`BlendSurface::placed_across`].
    pub(crate) fn across_by(&self, across: Extent1d) -> Result<Option<(Self, f64)>, SurfaceError> {
        Self::across_of(Arc::clone(&self.base), &self.place, self.flip, across)
    }

    fn of(base: Arc<BlendNet>, place: &Affine, flip: [bool; 2]) -> Result<Self, SurfaceError> {
        Self::unplaced(base).placed_as(place, flip)
    }

    /// This unplaced face (no flips, no placement) flipped by `flip` and placed by `place`.
    fn placed_as(self, place: &Affine, flip: [bool; 2]) -> Result<Self, SurfaceError> {
        let mut s = self;
        for (axis, f) in [ParamAxis::U, ParamAxis::V].into_iter().zip(flip) {
            if f {
                s = s.reversed(axis);
            }
        }
        if *place == Affine::IDENTITY {
            return Ok(s);
        }
        // `mapped_net` refuses a bound that is not finite, so an unproven net's is mapped
        // as 0 (for the points' rounding check) and stays infinite.
        let proven = s.bound.is_finite();
        let (net, grown) = mapped_net(&s.net, if proven { s.bound } else { 0.0 }, place)?;
        Ok(Self {
            place: *place,
            net: Arc::new(net),
            bound: if proven { grown } else { f64::INFINITY },
            ..s
        })
    }

    /// The blend's net, with its definition and certificates.
    #[must_use]
    pub fn base(&self) -> &BlendNet {
        &self.base
    }

    /// The affine map applied to the net ([`Affine::IDENTITY`] until transformed).
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// Whether each direction `[u, v]` runs against the net's.
    #[must_use]
    pub const fn flip(&self) -> [bool; 2] {
        self.flip
    }

    /// The net the face carries, placed.
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// [`Self::net`] as the shared value held: the procedural surface over this blend holds
    /// the same `Arc` (AR-6).
    #[must_use]
    pub const fn shared_net(&self) -> &Arc<NurbsSurface<3>> {
        &self.net
    }

    /// The bound of the net's gap from the blend's surface at the same `uv`: certified where
    /// every span is, infinite where one is unproven ([`BlendNet::undecided`]).
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    pub(crate) fn eval<T: Trig>(&self, u: T, v: T) -> Point3<T> {
        let [x, y, z] = self.net.point_over([u, v], [Approach::Above; 2]);
        Point3::new(x, y, z)
    }

    pub(crate) fn jet<const D: usize>(
        &self,
        uv: Point2,
        side: [Approach; 2],
    ) -> SurfaceJet<Vec3, D> {
        self.net.jet::<D>([uv.x, uv.y], side).map_or_else(
            |_| SurfaceJet::from_fn(|_, _| Vec3::splat(f64::NAN)),
            |j| j.map(|[x, y, z]| Vec3::new(x, y, z)),
        )
    }

    pub(crate) fn domain(&self) -> UvDomain {
        let d = self.net.domain();
        UvDomain::new(
            ParamDomain::Bounded(d.x_interval()),
            ParamDomain::Bounded(d.y_interval()),
        )
    }

    /// The same face run the other way along `axis`: the net reversed exactly, the bound
    /// kept.
    pub(crate) fn reversed(&self, axis: ParamAxis) -> Self {
        let mut flip = self.flip;
        match axis {
            ParamAxis::U => flip[0] = !flip[0],
            ParamAxis::V => flip[1] = !flip[1],
        }
        Self {
            flip,
            net: Arc::new(self.net.reversed(axis)),
            ..self.clone()
        }
    }

    /// The image under `a`, on the same uv: the blend's net mapped by `a` after the
    /// placement, the bound grown ([`super::InVolume`]'s rule). An infinite bound stays
    /// infinite.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point
    /// overflows; [`SurfaceError::Procedural`] with [`ProceduralError::NotFinite`] where a
    /// certified bound grows past finite.
    pub(crate) fn transformed(&self, a: &Affine) -> Result<Self, SurfaceError> {
        let base = Arc::clone(&self.base);
        let place = *a * self.place;
        match self.across {
            None => Self::of(base, &place, self.flip),
            // the same net past the feet as this face's: its weights were positive
            Some(r) => Self::across_of(base, &place, self.flip, r)?
                .map(|(s, _)| s)
                .ok_or(SurfaceError::WeightVanishes { workable: None }),
        }
    }

    /// The section's `t` range past the feet, in the base net's `v` (`None`: the section
    /// itself).
    #[must_use]
    pub const fn across(&self) -> Option<Extent1d> {
        self.across
    }

    /// The face over a domain covering `to`: along `u` (the spine) the net edited to the
    /// wider run, only the spans it adds certified; along `v` (the section, whole already)
    /// refused. `None` where `to` lies in the domain.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotExtendable`] past `v`'s ends; [`SurfaceError::Procedural`] with
    /// [`ProceduralError::BlendNet`] where the edit has no station or section at a new end;
    /// those of [`BlendSurface::placed`].
    pub(crate) fn extended(&self, to: Extent2d) -> Result<Option<Self>, SurfaceError> {
        let d = self.net.domain();
        let (have, want) = (d.x_interval(), to.x_interval());
        let (hv, wv) = (d.y_interval(), to.y_interval());
        if wv.min() < hv.min() || wv.max() > hv.max() {
            return Err(SurfaceError::NotExtendable {
                axis: ParamAxis::V,
                kind: "blend section",
            });
        }
        if have.min() <= want.min() && want.max() <= have.max() {
            return Ok(None);
        }
        // the spine edit rebuilds the net on the section only (PF1203)
        if self.across.is_some() {
            return Err(SurfaceError::NotExtendable {
                axis: ParamAxis::U,
                kind: "blend spine, on a face continued past its feet",
            });
        }
        let wide = have.union(want);
        // The surface's u is the net's, negated where flipped, and the net's is the spine's
        // t through its leader (a revolution net's arcs map)
        let (lo, hi) = if self.flip[0] {
            (-wide.max(), -wide.min())
        } else {
            (wide.min(), wide.max())
        };
        let leader = self.base.leader();
        let along = Extent1d::new(leader.t(lo), leader.t(hi))
            .ok_or(SurfaceError::Procedural(ProceduralError::NotFinite))?;
        let base = self
            .base
            .edited(along, &mut Budget::unlimited(), &Stop::new())
            .map_err(|e| SurfaceError::Procedural(ProceduralError::BlendNet(e)))?;
        Self::placed(base, &self.place, self.flip).map(Some)
    }
}

/// `T_m(x) (max W max V) / (min W min V)`, rounded up (the pin's
/// `blend::fillet_section::continuation::growth`): the growth of a distance proved on the
/// section's range at the farthest point `x` of its continuation, `m` the sum of the
/// section's and the net's degrees in `t`, `w` and `v` the (largest, least) of the section's
/// weight ([`section_weight_range`]) and the net's ([`net_weights`]).
fn growth(m: usize, x: f64, (w_hi, w_lo): (f64, f64), (v_hi, v_lo): (f64, f64)) -> f64 {
    chebyshev(m, x) * (w_hi * v_hi) / (w_lo * v_lo) * (1.0 + gamma(4 * m + 16))
}

/// Why a section's weight has no range past its feet.
enum SectionWeight {
    /// It vanishes there (the pin's `ExtendRefusal::WeightVanishes`).
    Vanishes,
    /// Its bounds are not finite and positive (the pin's `SectionWeightPositive` not proved).
    NotProved,
}

/// The section's weight `W(t)` of order `order` (0 the chord, 1 the circle, `n >= 2` a Gⁿ
/// section; the pin's `continuation::section_weight_range`): its largest value over
/// `certified`, the `t` range the distance is proved on, and its least over `ext`, the
/// continuation's. The chord's is 1; the circle's `1 - 2 t (1 - t) (1 - c)` is at most
/// `1 + 2 max(0, t (t - 1))` (1 on `[0, 1]`) and at least 1 off `(0, 1)`, above 1/2 on it; a
/// Gⁿ section's is [`gn_weight_range`] over `thumbweight`, the thumbweight's proved interval
/// (given for a Gⁿ section only).
fn section_weight_range(
    order: usize,
    certified: [f64; 2],
    ext: [f64; 2],
    thumbweight: Option<Ivl>,
) -> Result<(f64, f64), SectionWeight> {
    match (order, thumbweight) {
        (0, _) => Ok((1.0, 1.0)),
        (1, _) => {
            let off = |t: f64| (t * (t - 1.0)).max(0.0);
            let hi = 1.0 + 2.0 * off(certified[0]).max(off(certified[1]));
            let lo = if ext[0] < 1.0 && ext[1] > 0.0 {
                0.5
            } else {
                1.0
            };
            Ok((hi, lo))
        }
        (n, Some(w)) if w.lo.is_finite() && w.hi.is_finite() && w.lo <= w.hi => {
            gn_weight_range(n, certified, ext, [w.lo, w.hi])
        }
        _ => Err(SectionWeight::NotProved),
    }
}

/// A Gⁿ section's weight `W(t) = A(t) B(t)^n C(t)^n` (`A = (1 - t)^(n+1) + t^(n+1)`,
/// `B = 1 - w + w t`, `C = 1 - w t`, `w` the thumbweight in `w`; the pin's
/// `continuation::gn_weight_range`): its largest value over the source's `t` range `src` and
/// its least over the continuation's `ext`, rounded outward. `A` grows with `|t - 1/2|`
/// (`A' = (n + 1) (t^n - (1 - t)^n)`, of the sign of `t - 1/2`), so its extremes on an
/// interval are at the points farthest from and nearest to 1/2; `B` and `C` are bilinear in
/// `(t, w)`, so their extremes on a box are at its corners. A corner of the continuation's
/// box where `B` or `C` is not positive is a weight that vanishes there.
fn gn_weight_range(
    n: usize,
    src: [f64; 2],
    ext: [f64; 2],
    w: [f64; 2],
) -> Result<(f64, f64), SectionWeight> {
    let exp = i32::try_from(n).map_err(|_| SectionWeight::NotProved)?;
    let a = |t: f64| fmath::powi(1.0 - t, exp + 1) + fmath::powi(t, exp + 1);
    let far = |[x, y]: [f64; 2]| {
        if (x - 0.5).abs() >= (y - 0.5).abs() {
            x
        } else {
            y
        }
    };
    let near = |[x, y]: [f64; 2]| {
        if x <= 0.5 && y >= 0.5 {
            0.5
        } else if (x - 0.5).abs() <= (y - 0.5).abs() {
            x
        } else {
            y
        }
    };
    // `B` and `C` at the box's corners `(t, w)`
    let corners = |[t0, t1]: [f64; 2]| {
        let at = [(t0, w[0]), (t0, w[1]), (t1, w[0]), (t1, w[1])];
        (
            at.map(|(t, wt)| 1.0 - wt + wt * t),
            at.map(|(t, wt)| 1.0 - wt * t),
        )
    };
    let (bs, cs) = corners(src);
    let mag = |x: &[f64; 4]| x.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let hi = a(far(src)) * fmath::powi(mag(&bs), exp) * fmath::powi(mag(&cs), exp);
    let (be, ce) = corners(ext);
    let least = |x: &[f64; 4]| x.iter().fold(f64::INFINITY, |m, &v| m.min(v));
    let (bl, cl) = (least(&be), least(&ce));
    if !(bl > 0.0 && cl > 0.0) {
        return Err(SectionWeight::Vanishes);
    }
    let lo = a(near(ext)) * fmath::powi(bl, exp) * fmath::powi(cl, exp);
    // each a product of 3 n + 2 roundings at most: up and down by gamma_(4 n + 8)
    let g = gamma(4 * n + 8);
    let (hi, lo) = (hi * (1.0 + g), lo * (1.0 - g));
    if !(hi.is_finite() && lo > 0.0) {
        return Err(SectionWeight::NotProved);
    }
    Ok((hi, lo))
}

/// `T_m(x)` for `x >= 1` (`|x|` taken), by its recurrence (every term positive and
/// increasing there), rounded up (the pin's `continuation::chebyshev`).
fn chebyshev(m: usize, x: f64) -> f64 {
    let x = x.abs().max(1.0);
    if m == 0 {
        return 1.0;
    }
    let (mut prev, mut cur) = (1.0_f64, x);
    for _ in 1..m {
        let next = 2.0 * x * cur - prev;
        prev = cur;
        cur = next;
    }
    cur * (1.0 + gamma(3 * m + 3))
}

/// The largest and least control weight of a net (1 for a polynomial one): the `V` of
/// [`growth`] (the pin's `continuation::net_weights`).
fn net_weights(net: &NurbsSurface<3>) -> (f64, f64) {
    net.weights().map_or((1.0, 1.0), |w| {
        w.points()
            .iter()
            .fold((0.0_f64, f64::INFINITY), |(hi, lo), &x| {
                (hi.max(x), lo.min(x))
            })
    })
}
