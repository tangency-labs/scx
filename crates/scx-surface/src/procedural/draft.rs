// Written for solidcorex. Apache-2.0.
//! [`DraftWall`]: the wall a profile curve sweeps when it is extruded with a draft, every
//! point of the curve moving to its left in proportion to the height (research 78 §5.5, task
//! TA3).
//!
//! # The definition
//!
//! With `G(u)` the generator, `k` the unit direction, `t` the slope (the tangent of the draft
//! angle) and `n(u) = (k x G'(u)) / |k x G'(u)|` the generator's left normal looking down `k`:
//!
//! `S(u, v) = place(G(u) + v (k + t n(u)))`.
//!
//! For a generator in a plane square to `k`, the section at height `v` is the generator's
//! planar offset by `t v` to its left (inward for a counter-clockwise outer loop and a
//! positive `t`, as research 78's taper signs it), raised by `v`: a line's wall is a plane,
//! a circle's a cone, an ellipse's the ruled surface of its offsets. `u` is the generator's
//! parameter (a conic's quarter-arc parameter, as [`super::Extrusion`]'s), `v` the height.
//! `place` is the identity until the surface is transformed. A generator off that plane is
//! read through the same formula; the fold check below is exact for it too.
//!
//! A point reads the generator and its first derivative in one evaluation in a dual number
//! ([`D1`]) over the caller's scalar, so an enclosure over a box (each direction cut at the
//! generator's breaks) is the same code in intervals and a jet the same code in a truncated
//! series.
//!
//! # Folds
//!
//! `S_u = G' + v t n'` and `S_v = k + t n`. With `c = k x G'`, `n' = mu tau` for the unit
//! `tau = n x k` and `S_u x S_v` is
//! `-(alpha + v t mu) n + t (alpha + v t mu) k - t (G'.k) tau`, `alpha = |c|`, so the wall
//! keeps the generator's side exactly where `alpha + v t mu > 0`. Multiplied by `|c|^2`:
//!
//! `Phi(u, v) = |c|^3 - v t k . (G' x G'')`,
//!
//! which for a plane curve is `|G'|^3 (1 - v t kappa)`, `kappa` the signed curvature: the wall
//! folds where the offset passes a radius of curvature on its side. `Phi` is linear in `v`, so
//! it is positive over the heights exactly where it is positive at both ends. [`DraftWall::new`]
//! encloses it over pieces of the generator's range (cut at its breaks), natural and centred
//! on the piece's middle (the generator read in a dual of a dual of a dual), and bisects: a
//! piece proved positive at both heights is clear; a piece whose middle is not proved positive
//! even as a point is refused, [`ProceduralError::SelfIntersecting`] with about the least radius
//! of curvature on that side near it and where that is ([`tightest_near`]: an estimate, another
//! fold may start sooner); past [`MAX_DRAFT_PIECES`] the wall is kept with [`Fold::Undecided`]. A
//! generator whose tangent runs along `k` (or vanishes) at a piece's middle has no wall there,
//! [`ProceduralError::NoNormal`]. Nothing is sampled. A self-intersection that is not local
//! (two far parts of the wall meeting, as a taper's walls do at an event) is not decided here.
//!
//! # The net
//!
//! `FT7`'s certified fit ([`approximate`]) of the definition over the generator's range and
//! the heights, cubic in `u` and linear in `v` (the definition is linear in `v`, so the fit's
//! `v` direction is exact and only `u` is split), aimed at the aim its maker states
//! ([`DraftWall::new`]), the generator's breaks its breaks. As for a path sweep, its work is bounded by
//! `FT7`'s constant cap, and where the certificate stops past the aim the net is kept with the
//! bound reached ([`NetProof::Unproven`](super::NetProof::Unproven)). `to_nurbs` refuses it.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::base::placed;
use super::dual::D1;
use super::path::profile_breaks;
use super::series::Ser;
use super::{Fold, Generator, ProceduralError, Profile, Shape};
use crate::approximate::BoxJet;
use crate::approximate::{Ended, SurfaceAim, SurfaceFn, approximate};
use scx_curve::Curve;
use scx_num::jet::SurfaceJet;

/// The pieces the fold check bisects the generator's range into before the wall is kept
/// with [`Fold::Undecided`]. The check is one-dimensional and its centred form converges
/// quadratically, so a margin of `m` of the least radius needs pieces about `sqrt(m)` of the
/// range: a margin of `1e-6` about a thousand.
pub const MAX_DRAFT_PIECES: usize = 1 << 12;

/// Asks `stop`, then charges `n` to `budget`: before the work they are for.
pub(super) fn pay(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), ProceduralError> {
    stop.check().map_err(|e| ProceduralError::Fit(e.into()))?;
    budget
        .charge(n as u64)
        .map_err(|e| ProceduralError::Fit(e.into()))?;
    #[cfg(test)]
    crate::blend::seen::one();
    Ok(())
}

/// What a walk over a profile reads: the knots and control points of a NURBS generator.
fn numbers(profile: &Profile) -> usize {
    match &profile.shape {
        Shape::Nurbs(n) => n.knots().len() + n.points().len(),
        Shape::Closed(_) | Shape::Meridian(_) => 1,
    }
}

/// A drafted wall: its generator, direction, slope and heights (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct DraftWall {
    pub(super) profile: Profile,
    up: UnitVec3,
    slope: f64,
    heights: Extent1d,
    aim: f64,
    fold: Fold,
    place: Affine,
    /// Whether the wall closes smoothly across its generator's ends ([`closes`]).
    closes: bool,
}

impl DraftWall {
    /// `generator` over `range` (its own parameter; radians for a circle or ellipse, whole
    /// quarter turns) raised along `up` over `heights`, each point moving to its left by
    /// `slope` times the height (`slope` the tangent of the draft angle; positive leans to
    /// the left of the generator looking down `up`, negative to its right); its net fitted
    /// within `aim` when the surface is made. The caller states the aim from its own
    /// resolution (the taper's walls within a tenth of the zone, solidcore's bound for a
    /// drafted extrusion's wall).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] (`Unsupported`) for a parabola or hyperbola;
    /// `Refused`: [`ProceduralError::Range`] (either range), [`ProceduralError::NotFinite`]
    /// for a direction, slope or aim not finite (or an aim not above 0),
    /// [`ProceduralError::ZeroDirection`],
    /// [`ProceduralError::NoNormal`] where the generator's tangent runs along `up`, and
    /// [`ProceduralError::SelfIntersecting`] where the wall folds over the heights.
    pub fn new(
        generator: &Curve,
        range: Extent1d,
        up: Vec3,
        slope: f64,
        heights: Extent1d,
        aim: Length,
    ) -> Result<Self, ProceduralError> {
        let aim = aim.mm();
        if !(up.is_finite() && aim.is_finite() && aim > 0.0) {
            return Err(ProceduralError::NotFinite);
        }
        let up = up.normalized().ok_or(ProceduralError::ZeroDirection)?;
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let profile = Profile::new(generator, range)?;
        Self::stated(profile, up, slope, heights, aim, budget, stop)
    }

    /// The wall of a generator stated as its definition holds it ([`DraftWall::generator`]),
    /// over `range` in the definition's own `u` ([`DraftWall::range`]: whole quarter arcs
    /// `k / 4` for a conic), raised along `up` over `heights` with `slope`, its net fitted
    /// within `aim` (mm): the definition a record states, rebuilt to the bit. It is never
    /// placed; a record places it by [`Procedural::transformed`](super::Procedural::transformed).
    ///
    /// # Errors
    ///
    /// As [`DraftWall::new`]; [`ProceduralError::NotFinite`] for a generator that is not
    /// finite or an aim that is not finite and positive, [`ProceduralError::ZeroDirection`]
    /// for a line's zero direction, and [`ProceduralError::Range`] for a conic's range that
    /// is not 1 to 4 whole quarter arcs.
    pub fn from_generator(
        generator: &Generator,
        range: Extent1d,
        up: UnitVec3,
        slope: f64,
        heights: Extent1d,
        aim: f64,
    ) -> Result<Self, ProceduralError> {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        Self::from_generator_within(generator, range, up, slope, heights, aim, budget, stop)
    }

    /// [`DraftWall::from_generator`] within `budget`, ended by `stop`: a unit for each piece the
    /// fold check asks, and for each knot and control point of a NURBS generator before it is cut
    /// into them and again before its two ends are compared.
    ///
    /// # Errors
    ///
    /// As [`DraftWall::from_generator`]; [`ProceduralError::Fit`] of kind `Exhausted` when the
    /// budget runs out and `Cancelled` when `stop` is set.
    #[expect(
        clippy::too_many_arguments,
        reason = "the definition's parts, and the work"
    )]
    pub fn from_generator_within(
        generator: &Generator,
        range: Extent1d,
        up: UnitVec3,
        slope: f64,
        heights: Extent1d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        if !(aim.is_finite() && aim > 0.0) {
            return Err(ProceduralError::NotFinite);
        }
        let profile = Profile::of_generator(generator, range)?;
        Self::stated(profile, up, slope, heights, aim, budget, stop)
    }

    /// The unplaced wall of `profile`, its slope and heights checked.
    fn stated(
        profile: Profile,
        up: UnitVec3,
        slope: f64,
        heights: Extent1d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        if !slope.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        let (h0, h1) = (heights.min(), heights.max());
        if !(h0.is_finite() && h1.is_finite()) || h0 >= h1 {
            return Err(ProceduralError::Range { min: h0, max: h1 });
        }
        let place = Affine::IDENTITY;
        Self::of(profile, up, slope, heights, aim, place, budget, stop)
    }

    /// The wall from its parts, after the fold check.
    #[expect(
        clippy::too_many_arguments,
        reason = "the definition's parts, and the work"
    )]
    fn of(
        profile: Profile,
        up: UnitVec3,
        slope: f64,
        heights: Extent1d,
        aim: f64,
        place: Affine,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let cap = MAX_DRAFT_PIECES;
        let fold = fold(&profile, up, slope, heights, cap, budget, stop)?;
        pay(budget, stop, numbers(&profile))?;
        let closes = closes(&profile, up);
        Ok(Self {
            profile,
            up,
            slope,
            heights,
            aim,
            fold,
            place,
            closes,
        })
    }

    /// Whether the wall closes on itself smoothly across its generator's two ends
    /// ([`closes`]): its `u` is then periodic, one range long, and its net is closed there.
    #[must_use]
    pub const fn closes(&self) -> bool {
        self.closes
    }

    /// Whether a wall of `generator` in a plane square to its direction has its net ruled
    /// between the generator's planar offsets, exact in `v` (row `PF2469`, the pin's taper
    /// wall): a polynomial NURBS curve of degree at most
    /// [`FIT_DEGREE`](scx_curve::offset_hermite::FIT_DEGREE). Its rows are fitted within the
    /// aim the maker states, the rest of the wall within it in both directions (module docs).
    #[must_use]
    pub fn ruled_generator(generator: &Curve) -> bool {
        matches!(generator, Curve::Nurbs(n) if ruled::polynomial(n))
    }

    /// The direction the wall rises along: `S_v` less the lean.
    #[must_use]
    pub const fn up(&self) -> UnitVec3 {
        self.up
    }

    /// The slope: the lean to the generator's left per unit of height.
    #[must_use]
    pub const fn slope(&self) -> f64 {
        self.slope
    }

    /// The heights: the range of `v`.
    #[must_use]
    pub const fn heights(&self) -> Extent1d {
        self.heights
    }

    /// The generator, as the definition holds it (a conic's semi-diameters, a line's
    /// direction per unit of `u`), before [`DraftWall::place`].
    #[must_use]
    pub fn generator(&self) -> Generator {
        self.profile.generator()
    }

    /// The generator's range in the surface's `u`.
    #[must_use]
    pub const fn range(&self) -> Extent1d {
        self.profile.range
    }

    /// The aim the net is fitted within (mm), as the maker stated it ([`DraftWall::new`]).
    #[must_use]
    pub const fn aim(&self) -> f64 {
        self.aim
    }

    /// What the fold check proved over the generator's range and the heights.
    #[must_use]
    pub const fn fold(&self) -> Fold {
        self.fold
    }

    /// The affine map applied after the definition ([`Affine::IDENTITY`] until the surface
    /// is transformed).
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// `S(u, v)` in any [`Trig`] scalar, the generator's formulas those of the arc holding
    /// `near` (a NURBS generator's span picked by `side`).
    /// On a wall that closes, every turn of `u` is its own ([`DraftWall::home`]).
    pub(crate) fn eval<T: Trig>(&self, u: T, v: T, near: f64, side: Approach) -> Point3<T> {
        if self.closes && self.past(u) {
            return self.home(
                u,
                side,
                |u, side| {
                    let (g, w) = self.column(u, near, side);
                    self.at(g, w, v)
                },
                join_points,
            );
        }
        let (g, w) = self.column(u, near, side);
        self.at(g, w, v)
    }

    /// The wall's line at `u`, `S(u, v) = g + v w` before the placement: the generator's
    /// point `g` and the rise `w = k + t n(u)`, in any [`Trig`] scalar, the generator's
    /// formulas those of the arc holding `near`. Neither depends on `v`, so a run of samples
    /// along one iso-`u` line reads the generator once ([`DraftWall::at`]); [`DraftWall::eval`]
    /// is the two composed, so both give the same bits. `u` is the generator's own: a caller
    /// past the range of a wall that closes takes it there first ([`DraftWall::home_at`]).
    pub(crate) fn column<T: Trig>(&self, u: T, near: f64, side: Approach) -> (Point3<T>, Vec3<T>) {
        let g = self.profile.point_on(D1::u(u), near, side);
        self.rise(
            Point3::new(g.x.v, g.y.v, g.z.v),
            Vec3::new(g.x.du, g.y.du, g.z.du),
        )
    }

    /// Whether `u` has an end past the generator's range.
    #[inline]
    fn past<T: Trig>(&self, u: T) -> bool {
        let (lo, hi) = u.ends();
        lo < self.profile.range.min() || hi > self.profile.range.max()
    }

    /// The parameter and side of the generator that the wall's line at `u` is read at:
    /// themselves, or on a wall that closes the ones [`DraftWall::home`] moves them to.
    #[inline]
    pub(super) fn home_at(&self, u: f64, side: Approach) -> (f64, Approach) {
        if self.closes && self.past(u) {
            self.home(u, side, |u, side| (u, side), |a, _| a)
        } else {
            (u, side)
        }
    }

    /// The period of `u` and its start: the generator's range where the wall closes
    /// ([`DraftWall::closes`]), as [`Procedural::domain`](super::Procedural::domain) states it.
    pub(super) fn turn(&self) -> Option<ParamDomain> {
        let r = self.profile.range;
        (self.closes)
            .then(|| ParamDomain::periodic(r.max() - r.min(), r.min()))
            .flatten()
    }

    /// `read` at `u` moved by whole periods into the generator's range, where the wall closes
    /// and `u` lies past it: the parts of a wide `u` in each copy it meets, joined.
    /// The pin's `EvalSurface::wrap`: a parameter in the range is kept, its two ends included (row
    /// `PF8949`: the generator read past its knots runs on along its end span, which is no
    /// part of a closed wall, and no enclosure that takes `u` into the period held it). `u` is
    /// moved by the domain's own reduction ([`ParamDomain::turned_to`], for a box
    /// [`ParamDomain::turned_back`]), as the enclosures move theirs, and keeps its derivatives.
    // Out of line: a point on the wall's own turn pays the test alone.
    #[cold]
    #[inline(never)]
    fn home<T: Trig, R>(
        &self,
        u: T,
        side: Approach,
        read: impl Fn(T, Approach) -> R,
        join: impl Fn(R, R) -> R,
    ) -> R {
        let (lo, hi) = u.ends();
        let turn = self.turn();
        let Some((turn, first, last)) = turn.and_then(|d| Some((d, d.turns(lo)?, d.turns(hi)?)))
        else {
            // not finite: undefined, as the generator reads it
            return read(u, side);
        };
        let r = self.profile.range;
        // the lower end moved, and `u` from there, which keeps its derivatives
        let from = u - T::lift(lo);
        let back = |k: f64| {
            if lo == hi {
                let at = turn.turned_to(lo, k).clamp(r.min(), r.max());
                return (T::lift(at) + from).clip(at, at);
            }
            let at = turn.turned_back(Ivl::from(lo), k);
            (from + T::lift(at.lo).join(T::lift(at.hi))).clip(r.min(), r.max())
        };
        if lo == hi {
            // a cut between two copies read from below is the end of the lower one
            let at = back(first);
            return if side == Approach::Below && at.ends().0 <= r.min() {
                read(back(first - 1.0), side)
            } else {
                read(at, side)
            };
        }
        let mut out = read(back(first), side);
        if last > first {
            // every copy between the first and the last is met whole: one stands for them
            if last > first + 1.0 {
                out = join(out, read(back(first + 1.0), side));
            }
            out = join(out, read(back(last), side));
        }
        out
    }

    /// [`DraftWall::column`] over the box `u` as a jet of total order `W - 1`, from one reading
    /// of the generator in a jet `V = W + 1` (one order higher): its point is that jet to
    /// order `W - 1` and `G'` its `u` partial, exact to the same order. [`DraftWall::column`]
    /// reads the generator in a dual of jets, which carries `G` and `G'` as two jets of
    /// order `W - 1` and costs about twice as much (row `PF2052`: the certified fit's
    /// enclosures over its boxes are most of a drafted spline wall's build).
    pub(crate) fn column_jet<const V: usize, const W: usize>(
        &self,
        u: Ivl,
        near: f64,
    ) -> (Point3<BoxJet<W>>, Vec3<BoxJet<W>>) {
        if self.closes && self.past(u) {
            return self.home(
                u,
                Approach::Above,
                |u, _| self.line_of::<V, W>(self.profile.box_jet(u, near)),
                |a, b| (join_points(a.0, b.0), join_vecs(a.1, b.1)),
            );
        }
        self.line_of::<V, W>(self.profile.box_jet(u, near))
    }

    /// The wall's line from the generator's point as a jet in `u` of one order more:
    /// [`Self::rise`] with one reciprocal root in place of a root and a division for each
    /// coordinate, each of which composes a series with the jet (PF8349).
    fn line_of<const V: usize, const W: usize>(
        &self,
        g: Point3<BoxJet<V>>,
    ) -> (Point3<BoxJet<W>>, Vec3<BoxJet<W>>) {
        let gp = Vec3::new(g.x.partial(0), g.y.partial(0), g.z.partial(0));
        let k = self.up.as_vec().map(Ring::lift);
        let c = k.cross(gp);
        let r = c.dot(c).recip_sqrt();
        let n = (c * r).map(|x| x.clip(-1.0, 1.0));
        (
            Point3::new(g.x.to_order(), g.y.to_order(), g.z.to_order()),
            k + n * Ring::lift(self.slope),
        )
    }

    /// [`DraftWall::column`] at `u` to first order in `u`, from the generator's jet at `u`
    /// (its point and first two derivatives, the NURBS span picked by `side`): the series
    /// are seeded with them, where [`DraftWall::column`] reads the generator in a dual of
    /// series. The same line to rounding, at a fraction of the cost: it is what a wall's
    /// mass reads once per iso-`u` line (PF1689).
    pub(crate) fn column_first(
        &self,
        u: f64,
        side: Approach,
    ) -> (Point3<Ser<f64, 2>>, Vec3<Ser<f64, 2>>) {
        let j = self.profile.jet::<2>(u, side);
        let [d1, d2] = j.d;
        let s = |x: f64, dx: f64| Ser::<f64, 2>::variable(x, dx, 0, 1);
        self.rise(
            Point3::new(s(j.point.x, d1.x), s(j.point.y, d1.y), s(j.point.z, d1.z)),
            Vec3::new(s(d1.x, d2.x), s(d1.y, d2.y), s(d1.z, d2.z)),
        )
    }

    /// The line from the generator's point `g` and derivative `gp`: `g` and the rise
    /// `w = k + t n`, `n` the unit `k x G'`.
    fn rise<T: Trig>(&self, g: Point3<T>, gp: Vec3<T>) -> (Point3<T>, Vec3<T>) {
        let l = T::lift;
        let k = self.up.as_vec().map(l);
        let c = k.cross(gp);
        let len = c.dot(c).sqrt();
        // Each component of a unit vector is in [-1, 1]: a free tightening of an enclosure.
        let n = Vec3::new(
            (c.x / len).clip(-1.0, 1.0),
            (c.y / len).clip(-1.0, 1.0),
            (c.z / len).clip(-1.0, 1.0),
        );
        (g, k + n * l(self.slope))
    }

    /// The wall's line over a range of `u` in [`D1`] over [`Ivl`], from the generator's
    /// point and first two derivatives enclosed over that range (`g`, `g1`, `g2`): `g`
    /// carrying `G'`, and the rise `w = k + t n` carrying `t n'`, with `c = k x G'`,
    /// `n = c / |c|` and `n' = (k x G'' - n (n . k x G'')) / |c|`. [`DraftWall::at`] then
    /// encloses `S_u` and `S_v`. ([`DraftWall::column`] read in a dual does not: a NURBS
    /// generator over several spans is enclosed from its control points, which pass no
    /// partials.)
    pub(crate) fn column_over(
        &self,
        g: Point3<Ivl>,
        g1: Vec3<Ivl>,
        g2: Vec3<Ivl>,
    ) -> (Point3<D1<Ivl>>, Vec3<D1<Ivl>>) {
        let k = self.up.as_vec().map(Ivl::from);
        let c = k.cross(g1);
        let len = c.dot(c).sqrt();
        let n = Vec3::new(
            (c.x / len).clip(-1.0, 1.0),
            (c.y / len).clip(-1.0, 1.0),
            (c.z / len).clip(-1.0, 1.0),
        );
        let turn = k.cross(g2);
        let dn = (turn - n * n.dot(turn)) * (Ivl::from(1.0) / len);
        let t = Ivl::from(self.slope);
        let (w, dw) = (k + n * t, dn * t);
        let along_u = |v: Ivl, du: Ivl| D1 {
            v,
            du,
            dv: Ivl::from(0.0),
        };
        (
            Point3::new(along_u(g.x, g1.x), along_u(g.y, g1.y), along_u(g.z, g1.z)),
            Vec3::new(along_u(w.x, dw.x), along_u(w.y, dw.y), along_u(w.z, dw.z)),
        )
    }

    /// [`DraftWall::column_over`] of a conic or line generator over `u`, within the arc that
    /// holds `near`: its jet over `u` to the second order ([`Profile::box_jet`]), which
    /// encloses `G`, `G'` and `G''` there.
    pub(crate) fn closed_column_over(&self, u: Ivl, near: f64) -> (Point3<D1<Ivl>>, Vec3<D1<Ivl>>) {
        let g = self.profile.box_jet::<3>(u, near);
        let j = BoxJet::partials::<3, 2>(&[g.x, g.y, g.z]);
        let d = |i: usize| Vec3::from_array(j.get(i, 0).unwrap_or([Ivl::whole(); 3]));
        let p = d(0);
        self.column_over(Point3::new(p.x, p.y, p.z), d(1), d(2))
    }

    /// `[S, S_u, S_v]` at `v` from a first-order line at `u` ([`DraftWall::column_first`]):
    /// `g + w v`, `g' + w' v` and `w`, placed. [`DraftWall::at`] in series stored to the
    /// first order gives these values, but its product also adds the zero terms of `v` as a
    /// series: in plain numbers they are the same bits, up to the sign of a zero (PF1689: the
    /// line is read at every inner node of a wall's mass).
    pub(crate) fn at_first(
        &self,
        g: Point3<Ser<f64, 2>>,
        w: Vec3<Ser<f64, 2>>,
        v: f64,
    ) -> [Vec3; 3] {
        let c =
            |p: Vec3<Ser<f64, 2>>, i: usize| Vec3::new(p.x.at(i, 0), p.y.at(i, 0), p.z.at(i, 0));
        let (g0, g1) = (c(g.to_vec(), 0), c(g.to_vec(), 1));
        let (w0, w1) = (c(w, 0), c(w, 1));
        let (p, su, sv) = (g0 + w0 * v, g1 + w1 * v, w0);
        if self.place == Affine::IDENTITY {
            [p, su, sv]
        } else {
            let p = self.place.apply(Point3::new(p.x, p.y, p.z));
            [
                Vec3::new(p.x, p.y, p.z),
                self.place.apply_vec(su),
                self.place.apply_vec(sv),
            ]
        }
    }

    /// `S(u, v)` from the line at `u` ([`DraftWall::column`]): `g + w v`, placed.
    pub(crate) fn at<T: Trig>(&self, g: Point3<T>, w: Vec3<T>, v: T) -> Point3<T> {
        let p = g + w * v;
        if self.place == Affine::IDENTITY {
            p
        } else {
            placed(&self.place, p)
        }
    }

    /// The same wall run the other way along `axis`, `S'(-u, v) = S(u, v)` (or in `v`),
    /// exactly: in `u` the generator reversed and the slope negated (its left is the old
    /// right); in `v` the direction and the heights negated, the slope kept.
    pub(crate) fn reversed(&self, axis: ParamAxis) -> Self {
        match axis {
            ParamAxis::U => Self {
                profile: self.profile.reversed(),
                slope: -self.slope,
                ..self.clone()
            },
            ParamAxis::V => Self {
                up: -self.up,
                heights: Extent1d::new(-self.heights.max(), -self.heights.min())
                    .unwrap_or(self.heights),
                ..self.clone()
            },
        }
    }

    /// The wall placed by `place` in place of its own placement (the fold check kept: an
    /// invertible map keeps a regular surface regular).
    pub(super) fn placed(&self, place: Affine) -> Self {
        Self {
            place,
            ..self.clone()
        }
    }

    /// The same wall over a domain that covers `to`, its generator continued by
    /// [`Profile::extended`] and its heights widened, with the joints a continued NURBS
    /// generator left; `None` where `to` lies in the domain.
    pub(crate) fn extended(
        &self,
        to: Extent2d,
    ) -> Result<Option<(Self, Vec<f64>)>, crate::SurfaceError> {
        let (tu, tv) = (to.x_interval(), to.y_interval());
        // Every turn of a wall that closes is the wall already; past a period it has no more.
        let profile = match self.turn() {
            Some(d) if super::within(d, tu) => None,
            Some(_) => {
                return Err(crate::SurfaceError::OutsideDomain {
                    axis: ParamAxis::U,
                    min: tu.min(),
                    max: tu.max(),
                });
            }
            None => self.profile.extended(ParamAxis::U, tu)?,
        };
        let wide = !(self.heights.min() <= tv.min() && tv.max() <= self.heights.max());
        if profile.is_none() && !wide {
            return Ok(None);
        }
        let (profile, at) = profile.unwrap_or_else(|| (self.profile.clone(), Vec::new()));
        let heights = if wide {
            self.heights.union(tv)
        } else {
            self.heights
        };
        let w = Self::of(
            profile,
            self.up,
            self.slope,
            heights,
            self.aim,
            self.place,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map_err(crate::SurfaceError::Procedural)?;
        Ok(Some((w, at)))
    }
}

fn join_points<T: Trig>(a: Point3<T>, b: Point3<T>) -> Point3<T> {
    Point3::new(a.x.join(b.x), a.y.join(b.y), a.z.join(b.z))
}

fn join_vecs<T: Trig>(a: Vec3<T>, b: Vec3<T>) -> Vec3<T> {
    Vec3::new(a.x.join(b.x), a.y.join(b.y), a.z.join(b.z))
}

/// Whether the wall of `profile` along `up` closes on itself smoothly across the profile's
/// two ends: a NURBS generator over its whole domain whose extrusion along `up` (degree 1,
/// its rows `G` and `G + up`) closes smoothly there
/// ([`NurbsSurface::with_smooth_periods`]: the ends one point to rounding, their first
/// derivatives one direction). `S` reads only `G` and the direction of `G'`, so the wall's
/// two ends are one smooth surface too. A conic's whole turn is periodic by its own domain.
fn closes(profile: &Profile, up: UnitVec3) -> bool {
    let Shape::Nurbs(g) = &profile.shape else {
        return false;
    };
    let k = up.as_vec();
    let mut points = Vec::with_capacity(2 * g.points().len());
    for &[x, y, z] in g.points() {
        points.extend([[x, y, z], [x + k.x, y + k.y, z + k.z]]);
    }
    let weights = g
        .weights()
        .map(|w| Net::new(w.len(), 2, w.iter().flat_map(|&x| [x, x]).collect()));
    let (Ok(v), Ok(net)) = (
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]),
        Net::new(g.points().len(), 2, points),
    ) else {
        return false;
    };
    let Ok(weights) = weights.transpose() else {
        return false;
    };
    NurbsSurface::new(g.knot_vector().clone(), v, net, weights).is_ok_and(|s| {
        Arc::new(s)
            .with_smooth_periods()
            .period(ParamAxis::U)
            .is_some()
    })
}

/// The generator's derivatives `G'`, `G''` and `G'''` at `u` in `T` (a point, or a box in
/// [`Ivl`], where each encloses the derivative over the box), the generator read once in a
/// series in `u` ([`Ser`]) to order `W - 1` (a derivative past it undefined). A dual of
/// duals gives the same derivatives, but carries a second partial at every level that is
/// zero here and multiplies it all the same: for the fold check's third derivatives 27
/// coefficients a scalar where the series holds 4 (row `SD37`: the check was most of a
/// drafted spline wall's build).
fn derivs<T: Trig, const W: usize>(profile: &Profile, u: T, near: f64) -> [Vec3<T>; 3] {
    let x = Ser::<T, W>::variable(u, T::lift(1.0), 0, W - 1);
    let g = profile.point_on(x, near, Approach::Above);
    [1, 2, 3].map(|i| Vec3::new(g.x.partial(i, 0), g.y.partial(i, 0), g.z.partial(i, 0)))
}

/// [`derivs`] in [`Ivl`] at the point or over the box `u`: a NURBS generator's from its own
/// interval jet ([`NurbsCurve::jet_centred_over`](scx_nurbs::NurbsCurve::jet_centred_over),
/// each derivative below the third centred on the next, as the property search reads a
/// piece it halves), with no series arithmetic; a conic's, a line's or a meridian
/// section's by [`derivs`].
fn derivs_over(profile: &Profile, u: Ivl, near: f64) -> [Vec3<Ivl>; 3] {
    match &profile.shape {
        Shape::Nurbs(n) => n
            .jet_centred_over::<Ivl, 3>(u, Approach::Above)
            .1
            .map(Vec3::from_array),
        Shape::Closed(_) | Shape::Meridian(_) => derivs::<Ivl, 4>(profile, u, near),
    }
}

/// The fold check's quantities at the point `u`: `|c|^2` and `k . (G' x G'')`, the generator read
/// on `piece` alone, a stretch between two of its breaks, at the ends of it from its own side.
fn shape(profile: &Profile, up: UnitVec3, u: f64, piece: (f64, f64)) -> (f64, f64) {
    let g = profile.point_within(Ser::<f64, 3>::variable(u, 1.0, 0, 2), piece);
    let [g1, g2] =
        [1, 2].map(|i| Vec3::new(g.x.partial(i, 0), g.y.partial(i, 0), g.z.partial(i, 0)));
    let k = up.as_vec();
    let c = k.cross(g1);
    (c.dot(c), k.dot(g1.cross(g2)))
}

/// [`shape`] at the point `u` in [`Ivl`], the generator read by [`derivs_over`].
fn shape_at(profile: &Profile, up: UnitVec3, u: f64) -> (Ivl, Ivl) {
    let [g1, g2, _] = derivs_over(profile, Ivl::from(u), u);
    let k = up.as_vec().map(Ivl::from);
    let c = k.cross(g1);
    (c.dot(c), k.dot(g1.cross(g2)))
}

/// The fold check's quantities over the box `u`, each with its derivative in `u`, all
/// enclosed over the box: `|c|^2` with `2 c . (k x G'')`, and `k . (G' x G'')` with
/// `k . (G' x G''')` (the term `G'' x G''` is zero).
fn shape_over(profile: &Profile, up: UnitVec3, u: Ivl, near: f64) -> (D1<Ivl>, D1<Ivl>) {
    let [g1, g2, g3] = derivs_over(profile, u, near);
    let k = up.as_vec().map(Ivl::from);
    let (c, dc) = (k.cross(g1), k.cross(g2));
    let along_u = |v: Ivl, du: Ivl| D1 {
        v,
        du,
        dv: Ivl::from(0.0),
    };
    (
        along_u(c.dot(c), Ivl::from(2.0) * c.dot(dc)),
        along_u(k.dot(g1.cross(g2)), k.dot(g1.cross(g3))),
    )
}

/// `Phi` at the height `v` from the quantities (module docs).
fn phi<T: Trig>((c2, w): (T, T), slope: f64, v: f64) -> T {
    c2 * c2.sqrt() - T::lift(v * slope) * w
}

/// Positive over the piece, proved: the natural enclosure or the centred one
/// `f(m) + f_u (u - u_m)` above zero.
fn above(f: D1<Ivl>, mid: Ivl, h: Ivl) -> bool {
    f.v.lo > 0.0 || (mid + f.du * h).lo > 0.0
}

/// The readings [`tightest_near`] takes over its piece before it closes in on the best.
const TIGHTEST_SAMPLES: u32 = 16;

/// About where a wall folds, from the piece the fold check ended on, moved to the side of `lean`:
/// the generator's parameter of the tightest turn on that side found in `piece`, and the radius
/// there. `found` is the piece's middle, where the wall is not proved to keep its side, and what
/// is returned turns no less tightly. The piece's ends are breaks or middles the check has
/// cleared, so the fold through `found` lies inside it; another fold of the wall may start
/// sooner, on this piece or on one the check had still to read. An estimate, therefore
/// ([`Owed::FoldWall`]), for the refusal to name: the same few readings whatever the generator's
/// length.
fn tightest_near(
    profile: &Profile,
    up: UnitVec3,
    piece: [f64; 2],
    lean: f64,
    found: f64,
) -> (f64, f64) {
    let [a, b] = piece;
    // read on the piece's own side of its ends, a generator's knot among them
    let bend = |u: f64| {
        let (c2, w) = shape(profile, up, u, (a, b));
        let bend = w * lean.signum() / (c2 * c2.sqrt());
        if bend.is_finite() { bend } else { f64::MIN }
    };
    let mut best = (found, bend(found));
    let mut take = |u: f64| {
        let k = bend(u);
        if k > best.1 {
            best = (u, k);
        }
    };
    let step = (b - a) / f64::from(TIGHTEST_SAMPLES);
    for i in 0..=TIGHTEST_SAMPLES {
        take((a + step * f64::from(i)).min(b));
    }
    let (mut lo, mut hi) = ((best.0 - step).max(a), (best.0 + step).min(b));
    for _ in 0..40 {
        let third = (hi - lo) / 3.0;
        if bend(lo + third) < bend(hi - third) {
            lo += third;
        } else {
            hi -= third;
        }
    }
    for u in [lo, hi] {
        let k = bend(u);
        if k > best.1 {
            best = (u, k);
        }
    }
    (best.0, 1.0 / best.1)
}

/// The fold check over the generator's range and the heights (module docs), a unit of `budget` a
/// piece and one for each number of the generator before it is cut at its breaks.
fn fold(
    profile: &Profile,
    up: UnitVec3,
    slope: f64,
    heights: Extent1d,
    cap: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fold, ProceduralError> {
    let (lo, hi) = (profile.range.min(), profile.range.max());
    pay(budget, stop, numbers(profile))?;
    let mut cuts = vec![lo];
    cuts.extend(profile_breaks(profile));
    cuts.push(hi);
    let mut queue: VecDeque<[f64; 2]> = cuts
        .windows(2)
        .filter_map(|w| match *w {
            [a, b] => Some([a, b]),
            _ => None,
        })
        .collect();
    let ends = [heights.min(), heights.max()];
    let mut pieces = 0_usize;
    while let Some([u0, u1]) = queue.pop_front() {
        pay(budget, stop, 1)?;
        pieces += 1;
        let um = u0 + (u1 - u0) / 2.0;
        let at = shape_at(profile, up, um);
        let over = shape_over(profile, up, Ivl::new(u0, u1), um);
        let h = Ivl::new(u0 - um, u1 - um);
        let clear = above(over.0, at.0, h)
            && ends
                .iter()
                .all(|&v| above(phi(over, slope, v), phi(at, slope, v), h));
        if clear {
            continue;
        }
        if at.0.hi.is_nan() || at.0.lo <= 0.0 {
            return Err(ProceduralError::NoNormal {
                at: Point2::new(um, ends[0]),
            });
        }
        if let Some(&v) = ends.iter().find(|&&v| phi(at, slope, v).lo <= 0.0) {
            let (at, radius) = tightest_near(profile, up, [u0, u1], v * slope, um);
            return Err(ProceduralError::SelfIntersecting {
                at: Point2::new(at, v),
                radius,
                owed: Some(Owed::FoldWall),
            });
        }
        let room = um > u0 && um < u1;
        if pieces + queue.len() >= cap || !room {
            return Ok(Fold::Undecided {
                at: Point2::new(um, ends[0]),
            });
        }
        queue.push_back([u0, um]);
        queue.push_back([um, u1]);
    }
    Ok(Fold::Clear)
}

/// The wall's point and partials to order 2 over every `(u, v)` in `uv`, certified, from the
/// definition cut at its profile's breaks (the fit's own enclosures,
/// [`crate::approximate::jet_of`]); `None` where a part is not enclosed.
pub(super) fn defining_jet(wall: &DraftWall, uv: Extent2d) -> Option<crate::patch::Jet> {
    let (lo, hi) = (uv.x_interval().min(), uv.x_interval().max());
    let breaks = profile_breaks(&wall.profile)
        .into_iter()
        .filter(|&k| lo < k && k < hi)
        .collect();
    let source = Source {
        wall,
        over: uv,
        breaks: [breaks, Vec::new()],
        seams: [false, false],
    };
    crate::approximate::jet_of(&source, uv)
}

/// The definition over its domain, for [`approximate`].
struct Source<'a> {
    wall: &'a DraftWall,
    over: Extent2d,
    breaks: [Vec<f64>; 2],
    /// Closed across `u` where the wall closes and the box is its whole range.
    seams: [bool; 2],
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

    fn seams(&self) -> [bool; 2] {
        self.seams
    }

    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (lo, hi) = u.ends();
        let p = self.wall.eval(u, v, lo + (hi - lo) / 2.0, Approach::Above);
        [p.x, p.y, p.z]
    }

    /// The default enclosures with every partial of order two or more in `v` exactly zero:
    /// the definition `G(u) + v (k + t n(u))`, placed by an affine map, is affine in `v` at
    /// every `u`. Run on intervals, the jets need not show it: where the box's `n(u)` is the
    /// whole line (a wide first box), its `v` coefficients are too, the fit's `v` share is
    /// infinite and the search halved `v` as well as `u` (row `PF2052`).
    fn partials_over(&self, u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; 3], 3> {
        let (lo, hi) = u.ends();
        let (g, w) = self.wall.column_jet::<5, 4>(u, lo + (hi - lo) / 2.0);
        let p = self.wall.at(g, w, BoxJet::variable(v, 1));
        affine_in_v(&BoxJet::partials(&[p.x, p.y, p.z]))
    }

    /// As [`Source::partials_over`], at the point.
    fn partials_at(&self, u: f64, v: f64) -> SurfaceJet<[Ivl; 3], 2> {
        let (g, w) = self.wall.column_jet::<4, 3>(Ivl::from(u), u);
        let p = self.wall.at(g, w, BoxJet::variable(Ivl::from(v), 1));
        affine_in_v(&BoxJet::partials(&[p.x, p.y, p.z]))
    }
}

/// `j` with its partials `(i, k)`, `k >= 2`, exactly zero: those of a function affine in `v`.
fn affine_in_v<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>) -> SurfaceJet<[Ivl; 3], N> {
    SurfaceJet::from_fn(|i, k| {
        if k >= 2 {
            [Ivl::from(0.0); 3]
        } else {
            j.get(i, k).unwrap_or([Ivl::whole(); 3])
        }
    })
}

/// The fitted net of `wall`, its certified bound and why the search stopped (module docs).
///
/// # Errors
///
/// [`ProceduralError::Fit`] over the fit's refusals (a definition not finite on the domain), its
/// budget's end and its stop.
pub(super) fn fit(
    wall: &DraftWall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    let (u, v) = (wall.profile.range, wall.heights);
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
        .ok_or(ProceduralError::NotFinite)?;
    fit_over(wall, over, wall.aim, budget, stop)
}

/// [`fit`] over the box `over` of the wall's parameters (inside its range and heights) aimed
/// at `within` (row `PF2045`): a polynomial generator's wall ruled between its offset rows at
/// the window's heights over the window's range ([`ruled`], row `PF2469`); any other the same
/// certified search on the window alone, the generator's breaks inside it its breaks.
///
/// # Errors
///
/// As [`fit`]; [`ProceduralError::DraftRow`] for a ruled wall's row with no proved fit.
pub(super) fn fit_over(
    wall: &DraftWall,
    over: Extent2d,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    pay(budget, stop, numbers(&wall.profile))?;
    if let Some(g) = ruled::generator(wall) {
        return ruled::fit(wall, g, over, within, budget, stop);
    }
    let (lo, hi) = (over.x_interval().min(), over.x_interval().max());
    let breaks = profile_breaks(&wall.profile)
        .into_iter()
        .filter(|&k| lo < k && k < hi)
        .collect();
    let source = Source {
        wall,
        over,
        breaks: [breaks, Vec::new()],
        seams: [
            wall.closes && over.x_interval() == wall.profile.range,
            false,
        ],
    };
    let fit = approximate(
        &source,
        &SurfaceAim {
            within,
            degrees: (3, 1),
        },
        budget,
        stop,
    )
    .map_err(ProceduralError::Fit)?;
    Ok((fit.surface, fit.bound.value(), fit.ended))
}

mod pieces;
mod ruled;

#[cfg(test)]
mod tests;
