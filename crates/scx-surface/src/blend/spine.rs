// Written for solidcorex. Apache-2.0.
//! A blend's spine joined from a smooth chain's edges (row `PF2406`, ruled 12-08 option A):
//! the scx form of the pin's one composite spine (`FilletExecutive::create_smooth_edge_sequence`,
//! solidcore-blend `fillet_executive/p1.rs`).
//!
//! The pin turns every edge of a smooth sequence into a B-spline, rescales each interval after
//! the first so its speed at the joint is the one before's, and joins them into one curve. scx
//! keeps each piece its own exact curve on its own parameter (a circle or an ellipse on its
//! angle, which no NURBS form keeps): the spine's parameter `t` is the first piece's, and each
//! later piece is read through an affine map `u = at + scale (t - joint)` (ruling condition 1,
//! only an affine reparametrisation). The pin's C1 rescale is `scale`: the speed ratio at the
//! joint. Where the pieces meet, the spine's points may stand apart by the edges' accuracy;
//! that gap is recorded per joint ([`Spine::gaps`], ruling condition 2), never assumed zero.
//!
//! A [`crate::blend::Blend`] holds one; every reader of its spine reads through it. A spine
//! of one curve ([`Spine::single`]) reads as that curve, bit for bit. Across a joint, an
//! enclosure over a range is the hull of each piece's over its part of the range, the
//! derivatives times the powers of the scale, and the point widened by the joint's gap.

use core::cmp::Ordering;
use std::sync::Arc;

use scx_curve::{Curve, INNER_POLE_ZONE};
use scx_num::domain::ParamDomain;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use super::walk::{Walk, whole};

/// A piece past a joint: its curve read at `u = at + scale (t - joint)`.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The piece's own curve, on its own parameter.
    pub curve: Curve,
    /// The spine parameter of the joint where this piece starts (or ends, before the first).
    pub joint: f64,
    /// The piece's own parameter at the joint.
    pub at: f64,
    /// `du/dt`: the pin's C1 rescale (the speed before the joint over this piece's there).
    /// Negative where the piece runs backwards from the joint.
    pub scale: f64,
    /// How far the piece's point at the joint may stand from the spine's before it: the two
    /// edges' accuracy (ruling condition 2).
    pub gap: f64,
}

impl Piece {
    /// The piece's own parameter at spine parameter `t`.
    #[must_use]
    pub fn u(&self, t: f64) -> f64 {
        self.at + self.scale * (t - self.joint)
    }

    /// The piece's own parameter at which it is read at spine parameter `t`: [`Piece::u`], but
    /// where `t` is the image ([`Piece::t`]) of a knot of a NURBS piece, that knot. The map
    /// there and back rounds, and a hair before the knot is the piece before it whatever side
    /// is asked: the derivatives past the knot read as those before it (row PF6437: a joined
    /// spine's break read the lower piece from above, so a sampled net's span there stood off
    /// its sections by the derivatives' jump times its length, and its halving stalled).
    // perf: a binary search of the piece's knots per read of a joined NURBS piece: 0.5 % of the
    // touching pipes' links round under Prove (12.559 G to 12.626 G instructions).
    fn read_at(&self, t: f64) -> f64 {
        let u = self.u(t);
        let Curve::Nurbs(n) = &self.curve else {
            return u;
        };
        let knots = n.knot_vector().knots();
        let i = knots.partition_point(|&k| k < u);
        [i.checked_sub(1), Some(i)]
            .into_iter()
            .flatten()
            .filter_map(|i| knots.get(i).copied())
            .find(|&k| self.t(k) == t)
            .unwrap_or(u)
    }

    /// The spine parameter at the piece's own parameter `u`.
    #[must_use]
    pub fn t(&self, u: f64) -> f64 {
        self.joint + (u - self.at) / self.scale
    }
}

/// The side of a piece read at `side` of the spine: the other where the piece runs backwards.
const fn flip(side: Approach, scale: f64) -> Approach {
    if scale < 0.0 {
        match side {
            Approach::Above => Approach::Below,
            Approach::Below => Approach::Above,
        }
    } else {
        side
    }
}

/// The images under `t` of the interior knots of `n` (its domain's ends are none) that lie
/// strictly between `lo` and `hi`. `t` rises with the knot where `rising` and falls
/// otherwise. The search is among the images, not among the knots between the images' own
/// inverses: the inverse rounds, and may put a knot on the wrong side of `lo` or `hi`
/// (row PF6437: a break found over a run was not found again between its two neighbours).
fn knot_images(
    n: &scx_nurbs::NurbsCurve<3>,
    t: impl Fn(f64) -> f64,
    rising: bool,
    lo: f64,
    hi: f64,
) -> impl DoubleEndedIterator<Item = f64> {
    let kv = n.knot_vector();
    let (d, knots) = (kv.domain(), kv.knots());
    let from = knots.partition_point(|&k| k <= d.min());
    let to = knots.partition_point(|&k| k < d.max()).max(from);
    let inside = knots.get(from..to).unwrap_or(&[]);
    // each operation of `t` rounds a monotone map, so the images are in order too
    let (from, to) = if rising {
        (
            inside.partition_point(|&k| t(k) <= lo),
            inside.partition_point(|&k| t(k) < hi),
        )
    } else {
        (
            inside.partition_point(|&k| t(k) >= hi),
            inside.partition_point(|&k| t(k) > lo),
        )
    };
    let between = inside.get(from..to).unwrap_or(&[]);
    between.iter().map(move |&k| {
        #[cfg(test)]
        super::walk::seen::one();
        t(k)
    })
}

/// `t` after the last of `out`, once.
fn push(out: &mut Vec<f64>, t: f64) {
    if out.last() != Some(&t) {
        out.push(t);
    }
}

/// A spine: one curve, or a curve run on past its ends along the pieces joined there.
#[derive(Debug, Clone, PartialEq)]
pub struct Spine {
    own: Curve,
    /// Pieces before the own curve (`t` below their joints), nearest first.
    before: Vec<Piece>,
    /// Pieces after the own curve (`t` above their joints), nearest first.
    after: Vec<Piece>,
}

/// The least length [`Spine::unit`] runs, in mm: the smallest share stepped by, `2^-20`, is then
/// 1e-8 mm, in which the rounding of coordinates of 100 mm turns a difference by 1e-6 rad.
const LEAST_UNIT: f64 = 0.01;

/// The lengths of the legs of `n`'s control polygon.
fn legs(n: &scx_nurbs::NurbsCurve<3>) -> impl Iterator<Item = f64> + '_ {
    n.points().windows(2).map(|leg| {
        #[cfg(test)]
        super::walk::seen::one();
        match *leg {
            [a, b] => Point3::from_array(a).distance(Point3::from_array(b)),
            _ => 0.0,
        }
    })
}

/// The two lengths a spine's stations are told apart by, each a walk of its control polygon: read
/// once ([`Spine::scales`]) by a caller that compares many.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Scales {
    /// [`Spine::unit`].
    pub(super) unit: f64,
    /// [`Spine::even_end_run`].
    pub(super) even_end_run: Option<f64>,
}

impl From<Curve> for Spine {
    fn from(own: Curve) -> Self {
        Self {
            own,
            before: Vec::new(),
            after: Vec::new(),
        }
    }
}

/// Why a piece was not joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JoinError {
    /// The joint does not lie past the pieces already joined on that side.
    Order,
    /// The speed of either curve at the joint is zero or not finite.
    Speed,
    /// The curves stand apart at the joint by more than the gap allowed.
    Apart,
}

impl core::fmt::Display for JoinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Order => "a joint is not past those joined on its side",
            Self::Speed => "a speed at a joint is zero or not finite",
            Self::Apart => "the curves stand apart at a joint by more than its gap",
        })
    }
}

impl Spine {
    /// The spine's own curve: the link's, on the spine's parameter.
    #[must_use]
    pub const fn own(&self) -> &Curve {
        &self.own
    }

    /// The unit of the spine's parameter (row `PF7499`), what a step along it is a share of: 1,
    /// but on a NURBS curve, whose knots may be of any length for the same curve, no less than the
    /// parameter that runs [`LEAST_UNIT`] mm of it and, before that, no more than its whole knot
    /// length.
    ///
    /// An average over the whole curve, by the length of its control polygon: it bounds nothing
    /// about the travel near one parameter. On uneven knots a small share of it can run most of
    /// the curve, so it says how far to step for a difference, never that two parameters are
    /// near each other on the curve.
    #[must_use]
    pub fn unit(&self) -> f64 {
        let Curve::Nurbs(n) = &self.own else {
            return 1.0;
        };
        let whole = n.domain().length();
        let unit = whole.min(1.0);
        // perf: a polygon this long is above the floor, so an ordinary curve stops at its first leg
        let enough = LEAST_UNIT * whole / unit;
        let mut length = 0.0;
        for leg in legs(n) {
            length += leg;
            if length >= enough {
                return unit;
            }
        }
        if length > 0.0 {
            (LEAST_UNIT * whole / length).min(whole)
        } else {
            unit
        }
    }

    /// How far a NURBS spine would run over its whole knot length at the speed of its ends, were
    /// its knots and the legs of its control polygon even: `p` times the polygon's length at
    /// degree `p`, less for few spans. `None` for a curve whose parameter is not on knots.
    pub(super) fn even_end_run(&self) -> Option<f64> {
        match &self.own {
            #[allow(clippy::cast_precision_loss)]
            Curve::Nurbs(n) => Some(n.knot_vector().degree() as f64 * legs(n).sum::<f64>()),
            _ => None,
        }
    }

    /// [`Self::unit`] and [`Self::even_end_run`], bit for bit, from one walk of the polygon that tells
    /// `poll` of its legs as they are read.
    ///
    /// # Errors
    ///
    /// `poll`'s, which ends the walk.
    pub(super) fn scales<E>(&self, poll: impl FnMut(usize) -> Result<(), E>) -> Result<Scales, E> {
        let Curve::Nurbs(n) = &self.own else {
            return Ok(Scales {
                unit: 1.0,
                even_end_run: None,
            });
        };
        let whole = n.domain().length();
        let unit = whole.min(1.0);
        let enough = LEAST_UNIT * whole / unit;
        let (mut length, mut long) = (0.0, false);
        let mut walk = Walk::new(poll);
        for leg in legs(n) {
            length += leg;
            long |= length >= enough;
            walk.step(1)?;
        }
        walk.end()?;
        let even_end_run = Some(n.knot_vector().degree() as f64 * length);
        let unit = if !long && length > 0.0 {
            (LEAST_UNIT * whole / length).min(whole)
        } else {
            unit
        };
        Ok(Scales { unit, even_end_run })
    }

    /// Whether the spine is its own curve alone.
    #[must_use]
    pub fn is_single(&self) -> bool {
        self.before.is_empty() && self.after.is_empty()
    }

    /// The own curve where the spine is it alone, broken or not ([`Spine::broken_at`]): for the
    /// readers of a curve's own form (a line's, a circle's, a NURBS curve's points), which a spine
    /// joined to another curve has not.
    #[must_use]
    pub fn single(&self) -> Option<&Curve> {
        let own = |p: &Piece| p.curve == self.own && p.scale == 1.0 && p.at == p.joint;
        (self.before.iter().chain(&self.after).all(own)).then_some(&self.own)
    }

    /// The spine with a joint at `t`, inside its own curve, on the side `after` of which (else
    /// before which) it runs on along that same curve: a break where what is held about the
    /// spine turns and the spine does not (row `PF1992`, a chamfer that starts to narrow). As it
    /// was where a piece is joined on that side, or the curve has no speed at `t`.
    #[must_use]
    pub fn broken_at(self, t: f64, after: bool) -> Self {
        let taken = if after { &self.after } else { &self.before };
        if !taken.is_empty() {
            return self;
        }
        let own = self.own.clone();
        match self.clone().joined(after, t, own, t, after, 0.0) {
            Ok(broken) if broken.single().is_some() || self.single().is_none() => broken,
            _ => self,
        }
    }

    /// The pieces before the own curve, nearest first.
    #[must_use]
    pub fn before(&self) -> &[Piece] {
        &self.before
    }

    /// The pieces after the own curve, nearest first.
    #[must_use]
    pub fn after(&self) -> &[Piece] {
        &self.after
    }

    /// The spine of the own curve with the pieces `before` and `after` (each nearest first),
    /// as read back from a record: the joints in order, the scales finite and not zero.
    ///
    /// # Errors
    ///
    /// [`JoinError::Order`] for joints out of order, [`JoinError::Speed`] for a scale zero
    /// or not finite.
    pub fn from_pieces(
        own: Curve,
        before: Vec<Piece>,
        after: Vec<Piece>,
    ) -> Result<Self, JoinError> {
        let ordered = |ps: &[Piece], up: bool| {
            ps.windows(2).all(|w| match w {
                [a, b] => (a.joint < b.joint) == up && a.joint != b.joint,
                _ => true,
            })
        };
        if !ordered(&before, false) || !ordered(&after, true) {
            return Err(JoinError::Order);
        }
        if let (Some(b), Some(a)) = (before.first(), after.first())
            && !matches!(
                b.joint.partial_cmp(&a.joint),
                Some(Ordering::Less | Ordering::Equal)
            )
        {
            return Err(JoinError::Order);
        }
        let fine = |p: &Piece| p.scale.is_finite() && p.scale != 0.0 && p.gap >= 0.0;
        if !before.iter().chain(&after).all(fine) {
            return Err(JoinError::Speed);
        }
        Ok(Self { own, before, after })
    }

    /// Each part of the spine with the range of `t` it holds, in increasing `t`: `None` the
    /// own curve. The farthest pieces hold the line on past them.
    fn spans(&self) -> Vec<(f64, f64, Option<&Piece>)> {
        let mut out = Vec::with_capacity(self.before.len() + self.after.len() + 1);
        // the pieces before, farthest first; the own curve; the pieces after
        let mut lo = f64::NEG_INFINITY;
        for p in self.before.iter().rev() {
            out.push((lo, p.joint, Some(p)));
            lo = p.joint;
        }
        let own_hi = self.after.first().map_or(f64::INFINITY, |p| p.joint);
        out.push((lo, own_hi, None));
        for (i, p) in self.after.iter().enumerate() {
            let hi = self.after.get(i + 1).map_or(f64::INFINITY, |n| n.joint);
            out.push((p.joint, hi, Some(p)));
        }
        out
    }

    /// The breaks of the spine strictly between `lo` and `hi`, increasing, each once: the
    /// own curve's interior knots where it holds the spine, each joint, and each NURBS
    /// piece's interior knots on the spine's parameter. For a single spine, its NURBS
    /// curve's interior knots (none for an analytic curve).
    #[must_use]
    pub fn breaks(&self, lo: f64, hi: f64) -> Vec<f64> {
        whole(self.breaks_walked(lo, hi, |_| Ok(())))
    }

    /// [`Self::breaks`], telling `poll` of the pieces and the knots as they are read.
    ///
    /// # Errors
    ///
    /// `poll`'s, which ends the walk.
    pub(super) fn breaks_walked<E>(
        &self,
        lo: f64,
        hi: f64,
        poll: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Vec<f64>, E> {
        let mut walk = Walk::new(poll);
        walk.step(self.before.len() + self.after.len())?;
        // the spans, their joints and each one's knots come in order, so nothing is sorted after
        let mut out: Vec<f64> = Vec::new();
        for (a, b, p) in self.spans() {
            // a joint starts the span after it
            if a > lo && a < hi {
                push(&mut out, a);
            }
            let (from, to) = (lo.max(a), hi.min(b));
            if from.partial_cmp(&to) != Some(Ordering::Less) {
                continue;
            }
            let (curve, rising) = p.map_or((&self.own, true), |p| (&p.curve, p.scale > 0.0));
            let Curve::Nurbs(n) = curve else { continue };
            let t = |k: f64| p.map_or(k, |p| p.t(k));
            let mut images = knot_images(n, t, rising, from, to);
            let mut next = || {
                if rising {
                    images.next()
                } else {
                    images.next_back()
                }
            };
            while let Some(k) = next() {
                push(&mut out, k);
                walk.step(1)?;
            }
        }
        walk.end()?;
        Ok(out)
    }

    /// The spine parameter at each end where the spine's curve there ends (a NURBS curve's
    /// domain end), or `None` (an analytic curve runs on as itself).
    #[must_use]
    pub fn ends(&self) -> [Option<f64>; 2] {
        let end = |p: Option<&Piece>, up: bool| -> Option<f64> {
            match p {
                None => {
                    let Curve::Nurbs(n) = &self.own else {
                        return None;
                    };
                    let d = n.domain();
                    Some(if up { d.max() } else { d.min() })
                }
                Some(p) => {
                    let Curve::Nurbs(n) = &p.curve else {
                        return None;
                    };
                    let d = n.domain();
                    let (a, b) = (p.t(d.min()), p.t(d.max()));
                    Some(if up { a.max(b) } else { a.min(b) })
                }
            }
        };
        [end(self.before.last(), false), end(self.after.last(), true)]
    }

    /// Whether the spine's second derivative is one value at `t`: false at a joint; at a
    /// NURBS piece's interior knot of multiplicity `m` and degree `p`, `m + 2 <= p`.
    #[must_use]
    pub fn smooth_at(&self, t: f64) -> bool {
        if self.joints().contains(&t) {
            return false;
        }
        let (c, u, _) = self.piece_at(t, Approach::Above);
        match c {
            Curve::Nurbs(n) => {
                let kv = n.knot_vector();
                let d = kv.domain();
                let interior = u > d.min() && u < d.max() && kv.multiplicity(u) > 0;
                !interior || kv.multiplicity(u) + 2 <= kv.degree()
            }
            _ => true,
        }
    }

    /// An enclosure of the point and the first `K` derivatives over `t`
    /// ([`Curve::enclose_derivs_over`] for a single spine, bit for bit): across a joint the
    /// hull of each piece's over its part of `t`, the point widened by the joint's gap.
    #[must_use]
    pub fn enclose_derivs_over<const K: usize>(&self, t: Ivl) -> CurveJet<K, Ivl> {
        if self.is_single() {
            return self.own.enclose_derivs_over::<K>(t);
        }
        self.enclose_parts(t, Curve::enclose_derivs_over::<K>)
    }

    /// [`Spine::enclose_derivs_over`] with [`Curve::enclose_derivs_continued`].
    #[must_use]
    pub fn enclose_derivs_continued<const K: usize>(&self, t: Ivl) -> CurveJet<K, Ivl> {
        if self.is_single() {
            return self.own.enclose_derivs_continued::<K>(t);
        }
        self.enclose_parts(t, Curve::enclose_derivs_continued::<K>)
    }

    /// An enclosure of the points and first derivatives over `[a, b]`, `a < b`
    /// ([`Curve::enclose_jet_over`] for a single spine, bit for bit), as
    /// [`Spine::enclose_derivs_over`] across a joint.
    #[must_use]
    pub fn enclose_jet_over(&self, a: f64, b: f64) -> CurveJet<1, Ivl> {
        if self.is_single() {
            return self.own.enclose_jet_over(a, b);
        }
        self.enclose_parts(Ivl::new(a, b), |c, u| {
            if u.lo < u.hi {
                c.enclose_jet_over(u.lo, u.hi)
            } else {
                c.jet_over::<Ivl, 1>(u, Approach::Above)
            }
        })
    }

    /// [`Curve::jet_over`] over `t` from `side`: at a point, the piece's read from `side`
    /// (as [`Spine::jet`]); over a range across a joint, as [`Spine::enclose_derivs_over`].
    #[must_use]
    pub fn jet_over<const K: usize>(&self, t: Ivl, side: Approach) -> CurveJet<K, Ivl> {
        if self.is_single() {
            return self.own.jet_over::<Ivl, K>(t, side);
        }
        if t.lo == t.hi {
            let (curve, u, scale) = self.piece_at(t.lo, side);
            if scale == 1.0 && core::ptr::eq(curve, core::ptr::from_ref(&self.own)) {
                return curve.jet_over::<Ivl, K>(t, side);
            }
            let s = Ivl::from(scale);
            let u = Ivl::from(u);
            let mut j = curve.jet_over::<Ivl, K>(u, flip(side, scale));
            let mut f = Ivl::from(1.0);
            for d in &mut j.d {
                f = f * s;
                *d = Vec3::new(d.x * f, d.y * f, d.z * f);
            }
            return j;
        }
        self.enclose_parts(t, |c, u| c.jet_over::<Ivl, K>(u, side))
    }

    fn enclose_parts<const K: usize>(
        &self,
        t: Ivl,
        each: impl Fn(&Curve, Ivl) -> CurveJet<K, Ivl>,
    ) -> CurveJet<K, Ivl> {
        let mut out: Option<CurveJet<K, Ivl>> = None;
        for (a, b, p) in self.spans() {
            let (lo, hi) = (t.lo.max(a), t.hi.min(b));
            if !matches!(lo.partial_cmp(&hi), Some(Ordering::Less | Ordering::Equal)) {
                continue;
            }
            let part = Ivl::new(lo, hi);
            let mut j = match p {
                None => each(&self.own, part),
                Some(p) => {
                    let s = Ivl::from(p.scale);
                    let u = Ivl::from(p.at) + s * (part - Ivl::from(p.joint));
                    let mut j = each(&p.curve, u);
                    let mut f = Ivl::from(1.0);
                    for d in &mut j.d {
                        f = f * s;
                        *d = Vec3::new(d.x * f, d.y * f, d.z * f);
                    }
                    j
                }
            };
            // a joint in the range: the pieces' points there stand apart by its gap
            if let Some(p) = p
                && t.lo <= p.joint
                && p.joint <= t.hi
            {
                let g = Ivl::new(-p.gap, p.gap);
                j.point = Point3::new(j.point.x + g, j.point.y + g, j.point.z + g);
            }
            out = Some(match out {
                None => j,
                Some(mut o) => {
                    o.point = Point3::new(
                        o.point.x.hull(j.point.x),
                        o.point.y.hull(j.point.y),
                        o.point.z.hull(j.point.z),
                    );
                    for (d, e) in o.d.iter_mut().zip(j.d) {
                        *d = Vec3::new(d.x.hull(e.x), d.y.hull(e.y), d.z.hull(e.z));
                    }
                    o
                }
            });
        }
        out.unwrap_or_else(|| self.own.jet_over::<Ivl, K>(t, Approach::Above))
    }

    /// The joints, in increasing `t`.
    #[must_use]
    pub fn joints(&self) -> Vec<f64> {
        let mut j: Vec<f64> = self.before.iter().rev().map(|p| p.joint).collect();
        j.extend(self.after.iter().map(|p| p.joint));
        j
    }

    /// The gap recorded at each joint, in the order of [`Spine::joints`].
    #[must_use]
    pub fn gaps(&self) -> Vec<f64> {
        let mut g: Vec<f64> = self.before.iter().rev().map(|p| p.gap).collect();
        g.extend(self.after.iter().map(|p| p.gap));
        g
    }

    /// The spine run on past `t = joint` along `next` (`after`: past the top, else past the
    /// bottom), `next` read from its parameter `at` at the joint, one way along it (`forward`:
    /// its parameter grows away from the joint). The scale is the pin's C1 rescale: the
    /// spine's speed at the joint from the joined side over `next`'s there. `gap` is how far
    /// the two may stand apart there (the edges' accuracy).
    ///
    /// # Errors
    ///
    /// [`JoinError`]: a joint not past those joined on that side, a speed that is zero or not
    /// finite, or ends further apart than `gap`.
    pub fn joined(
        mut self,
        after: bool,
        joint: f64,
        next: Curve,
        at: f64,
        forward: bool,
        gap: f64,
    ) -> Result<Self, JoinError> {
        let past = if after {
            self.after.last().is_none_or(|p| joint > p.joint)
        } else {
            self.before.last().is_none_or(|p| joint < p.joint)
        };
        if !past {
            return Err(JoinError::Order);
        }
        let (side, next_side) = if after {
            (
                Approach::Below,
                if forward {
                    Approach::Above
                } else {
                    Approach::Below
                },
            )
        } else {
            (
                Approach::Above,
                if forward {
                    Approach::Below
                } else {
                    Approach::Above
                },
            )
        };
        let here = self.jet::<1>(joint, side);
        let there = next.jet::<1>(at, next_side);
        let (s, n) = (here.d[0].length(), there.d[0].length());
        if !(s > 0.0 && n > 0.0 && s.is_finite() && n.is_finite()) {
            return Err(JoinError::Speed);
        }
        // `forward` along the spine's growing `t` past the top; past the bottom the spine runs
        // the other way, so a piece whose parameter grows away from the joint runs backwards
        let grows = forward == after;
        let scale = if grows { s / n } else { -s / n };
        let apart = (here.point - there.point).length();
        if apart.is_nan() || apart > gap {
            return Err(JoinError::Apart);
        }
        let piece = Piece {
            curve: next,
            joint,
            at,
            scale,
            gap,
        };
        if after {
            self.after.push(piece);
        } else {
            self.before.push(piece);
        }
        Ok(self)
    }

    /// The spine with the last piece joined past its top (`after`, else past its bottom) made
    /// tangent-continuous at its joint, where that piece is a NURBS curve (a fitted edge's):
    /// its point at the joint moved onto the spine's before the joint and its derivative
    /// there, times the piece's scale, onto the spine's (ruling 12-10, PF2362 (2)), the move
    /// fading out along the piece ([`tangent_end`], row PF6270). With the move, a bound of
    /// how far any point of the piece moved: the largest of its control points' moves, since
    /// the piece's rational basis functions are non-negative and sum to one with its weights
    /// unchanged (Piegl and Tiller, *The NURBS Book*, 2nd ed., §4.2), and what raising its
    /// degree and knots for them moved it by. Zero, and the spine as
    /// it was, where the piece is not a NURBS curve of degree two or more, its joint is not
    /// a knot it can be cut at, it already meets the spine so, or the move would pass the
    /// joint's gap (the edges' accuracy).
    ///
    /// The spine is a guide: each station is still the exact ball in its plane, and the rails
    /// are certified on the faces; a joint the two fitted edges meet at with a turn inside
    /// their accuracy otherwise leaves the stations either side of it apart by the turn
    /// times the ball's reach, a jump in each rail there.
    #[must_use]
    pub fn tangent_at_last_joint(mut self, after: bool) -> (Self, f64) {
        let (side, beyond) = if after {
            (Approach::Below, Approach::Above)
        } else {
            (Approach::Above, Approach::Below)
        };
        let Some(p) = (if after {
            self.after.last()
        } else {
            self.before.last()
        }) else {
            return (self, 0.0);
        };
        let Curve::Nurbs(n) = &p.curve else {
            return (self, 0.0);
        };
        let here = self.jet::<1>(p.joint, side);
        let Some((curve, moved)) = tangent_end(
            n,
            p.at,
            flip(beyond, p.scale),
            here.point,
            here.d[0] * (1.0 / p.scale),
            p.gap,
        ) else {
            return (self, 0.0);
        };
        let last = if after {
            self.after.last_mut()
        } else {
            self.before.last_mut()
        };
        if let Some(p) = last {
            p.curve = Curve::Nurbs(Arc::new(curve));
        }
        (self, moved)
    }

    /// The spine with the last piece joined past its top (`after`, else past its bottom) leaving
    /// its joint with the spine's curvature there, not its own (row `PF8640`), where that piece is
    /// a polynomial B-spline read from an end of its domain and tangent to the spine
    /// ([`Spine::tangent_at_last_joint`]). The point, the tangent and the speed at the joint stay;
    /// one control point moves ([`curved_end`]), by at most `most`, and no point of the piece by
    /// more. With the spine, how far that is: zero, and the spine as it was, where the piece is
    /// another curve or the curvatures are one already.
    ///
    /// For a piece that is the spine's own curve gone on, found another way: an edge's fit is
    /// within its accuracy in place, while its curvature at its end is off by that over a span's
    /// length squared (1.2e-4 per mm for a fit within 1e-5 mm). The sections either side of the
    /// joint then turn at two rates, and a face is told to turn where its walls do not. Not for
    /// a joint of two edges, whose curvatures may differ.
    #[must_use]
    pub fn curved_at_last_joint(mut self, after: bool, most: f64) -> (Self, f64) {
        let (side, beyond) = if after {
            (Approach::Below, Approach::Above)
        } else {
            (Approach::Above, Approach::Below)
        };
        let Some(p) = (if after {
            self.after.last()
        } else {
            self.before.last()
        }) else {
            return (self, 0.0);
        };
        let Curve::Nurbs(n) = &p.curve else {
            return (self, 0.0);
        };
        let (own, past) = (self.jet::<2>(p.joint, side), self.jet::<2>(p.joint, beyond));
        let speed2 = own.d[0].dot(own.d[0]);
        if speed2.is_nan() || speed2 <= 0.0 {
            return (self, 0.0);
        }
        // the part of the second derivatives' difference square to the spine: the rest is a
        // change of speed along it, no bend
        let step = own.d[1] - past.d[1];
        let bend = step - own.d[0] * (step.dot(own.d[0]) / speed2);
        let Some((curve, moved)) = curved_end(
            n,
            p.at,
            flip(beyond, p.scale),
            bend * (1.0 / (p.scale * p.scale)),
            most,
        ) else {
            return (self, 0.0);
        };
        let last = if after {
            self.after.last_mut()
        } else {
            self.before.last_mut()
        };
        if let Some(p) = last {
            p.curve = Curve::Nurbs(Arc::new(curve));
        }
        (self, moved)
    }

    /// The spine with the last joint past its top (`after`, else past its bottom) on a knot that
    /// either curve has within the curve check's inner pole zone ([`INNER_POLE_ZONE`]) of it, the
    /// nearest (row `PF7282`: the first pass cuts its intersection curve at a vertex `3e-13` from
    /// the curve's own knot, and the second pass's spine joins at the vertex). Joint and knot are
    /// each a break of the spine, and the net's span between them would be one point of a rail.
    ///
    /// Speeds, scale and tangents are read again at the new place, each curve from its own side.
    /// The joint stays where a speed there is zero or not finite, the curves stand further apart
    /// than its gap or turn by `most` or more, the place is a joint already (on either side), or
    /// either curve would be cut back or run on by more than the zone, a bound of its length.
    #[must_use]
    pub fn last_joint_on_break(mut self, after: bool, most: f64) -> Self {
        let pieces = if after {
            &mut self.after
        } else {
            &mut self.before
        };
        let Some(p) = pieces.pop() else {
            return self;
        };
        let moved = self.on_break(&p, after, most);
        let p = match moved {
            Some((joint, at, scale)) => Piece {
                joint,
                at,
                scale,
                ..p
            },
            None => p,
        };
        if after {
            self.after.push(p);
        } else {
            self.before.push(p);
        }
        self
    }

    /// The joint, the piece's parameter there and its scale once `p`, joined to this spine, is
    /// joined on a knot ([`Spine::last_joint_on_break`]); `None` where it stays.
    fn on_break(&self, p: &Piece, after: bool, most: f64) -> Option<(f64, f64, f64)> {
        let (side, beyond) = if after {
            (Approach::Below, Approach::Above)
        } else {
            (Approach::Above, Approach::Below)
        };
        let near = |breaks: Vec<f64>, t: f64| -> f64 {
            breaks
                .into_iter()
                .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
                .unwrap_or(t)
        };
        let next = Self::from(p.curve.clone());
        // where to look, by the speeds at the joint; the lengths moved are bounded below
        let w = INNER_POLE_ZONE / self.jet::<1>(p.joint, side).d[0].length();
        let wn = w * p.scale.abs();
        let joint = near(self.breaks(p.joint - w, p.joint + w), p.joint);
        let at = near(next.breaks(p.at - wn, p.at + wn), p.at);
        if (joint == p.joint && at == p.at) || self.joints().contains(&joint) {
            return None;
        }
        let past = if after {
            self.after.last().is_none_or(|q| joint > q.joint)
        } else {
            self.before.last().is_none_or(|q| joint < q.joint)
        };
        let short = |spine: &Self, a: f64, b: f64| {
            let d = spine
                .enclose_derivs_over::<1>(Ivl::new(a.min(b), a.max(b)))
                .d[0];
            let width = Ivl::new(b, b) - Ivl::new(a, a);
            (d.norm() * width).mag() <= INNER_POLE_ZONE
        };
        if !past
            || (joint != p.joint && !short(self, p.joint, joint))
            || (at != p.at && !short(&next, p.at, at))
        {
            return None;
        }
        let here = self.jet::<1>(joint, side);
        let there = p.curve.jet::<1>(at, flip(beyond, p.scale));
        let (s, n) = (here.d[0].length(), there.d[0].length());
        if !(s > 0.0 && n > 0.0 && s.is_finite() && n.is_finite()) {
            return None;
        }
        let scale = (s / n).copysign(p.scale);
        let on = there.d[0] * scale;
        let turn = fmath::atan2(here.d[0].cross(on).length(), here.d[0].dot(on));
        let apart = (here.point - there.point).length();
        (apart <= p.gap && turn < most).then_some((joint, at, scale))
    }

    /// The curve and its parameter at spine parameter `t`, read from `side` at a joint: at the
    /// image of a piece's knot ([`Spine::breaks`]) that knot, so each side's derivatives there
    /// are its own.
    #[must_use]
    pub fn piece_at(&self, t: f64, side: Approach) -> (&Curve, f64, f64) {
        let above = side == Approach::Above;
        let mut found: Option<&Piece> = None;
        for p in &self.after {
            if t > p.joint || (t == p.joint && above) {
                found = Some(p);
            }
        }
        for p in &self.before {
            if t < p.joint || (t == p.joint && !above) {
                found = Some(p);
            }
        }
        match found {
            Some(p) => (&p.curve, p.read_at(t), p.scale),
            None => (&self.own, t, 1.0),
        }
    }

    /// The unit direction of travel at `t` from `side` ([`Curve::tangent_dir`]): the piece's,
    /// turned where the piece runs backwards.
    #[must_use]
    pub fn tangent_dir(&self, t: f64, side: Approach) -> Option<UnitVec3> {
        let (curve, u, scale) = self.piece_at(t, side);
        let d = curve.tangent_dir(u, flip(side, scale))?;
        Some(if scale < 0.0 { -d } else { d })
    }

    /// Whether `t` lies within the spine's run: its own curve's bounded domain for a single
    /// spine ([`Curve::domain`]); between the ends of a joined one ([`Spine::ends`]), each
    /// end without one open.
    #[must_use]
    pub fn within(&self, t: f64) -> bool {
        if self.is_single() {
            return match self.own.domain() {
                ParamDomain::Bounded(e) => e.min() <= t && t <= e.max(),
                _ => true,
            };
        }
        let [lo, hi] = self.ends();
        lo.is_none_or(|a| a <= t) && hi.is_none_or(|b| t <= b)
    }

    /// The point at `t` (from above at a joint).
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        self.jet::<0>(t, Approach::Above).point
    }

    /// The point and the first `D` derivatives in `t`, from `side` at a joint: the piece's
    /// derivatives times the powers of its scale.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        let (curve, u, scale) = self.piece_at(t, side);
        let mut j = curve.jet::<D>(u, flip(side, scale));
        let mut f = 1.0;
        for d in &mut j.d {
            f *= scale;
            *d *= f;
        }
        j
    }
}

/// `n` moved on `side` of `at` so it passes through `point` there with derivative `d` from
/// that side, the move fading out along the curve. With the largest move of a control point,
/// which bounds the curve's ([`Spine::tangent_at_last_joint`]).
///
/// The move is one cubic `D`, over a window from `at` to a knot of the curve: at `at` it
/// makes up the point's difference `dp` and the derivative's `dd`, at the window's far end it
/// and its derivative are zero. Its Bezier controls over a window of length `L` are `dp`,
/// `dp + L dd / 3`, `0`, `0`. The window is the span at the joint, or runs on to the farthest
/// knot (at most the domain's end) where `L |dd| / 3 <= |dp|` and the controls are within
/// `most`, never past a knot of multiplicity `p` or more: there the curve may be tangent by its
/// points and not by its knots (a chain of parabolas), its speed stepping, and a move with one
/// derivative on both sides would turn it (row `PF6437`; below that multiplicity the basis is
/// `C1`, whatever the points). For the longer window no point moves more than twice `dp`. So
/// `dp` adds a second derivative of `6 |dp| / L^2` over the window's length, not over the length
/// of the one span at the joint: a trace's last step may be any length, and over one of 3e-3 mm a difference
/// of 1.3e-6 mm, inside the edges' accuracy, bent the spine by 0.9 per mm, which stopped a
/// 1.2 mm chamfer's rail there and folded its face (row `PF6270`).
///
/// A very short first span that ends at a knot of multiplicity `p` or more still takes the whole
/// move, and so that bend: the window cannot pass the knot, and a span's length alone is no
/// ground to refuse.
///
/// `D` is added in the curve's own basis, exactly: control point `i` moves by the polar form
/// of `D` at its knots `i + 1 ..= i + p` (Piegl and Tiller, *The NURBS Book*, 2nd ed.,
/// §5.3; Ramshaw), a degree under three raised to three first, and the knot at the window's
/// end raised to multiplicity `p - 1`, where `D` is `C1`. A rational curve's control points
/// take the same moves, its weights unchanged, so it moves by a mean of them.
///
/// Raising the degree and the knots rounds, by the points' distance from the origin and not by
/// their moves. The move returned, and held to `most`, is of the curve given: the largest move
/// of a control point and a bound of the raised curve's distance from `n`
/// ([`scx_nurbs::deviation::distance`]; row `PF6437`).
///
/// At `at` the knot is raised to multiplicity `p` first, so one control point is the curve's
/// point there and the next one along `side` sets its derivative, `c (P_nb - P_k)` from
/// above, `c (P_k - P_nb)` from below, `c = p / du * w_nb / w_k` with `du` the span's length
/// on that side (the end derivative of a rational B-spline, §§3.3, 4.3).
///
/// `None` where the degree is under two, `at` is not inside or at an end of the domain, the
/// knot is a break already (multiplicity over `p` inside the domain), the span on `side` is
/// empty, the raising has no bound, or the move of the control points is zero, or with the
/// raising's passes `most` or is not finite. That is
/// read from the points as moved, not from `D`: a rational curve's neighbour of the joint
/// goes where the derivative puts it, by `w_k / w_nb` times what `D` gives there.
fn tangent_end(
    n: &scx_nurbs::NurbsCurve<3>,
    at: f64,
    side: Approach,
    point: Point3,
    d: Vec3,
    most: f64,
) -> Option<(scx_nurbs::NurbsCurve<3>, f64)> {
    let dom = n.domain();
    if n.degree() < 2 || !(dom.min() <= at && at <= dom.max()) {
        return None;
    }
    let cubic = if n.degree() < 3 {
        n.elevate(1).ok()?
    } else {
        n.clone()
    };
    let p = cubic.degree();
    let m = cubic.knot_vector().multiplicity(at);
    let end = at == dom.min() || at == dom.max();
    if m > p && !end {
        return None;
    }
    let raised = if m < p {
        cubic.insert_knot(at, p - m).ok()?
    } else {
        cubic
    };
    let (k, nb, next) = end_controls(&raised, at, side)?;
    let du = (next - at).abs();
    let at_control = |i: usize| raised.points().get(i).copied().map(Point3::from_array);
    let w = |i: usize| raised.weights().map_or(Some(1.0), |w| w.get(i).copied());
    #[expect(clippy::cast_precision_loss, reason = "a degree is small")]
    let c = p as f64 / du * w(nb)? / w(k)?;
    let (pk, pn) = (at_control(k)?, at_control(nb)?);
    // away from the joint: the derivative's sign on the side the window runs to
    let away = if side == Approach::Above { 1.0 } else { -1.0 };
    let dp = point - pk;
    let dd = d * away - (pn - pk) * c;
    let leg = |to: f64| dp + dd * ((to - at).abs() / 3.0);
    // the farthest knot over which the derivative's share of the move is no more than the
    // point's: past it a longer window moves the piece more than it straightens it
    let within =
        |to: f64| dd.length() * ((to - at).abs() / 3.0) <= dp.length() && leg(to).length() <= most;
    let mut to = next;
    let least = dp.length().max(leg(to).length());
    if !(least > 0.0 && least <= most) {
        return None;
    }
    let past = |k: f64| (k - to) * away > 0.0;
    let mut ahead: Vec<f64> = raised
        .knots()
        .iter()
        .copied()
        .filter(|&k| past(k))
        .collect();
    if side == Approach::Below {
        ahead.reverse();
    }
    for k in ahead {
        if raised.knot_vector().multiplicity(to) >= p || !within(k) {
            break;
        }
        to = k;
    }
    let far = raised.knot_vector().multiplicity(to);
    let faded = if to != dom.min() && to != dom.max() && far + 1 < p {
        raised.insert_knot(to, p - 1 - far).ok()?
    } else {
        raised
    };
    let (k, nb, _) = end_controls(&faded, at, side)?;
    // what raising the degree and the knots moved the curve by
    let raising = if faded == *n {
        0.0
    } else {
        scx_nurbs::deviation::distance(n, &faded).ok()?
    };
    let bezier = [dp, leg(to), Vec3::ZERO, Vec3::ZERO];
    let share = |u: f64| (u - at) / (to - at);
    let mut points = faded.points().to_vec();
    let mut moved = 0.0_f64;
    let own = |i: usize| match side {
        Approach::Above => i >= k,
        Approach::Below => i <= k,
    };
    for (i, q) in points.iter_mut().enumerate().filter(|&(i, _)| own(i)) {
        let knots = faded.knots().get(i + 1..=i + p)?;
        // past the window's end the move is zero
        if knots.iter().filter(|&&u| share(u) >= 1.0).count() + 1 >= p {
            continue;
        }
        let was = Point3::from_array(*q);
        let new = if i == k {
            point
        } else if i == nb {
            point + d * (away / c)
        } else {
            was + polar(
                &bezier,
                &knots.iter().map(|&u| share(u)).collect::<Vec<_>>(),
            )
        };
        // each difference rounds once, the norm and the sum up
        let step = scx_nurbs::deviation::norm_up(&(new - was).to_array())?;
        let step = if step > 0.0 {
            (step * (1.0 + 2.0 * f64::EPSILON) + raising).next_up()
        } else {
            0.0
        };
        if !(step.is_finite() && step <= most) {
            return None;
        }
        moved = moved.max(step);
        *q = new.to_array();
    }
    if moved <= 0.0 {
        return None;
    }
    let weights = faded.weights().map(<[f64]>::to_vec);
    let out = scx_nurbs::NurbsCurve::new(faded.knot_vector().clone(), points, weights).ok()?;
    Some((out, moved))
}

/// The B-spline `n` with `bend` added to its second derivative at its end `at`, read on `side`,
/// its point and first derivative there kept (row `PF8640`): the third control point from the
/// end moved by `bend u1 u2 / (p (p - 1))`, `u1` and `u2` the distances from `at` to the end of
/// the first span and of the second (the second derivative of a clamped B-spline at its end,
/// Piegl and Tiller, *The NURBS Book*, 2nd ed., §3.3). The curve moves by that control point's
/// basis function times the move: by no more than it, as smoothly as the knots let it, and not
/// at all past the third span. Where the move would pass `most`, two knots are put in first, at
/// `w / 2` and `w` from the end, `w` the length the move is half of `most` at.
///
/// With the curve, the move and a bound of what putting the knots in moved it by. `None` for a
/// rational curve, one of degree under three (raising it first is left to the caller), an
/// `at` that is not an end of the domain with a knot of the degree's multiplicity, a `bend` of
/// zero, or a move that is not finite or passes `most`.
fn curved_end(
    n: &scx_nurbs::NurbsCurve<3>,
    at: f64,
    side: Approach,
    bend: Vec3,
    most: f64,
) -> Option<(scx_nurbs::NurbsCurve<3>, f64)> {
    let (dom, p) = (n.domain(), n.degree());
    let end = match side {
        Approach::Above => dom.min(),
        Approach::Below => dom.max(),
    };
    let size = bend.length();
    if n.weights().is_some()
        || p < 3
        || at != end
        || n.knot_vector().multiplicity(at) < p
        || !(size > 0.0 && size.is_finite() && most > 0.0)
    {
        return None;
    }
    #[expect(clippy::cast_precision_loss, reason = "a degree is small")]
    let c = (p * (p - 1)) as f64;
    // the third control point from the end, and the lengths to the first two spans' ends
    let third = |n: &scx_nurbs::NurbsCurve<3>| -> Option<(usize, f64, f64)> {
        let (_, nb, k1) = end_controls(n, at, side)?;
        let (i, k2) = match side {
            Approach::Above => (nb + 1, *n.knots().get(nb + p + 1)?),
            Approach::Below => (nb.checked_sub(1)?, *n.knots().get(nb)?),
        };
        Some((i, (k1 - at).abs(), (k2 - at).abs()))
    };
    let (_, u1, u2) = third(n)?;
    let mut out = n.clone();
    let mut raising = 0.0;
    if size * u1 * u2 / c > 0.5 * most {
        let w = (most * c / size).sqrt();
        let w = w.min(u1);
        let away = if side == Approach::Above { 1.0 } else { -1.0 };
        for to in [0.5 * w, w] {
            let k = at + away * to;
            if k > dom.min() && k < dom.max() && n.knot_vector().multiplicity(k) == 0 {
                out = out.insert_knot(k, 1).ok()?;
            }
        }
        raising = scx_nurbs::deviation::distance(n, &out).ok()?;
    }
    let (i, u1, u2) = third(&out)?;
    let mut points = out.points().to_vec();
    let q = points.get_mut(i)?;
    let was = Point3::from_array(*q);
    let new = was + bend * (u1 * u2 / c);
    let moved = scx_nurbs::deviation::norm_up(&(new - was).to_array())?;
    let moved = (moved * (1.0 + 2.0 * f64::EPSILON) + raising).next_up();
    if !(moved.is_finite() && moved <= most) {
        return None;
    }
    *q = new.to_array();
    let out = scx_nurbs::NurbsCurve::new(out.knot_vector().clone(), points, None).ok()?;
    Some((out, moved))
}

/// The control point of `n` that is its point at `at`, a knot of multiplicity at least the
/// degree, the next one on `side`, and the knot that ends the span on that side. `None`
/// where that side holds no span.
fn end_controls(
    n: &scx_nurbs::NurbsCurve<3>,
    at: f64,
    side: Approach,
) -> Option<(usize, usize, f64)> {
    let knots = n.knots();
    let (k, nb, next) = match side {
        Approach::Above => {
            let last = knots.partition_point(|&k| k <= at).checked_sub(1)?;
            let k = last.checked_sub(n.degree())?;
            (k, k + 1, *knots.get(last + 1)?)
        }
        Approach::Below => {
            let k = knots.partition_point(|&k| k < at).checked_sub(1)?;
            (k, k.checked_sub(1)?, *knots.get(k)?)
        }
    };
    (next != at).then_some((k, nb, next))
}

/// The polar form at the parameters `at` (three or more) of the cubic with Bezier controls
/// `bezier` over `[0, 1]`: the mean over the triples of `at` of the cubic's own, which is
/// de Casteljau's with one parameter a step.
fn polar(bezier: &[Vec3; 4], at: &[f64]) -> Vec3 {
    let [a, b, c, d] = *bezier;
    let mix = |p: Vec3, q: Vec3, s: f64| p * (1.0 - s) + q * s;
    let (mut sum, mut n) = (Vec3::ZERO, 0.0);
    for (i, &r) in at.iter().enumerate() {
        let one = [mix(a, b, r), mix(b, c, r), mix(c, d, r)];
        for (j, &s) in at.iter().enumerate().skip(i + 1) {
            let two = [mix(one[0], one[1], s), mix(one[1], one[2], s)];
            for &t in at.iter().skip(j + 1) {
                sum += mix(two[0], two[1], t);
                n += 1.0;
            }
        }
    }
    sum * (1.0 / n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{Ellipse, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    // an ellipse in z = 0, semi-axes 2 and 1, run on past its angle pi/2 (the top of its
    // minor axis, where its tangent is -x) along the line y = 1 going -x at unit speed
    fn ellipse_then_line() -> (Spine, f64) {
        let e = Ellipse::new(
            Frame::WORLD,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let joint = core::f64::consts::FRAC_PI_2;
        let line = Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        let s = Spine::from(Curve::Ellipse(e))
            .joined(true, joint, Curve::Line(line), 0.0, true, 1e-12)
            .unwrap();
        (s, joint)
    }

    #[test]
    fn an_ellipse_run_on_along_a_line_is_c1_at_the_joint_and_each_piece_on_its_own_parameter() {
        let (s, joint) = ellipse_then_line();
        let below = s.jet::<1>(joint, Approach::Below);
        let above = s.jet::<1>(joint, Approach::Above);
        assert!((below.point - above.point).length() <= 1e-15);
        assert!(
            (below.d[0] - above.d[0]).length() <= 1e-15,
            "{below:?} {above:?}"
        );
        // the own piece is the ellipse on its angle, bit for bit
        let Curve::Ellipse(e) = s.own().clone() else {
            unreachable!()
        };
        assert_eq!(s.point(1.0), Curve::Ellipse(e).point(1.0));
        // past the joint, the line at the ellipse's speed there (2: the major semi-axis)
        let p = s.point(joint + 0.25);
        assert!((p - Point3::new(-0.5, 1.0, 0.0)).length() <= 1e-15, "{p:?}");
        assert_eq!(s.joints(), vec![joint]);
        assert_eq!(s.gaps(), vec![1e-12]);
    }

    #[test]
    fn a_piece_run_on_before_the_start_reads_backwards() {
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        // a second line, reached at its parameter 3, its parameter growing toward the joint
        let other = Line::new(Point3::new(-3.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 0.0)).unwrap();
        let s = Spine::from(Curve::Line(line))
            .joined(false, 0.0, Curve::Line(other), 1.5, false, 1e-12)
            .unwrap();
        let j = s.jet::<1>(-1.0, Approach::Above);
        assert!(
            (j.point - Point3::new(-1.0, 0.0, 0.0)).length() <= 1e-15,
            "{j:?}"
        );
        assert!(
            (j.d[0] - Vec3::new(1.0, 0.0, 0.0)).length() <= 1e-15,
            "{j:?}"
        );
    }

    #[test]
    fn pieces_apart_or_out_of_order_are_not_joined() {
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let off = Line::new(Point3::new(1.0, 1e-6, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let s = Spine::from(Curve::Line(line));
        assert_eq!(
            s.clone()
                .joined(true, 1.0, Curve::Line(off), 0.0, true, 1e-9)
                .err(),
            Some(JoinError::Apart)
        );
        let s = s
            .joined(true, 1.0, Curve::Line(off), 0.0, true, 1e-5)
            .unwrap();
        assert_eq!(
            s.joined(true, 0.5, Curve::Line(off), 0.0, true, 1e-5).err(),
            Some(JoinError::Order)
        );
    }

    /// Row PF1992: a spine broken inside its own curve is that curve, point for point, with a
    /// joint at the break and nowhere else; the other side can be broken too, a side once.
    #[test]
    fn a_spine_broken_inside_its_curve_is_that_curve_with_a_joint() {
        let ellipse = ellipse_then_line().0.own().clone();
        let s = Spine::from(ellipse.clone());
        let b = s.clone().broken_at(1.25, true).broken_at(0.5, false);
        assert_eq!(b.joints(), vec![0.5, 1.25]);
        assert_eq!(b.single(), Some(&ellipse));
        assert!(!b.is_single() && s.smooth_at(1.25) && !b.smooth_at(1.25) && b.smooth_at(1.0));
        for t in [-0.5, 0.5, 0.75, 1.25, 2.0] {
            for side in [Approach::Below, Approach::Above] {
                assert_eq!(b.jet::<2>(t, side), s.jet::<2>(t, side), "{t} {side:?}");
            }
        }
        assert_eq!(b.clone().broken_at(1.5, true), b);
    }

    #[test]
    fn an_enclosure_across_a_joint_holds_both_pieces_and_a_single_spine_reads_as_its_curve() {
        let (s, joint) = ellipse_then_line();
        let t = Ivl::new(joint - 0.3, joint + 0.4);
        let j = s.enclose_derivs_over::<2>(t);
        let inside = |x: Ivl, v: f64| x.lo <= v && v <= x.hi;
        for k in 0..=20 {
            let at = t.lo + (t.hi - t.lo) * f64::from(k) / 20.0;
            for side in [Approach::Below, Approach::Above] {
                let p = s.jet::<2>(at, side);
                assert!(
                    inside(j.point.x, p.point.x) && inside(j.point.y, p.point.y),
                    "{at}"
                );
                for (d, e) in j.d.iter().zip(p.d) {
                    assert!(inside(d.x, e.x) && inside(d.y, e.y), "{at}: {d:?} {e:?}");
                }
            }
        }
        // the joint's gap widens the point
        assert!(j.point.z.lo <= -1e-12 && j.point.z.hi >= 1e-12);
        // a single spine: its curve's own enclosure, bit for bit
        let one = Spine::from(s.own().clone());
        assert_eq!(one.single(), Some(s.own()));
        assert_eq!(
            one.enclose_derivs_over::<2>(Ivl::new(0.1, 0.7)),
            s.own().enclose_derivs_over::<2>(Ivl::new(0.1, 0.7))
        );
        assert!(s.single().is_none());
    }

    #[test]
    fn the_joints_are_breaks_and_the_pieces_read_back_from_their_parts() {
        let (s, joint) = ellipse_then_line();
        assert_eq!(s.breaks(0.0, 3.0), vec![joint]);
        assert!(s.breaks(0.0, joint).is_empty());
        assert!(!s.smooth_at(joint) && s.smooth_at(1.0));
        let back = Spine::from_pieces(s.own().clone(), s.before().to_vec(), s.after().to_vec());
        assert_eq!(back, Ok(s.clone()));
        let mut bad = s.after().to_vec();
        bad[0].scale = 0.0;
        assert_eq!(
            Spine::from_pieces(s.own().clone(), Vec::new(), bad).err(),
            Some(JoinError::Speed)
        );
        let twice = [s.after()[0].clone(), s.after()[0].clone()].to_vec();
        assert_eq!(
            Spine::from_pieces(s.own().clone(), Vec::new(), twice).err(),
            Some(JoinError::Order)
        );
        // the line past the joint runs on with no end; the ellipse's tangent there is -x
        assert_eq!(s.ends(), [None, None]);
        let d = s.tangent_dir(joint + 0.1, Approach::Above).unwrap();
        assert!((Vec3::from(d) - Vec3::new(-1.0, 0.0, 0.0)).length() <= 1e-15);
    }

    // a cubic B-spline from `a` along `d0` at its start bending gently, on [0, 2]: the
    // piece of a fitted edge, rational where `weights` are given
    fn cubic(a: Point3, d0: Vec3, weights: Option<Vec<f64>>) -> Curve {
        let pts = [
            a,
            a + d0 * 0.4,
            a + Vec3::new(0.8, 0.05, 0.0),
            a + Vec3::new(1.4, 0.2, 0.01),
            a + Vec3::new(2.0, 0.3, 0.0),
        ]
        .map(Point3::to_array)
        .to_vec();
        let kv = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0])
            .unwrap();
        Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(kv, pts, weights).unwrap(),
        ))
    }

    /// Row PF8640: a piece that bends `1e-4` per mm away from the spine it is tangent to leaves the
    /// joint with the spine's curvature, at either end and at a piece's own speed, its point and
    /// tangent there kept; no point moves more than the bound, nor that more than asked, however
    /// little is asked.
    #[test]
    fn a_piece_that_goes_on_from_the_spine_leaves_it_with_its_curvature() {
        let bend = |s: &Spine, t: f64, side: Approach| {
            let j = s.jet::<2>(t, side);
            let v = j.d[0].length();
            j.d[0].cross(j.d[1]) * (1.0 / (v * v * v))
        };
        for (after, speed) in [(true, 1.0), (true, 2.0), (false, 1.0), (false, 0.5)] {
            let way = if after { 1.0 } else { -1.0 };
            let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            // y = 5e-5 x^2 run away from the origin, as a cubic with two knots inside
            let kv = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
                .unwrap();
            let l = 2.0;
            let pts = vec![
                [0.0, 0.0, 0.0],
                [way * l / 3.0, 0.0, 0.0],
                [way * 2.0 * l / 3.0, 5e-5 * l * l / 3.0, 0.0],
                [way * l, 5e-5 * l * l, 0.0],
            ];
            let n = scx_nurbs::NurbsCurve::new(kv, pts, None).unwrap();
            let n = n.insert_knot(0.3, 1).unwrap().insert_knot(0.7, 1).unwrap();
            let piece = Curve::Nurbs(Arc::new(n));
            let line = Line::new(line.origin(), Vec3::new(speed, 0.0, 0.0)).unwrap();
            let joined = Spine::from(Curve::Line(line))
                .joined(after, 0.0, piece.clone(), 0.0, true, 1e-9)
                .unwrap();
            let (own, past) = if after {
                (Approach::Below, Approach::Above)
            } else {
                (Approach::Above, Approach::Below)
            };
            assert!((bend(&joined, 0.0, past).length() - 1e-4).abs() < 1e-12);
            for most in [1e-3, 1e-6, 1e-9] {
                let (s, moved) = joined.clone().curved_at_last_joint(after, most);
                assert!(moved > 0.0 && moved <= most, "{moved} for {most}");
                assert!(bend(&s, 0.0, past).length() < 1e-12, "{after} {most}");
                let (was, now) = (joined.jet::<1>(0.0, past), s.jet::<1>(0.0, past));
                assert!((was.point - now.point).length() <= 1e-15);
                assert!((was.d[0] - now.d[0]).length() <= 1e-13);
                assert_eq!(s.jet::<1>(0.0, own), joined.jet::<1>(0.0, own));
                let p = if after { s.after() } else { s.before() };
                for k in 0..=400 {
                    let u = f64::from(k) / 400.0;
                    let off = (p[0].curve.point(u) - piece.point(u)).length();
                    assert!(off <= moved * (1.0 + 1e-9) + 1e-15, "{u}: {off}");
                }
                // nothing left to bend
                let (_, again) = s.curved_at_last_joint(after, most);
                assert!(again < 1e-6 * most, "{again}");
            }
        }
    }

    #[test]
    fn a_fitted_piece_turned_inside_its_gap_is_made_tangent_and_moves_no_more_than_its_bound() {
        let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        for weights in [None, Some(vec![1.0, 0.9, 1.2, 1.0, 1.1])] {
            // the piece starts 2e-6 off the line's end and turned 3e-6 rad off its direction
            let a = Point3::new(1.0, 2e-6, 0.0);
            let piece = cubic(a, Vec3::new(1.0, 3e-6, 0.0), weights.clone());
            let joined = Spine::from(Curve::Line(line))
                .joined(true, 1.0, piece.clone(), 0.0, true, 1e-4)
                .unwrap();
            let below = joined.jet::<1>(1.0, Approach::Below);
            let before = joined.jet::<1>(1.0, Approach::Above);
            assert!(
                (below.d[0].normalized().unwrap().as_vec()
                    - before.d[0].normalized().unwrap().as_vec())
                .length()
                    > 1e-6
            );
            let (s, moved) = joined.tangent_at_last_joint(true);
            assert!(moved > 2e-6 && moved < 1e-4, "{moved}");
            let above = s.jet::<1>(1.0, Approach::Above);
            assert!((above.point - below.point).length() <= 1e-15, "{above:?}");
            assert!(
                (above.d[0] - below.d[0]).length() <= 1e-14,
                "{above:?} {below:?}"
            );
            // every point of the piece moved within the bound; its far end not at all
            let Curve::Nurbs(n) = &s.after()[0].curve else {
                unreachable!()
            };
            for k in 0..=200 {
                let u = 2.0 * f64::from(k) / 200.0;
                let was = piece.point(u);
                let now = Point3::from_array(n.point(u, Approach::Below).unwrap());
                assert!((now - was).length() <= moved * (1.0 + 1e-9), "{u}");
            }
            assert_eq!(
                n.point(2.0, Approach::Below).unwrap(),
                piece.point(2.0).to_array()
            );
            // the same piece reached backwards past the bottom of a spine running -x
            let back = Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
            let joined = Spine::from(Curve::Line(back))
                .joined(false, 1.0, piece.clone(), 0.0, true, 1e-4)
                .unwrap();
            let above = joined.jet::<1>(1.0, Approach::Above);
            let (s, moved) = joined.tangent_at_last_joint(false);
            assert!(moved > 2e-6 && moved < 1e-4, "{moved}");
            let below = s.jet::<1>(1.0, Approach::Below);
            assert!((above.point - below.point).length() <= 1e-15);
            assert!(
                (above.d[0] - below.d[0]).length() <= 1e-14,
                "{above:?} {below:?}"
            );
        }
    }

    // The unit circle about the origin from the angle 1 to 0, run on past a line's end, as
    // cubic Hermite spans with a double knot between them, the first 3e-3 long as a trace's
    // last step may be: its start 1.3e-6 off the line's end along the line, inside the
    // edges' accuracy (a torus slit's rims met so, row PF6270). Made tangent, the piece keeps
    // the circle's curvature to the Hermite spans' own error (h^2 / 12 = 0.013 at h = 0.4):
    // over the first span alone the move added 6 * 1.3e-6 / 9e-6 = 0.87.
    #[test]
    fn a_short_first_span_does_not_bend_a_piece_made_tangent() {
        let ends = [0.0, 3e-3, 0.4, 0.8, 1.0];
        let at = |t: f64| {
            let (sn, c) = fmath::sin_cos(t);
            (Point3::new(sn, 1.0 - c, 0.0), Vec3::new(c, sn, 0.0))
        };
        let (mut knots, mut pts) = (vec![0.0; 4], vec![at(0.0).0]);
        for w in ends.windows(2) {
            let ((p, dp), (q, dq)) = (at(w[0]), at(w[1]));
            let h = (w[1] - w[0]) / 3.0;
            pts.extend([p + dp * h, q - dq * h]);
            knots.extend([w[1]; 2]);
        }
        pts.push(at(1.0).0);
        knots.extend([1.0; 2]);
        let kv = scx_nurbs::KnotVector::new(3, knots).unwrap();
        let pts = pts.into_iter().map(Point3::to_array).collect();
        let piece = Curve::Nurbs(Arc::new(scx_nurbs::NurbsCurve::new(kv, pts, None).unwrap()));
        let off = 1.3e-6;
        let line = Line::new(Point3::new(off - 1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let joined = Spine::from(Curve::Line(line))
            .joined(true, 1.0, piece, 0.0, true, 5e-6)
            .unwrap();
        let (s, moved) = joined.tangent_at_last_joint(true);
        assert!(moved >= off * (1.0 - 1e-9) && moved <= 5e-6, "{moved}");
        assert!((s.point(1.0) - Point3::new(off, 0.0, 0.0)).length() < 1e-15);
        for w in ends.windows(2) {
            for k in 0..=8 {
                let t = 1.0 + w[0] + (w[1] - w[0]) * f64::from(k) / 8.0;
                let side = if k == 0 {
                    Approach::Above
                } else {
                    Approach::Below
                };
                let j = s.jet::<2>(t, side);
                let speed = j.d[0].length();
                let bend = j.d[0].cross(j.d[1]).length() / (speed * speed * speed);
                assert!((bend - 1.0).abs() < 0.02, "{t}: {bend}");
            }
        }
    }

    /// Row `PF7282`: a joint a hair from a knot of either curve is on the knot, so the spine has
    /// one break there, both ways along it; a knot past the inner pole zone keeps its own break,
    /// and so does one where the two curves stand further apart than the gap.
    #[test]
    fn a_joint_beside_a_knot_is_on_it() {
        // the line along x, as cubics of three spans with double knots, `x` its parameter
        let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0, 1.0];
        let kv = scx_nurbs::KnotVector::new(3, knots.to_vec()).unwrap();
        let pts = (1..9)
            .map(|i| [knots[i..i + 3].iter().sum::<f64>() / 3.0, 0.0, 0.0])
            .collect();
        let curve = Curve::Nurbs(Arc::new(scx_nurbs::NurbsCurve::new(kv, pts, None).unwrap()));
        let line = |x: f64, y: f64| {
            Curve::Line(Line::new(Point3::new(x, y, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
        };
        for after in [false, true] {
            for (off, y, breaks) in [
                (3e-13, 0.0, 1),
                (-3e-13, 0.0, 1),
                (5e-7, 0.0, 1),
                (1e-3, 0.0, 2),
                (5e-7, 1e-12, 2),
            ] {
                let off = if after { -off } else { off };
                let joint = 0.5 - off;
                let gap = if y > 0.0 { 1e-10 } else { 1e-6 };
                let s = Spine::from(curve.clone())
                    .joined(after, joint, line(joint, y), 0.0, after, gap)
                    .unwrap()
                    .last_joint_on_break(after, 1e-5);
                let found = s.breaks(0.3, 0.7);
                assert_eq!(found.len(), breaks, "{after} {off} {y}: {found:?}");
                let on = if breaks == 1 { 0.5 } else { joint };
                assert_eq!(s.joints(), [on], "{after} {off} {y}");
            }
        }
        // the piece's own knot beside the place it is read from
        let s = Spine::from(line(0.0, 0.0))
            .joined(true, 0.5, curve, 0.5 - 3e-13, true, 1e-6)
            .unwrap()
            .last_joint_on_break(true, 1e-5);
        assert_eq!(s.breaks(0.3, 0.7), [0.5]);
    }

    /// A curve ending at `0` at unit speed along x, its last knot `h` before the end: past the
    /// knot `(t - f t^2 / 2h, -b t^2 / 2h)`, before it the tangent line there, of speed `1 + f`
    /// along x and `b` along y. Turned about for `!after`: it starts at `0`.
    fn ending(h: f64, f: f64, b: f64, after: bool) -> Spine {
        let line = |t: f64| {
            let u = t + h;
            [-h - f * h / 2.0 + (1.0 + f) * u, b * (u - h / 2.0), 0.0]
        };
        let mut pts = vec![
            line(-1.0),
            line((-1.0 - h) / 2.0),
            [-h / 2.0, 0.0, 0.0],
            [0.0; 3],
        ];
        let mut knots = vec![-1.0, -1.0, -1.0, -h, 0.0, 0.0, 0.0];
        if !after {
            pts.reverse();
            for x in pts.iter_mut().flatten() {
                *x = -*x;
            }
            knots.reverse();
            for k in &mut knots {
                *k = -*k;
            }
        }
        let kv = scx_nurbs::KnotVector::new(2, knots).unwrap();
        Spine::from(Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(kv, pts, None).unwrap(),
        )))
    }

    /// Row `PF7282` (review 1233D): a joint put on a knot takes the speeds and tangents there, and
    /// stays where the join would not hold there, both ways along the spine and with the line
    /// joined run either way.
    #[test]
    fn a_joint_on_a_knot_joins_as_the_curves_do_there() {
        for (after, along) in [(true, true), (true, false), (false, true), (false, false)] {
            let x = if along { 1.0 } else { -1.0 };
            let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(x, 0.0, 0.0)).unwrap();
            let joined = |h: f64, f: f64, b: f64, most: f64| {
                ending(h, f, b, after)
                    .joined(after, 0.0, Curve::Line(line), 0.0, after == along, 1e-5)
                    .unwrap()
                    .last_joint_on_break(after, most)
            };
            let knot = |h: f64| if after { -h } else { h };
            let sides = |s: &Spine| {
                let j = s.joints()[0];
                [Approach::Below, Approach::Above].map(|a| s.jet::<1>(j, a).d[0])
            };
            // twice as fast at the knot as at the end: the scale is the knot's
            let s = joined(2e-7, 1.0, 0.0, 2e-5);
            assert_eq!(s.joints(), [knot(2e-7)], "{after} {along}");
            let [a, b] = sides(&s);
            assert!((a - b).length() < 1e-9, "{after} {along}: {a:?} {b:?}");
            // tangent at the end and turned by 0.001 at the knot: the joint stays
            for h in [2e-7, 5e-7] {
                let s = joined(h, 0.0, 1e-3, 2e-5);
                assert_eq!(s.joints(), [0.0], "{after} {along} {h}");
                let [a, b] = sides(&s);
                assert!((a - b).length() < 1e-9, "{after} {along} {h}: {a:?} {b:?}");
            }
            // the same turn allowed: it moves
            assert_eq!(joined(2e-7, 0.0, 1e-3, 2e-3).joints(), [knot(2e-7)]);
            // a knot within the zone by the end's speed, 1.35e-6 along the curve: it stays
            assert_eq!(joined(9e-7, 1.0, 0.0, 2e-5).joints(), [0.0]);
        }
    }

    // Three lines end to end along x, the middle one `5e-7` long: neither has a knot, and the only
    // break near the last joint is the joint at the other end, which is not a place for it.
    #[test]
    fn a_joint_is_not_put_on_the_joint_at_the_other_end() {
        let line = || Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
        for after in [true, false] {
            let t = if after { 5e-7 } else { -5e-7 };
            let s = Spine::from(line())
                .joined(!after, 0.0, line(), 0.0, !after, 1e-6)
                .unwrap()
                .joined(after, t, line(), t, after, 1e-6)
                .unwrap();
            assert_eq!(s.joints().len(), 2, "{after}");
            assert_eq!(s.clone().last_joint_on_break(after, 1e-5), s, "{after}");
        }
    }

    // The limitation left by row PF6270, as it is today: a straight piece run on past a line 1.3e-6
    // beside it, its first span 3e-3 long. As parabolas its knots are of full multiplicity, so
    // the move `e (1 - s)^2 (1 + 2 s)` ends at the first of them and bends the piece by
    // 6 * 1.3e-6 / 9e-6 = 0.87 at both ends of that span; nothing past it moves. As cubics with
    // double knots it runs on to the piece's end, a length of 1, and bends it by 7.8e-6 at most.
    #[test]
    fn a_short_first_span_before_a_knot_of_full_multiplicity_takes_the_whole_bend() {
        let (off, first) = (1.3e-6, 3e-3);
        let line = Line::new(Point3::new(-1.0, off, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        for (p, degree, length) in [(2, 2.0, first), (3, 3.0, 1.0)] {
            let mut knots = vec![0.0; p + 1];
            knots.extend([first, first, 0.4, 0.4]);
            knots.extend(vec![1.0; p + 1]);
            // each control at the mean of its knots, so the piece's parameter is its x
            let points = (0..knots.len() - p - 1)
                .map(|i| [knots[i + 1..=i + p].iter().sum::<f64>() / degree, 0.0, 0.0])
                .collect();
            let kv = scx_nurbs::KnotVector::new(p, knots).unwrap();
            let n = scx_nurbs::NurbsCurve::new(kv, points, None).unwrap();
            let (s, moved) = Spine::from(Curve::Line(line))
                .joined(true, 1.0, Curve::Nurbs(Arc::new(n)), 0.0, true, 5e-6)
                .unwrap()
                .tangent_at_last_joint(true);
            assert!(moved >= off && moved <= off * (1.0 + 1e-6), "{p}: {moved}");
            let bend = |t: f64, side| {
                let j = s.jet::<2>(t, side);
                let speed = j.d[0].length();
                j.d[0].cross(j.d[1]).length() / (speed * speed * speed)
            };
            let want = 6.0 * off / (length * length);
            let joint = bend(1.0, Approach::Above);
            assert!((joint - want).abs() <= 1e-6 * want + 1e-9, "{p}: {joint}");
            let knot = s.breaks(1.0, f64::INFINITY)[0];
            let below = bend(knot, Approach::Below);
            // the move's second derivative goes evenly from -6 e / L^2 to 6 e / L^2 over its length
            let there = want * (1.0 - 2.0 * first / length).abs();
            assert!((below - there).abs() <= 1e-6 * want + 1e-9, "{p}: {below}");
            let above = bend(knot, Approach::Above);
            let past = if p == 2 { 0.0 } else { there };
            assert!((above - past).abs() <= 1e-6 * want + 1e-9, "{p}: {above}");
            // no corner is made at the knot
            let [a, b] = [Approach::Below, Approach::Above]
                .map(|side| s.jet::<1>(knot, side).d[0].normalized().unwrap().as_vec());
            assert!(a.cross(b).length() <= 1e-12, "{p}");
        }
    }

    // The segment from (0, 0) to (3, 0) as one cubic with evenly spaced controls and weights
    // falling tenfold from one to the next, met at its heavy end by a line through the origin
    // turned 1e-5 rad. The derivative there is 3 * 0.1 * (1, 0, 0), so turning it moves the
    // next control 1e-5 / 0.3 * 0.3 = 1e-5, ten times what the fading cubic has there (a third
    // of the derivative's difference, 1e-6). The control's basis function is 3/8 at
    // t = 10/11, so the curve itself would move 3.75e-6: with a gap of 2e-6 the piece is left as
    // it is, run forwards or backwards, past the spine's top or its bottom; with one of 1.1e-5 it
    // is turned, moved by 1e-5.
    #[test]
    fn a_rational_piece_is_not_moved_past_its_gap_by_its_weights() {
        let kv = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let kv = kv.unwrap();
        let points = [0.0, 1.0, 2.0, 3.0].map(|x| [x, 0.0, 0.0]);
        let weights = [1.0, 0.1, 0.01, 0.001];
        let piece = |backwards: bool| {
            let (mut p, mut w) = (points.to_vec(), weights.to_vec());
            if backwards {
                p.reverse();
                w.reverse();
            }
            let n = scx_nurbs::NurbsCurve::new(kv.clone(), p, Some(w)).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let (sn, c) = fmath::sin_cos(1e-5);
        for after in [true, false] {
            // travelling towards the piece past the top, away from it past the bottom
            let along = Vec3::new(c, sn, 0.0) * if after { 1.0 } else { -1.0 };
            let line = Line::new(Point3::ORIGIN, along).unwrap();
            for backwards in [false, true] {
                let what = format!("after {after}, backwards {backwards}");
                let at = if backwards { 1.0 } else { 0.0 };
                // whether the piece's parameter grows away from the joint
                let forward = !backwards;
                let joined = |gap: f64| {
                    Spine::from(Curve::Line(line))
                        .joined(after, 0.0, piece(backwards), at, forward, gap)
                        .unwrap()
                };
                let tight = joined(2e-6);
                assert_eq!(
                    tight.clone().tangent_at_last_joint(after),
                    (tight, 0.0),
                    "{what}"
                );
                let (s, moved) = joined(1.1e-5).tangent_at_last_joint(after);
                assert!((moved - 1e-5).abs() < 1e-9, "{what}: {moved}");
                let [below, above] =
                    [Approach::Below, Approach::Above].map(|side| s.jet::<1>(0.0, side).d[0]);
                assert!(
                    (below - above).length() < 1e-14,
                    "{what}: {below:?} {above:?}"
                );
            }
        }
    }

    /// Row PF6437: at the image of a piece's knot each side reads its own polynomial, whatever
    /// the map between the spine's parameter and the piece's rounds to. The piece's second
    /// derivative jumps by a known amount at its double knot.
    #[test]
    fn a_joined_piece_s_knot_reads_each_side_s_derivatives() {
        // y = 0 up to u = 1 and (u - 1)^2 past it, x = u: C1, y'' from 0 to 2
        let pts = [
            [0.0, 0.0, 0.0],
            [1.0 / 3.0, 0.0, 0.0],
            [2.0 / 3.0, 0.0, 0.0],
            [4.0 / 3.0, 0.0, 0.0],
            [5.0 / 3.0, 1.0 / 3.0, 0.0],
            [2.0, 1.0, 0.0],
        ];
        let kv =
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0])
                .unwrap();
        let piece = Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(kv, pts.to_vec(), None).unwrap(),
        ));
        let mut rounded = 0;
        for i in 1..200 {
            let joint = f64::from(i) * 0.153_711;
            let speed = 1.0 + f64::from(i) * 0.013_7;
            for forward in [true, false] {
                // a line reaching the piece's start (or its end, run backwards) at `joint`
                let (at, from, d) = if forward {
                    (0.0, Point3::ORIGIN, Vec3::new(speed, 0.0, 0.0))
                } else {
                    let d = Vec3::new(-1.0, -2.0, 0.0).normalized().unwrap().as_vec();
                    (2.0, Point3::new(2.0, 1.0, 0.0), d * speed)
                };
                let line = Line::new(from - d * joint, d).unwrap();
                let s = Spine::from(Curve::Line(line))
                    .joined(true, joint, piece.clone(), at, forward, 1e-9)
                    .unwrap();
                let breaks = s.breaks(joint, f64::INFINITY);
                assert_eq!(breaks.len(), 1, "{breaks:?}");
                let (t, p) = (breaks[0], &s.after()[0]);
                rounded += i32::from(p.u(t) != 1.0);
                let second = |side| s.jet::<2>(t, side).d[1].y / (p.scale * p.scale);
                let (below, above) = (second(Approach::Below), second(Approach::Above));
                let want = if forward { [0.0, 2.0] } else { [2.0, 0.0] };
                assert!((below - want[0]).abs() <= 1e-9, "{i} {forward}: {below}");
                assert!((above - want[1]).abs() <= 1e-9, "{i} {forward}: {above}");
                let over = |side| {
                    let y = s.jet_over::<2>(Ivl::from(t), side).d[1].y;
                    y.mid() / (p.scale * p.scale)
                };
                assert!((over(Approach::Below) - want[0]).abs() <= 1e-9);
                assert!((over(Approach::Above) - want[1]).abs() <= 1e-9);
            }
        }
        // the map rounds off the knot in some of them, so the test reads what it is about
        assert!(rounded > 20, "{rounded}");
    }

    /// Row PF6437: a chain of parabolas met a little off its start, its speed stepping at its
    /// double knot, keeps its tangent there: the move ends at that knot. Over both spans it
    /// would add the one derivative to either side's speed and turn the chain by their quotients.
    #[test]
    fn a_move_across_a_chain_of_parabolas_ends_at_its_knot() {
        let line = Line::new(Point3::new(0.0, 1e-6, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        // the speed 1 up to the knot and 1/4 past it
        let kv = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 5.0, 5.0, 5.0]);
        let pts = [1.0, 1.5, 2.0, 2.5, 3.0].map(|x| [x, 0.0, 0.0]);
        for weights in [None, Some(vec![1.0, 0.9, 1.0, 0.9, 1.0])] {
            let n = scx_nurbs::NurbsCurve::new(kv.clone().unwrap(), pts.to_vec(), weights);
            let piece = Curve::Nurbs(Arc::new(n.unwrap()));
            let joined = Spine::from(Curve::Line(line))
                .joined(true, 1.0, piece, 0.0, true, 1e-4)
                .unwrap();
            let (s, moved) = joined.tangent_at_last_joint(true);
            assert!((1e-6..1e-5).contains(&moved), "{moved}");
            let t = s.breaks(1.0, f64::INFINITY)[0];
            let [a, b] = [Approach::Below, Approach::Above]
                .map(|side| s.jet::<1>(t, side).d[0].normalized().unwrap().as_vec());
            let turn = a.cross(b).length();
            assert!(turn <= 1e-14, "{turn}");
        }
    }

    /// Row PF6437 (review 1222fA): the move is of the piece given. A weighted chain of parabolas
    /// far from the origin is raised to a cubic first, which rounds by that distance: the bound
    /// returned holds the raising with the control points' moves, and a gap that holds the
    /// points' moves alone leaves the piece as it is.
    #[test]
    fn a_far_weighted_chain_is_not_moved_past_its_gap_by_raising_its_degree() {
        let kv = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        let kv = kv.unwrap();
        for far in [1e5, 3e6] {
            // turned 1e-5 rad off the line at its start; one direction either side of its knot
            let pts = [
                [far + 1.0, far, far],
                [far + 1.5, far + 5e-6, far],
                [far + 2.0, far + 0.1, far],
                [far + 2.5, far + 0.2, far],
                [far + 3.0, far + 0.5, far],
            ];
            let n = scx_nurbs::NurbsCurve::new(
                kv.clone(),
                pts.to_vec(),
                Some(vec![1.0, 0.9, 1.1, 0.7, 1.3]),
            )
            .unwrap();
            let line = Line::new(Point3::new(far, far, far), Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let joined = |gap: f64| {
                Spine::from(Curve::Line(line))
                    .joined(true, 1.0, Curve::Nurbs(Arc::new(n.clone())), 0.0, true, gap)
                    .unwrap()
            };
            let (s, moved) = joined(1e-3).tangent_at_last_joint(true);
            let Curve::Nurbs(now) = &s.after()[0].curve else {
                unreachable!()
            };
            // the span's far knot is held three times as a cubic's: nothing is inserted
            let raised = n.elevate(1).unwrap();
            assert_eq!(raised.knots(), now.knots());
            let points = raised
                .points()
                .iter()
                .zip(now.points())
                .map(|(a, b)| (Point3::from_array(*a) - Point3::from_array(*b)).length())
                .fold(0.0, f64::max);
            let raising = scx_nurbs::deviation::distance(&n, &raised).unwrap();
            assert!(points > 1e-6 && raising > 0.0, "{far}: {points} {raising}");
            assert!(moved >= points + raising, "{far}: {moved}");
            assert!(
                moved <= (points + raising) * (1.0 + 1e-12),
                "{far}: {moved}"
            );
            // held at the bound itself, and left alone under it
            assert_eq!(joined(moved).tangent_at_last_joint(true).1, moved);
            for gap in [moved.next_down(), points + 0.5 * raising, points] {
                let left = joined(gap);
                assert_eq!(left.clone().tangent_at_last_joint(true), (left, 0.0));
            }
        }
    }

    /// Row PF6437: a chain of parabolas made tangent at its joint stays tangent at its next
    /// knot, a double one, though its tangent there is its points' and not its knots'.
    #[test]
    fn a_chain_of_parabolas_made_tangent_at_a_joint_keeps_its_tangent_at_the_next_knot() {
        let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let kv = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        let kv = kv.unwrap();
        // turned 1e-5 rad off the line at 0; one direction either side of 1
        let pts = [
            [1.0, 0.0, 0.0],
            [1.5, 5e-6, 0.0],
            [2.0, 0.1, 0.0],
            [2.5, 0.199_995, 0.0],
            [3.0, 0.5, 0.0],
        ];
        let weights = [None, Some(vec![1.0, 0.9, 1.0, 0.9, 1.0])];
        for weights in weights {
            let n = scx_nurbs::NurbsCurve::new(kv.clone(), pts.to_vec(), weights).unwrap();
            let piece = Curve::Nurbs(Arc::new(n));
            let joined = Spine::from(Curve::Line(line))
                .joined(true, 1.0, piece.clone(), 0.0, true, 1e-4)
                .unwrap();
            let (s, moved) = joined.tangent_at_last_joint(true);
            assert!(moved > 1e-6 && moved < 1e-4, "{moved}");
            let turn = |t: f64| {
                let [a, b] = [Approach::Below, Approach::Above]
                    .map(|side| s.jet::<1>(t, side).d[0].normalized().unwrap().as_vec());
                a.cross(b).length()
            };
            assert!(turn(1.0) <= 1e-14, "{}", turn(1.0));
            let t = s.breaks(1.0, f64::INFINITY)[0];
            assert!(turn(t) <= 1e-14, "{}", turn(t));
            for i in 0..=200 {
                let u = f64::from(i) / 100.0;
                let now = s.after()[0].curve.point(u);
                assert!(
                    (now - piece.point(u)).length() <= moved * (1.0 + 1e-9),
                    "{u}"
                );
            }
        }
    }

    #[test]
    fn a_joint_past_its_gap_or_on_an_analytic_piece_is_left_as_it_is() {
        let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let a = Point3::new(1.0, 0.0, 0.0);
        // turned 1e-3 rad: the leg's move (about 0.13 times that) passes a gap of 1e-5
        let piece = cubic(a, Vec3::new(1.0, 1e-3, 0.0), None);
        let joined = Spine::from(Curve::Line(line))
            .joined(true, 1.0, piece, 0.0, true, 1e-5)
            .unwrap();
        let (s, moved) = joined.clone().tangent_at_last_joint(true);
        assert_eq!((s, moved), (joined, 0.0));
        let (s, _) = ellipse_then_line();
        assert_eq!(s.clone().tangent_at_last_joint(true), (s.clone(), 0.0));
        assert_eq!(s.clone().tangent_at_last_joint(false), (s, 0.0));
    }

    /// Row `PF7499`: the unit of a line 20 long is 1 at ordinary speeds, the whole line where its
    /// knots are shorter than 1, and a hundredth of a millimetre of it where they are very long;
    /// 1 for a curve that is not a NURBS curve.
    #[test]
    fn the_unit_is_neither_longer_than_the_curve_nor_lost_in_rounding() {
        for (to, unit) in [
            (1e-9, 1e-9),
            (1e-4, 1e-4),
            (1.0, 1.0),
            (20.0, 1.0),
            (2000.0, 1.0),
            (2e4, 10.0),
            (2e9, 1e6),
        ] {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
            let ends = vec![[0.0, 0.0, 0.0], [20.0, 0.0, 0.0]];
            let n = scx_nurbs::NurbsCurve::new(knots, ends, None).unwrap();
            let got = Spine::from(Curve::Nurbs(Arc::new(n))).unit();
            assert!((got - unit).abs() <= 1e-12 * unit, "{to:e}: {got}");
        }
        // a line shorter than the least length: its whole knots, never more
        for to in [1e-3, 1.0, 100.0] {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
            let ends = vec![[0.0, 0.0, 0.0], [0.001, 0.0, 0.0]];
            let n = scx_nurbs::NurbsCurve::new(knots, ends, None).unwrap();
            assert_eq!(Spine::from(Curve::Nurbs(Arc::new(n))).unit(), to);
        }
        let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        assert_eq!(Spine::from(Curve::Line(line)).unit(), 1.0);
    }
}
