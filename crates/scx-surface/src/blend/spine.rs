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

use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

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

/// The interior knots of `n` strictly between `lo` and `hi`, increasing, each once.
fn interior_knots(
    n: &scx_nurbs::NurbsCurve<3>,
    lo: f64,
    hi: f64,
) -> impl Iterator<Item = f64> + '_ {
    let kv = n.knot_vector();
    let (d, knots) = (kv.domain(), kv.knots());
    let from = knots.partition_point(|&k| k <= lo.max(d.min()));
    let to = knots.partition_point(|&k| k < hi.min(d.max())).max(from);
    let inside = knots.get(from..to).unwrap_or(&[]);
    inside
        .iter()
        .enumerate()
        .filter(move |&(i, k)| i == 0 || inside.get(i - 1) != Some(k))
        .map(|(_, &k)| k)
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

    /// Whether the spine is its own curve alone.
    #[must_use]
    pub fn is_single(&self) -> bool {
        self.before.is_empty() && self.after.is_empty()
    }

    /// The own curve where the spine is it alone: for the readers of a curve's own form (a
    /// line's, a circle's, a NURBS curve's points), which a joined spine has not.
    #[must_use]
    pub fn single(&self) -> Option<&Curve> {
        self.is_single().then_some(&self.own)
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
        let mut out: Vec<f64> = self
            .joints()
            .into_iter()
            .filter(|&j| j > lo && j < hi)
            .collect();
        for (a, b, p) in self.spans() {
            let (from, to) = (lo.max(a), hi.min(b));
            if from.partial_cmp(&to) != Some(Ordering::Less) {
                continue;
            }
            match p {
                None => {
                    if let Curve::Nurbs(n) = &self.own {
                        out.extend(interior_knots(n, from, to));
                    }
                }
                Some(p) => {
                    if let Curve::Nurbs(n) = &p.curve {
                        let (u0, u1) = (p.u(from), p.u(to));
                        out.extend(
                            interior_knots(n, u0.min(u1), u0.max(u1))
                                .map(|u| p.t(u))
                                .filter(|&t| t > from && t < to),
                        );
                    }
                }
            }
        }
        out.sort_by(f64::total_cmp);
        out.dedup();
        out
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
    /// its control point at the joint moved onto the spine's point before the joint, and its
    /// neighbour moved so its derivative there, times the piece's scale, is the spine's
    /// before the joint (ruling 12-10, PF2362 (2)). With the move, a bound of how far any
    /// point of the piece moved: the larger of the two control points' moves, since the
    /// piece's rational basis functions are non-negative and sum to one with its weights
    /// unchanged (Piegl and Tiller, *The NURBS Book*, 2nd ed., §4.2). Zero, and the spine as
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

    /// The curve and its parameter at spine parameter `t`, read from `side` at a joint.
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
            Some(p) => (&p.curve, p.at + p.scale * (t - p.joint), p.scale),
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

/// `n` with its control points at `at`, read from `side`, moved so the curve passes through
/// `point` there with derivative `d` from that side: the knot `at` raised to multiplicity
/// `p` (the degree) first, so one control point is the curve's point there and the next
/// one along `side` sets its derivative, `c (P_nb - P_k)` from above, `c (P_k - P_nb)` from
/// below, `c = p / du * w_nb / w_k` with `du` the span's length on that side (the end
/// derivative of a rational B-spline, Piegl and Tiller §§3.3, 4.3). With the larger of the
/// two points' moves, which bounds the curve's ([`Spine::tangent_at_last_joint`]). `None`
/// where the degree is under two, `at` is not inside or at an end of the domain, the knot
/// is a break already (multiplicity over `p` inside the domain), the span on `side` is
/// empty, the move is zero or passes `most`.
fn tangent_end(
    n: &scx_nurbs::NurbsCurve<3>,
    at: f64,
    side: Approach,
    point: Point3,
    d: Vec3,
    most: f64,
) -> Option<(scx_nurbs::NurbsCurve<3>, f64)> {
    let p = n.degree();
    let dom = n.domain();
    if p < 2 || !(dom.min() <= at && at <= dom.max()) {
        return None;
    }
    let m = n.knot_vector().multiplicity(at);
    let end = at == dom.min() || at == dom.max();
    if m > p && !end {
        return None;
    }
    let raised = if m < p {
        n.insert_knot(at, p - m).ok()?
    } else {
        n.clone()
    };
    let knots = raised.knots();
    let first = knots.partition_point(|&k| k < at);
    let last = knots.partition_point(|&k| k <= at).checked_sub(1)?;
    let (k, nb, du) = match side {
        Approach::Above => {
            let k = last.checked_sub(p)?;
            (k, k + 1, knots.get(last + 1)? - at)
        }
        Approach::Below => {
            let k = first.checked_sub(1)?;
            (k, k.checked_sub(1)?, at - knots.get(first.checked_sub(1)?)?)
        }
    };
    if du.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let mut points = raised.points().to_vec();
    let weights = raised.weights().map(<[f64]>::to_vec);
    let w = |i: usize| weights.as_ref().map_or(Some(1.0), |w| w.get(i).copied());
    #[expect(clippy::cast_precision_loss, reason = "a degree is small")]
    let c = p as f64 / du * w(nb)? / w(k)?;
    let pk = Point3::from_array(*points.get(k)?);
    let pn = Point3::from_array(*points.get(nb)?);
    let leg = d * (1.0 / c);
    let new_n = match side {
        Approach::Above => point + leg,
        Approach::Below => point - leg,
    };
    let moved = (point - pk).length().max((new_n - pn).length());
    if !(moved > 0.0 && moved <= most) {
        return None;
    }
    *points.get_mut(k)? = point.to_array();
    *points.get_mut(nb)? = new_n.to_array();
    let out = scx_nurbs::NurbsCurve::new(raised.knot_vector().clone(), points, weights).ok()?;
    Some((out, moved))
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
}
