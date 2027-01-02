// Written for solidcorex. Apache-2.0.
//! A piece's own formula and certified enclosures of its point and partials to order 2 over
//! any uv box (research 73 §4.4, row SM5).
//!
//! A piece lies on one Bézier cell of its surface: one arc of an analytic kind (the arc that
//! holds its lower corner, as `Surface::box_over` picks it) or one knot span of a NURBS
//! surface. Its **home** is that cell's formula, continued past the cell where a box pokes
//! out of it (an arc's rational quadratic runs on round its circle; a span's polynomial
//! continues as `NurbsSurface::partials_over_piece` continues it). Along a direction a NURBS
//! surface repeats in, the span is one of the copy the piece is on ([`OnCopy`]). A proof over a box that
//! leaves the piece is then a proof about one smooth function, and a root on the piece's
//! edge is inside the box it is proved in.
//!
//! The analytic kinds are evaluated in [`Jet2`], a ring of values with their partials to
//! order 2 over intervals (forward-mode differentiation, rounded outward), through each kind's
//! own `eval` in any [`Ring`]; NURBS surfaces through `partials_over_piece::<2>`; a
//! procedural surface's definition in a dual of a dual of intervals (row PF1739: a round
//! on a twisted sweep's walls proves its stations against the walls themselves). A system
//! that needs only the first partials (an edge's or a ray's seed solve) takes [`Jet1`], the
//! same through [`Grad`] or `partials_over_piece::<1>`, at about half the work.

use core::ops::{Add, Div, Mul, Sub};

use crate::approximate::BoxJet;
use crate::gap::arcs_of;
use crate::procedural::dual::D1;
use crate::{Generator, Procedural, Surface};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{
    About, CopySpan, EnclosureCause, Expansion, NurbsSurface, NurbsSurfaceError, ParamAxis,
};

/// A surface's point and partials to order 2: over a uv box, each an enclosure
/// (`T = Ivl`, what [`Patch::jet`] gives), or at a point (`T = f64`).
#[derive(Clone, Copy, Debug)]
pub struct Jet<T = Ivl> {
    /// `S`.
    pub p: Vec3<T>,
    /// `S_u`.
    pub su: Vec3<T>,
    /// `S_v`.
    pub sv: Vec3<T>,
    /// `S_uu`.
    pub suu: Vec3<T>,
    /// `S_uv`.
    pub suv: Vec3<T>,
    /// `S_vv`.
    pub svv: Vec3<T>,
}

impl Jet {
    /// `S_u x S_v` over the box.
    pub fn normal(&self) -> Vec3<Ivl> {
        self.su.cross(self.sv)
    }

    /// The longest side of the box holding the point.
    pub fn size(&self) -> f64 {
        let w = |x: Ivl| x.hi - x.lo;
        w(self.p.x).max(w(self.p.y)).max(w(self.p.z))
    }

    /// The middle of the box holding the point.
    pub fn mid(&self) -> Point3 {
        Point3::new(self.p.x.mid(), self.p.y.mid(), self.p.z.mid())
    }

    /// The enclosure of the jet of the surface mapped by the linear map `m` (row `i` of the image is
    /// `m[i] . S`).
    #[must_use]
    pub fn mapped(&self, m: &[Vec3; 3]) -> Self {
        let rows = m.map(|r| Vec3::new(Ivl::from(r.x), Ivl::from(r.y), Ivl::from(r.z)));
        let of = |d: Vec3<Ivl>| Vec3::from(rows.map(|r| d.dot(r)));
        Self {
            p: of(self.p),
            su: of(self.su),
            sv: of(self.sv),
            suu: of(self.suu),
            suv: of(self.suv),
            svv: of(self.svv),
        }
    }

    /// The componentwise hull of two enclosures of jets: it holds every jet of the form
    /// `(1 - θ) J_a + θ J_b`, `θ` in `[0, 1]`, of any jets the two hold (each component's
    /// blend lies between its ends). Two pieces that meet along a knot line give a jet
    /// there for each; their hull holds every surface between them.
    #[must_use]
    pub fn hull(&self, b: &Self) -> Self {
        let h = |x: Vec3<Ivl>, y: Vec3<Ivl>| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
        Self {
            p: h(self.p, b.p),
            su: h(self.su, b.su),
            sv: h(self.sv, b.sv),
            suu: h(self.suu, b.suu),
            suv: h(self.suv, b.suv),
            svv: h(self.svv, b.svv),
        }
    }

    pub(crate) fn is_finite(&self) -> bool {
        [self.p, self.su, self.sv, self.suu, self.suv, self.svv]
            .iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
    }
}

/// A surface's point and first partials over a uv box, each an enclosure: what a system
/// that needs no curvature (an edge or a ray against a piece) evaluates, at about a third
/// of a [`Jet`]'s cost.
#[derive(Clone, Copy, Debug)]
pub struct Jet1 {
    /// `S`.
    pub p: Vec3<Ivl>,
    /// `S_u`.
    pub su: Vec3<Ivl>,
    /// `S_v`.
    pub sv: Vec3<Ivl>,
}

impl Jet1 {
    /// The componentwise hull of two enclosures, as [`Jet::hull`].
    #[must_use]
    pub fn hull(&self, b: &Self) -> Self {
        let h = |x: Vec3<Ivl>, y: Vec3<Ivl>| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
        Self {
            p: h(self.p, b.p),
            su: h(self.su, b.su),
            sv: h(self.sv, b.sv),
        }
    }

    /// The longest side of the box holding the point.
    pub fn size(&self) -> f64 {
        let w = |x: Ivl| x.hi - x.lo;
        w(self.p.x).max(w(self.p.y)).max(w(self.p.z))
    }

    /// The middle of the box holding the point.
    pub fn mid(&self) -> Point3 {
        Point3::new(self.p.x.mid(), self.p.y.mid(), self.p.z.mid())
    }

    fn is_finite(&self) -> bool {
        [self.p, self.su, self.sv]
            .iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
    }
}

/// Which formula a piece is evaluated with.
#[derive(Clone, Copy, Debug)]
enum Home {
    /// An analytic kind: the arc that holds this point (the piece's lower corner).
    Arc(Point2),
    /// A NURBS surface: the knot span that holds the piece, on the copy it is on along a
    /// direction the surface repeats in.
    Span(OnCopy),
}

/// A piece of a NURBS surface: a knot span of each direction, on the copy of the surface the
/// piece is on ([`NurbsSurface::copy_span`], row `PF7502`). Past the cut of a net with a period
/// the piece is the one points are read on there, not the end span's polynomial carried on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct OnCopy {
    pub(crate) spans: [usize; 2],
    turns: [f64; 2],
}

impl OnCopy {
    /// The piece of `n` that holds `m`, from `sides` on a knot line; `None` for a parameter not
    /// finite.
    pub(crate) fn of(n: &NurbsSurface<3>, m: Point2, [u, v]: [Approach; 2]) -> Option<Self> {
        let u = n.copy_span(ParamAxis::U, m.x, u)?;
        let v = n.copy_span(ParamAxis::V, m.y, v)?;
        Some(Self::from([u, v]))
    }

    /// The box `u x v` in the parameters the piece's own formula takes.
    pub(crate) fn own(&self, n: &NurbsSurface<3>, [u, v]: [Ivl; 2]) -> [Ivl; 2] {
        let [mu, mv] = self.turns;
        [
            n.turned_home(ParamAxis::U, mu, u),
            n.turned_home(ParamAxis::V, mv, v),
        ]
    }
}

impl OnCopy {
    /// [`OnCopy::own`], an end written on the piece's own line taken out to the exact knot (row
    /// `PF8464`). A copy's lines are rounded as written, so two boxes cut at one and moved home
    /// left a sliver between the knot and the line that neither held in its own formula. Taken
    /// out so, the boxes of a range cut at its lines hold the whole surface between them, each on
    /// one smooth formula; a point whose parameter is within a line's rounding of it
    /// ([`NurbsSurface::line_off`]) may be in the box beside its own.
    fn cell(&self, n: &NurbsSurface<3>, uv: [Ivl; 2]) -> [Ivl; 2] {
        let own = self.own(n, uv);
        if self.turns == [0.0; 2] {
            return own;
        }
        let ([u, v], [own_u, own_v]) = (uv, own);
        let [su, sv] = self.spans;
        let [tu, tv] = self.turns;
        [
            to_the_knots(
                n,
                ParamAxis::U,
                CopySpan {
                    span: su,
                    turns: tu,
                },
                u,
                own_u,
            ),
            to_the_knots(
                n,
                ParamAxis::V,
                CopySpan {
                    span: sv,
                    turns: tv,
                },
                v,
                own_v,
            ),
        ]
    }

    /// The point `at` on the net's own copy, rounded: a point to expand the piece's formula about.
    pub(crate) fn home(&self, n: &NurbsSurface<3>, at: Point2) -> Point2 {
        let [u, v] = self.own(n, [Ivl::from(at.x), Ivl::from(at.y)]);
        Point2::new(u.mid(), v.mid())
    }
}

/// `own`, the box `x` along `axis` moved home from the piece `on`, taken out to the knots whose
/// lines `x` ends on ([`OnCopy::cell`]).
fn to_the_knots(n: &NurbsSurface<3>, axis: ParamAxis, on: CopySpan, x: Ivl, own: Ivl) -> Ivl {
    let knots = n.formula().knot_vector(axis).knots();
    let (Some(&a), Some(&b)) = (knots.get(on.span), knots.get(on.span + 1)) else {
        return own;
    };
    // Short of the knot by no more than a line's rounding, and as written not on the piece from
    // that side: the end is the line.
    let short = |gap: f64, t: f64, k: f64, side: Approach| {
        gap > 0.0
            && gap <= 8.0 * f64::EPSILON * t.abs().max(k.abs())
            && n.copy_span(axis, t, side).is_some_and(|s| s != on)
    };
    let lo = if short(own.lo - a, x.lo, a, Approach::Below) {
        a
    } else {
        own.lo
    };
    let hi = if short(b - own.hi, x.hi, b, Approach::Above) {
        b
    } else {
        own.hi
    };
    Ivl::new(lo, hi)
}

impl From<[CopySpan; 2]> for OnCopy {
    fn from(s: [CopySpan; 2]) -> Self {
        Self {
            spans: s.map(|s| s.span),
            turns: s.map(|s| s.turns),
        }
    }
}

/// The non-empty knot spans of `axis` that the interval `x` meets: from the span
/// [`Approach::Above`] its low end to the span [`Approach::Below`] its high end (both sides of a
/// knot for a one-point `x` on it; the end spans past the domain's ends), as
/// [`Patch::jet1_over_pieces`] reads them. Along a direction with a period, [`spans_on_copies`].
/// `None` where an end is not finite.
fn spans_over(n: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> Option<Vec<CopySpan>> {
    if n.formula().period(axis).is_some() {
        return spans_on_copies(n, axis, x);
    }
    let lo = n.copy_span(axis, x.lo, Approach::Above)?.span;
    let hi = n.copy_span(axis, x.hi, Approach::Below)?.span;
    Some(filled(n.formula(), axis, lo.min(hi)..=lo.max(hi), 0.0).collect())
}

/// The non-empty of the spans `at` of `n` along `axis`, on the copy `turns`.
fn filled(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    at: core::ops::RangeInclusive<usize>,
    turns: f64,
) -> impl Iterator<Item = CopySpan> {
    let knots = n.knot_vector(axis).knots();
    at.filter(|&i| matches!((knots.get(i), knots.get(i + 1)), (Some(a), Some(b)) if a < b))
        .map(move |span| CopySpan { span, turns })
}

/// [`spans_over`] along a direction the surface repeats in. The lines there are rounded as they are
/// written, so a box that stops short of one as written may need the span past it: on each copy the
/// spans are the ones the box **moved home** meets, the move enclosed
/// ([`NurbsSurface::turned_home`]), not the ones its ends are written beside. Where the move is exact
/// a box that ends on a knot reads only the span it lies in; where it rounds, both.
///
/// A piece cut from the copies ([`NurbsSurface::as_piece_of`]) runs on past its two ends as its end
/// spans, so no span past them is listed. `None` where the box is two periods wide or wider, which
/// is no piece's box, an end is not finite, or its copies cannot be told ([`NurbsSurface::copies_met`]).
fn spans_on_copies(n: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> Option<Vec<CopySpan>> {
    let of = n.formula();
    let period = of.period(axis)?;
    let long = x.hi - x.lo;
    if long.is_nan() || long >= 2.0 * period {
        return None;
    }
    let (kv, domain) = (of.knot_vector(axis), of.param_domain(axis));
    let knots = kv.knots();
    let (first, last) = (kv.degree(), knots.len().checked_sub(kv.degree() + 2)?);
    let (a, b) = kv.ends();
    // a period that is not the domain's length exactly leaves a rounding between two copies, or
    // over both: the end spans reach over it
    let slack = if domain.turned_back(Ivl::from(b), 1.0) == Ivl::from(a) {
        0.0
    } else {
        4.0 * f64::EPSILON * a.abs().max(b.abs())
    };
    let mut out = Vec::new();
    let copies = of.copies_met(axis, x.lo, x.hi)?;
    for turns in copies.start() - 1..=copies.end() + 1 {
        let turns = turns as f64;
        let own = n.turned_home(axis, turns, x);
        out.extend(filled(of, axis, first..=last, turns).filter(|s| {
            let (Some(&lo), Some(&hi)) = (knots.get(s.span), knots.get(s.span + 1)) else {
                return false;
            };
            let lo = if lo == a { a - slack } else { lo };
            let hi = if hi == b { b + slack } else { hi };
            if own.lo == own.hi {
                lo <= own.lo && own.hi <= hi
            } else {
                lo < own.hi && own.lo < hi
            }
        }));
    }
    if core::ptr::eq(n, of) || n.period(axis).is_some() {
        return Some(out);
    }
    let (start, end) = n.knot_vector(axis).ends();
    let start = n.copy_span(axis, start, Approach::Above)?;
    let end = n.copy_span(axis, end, Approach::Below)?;
    let place = |s: &CopySpan| (s.turns, s.span);
    for s in &mut out {
        if place(s) < place(&start) {
            *s = start;
        } else if place(s) > place(&end) {
            *s = end;
        }
    }
    out.dedup();
    Some(out)
}

/// A piece of a surface with its home formula (module docs).
#[derive(Clone, Copy, Debug)]
pub struct Patch<'s> {
    surface: &'s Surface,
    home: Home,
}

/// Whether the first partials of `n` are continuous across every line of `axis` in `x`, by the
/// knots' multiplicities: never told of a cut, nor where the spans cannot be told.
fn joins_smoothly(n: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> bool {
    let Some(met) = spans_over(n, axis, x) else {
        return false;
    };
    let kv = n.formula().knot_vector(axis);
    met.iter().zip(met.iter().skip(1)).all(|(a, b)| {
        a.turns == b.turns
            && kv
                .knots()
                .get(b.span)
                .is_some_and(|&k| kv.multiplicity(k) < kv.degree())
    })
}

/// The pieces of a surface that hold points of one box ([`Met::of`]), themselves and not their
/// number: a box may lie on one piece and its middle round onto the line it ends on, and
/// [`Patch::at`] the middle is then the piece past it (row `PF8464`).
#[derive(Clone, Debug)]
pub(crate) struct Met<'s> {
    pieces: Vec<Patch<'s>>,
    /// The box asked for.
    ends: [Ivl; 2],
    /// The box the pieces are over: the one asked for, with what [`Met::as_read`] adds.
    over: [Ivl; 2],
    /// How far `over` runs past `ends` at most, along each direction.
    past: [f64; 2],
}

/// How far at most the parameter `t` of `n` along `axis` is from the one its point is read at
/// ([`NurbsSurface::home`]), whole periods apart: the rounding of the way home, nought where it
/// has none.
fn read_off(n: &NurbsSurface<3>, axis: ParamAxis, t: f64) -> f64 {
    let Some(p) = n.period(axis) else {
        return 0.0;
    };
    let (read, _) = n.home(axis, t, Approach::Above);
    let own = n.turned_home(axis, ((t - read) / p).round(), Ivl::from(t));
    if own.lo == read && own.hi == read {
        return 0.0;
    }
    (own - Ivl::from(read)).mag()
}

impl<'s> Met<'s> {
    /// The pieces of `surface` the box `u x v` meets, as [`Patch::jet1_over_pieces`] tells them
    /// (another kind's one, [`Patch::at`]'s at the middle). Each past the first is charged to
    /// `budget`. `None` where they cannot be told.
    pub(crate) fn of(
        surface: &'s Surface,
        [u, v]: [Ivl; 2],
        budget: &mut Budget,
    ) -> Result<Option<Self>, Exhausted> {
        let Surface::Nurbs(n) = surface else {
            let one = Patch::at(surface, Point2::new(u.mid(), v.mid()));
            return Ok(one.map(|p| Self {
                pieces: vec![p],
                ends: [u, v],
                over: [u, v],
                past: [0.0; 2],
            }));
        };
        let (Some(us), Some(vs)) = (
            spans_over(n, ParamAxis::U, u),
            spans_over(n, ParamAxis::V, v),
        ) else {
            return Ok(None);
        };
        let many = (us.len() as u64).saturating_mul(vs.len() as u64);
        budget.charge(many.saturating_sub(1))?;
        let pieces = us
            .iter()
            .flat_map(|&su| {
                vs.iter().map(move |&sv| Patch {
                    surface,
                    home: Home::Span(OnCopy::from([su, sv])),
                })
            })
            .collect();
        Ok(Some(Self {
            pieces,
            ends: [u, v],
            over: [u, v],
            past: [0.0; 2],
        }))
    }

    /// [`Met::of`] the box and every parameter a point of it is read at: a parameter on a copy is
    /// taken home with a rounding ([`NurbsSurface::home`]), so a point next to a line, inner knot
    /// or cut, may be read past it, on a span the box does not meet (t2 1273N). The reading only
    /// ever runs on with the parameter, so what the two ends of a side are read at bounds the rest.
    /// The box itself where nothing rounds.
    pub(crate) fn as_read(
        surface: &'s Surface,
        ends: [Ivl; 2],
        budget: &mut Budget,
    ) -> Result<Option<Self>, Exhausted> {
        let Surface::Nurbs(n) = surface else {
            return Self::of(surface, ends, budget);
        };
        let [(u, pu), (v, pv)] =
            [(ParamAxis::U, ends[0]), (ParamAxis::V, ends[1])].map(|(axis, x)| {
                let past = read_off(n, axis, x.lo).max(read_off(n, axis, x.hi));
                if past == 0.0 {
                    return (x, past);
                }
                let by = Ivl::from(past);
                let (lo, hi) = (Ivl::from(x.lo) - by, Ivl::from(x.hi) + by);
                (lo.hull(hi), past)
            });
        Ok(Self::of(surface, [u, v], budget)?.map(|met| Self {
            ends,
            past: [pu, pv],
            ..met
        }))
    }

    /// The part `u x v` of the box asked for, out to the box the pieces are over.
    pub(crate) fn out(&self, [u, v]: [Ivl; 2]) -> [Ivl; 2] {
        [u.hull(self.over[0]), v.hull(self.over[1])]
    }

    /// The most a point read past the box asked for is from the box, the pieces' first partials
    /// there at most `su` and `sv` long; what it steps by at a cut is [`Met::step`]'s.
    pub(crate) fn travel(&self, [su, sv]: [f64; 2]) -> f64 {
        let [pu, pv] = self.past.map(Ivl::from);
        if self.past == [0.0; 2] {
            return 0.0;
        }
        (pu * Ivl::from(su) + pv * Ivl::from(sv)).hi
    }

    /// The one piece the whole box lies on; `None` where it meets more.
    pub(crate) fn one(&self) -> Option<&Patch<'s>> {
        match self.pieces.as_slice() {
            [one] => Some(one),
            _ => None,
        }
    }

    /// The hull of the pieces' point and first partials over `u x v`, a part of the box.
    pub(crate) fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        self.over(|p| p.jet1(u, v), |a, b| a.hull(&b))
    }

    /// `each` of the pieces, joined; `None` where one has none.
    fn over<J>(
        &self,
        each: impl Fn(&Patch<'s>) -> Option<J>,
        join: impl Fn(J, J) -> J,
    ) -> Option<J> {
        let mut out: Option<J> = None;
        for p in &self.pieces {
            let j = each(p)?;
            out = Some(match out {
                None => j,
                Some(o) => join(o, j),
            });
        }
        out
    }

    /// The most a point of the closed box is from the formulas its pieces are read by, by the steps
    /// of the surface, which no partial counts: nothing across an inner knot, where the pieces
    /// share a point, and at the cut of a net with a period the distance its proof left its two
    /// ends apart ([`NurbsSurface::cut_gap`]).
    ///
    /// A box on one copy pays too where the point at an end of it is read on the copy beside
    /// ([`NurbsSurface::home`]): at the cut itself, which is read from above, on the row the next
    /// copy begins with, and next to it, where taking the parameter home rounds over the cut. The
    /// reading only ever runs on with the parameter, so where neither end is read so, no point
    /// between them is.
    ///
    /// `None` where that has no bound: none for the net, a box past the domain across the cut,
    /// where the bound does not hold, or a period that is not the domain's length to the bit, so a
    /// copy does not begin where the one below it ends.
    pub(crate) fn step(&self) -> Option<f64> {
        let Some(Surface::Nurbs(n)) = self.pieces.first().map(|p| p.surface) else {
            return Some(0.0);
        };
        let of = n.formula();
        let ([u, v], [over_u, over_v]) = (self.ends, self.over);
        let mut sum = 0.0;
        for (k, axis, x, across, y) in [
            (0, ParamAxis::U, u, ParamAxis::V, over_v),
            (1, ParamAxis::V, v, ParamAxis::U, over_u),
        ] {
            let turns = self.pieces.iter().filter_map(|p| match p.home {
                Home::Span(on) => on.turns.get(k).copied(),
                Home::Arc(_) => None,
            });
            let (lo, hi) = turns.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
                (lo.min(t), hi.max(t))
            });
            let (a, b) = of.knot_vector(axis).ends();
            // `t` of the copy `turns` is read at the other end of the net than it lies by
            let beside = |t: f64, turns: f64| {
                n.period(axis).is_some_and(|p| {
                    let (read, _) = n.home(axis, t, Approach::Above);
                    (Ivl::from(read) - n.turned_home(axis, turns, Ivl::from(t))).mag() > 0.5 * p
                })
            };
            let ends = u8::from(beside(x.lo, lo)) + u8::from(beside(x.hi, hi));
            let steps = hi - lo + f64::from(ends);
            if steps == 0.0 {
                continue;
            }
            // the net's own end is its knot; a copy's is a period from it
            if (lo != 0.0 || hi != 0.0)
                && of.param_domain(axis).turned_back(Ivl::from(b), 1.0) != Ivl::from(a)
            {
                return None;
            }
            // ends equal to the bit cost nothing, not the least outward rounding
            let gap = of.cut_gap(axis)?;
            if gap == 0.0 {
                continue;
            }
            let (c, d) = of.knot_vector(across).ends();
            if of.period(across).is_none() && !(c <= y.lo && y.hi <= d) {
                return None;
            }
            sum = (Ivl::from(sum) + Ivl::from(steps) * Ivl::from(gap)).hi;
        }
        Some(sum)
    }
}

/// The pieces of `s` that hold points of the box `u x v`, as many as [`Patch::jet1_over_pieces`]
/// reads (1 for another kind); `None` where they cannot be told.
pub fn pieces_met(s: &Surface, u: Ivl, v: Ivl) -> Option<usize> {
    let Surface::Nurbs(n) = s else {
        return Some(1);
    };
    let along = |axis, x| spans_over(n, axis, x).map(|met| met.len());
    Some(along(ParamAxis::U, u)?.saturating_mul(along(ParamAxis::V, v)?))
}

impl<'s> Patch<'s> {
    /// The patch of `surface` over the piece `uv`; `None` when a NURBS span cannot be found
    /// (a parameter not finite).
    pub fn new(surface: &'s Surface, uv: &Extent2d) -> Option<Self> {
        // The middle of two neighbouring `f64` rounds onto one of them: where that is the upper
        // end, and a line, the piece above it is not the box's (row `PF8464`).
        let (m, lo, hi) = (uv.mid(), uv.min(), uv.max());
        let side = |lo: f64, m: f64, hi: f64| {
            if lo < m && m == hi {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        Self::at_from(surface, m, [side(lo.x, m.x, hi.x), side(lo.y, m.y, hi.y)])
    }

    /// The patch of `surface` whose home holds the point `m` (the knot span above it, or the
    /// arc there); `None` when a NURBS span cannot be found (a parameter not finite).
    pub fn at(surface: &'s Surface, m: Point2) -> Option<Self> {
        Self::at_from(surface, m, [Approach::Above, Approach::Above])
    }

    /// [`Patch::at`] with the side each direction's knot span is taken from where `m` lies
    /// on a knot line: `sides[0]` in `u`, `sides[1]` in `v` (the span below a knot from
    /// [`Approach::Below`], above it from [`Approach::Above`]). Both pieces that meet along a
    /// knot line are then reachable, as a proof that holds either side of it needs.
    pub fn at_from(surface: &'s Surface, m: Point2, sides: [Approach; 2]) -> Option<Self> {
        let home = match surface {
            Surface::Nurbs(n) => Home::Span(OnCopy::of(n, m, sides)?),
            _ => Home::Arc(m),
        };
        Some(Self { surface, home })
    }

    /// Whether `other`, a patch of the same surface, is read by the same formula: the same knot
    /// spans on the same copy of a net, the same arcs of an analytic kind or a definition. Two
    /// formulas may agree nearly everywhere and still be two.
    pub(crate) fn same_formula(&self, other: &Self) -> bool {
        match (self.home, other.home) {
            (Home::Span(a), Home::Span(b)) => a == b,
            (Home::Arc(a), Home::Arc(b)) => {
                let [u, v] = match self.surface {
                    Surface::Procedural(p) => p.near_arcs(),
                    s => arcs_of(s).into(),
                };
                [(u, a.x, b.x), (v, a.y, b.y)]
                    .into_iter()
                    .all(|(arcs, a, b)| {
                        arcs.is_none_or(|k| {
                            k.piece(a, Approach::Above) == k.piece(b, Approach::Above)
                        })
                    })
            }
            _ => false,
        }
    }

    /// The box `uv` in the parameters the home formula takes ([`OnCopy::own`]).
    pub(crate) fn own(&self, uv: [Ivl; 2]) -> [Ivl; 2] {
        match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(piece)) => piece.own(n, uv),
            _ => uv,
        }
    }

    /// The box `uv` as the jets read it ([`OnCopy::cell`]).
    fn cell(&self, uv: [Ivl; 2]) -> [Ivl; 2] {
        match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(piece)) => piece.cell(n, uv),
            _ => uv,
        }
    }

    /// The jet over `u x v`, `None` where it cannot be enclosed (a value not finite, or a
    /// NURBS box whose weights the form cannot prove positive).
    pub fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => nurbs_jet(n, span, [u, v])?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (Surface::Procedural(p), Home::Arc(near)) => procedural_jet(p, u, v, near),
            (s, Home::Arc(near)) => analytic_jet(s, u, v, near)?,
        };
        j.is_finite().then_some(j)
    }

    /// The point and first partials over `u x v`, as [`Patch::jet`] encloses them.
    pub fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => nurbs_jet1(n, span, [u, v])?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (Surface::Procedural(p), Home::Arc(near)) => procedural_jet1(p, u, v, near),
            (s, Home::Arc(near)) => analytic_jet1(s, u, v, near)?,
        };
        j.is_finite().then_some(j)
    }

    /// The point and first partials of `surface` over `u x v` through every piece the box
    /// meets (row `PF4778`): each NURBS knot span the box reaches, each enclosed over the
    /// whole box from its own home as [`Patch::jet1`] continues it, hulled (the two pieces
    /// of a knot line's straddle, as the blend station's crossing feet read them). The
    /// surface is continuous and piecewise smooth, so along any segment in the box its
    /// derivative is that of the piece the segment is in (one-sided at a knot line, the
    /// common tangential one along it), and the hull holds them all: a mean-value enclosure
    /// over the box for a Krawczyk test, though no one piece's formula holds the surface
    /// over the whole box. Another kind is one piece, [`Patch::at`]'s at the box's middle.
    ///
    /// The pieces are picked by span index, never by a point inside each part (t2 1218y: the
    /// middle of two adjacent `f64` knots rounds onto the upper one, so a part was read twice
    /// and the span between them never): in each direction, from the span [`Approach::Above`]
    /// the box's low end to the span [`Approach::Below`] its high end, every non-empty span
    /// between. So an end exactly on a knot reads only the span the box lies in; a box one
    /// point wide on a knot reads the spans both sides (both one-sided derivatives); and
    /// past the domain's ends the end spans continue, as [`Patch`] continues them
    /// ([`scx_nurbs::KnotVector::span`]), or the surface's next copy does where it has a period. On
    /// a copy, whose lines are rounded as written, the box is moved home and every span it may meet
    /// there is read (row `PF7502`).
    ///
    /// The work is a jet per piece, `pieces` in each direction multiplied, which `budget`
    /// is charged for beyond the first (a box inside one span costs what [`Patch::jet1`]
    /// does). `Ok(None)` where a piece cannot be enclosed.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] where the pieces past the first exhaust `budget`, before any is read.
    // perf: one jet per piece the box meets (row PF4778); a box inside one span reads one.
    pub fn jet1_over_pieces(
        surface: &Surface,
        u: Ivl,
        v: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Jet1>, Exhausted> {
        Patch::over_met(surface, [u, v], budget, |p| p.jet1(u, v), |a, b| a.hull(&b))
    }

    /// [`Patch::jet1_over_pieces`], each piece's enclosure [`Patch::jet1_tight`]'s: the bits of the
    /// one piece's where the box meets one (row `PF8464`).
    ///
    /// # Errors
    ///
    /// As [`Patch::jet1_over_pieces`].
    pub fn jet1_tight_over_pieces(
        surface: &Surface,
        u: Ivl,
        v: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Jet1>, Exhausted> {
        Patch::over_met(
            surface,
            [u, v],
            budget,
            |p| p.jet1_tight(u, v),
            |a, b| a.hull(&b),
        )
    }

    /// The jet over `u x v` through every piece the box meets, for a Krawczyk test of a system
    /// that reads the first partials too, whose derivative reads the second (row `PF8464`): the
    /// first partials have to be continuous over the box for the mean value theorem to hold.
    /// `Ok(None)` where they may not be: a line in the box repeated as often as the degree or
    /// more, or a cut of the surface, across which nothing records how it closes. A box inside
    /// one span is [`Patch::jet`]'s, bit for bit.
    ///
    /// # Errors
    ///
    /// As [`Patch::jet1_over_pieces`].
    pub fn jet_over_pieces(
        surface: &Surface,
        u: Ivl,
        v: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Jet>, Exhausted> {
        if let Surface::Nurbs(n) = surface
            && !(joins_smoothly(n, ParamAxis::U, u) && joins_smoothly(n, ParamAxis::V, v))
        {
            return Ok(None);
        }
        Patch::over_met(surface, [u, v], budget, |p| p.jet(u, v), |a, b| a.hull(&b))
    }

    /// `each` of the pieces `uv` meets, joined ([`Patch::jet1_over_pieces`]).
    fn over_met<J>(
        surface: &'s Surface,
        uv: [Ivl; 2],
        budget: &mut Budget,
        each: impl Fn(&Self) -> Option<J>,
        join: impl Fn(J, J) -> J,
    ) -> Result<Option<J>, Exhausted> {
        Ok(Met::of(surface, uv, budget)?.and_then(|met| met.over(each, join)))
    }

    /// [`Patch::jet`], a NURBS piece's met with its Bernstein form
    /// ([`NurbsSurface::partials_over_piece_tight`]): no wider, and on a wide box of a rational
    /// piece much narrower, at the Bernstein form's cost. An analytic kind's is [`Patch::jet`]'s.
    // perf: the Bernstein form's products, 3.4x to 13x a NURBS jet's Taylor form per call
    // (PF1554, `partials_over_piece_tight`'s module docs); only `Surface::jet_over` pays it.
    pub fn jet_tight(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => jet_of(
                &n.formula()
                    .partials_over_piece_tight::<2>(span.spans, span.cell(n, [u, v]))
                    .ok()?,
            )?,
            _ => return self.jet(u, v),
        };
        j.is_finite().then_some(j)
    }

    /// The jet over `u x v` of the surface mapped by the linear map `m`
    /// ([`scx_nurbs_surface::NurbsSurface::partials_over_piece_mapped`]): a NURBS piece's
    /// only, `None` for any other kind or where the Bernstein form is not available.
    pub fn jet_mapped(&self, u: Ivl, v: Ivl, m: &[[f64; 3]; 3]) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => {
                jet_of(&n.formula().partials_over_piece_mapped::<2>(
                    span.spans,
                    span.cell(n, [u, v]),
                    m,
                )?)?
            }
            _ => return None,
        };
        j.is_finite().then_some(j)
    }

    /// [`Patch::jet1`] as [`Patch::jet_tight`] tightens [`Patch::jet`].
    // perf: as `jet_tight`, 3.2x to 6.6x for the first partials (PF1554).
    pub fn jet1_tight(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => jet1_of(
                &n.formula()
                    .partials_over_piece_tight::<1>(span.spans, span.cell(n, [u, v]))
                    .ok()?,
            )?,
            _ => return self.jet1(u, v),
        };
        j.is_finite().then_some(j)
    }

    /// The point and partials to total order 4 over `u x v`, as [`Patch::jet`] encloses
    /// them: a NURBS piece through `partials_over_piece::<4>`, an analytic kind's formula in
    /// [`BoxJet`] (each coefficient over the box, scaled back to the partial). For a proof
    /// that needs a function's Taylor series along a path on the surface to order 4 (the
    /// weld feet's series, `scx_weld`).
    pub fn jet4(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => n
                .formula()
                .partials_over_piece::<4>(span.spans, span.cell(n, [u, v]), About::Middle)
                .ok()?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (s, Home::Arc(near)) => analytic_jet4(s, u, v, near)?,
        };
        let finite = (0..=4).all(|i| {
            (0..=4 - i).all(|k| j.get(i, k).is_some_and(|c| c.iter().all(|x| x.is_finite())))
        });
        finite.then_some(j)
    }

    /// The patch expanded at the middle of `u x v` ([`Near`]), for the jets (`N = 2`) or the
    /// first partials (`N = 1`) over boxes about that point; `None` where a NURBS piece
    /// cannot be expanded (a range not finite). A NURBS expansion taken one point wide in a
    /// direction holds only the orders a point needs there, so a box wider there is enclosed
    /// on its own, as [`Patch::jet`] encloses it.
    pub fn near<const N: usize>(&self, u: Ivl, v: Ivl) -> Option<Near<'s, N>> {
        let expansion = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => Some(
                n.formula()
                    .expansion::<N>(span.spans, span.cell(n, [u, v]), About::Middle)
                    .ok()?,
            ),
            _ => None,
        };
        Some(Near {
            patch: *self,
            expansion,
        })
    }

    /// The jet at a point (each part a narrow enclosure).
    #[cfg(test)]
    pub fn jet_at(&self, u: f64, v: f64) -> Option<Jet> {
        self.jet(Ivl::from(u), Ivl::from(v))
    }
}

/// A patch expanded at one point: the jets over the boxes a Krawczyk test asks for about it
/// (a box, the box grown, its middle) share a NURBS piece's expansion there
/// ([`NurbsSurface::expansion`]), so each costs its Taylor sums and quotient alone. The bits
/// are those of [`Patch::jet`] over the box the expansion was taken from, and over another
/// box an enclosure as certified (the Taylor form about a nearby point: rounding apart). An
/// analytic kind shares nothing: its jets are [`Patch::jet`]'s.
#[derive(Clone, Debug)]
pub struct Near<'s, const N: usize> {
    patch: Patch<'s>,
    expansion: Option<Expansion<'s, 3, N>>,
}

impl Near<'_, 2> {
    /// The jet over `u x v`, as [`Patch::jet`] encloses it.
    pub fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let Some(e) = &self.expansion else {
            return self.patch.jet(u, v);
        };
        let j = match e.partials_over(self.patch.cell([u, v])) {
            Ok(j) => jet_of(&j)?,
            // Off a one-point direction of the expansion: the box's own enclosure.
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion { .. })) => {
                return self.patch.jet(u, v);
            }
            Err(_) => return None,
        };
        j.is_finite().then_some(j)
    }
}

impl Near<'_, 1> {
    /// The point and first partials over `u x v`, as [`Patch::jet1`] encloses them.
    pub fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let Some(e) = &self.expansion else {
            return self.patch.jet1(u, v);
        };
        let j = match e.partials_over(self.patch.cell([u, v])) {
            Ok(j) => jet1_of(&j)?,
            // Off a one-point direction of the expansion: the box's own enclosure.
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion { .. })) => {
                return self.patch.jet1(u, v);
            }
            Err(_) => return None,
        };
        j.is_finite().then_some(j)
    }
}

fn nurbs_jet(n: &NurbsSurface<3>, piece: OnCopy, uv: [Ivl; 2]) -> Option<Jet> {
    jet_of(
        &n.formula()
            .partials_over_piece::<2>(piece.spans, piece.cell(n, uv), About::Middle)
            .ok()?,
    )
}

fn jet_of(j: &SurfaceJet<[Ivl; 3], 2>) -> Option<Jet> {
    let g = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet {
        p: g(0, 0)?,
        su: g(1, 0)?,
        sv: g(0, 1)?,
        suu: g(2, 0)?,
        suv: g(1, 1)?,
        svv: g(0, 2)?,
    })
}

fn nurbs_jet1(n: &NurbsSurface<3>, piece: OnCopy, uv: [Ivl; 2]) -> Option<Jet1> {
    jet1_of(
        &n.formula()
            .partials_over_piece::<1>(piece.spans, piece.cell(n, uv), About::Middle)
            .ok()?,
    )
}

fn jet1_of(j: &SurfaceJet<[Ivl; 3], 1>) -> Option<Jet1> {
    let g = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet1 {
        p: g(0, 0)?,
        su: g(1, 0)?,
        sv: g(0, 1)?,
    })
}

/// A procedural surface's point and partials to order 2 over `u x v`: its definition read
/// in a dual of a dual of intervals ([`D1::seed2`]) with the formulas of the arc that holds
/// `near`, as the offset's fold check reads a base. The definition is the surface (the
/// `procedural` module docs), so the enclosure is of the surface itself, not of its net.
fn procedural_jet(p: &Procedural, u: Ivl, v: Ivl, near: Point2) -> Jet {
    let [du, dv] = D1::seed2(u, v);
    let s = placed_jet(p, u, v, |g, axis| {
        // the generator's point with its first and second derivatives along its axis
        let [g0, g1, g2] = g;
        let (zero, on_u) = (Ivl::from(0.0), axis == ParamAxis::U);
        let lift = |x: Ivl, y: Ivl| D1 {
            v: x,
            du: if on_u { y } else { zero },
            dv: if on_u { zero } else { y },
        };
        let d = |a: Ivl, b: Ivl, c: Ivl| {
            let z = D1::lift(0.0);
            D1 {
                v: lift(a, b),
                du: if on_u { lift(b, c) } else { z },
                dv: if on_u { z } else { lift(b, c) },
            }
        };
        let g = Point3::new(
            d(g0.x, g1.x, g2.x),
            d(g0.y, g1.y, g2.y),
            d(g0.z, g1.z, g2.z),
        );
        p.placed(du, dv, g, near)
    })
    .unwrap_or_else(|| p.eval(du, dv, near));
    let pick = |f: fn(D1<D1<Ivl>>) -> Ivl| Vec3::new(f(s.x), f(s.y), f(s.z));
    Jet {
        p: pick(|x| x.v.v),
        su: pick(|x| x.v.du),
        sv: pick(|x| x.v.dv),
        suu: pick(|x| x.du.du),
        suv: pick(|x| x.du.dv),
        svv: pick(|x| x.dv.dv),
    }
}

/// [`procedural_jet`]'s point and first partials, read in a dual of intervals.
fn procedural_jet1(p: &Procedural, u: Ivl, v: Ivl, near: Point2) -> Jet1 {
    let (du, dv) = (D1::u(u), D1::v(v));
    let s = placed_jet(p, u, v, |g, axis| {
        let [g0, g1, _] = g;
        let (zero, on_u) = (Ivl::from(0.0), axis == ParamAxis::U);
        let d = |a: Ivl, b: Ivl| D1 {
            v: a,
            du: if on_u { b } else { zero },
            dv: if on_u { zero } else { b },
        };
        let g = Point3::new(d(g0.x, g1.x), d(g0.y, g1.y), d(g0.z, g1.z));
        p.placed(du, dv, g, near)
    })
    .unwrap_or_else(|| p.eval(du, dv, near));
    let pick = |f: fn(D1<Ivl>) -> Ivl| Vec3::new(f(s.x), f(s.y), f(s.z));
    Jet1 {
        p: pick(|x| x.v),
        su: pick(|x| x.du),
        sv: pick(|x| x.dv),
    }
}

/// A procedural surface with a NURBS generator, read through its placing formula
/// ([`Procedural::placed`]) with the generator's point and derivatives `place` is handed
/// (row PF1739). The definition's own evaluation carries the partials through the NURBS
/// basis, where each term's width is the basis function's times the control point's size:
/// a twisted sweep's r 30 rim arc came out 80 times wider than its derivative's change over
/// the box, and its normal's length held zero. Here each derivative is the tighter of that
/// basis form and the centred form `C^(k)(m) + C^(k+1)(t) (t - m)` about the middle `m` (the
/// mean value theorem, on one smooth piece), as [`NurbsCurve::point_over`] already meets its
/// point. `None` (the caller evaluates the definition) for a line or conic generator, which
/// is closed form, a kind with no placing formula, and a box over an inside knot.
///
/// [`NurbsCurve::point_over`]: scx_nurbs::NurbsCurve::point_over
fn placed_jet<T>(
    p: &Procedural,
    u: Ivl,
    v: Ivl,
    place: impl FnOnce([Vec3<Ivl>; 3], ParamAxis) -> Option<Point3<T>>,
) -> Option<Point3<T>> {
    let (Generator::Nurbs(n), axis) = p.generator_along()? else {
        return None;
    };
    let t = if axis == ParamAxis::U { u } else { v };
    let (jets, _) = generator_jets(&n, t)?;
    place(jets, axis)
}

/// A generator's point and first two derivatives over a range.
type GeneratorJets = [Vec3<Ivl>; 3];

/// The middle of a range of a generator, with the point and first derivative there.
type GeneratorMiddle = (f64, [Vec3<Ivl>; 2]);

/// The point and first two derivatives of a generator over `t`, each derivative centred
/// ([`placed_jet`]), and the middle with the point and first derivative there. `None` over an inside
/// knot.
pub(crate) fn generator_jets(
    n: &scx_nurbs::NurbsCurve<3>,
    t: Ivl,
) -> Option<(GeneratorJets, GeneratorMiddle)> {
    let (lo, hi) = (t.lo, t.hi);
    if !(lo <= hi && lo.is_finite() && hi.is_finite())
        || n.knots().iter().any(|&k| lo < k && k < hi)
    {
        return None;
    }
    let (g, [g1, g2, g3]) = n.jet_over::<Ivl, 3>(t, Approach::Above);
    let m = 0.5 * (lo + hi);
    // The middle of two neighbouring `f64` rounds onto one of them. Where that is the upper end, and a
    // knot, the derivatives above it are the next span's, and would cut this one's off (t2 1304W).
    let side = if lo < m && m == hi {
        Approach::Below
    } else {
        Approach::Above
    };
    let (m0, [m1, m2, _]) = n.jet_over::<Ivl, 3>(Ivl::from(m), side);
    let dt = t - Ivl::from(m);
    let meet = |wide: [Ivl; 3], mid: [Ivl; 3], next: [Ivl; 3]| {
        Vec3::from_array(core::array::from_fn(|i| {
            let (w, c) = (at3(wide, i), at3(mid, i) + at3(next, i) * dt);
            if c.lo <= w.hi && c.hi >= w.lo {
                Ivl::new(w.lo.max(c.lo), w.hi.min(c.hi))
            } else {
                w
            }
        }))
    };
    let jets = [Vec3::from_array(g), meet(g1, m1, g2), meet(g2, m2, g3)];
    Some((jets, (m, [m0, m1].map(Vec3::from_array))))
}

fn at3(x: [Ivl; 3], i: usize) -> Ivl {
    x.get(i).copied().unwrap_or_else(Ivl::whole)
}

fn analytic_jet1(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<Jet1> {
    let (ju, jv) = (Grad::var(u, 0), Grad::var(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    let pick = |f: fn(Grad) -> Ivl| Vec3::new(f(p.x), f(p.y), f(p.z));
    Some(Jet1 {
        p: pick(|j| j.f),
        su: pick(|j| j.u),
        sv: pick(|j| j.v),
    })
}

fn analytic_jet(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<Jet> {
    let (ju, jv) = (Jet2::var(u, 0), Jet2::var(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    let pick = |f: fn(Jet2) -> Ivl| Vec3::new(f(p.x), f(p.y), f(p.z));
    Some(Jet {
        p: pick(|j| j.f),
        su: pick(|j| j.u),
        sv: pick(|j| j.v),
        suu: pick(|j| j.uu),
        suv: pick(|j| j.uv),
        svv: pick(|j| j.vv),
    })
}

fn analytic_jet4(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<SurfaceJet<[Ivl; 3], 4>> {
    let (ju, jv) = (BoxJet::<5>::variable(u, 0), BoxJet::<5>::variable(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    Some(BoxJet::partials(&[p.x, p.y, p.z]))
}

/// A value with its partials in `u` and `v` to order 2, each an interval enclosure over the
/// same box: the ring the analytic kinds' formulas are evaluated in. A quotient by a value
/// that may be 0 is the whole line (as [`Ivl`]'s), so the jet is then not finite.
#[derive(Clone, Copy, Debug)]
struct Jet2 {
    f: Ivl,
    u: Ivl,
    v: Ivl,
    uu: Ivl,
    uv: Ivl,
    vv: Ivl,
}

const Z: Ivl = Ivl::new(0.0, 0.0);

impl Jet2 {
    fn has_zero_partials(&self) -> bool {
        self.u == Z && self.v == Z && self.uu == Z && self.uv == Z && self.vv == Z
    }

    fn finite_first(&self) -> bool {
        self.f.is_finite() && self.u.is_finite() && self.v.is_finite()
    }

    /// The full product rule, also used for unbounded inputs.
    fn product(self, b: Self) -> Self {
        let (a, c) = (self, b);
        // Twice a product by a sum, not a second product: one rounding, not four.
        let (uu, vv) = (a.u * c.u, a.v * c.v);
        Self {
            f: a.f * c.f,
            u: a.u * c.f + a.f * c.u,
            v: a.v * c.f + a.f * c.v,
            uu: a.uu * c.f + (uu + uu) + a.f * c.uu,
            uv: a.uv * c.f + a.u * c.v + a.v * c.u + a.f * c.uv,
            vv: a.vv * c.f + (vv + vv) + a.f * c.vv,
        }
    }

    /// The variable `x` (`which` 0 for `u`, 1 for `v`) over its box.
    fn var(x: Ivl, which: usize) -> Self {
        let (du, dv) = if which == 0 {
            (Ivl::from(1.0), Z)
        } else {
            (Z, Ivl::from(1.0))
        };
        Self {
            f: x,
            u: du,
            v: dv,
            uu: Z,
            uv: Z,
            vv: Z,
        }
    }

    /// `1 / self`, by the chain rule on `1/x`: `r' = -x' r^2`, `r'' = 2 x'x' r^3 - x'' r^2`.
    fn recip(self) -> Self {
        let r = Ivl::from(1.0) / self.f;
        let r2 = r * r;
        let r3 = r2 * r;
        let two = Ivl::from(2.0);
        Self {
            f: r,
            u: Z - self.u * r2,
            v: Z - self.v * r2,
            uu: two * self.u * self.u * r3 - self.uu * r2,
            uv: two * self.u * self.v * r3 - self.uv * r2,
            vv: two * self.v * self.v * r3 - self.vv * r2,
        }
    }
}

impl Add for Jet2 {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
            uu: self.uu + b.uu,
            uv: self.uv + b.uv,
            vv: self.vv + b.vv,
        }
    }
}

impl Sub for Jet2 {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
            uu: self.uu - b.uu,
            uv: self.uv - b.uv,
            vv: self.vv - b.vv,
        }
    }
}

impl Mul for Jet2 {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let (a, c) = (self, b);
        // Multiplication by a lifted coefficient. Each finite interval
        // times zero widens either sign of zero to the same bounds.
        // Keep the addition order, which depends on the side of the lift.
        if c.has_zero_partials() && a.finite_first() {
            let z = Ivl::checked(0.0, 0.0);
            let twice = z + z;
            return Self {
                f: a.f * c.f,
                u: a.u * c.f + z,
                v: a.v * c.f + z,
                uu: a.uu * c.f + twice + z,
                uv: a.uv * c.f + z + z + z,
                vv: a.vv * c.f + twice + z,
            };
        }
        if a.has_zero_partials() && c.finite_first() {
            let z = Ivl::checked(0.0, 0.0);
            let twice = z + z;
            return Self {
                f: a.f * c.f,
                u: z + a.f * c.u,
                v: z + a.f * c.v,
                uu: z + twice + a.f * c.uu,
                uv: twice + z + a.f * c.uv,
                vv: z + twice + a.f * c.vv,
            };
        }
        a.product(c)
    }
}

impl Div for Jet2 {
    type Output = Self;
    #[allow(
        clippy::suspicious_arithmetic_impl,
        reason = "a quotient of jets is the product with the reciprocal's jet"
    )]
    fn div(self, b: Self) -> Self {
        self * b.recip()
    }
}

impl Ring for Jet2 {
    fn div_pair(self, other: Self, d: Self) -> (Self, Self) {
        let r = d.recip();
        (self * r, other * r)
    }

    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Z,
            v: Z,
            uu: Z,
            uv: Z,
            vv: Z,
        }
    }
}

/// A value with its first partials in `u` and `v`, each an interval enclosure over the same
/// box: [`Jet2`] without the second order.
#[derive(Clone, Copy, Debug)]
struct Grad {
    f: Ivl,
    u: Ivl,
    v: Ivl,
}

impl Grad {
    /// The variable `x` (`which` 0 for `u`, 1 for `v`) over its box.
    fn var(x: Ivl, which: usize) -> Self {
        let (u, v) = if which == 0 {
            (Ivl::from(1.0), Z)
        } else {
            (Z, Ivl::from(1.0))
        };
        Self { f: x, u, v }
    }
}

impl Add for Grad {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
        }
    }
}

impl Sub for Grad {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
        }
    }
}

impl Mul for Grad {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        // Lifted coefficients, as for Jet2. Each finite value times
        // either sign of zero gives the same outward-rounded interval.
        // Keep both widened terms of every partial in the same order.
        let z = Z.times_point(0.0);
        if self.u == Z && self.v == Z && b.f.is_finite() {
            if self.f == Z && b.u.is_finite() && b.v.is_finite() {
                let twice = z + z;
                return Self {
                    f: z,
                    u: twice,
                    v: twice,
                };
            }
            return Self {
                f: self.f * b.f,
                u: z + self.f * b.u,
                v: z + self.f * b.v,
            };
        }
        if b.u == Z && b.v == Z && self.f.is_finite() {
            if b.f == Z && self.u.is_finite() && self.v.is_finite() {
                let twice = z + z;
                return Self {
                    f: z,
                    u: twice,
                    v: twice,
                };
            }
            return Self {
                f: self.f * b.f,
                u: self.u * b.f + z,
                v: self.v * b.f + z,
            };
        }
        Self {
            f: self.f * b.f,
            u: self.u * b.f + self.f * b.u,
            v: self.v * b.f + self.f * b.v,
        }
    }
}

impl Div for Grad {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        // (a / b)' = (a' - q b') / b, with q = a / b.
        let q = self.f / b.f;
        Self {
            f: q,
            u: (self.u - q * b.u) / b.f,
            v: (self.v - q * b.v) / b.f,
        }
    }
}

impl Ring for Grad {
    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Z,
            v: Z,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::{Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use std::sync::Arc;

    #[test]
    fn lifted_grad_products_keep_both_ends() {
        let bits = |g: Grad| [g.f, g.u, g.v].map(|x| [x.lo.to_bits(), x.hi.to_bits()]);
        let full = |a: Grad, b: Grad| Grad {
            f: a.f * b.f,
            u: a.u * b.f + a.f * b.u,
            v: a.v * b.f + a.f * b.v,
        };
        let xs = [
            Z,
            Ivl::from(-0.0),
            Ivl::new(-0.0, 0.0),
            Ivl::new(-1.0, 2.0),
            Ivl::from(f64::from_bits(1)),
            Ivl::from(f64::MAX),
            Ivl::whole(),
            Ivl::from(f64::NAN),
        ];
        for f in xs {
            for u in xs {
                for v in xs {
                    let g = Grad { f, u, v };
                    for x in xs {
                        let c = Grad {
                            f: x,
                            u: Z,
                            v: Ivl::from(-0.0),
                        };
                        assert_eq!(bits(g * c), bits(full(g, c)));
                        assert_eq!(bits(c * g), bits(full(c, g)));
                    }
                }
            }
        }
    }

    #[test]
    fn lifted_products_and_paired_quotients_keep_every_endpoint() {
        fn bits(a: Jet2) -> [[u64; 2]; 6] {
            [a.f, a.u, a.v, a.uu, a.uv, a.vv].map(|x| [x.lo.to_bits(), x.hi.to_bits()])
        }
        let x = Ivl::new(-0.2, 0.3);
        let y = Ivl::new(0.7, 1.1);
        let a = Jet2::var(x, 0) * Jet2::var(y, 1);
        let b = Jet2 { f: y, ..a };
        for d in [a, b, Jet2::lift(1.0), Jet2::lift(0.0)] {
            let (s, t) = a.div_pair(b, d);
            assert_eq!(bits(s), bits(a / d));
            assert_eq!(bits(t), bits(b / d));
        }
        for f in [x, Z, Ivl::from(-0.0), Ivl::from(1e-300), Ivl::whole()] {
            for u in [y, Z, Ivl::whole()] {
                let j = Jet2 {
                    f,
                    u,
                    v: x,
                    uu: y,
                    uv: f,
                    vv: u,
                };
                for k in [0.0, -0.0, 0.3, -1.0, f64::MAX] {
                    let c = Jet2::lift(k);
                    assert_eq!(bits(c * j), bits(c.product(j)));
                    assert_eq!(bits(j * c), bits(j.product(c)));
                }
            }
        }
    }

    fn frame() -> Frame {
        Frame::new(
            Point3::new(0.5, -0.25, 1.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The jet over a box holds the surface's own jet at points in it, and the point jet
    /// is narrow; the first-order jet too; for a sphere, a torus and their NURBS forms.
    #[test]
    fn jets_hold_the_surface_partials() {
        let r = Length::from_mm(2.0);
        let sphere = Surface::Sphere(Sphere::new(frame(), r, Sense::Forward).unwrap());
        let torus = Surface::Torus(
            Torus::new(
                frame(),
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let ex = Extent2d::from_bounds(0.3, 0.2, 0.9, 0.7).unwrap();
        let nurbs = |s: &Surface| Surface::Nurbs(Arc::new(s.to_nurbs(&ex).unwrap()));
        for s in [sphere.clone(), nurbs(&sphere), torus.clone(), nurbs(&torus)] {
            let piece = Extent2d::from_bounds(0.4, 0.3, 0.5, 0.4).unwrap();
            let patch = Patch::new(&s, &piece).unwrap();
            let over = patch.jet(Ivl::new(0.4, 0.5), Ivl::new(0.3, 0.4)).unwrap();
            let first = patch.jet1(Ivl::new(0.4, 0.5), Ivl::new(0.3, 0.4)).unwrap();
            for (u, v) in [(0.4, 0.3), (0.45, 0.37), (0.5, 0.4)] {
                // The piece's own arcs: from below at its upper ends (the sphere's and torus's
                // quarter arcs join at 0.5, where the second partials jump).
                let side = |x: f64, hi: f64| {
                    if x == hi {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let truth = s.jet::<2>(Point2::new(u, v), [side(u, 0.5), side(v, 0.4)]);
                let at = patch.jet_at(u, v).unwrap();
                let holds = |b: Vec3<Ivl>, t: Vec3, slack: f64| {
                    let h = |i: Ivl, x: f64| i.lo - slack <= x && x <= i.hi + slack;
                    h(b.x, t.x) && h(b.y, t.y) && h(b.z, t.z)
                };
                let get = |i, j| truth.get(i, j).unwrap();
                let pairs = [
                    (over.p, at.p, get(0, 0)),
                    (over.su, at.su, get(1, 0)),
                    (over.sv, at.sv, get(0, 1)),
                    (over.suu, at.suu, get(2, 0)),
                    (over.suv, at.suv, get(1, 1)),
                    (over.svv, at.svv, get(0, 2)),
                    (first.p, at.p, get(0, 0)),
                    (first.su, at.su, get(1, 0)),
                    (first.sv, at.sv, get(0, 1)),
                ];
                for (k, (b, a, t)) in pairs.into_iter().enumerate() {
                    assert!(holds(b, t, 1e-9), "{k} {s:?} {b:?} {t:?}");
                    assert!(holds(a, t, 1e-9), "{k} {a:?} {t:?}");
                }
            }
        }
    }

    /// Row PF4778: a box across a NURBS knot line (the sphere's NURBS form joins its quarter
    /// arcs at `u = 0.5`) is read through both pieces: the hull holds the surface's point and
    /// one-sided first partials at points either side of the line and on it from both sides.
    #[test]
    fn a_box_across_a_knot_line_holds_both_pieces() {
        let r = Length::from_mm(2.0);
        let sphere = Surface::Sphere(Sphere::new(frame(), r, Sense::Forward).unwrap());
        let ex = Extent2d::from_bounds(0.3, 0.2, 0.9, 0.7).unwrap();
        let s = Surface::Nurbs(Arc::new(sphere.to_nurbs(&ex).unwrap()));
        let (u, v) = (Ivl::new(0.45, 0.55), Ivl::new(0.3, 0.4));
        let hull = Patch::jet1_over_pieces(&s, u, v, &mut Budget::unlimited())
            .unwrap()
            .unwrap();
        let holds = |b: Vec3<Ivl>, t: Vec3| {
            let h = |i: Ivl, x: f64| i.lo - 1e-9 <= x && x <= i.hi + 1e-9;
            h(b.x, t.x) && h(b.y, t.y) && h(b.z, t.z)
        };
        for (a, side) in [
            (0.45, Approach::Above),
            (0.5, Approach::Below),
            (0.5, Approach::Above),
            (0.55, Approach::Below),
        ] {
            for b in [0.3, 0.35, 0.4] {
                let t = s.jet::<1>(Point2::new(a, b), [side, Approach::Above]);
                let get = |i, j| t.get(i, j).unwrap();
                assert!(holds(hull.p, get(0, 0)), "p at {a} {b}");
                assert!(holds(hull.su, get(1, 0)), "su at {a} {b} {side:?}");
                assert!(holds(hull.sv, get(0, 1)), "sv at {a} {b}");
            }
        }
        // one piece's own box is that piece's jet
        let one = Patch::jet1_over_pieces(&s, Ivl::new(0.35, 0.45), v, &mut Budget::unlimited())
            .unwrap()
            .unwrap();
        let home = Patch::at(&s, Point2::new(0.4, 0.35))
            .unwrap()
            .jet1(Ivl::new(0.35, 0.45), v)
            .unwrap();
        assert_eq!(format!("{one:?}"), format!("{home:?}"));
    }

    /// The degree-one net through rows `(x, 0, z)`, `(x, 1, z)` for each `(x, z)` of `rows`
    /// on the `u` knots `knots` (clamped, one row per knot): the surface `(x(u), v, z(u))`,
    /// `x` and `z` piecewise linear between the rows (t2 1218y's reductions).
    fn ramp(knots: &[f64], rows: &[(f64, f64)]) -> Surface {
        let mut ku = vec![knots[0]];
        ku.extend_from_slice(knots);
        ku.push(knots[knots.len() - 1]);
        let points: Vec<[f64; 3]> = rows
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(1, ku).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(rows.len(), 2, points).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// Krawczyk's test on `line(t) - S(u, v) = 0` in `(t, u, v)` about `mid`, with the
    /// inverse `inv` (rows), `line`'s rate `dt`, and the surface read through
    /// [`Patch::jet1_over_pieces`], as the blend's crossing of a face across reads it.
    fn proved(
        s: &Surface,
        line: impl Fn(Ivl) -> [Ivl; 3],
        dt: [f64; 3],
        mid: [f64; 3],
        inv: [[f64; 3]; 3],
    ) -> Option<scx_algo::krawczyk::ProvedRoot<3>> {
        let mut budget = Budget::unlimited();
        let jet =
            |a: Ivl, b: Ivl, budget: &mut Budget| Patch::jet1_over_pieces(s, a, b, budget).unwrap();
        let mut jb = Budget::unlimited();
        scx_algo::krawczyk::krawczyk_region(
            mid,
            inv,
            |[t, a, b]: [Ivl; 3]| -> Result<_, ()> {
                let Some(j) = jet(a, b, &mut budget) else {
                    return Ok(None);
                };
                let c = line(t);
                Ok(Some([c[0] - j.p.x, c[1] - j.p.y, c[2] - j.p.z]))
            },
            |[_, a, b]: [Ivl; 3]| -> Result<_, ()> {
                let Some(j) = jet(a, b, &mut jb) else {
                    return Ok(None);
                };
                Ok(Some([
                    dt.map(Ivl::from),
                    [-j.su.x, -j.su.y, -j.su.z],
                    [-j.sv.x, -j.sv.y, -j.sv.z],
                ]))
            },
        )
        .unwrap()
    }

    /// A net of period `knots.last()` whose height is `z` at its knots, straight between them.
    fn heights(knots: &[f64], z: &[f64]) -> Surface {
        let last = knots.len() - 1;
        let mut u = vec![knots[0]];
        u.extend(knots);
        u.push(knots[last]);
        let points = z.iter().flat_map(|&z| [0.0, 1.0].map(|y| [0.0, y, z]));
        let n = NurbsSurface::new(
            KnotVector::new(1, u).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(z.len(), 2, points.collect()).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// t2 1261K: a copy's line is rounded as written, so a box beside it may need the span past it.
    /// The knot `1/4 + e` on turn -3 stands at `-0.875 - 5e` and is written at `-0.875 - 8e`: a box
    /// from `-0.875 - 6e` is on both sides of it, and one ending at 1.1 as written is past the knot
    /// 0.1 of the copy +1. Both slopes have to be in the hull, and on neither is one piece accepted.
    #[test]
    fn a_box_by_a_line_that_rounds_reads_both_spans() {
        let e = 0.25 * f64::EPSILON;
        let (k, p) = (0.25 + e, 0.375 + 2.0 * e);
        let s = heights(&[0.0, k, 0.3125, p], &[0.0, 1.0, 1.0, 0.0]);
        let v = Ivl::new(0.2, 0.6);
        let slopes = |s: &Surface, u: Ivl| {
            let j = Patch::jet1_over_pieces(s, u, v, &mut Budget::unlimited());
            j.unwrap().unwrap().su.z
        };
        let written = k + -3.0 * p;
        assert_eq!(written, -0.875 - 8.0 * e);
        let u = Ivl::new(written.next_up(), written.next_up().next_up());
        assert_eq!((u.lo, u.hi), (-0.875 - 6.0 * e, -0.875 - 4.0 * e));
        let got = slopes(&s, u);
        assert!(got.lo <= 0.0 && got.hi >= 3.999, "{got:?}");
        // clear of the line, one span
        let got = slopes(&s, Ivl::new(written + 0.01, written + 0.02));
        assert!(got.mag() < 1e-9, "{got:?}");

        let next = 0.1 + 1e-9;
        let s = heights(&[0.0, 0.1, next, 1.0], &[0.0, 0.0, 1.0, 0.0]);
        let got = slopes(&s, Ivl::new(1.05, 0.1 + 1.0));
        assert!(got.lo <= 0.0 && got.hi >= 0.99e9, "{got:?}");
        // on the net's own copy nothing is moved: the span the box lies in alone
        let got = slopes(&s, Ivl::new(0.05, 0.1));
        assert!(got.mag() < 1e-9, "{got:?}");
    }

    /// Row `PF8464`: the knot `1/4 + e` on turn -3 stands at `-0.875 - 5e` and is written at `-0.875 - 8e`,
    /// and the span below it climbs 1 in `2^-30`. The two boxes cut at the line as written hold the
    /// surface at every parameter of either between them, each on one span's formula: moved home
    /// alone they stopped `3e` short of the knot, and the points between, 2^-24 under the top,
    /// were in neither.
    #[test]
    fn the_two_boxes_cut_at_a_line_that_rounds_hold_the_surface_between_them() {
        let e = 0.25 * f64::EPSILON;
        let (k, p) = (0.25 + e, 0.375 + 2.0 * e);
        let foot = k - scx_num::fmath::powi(2.0, -30);
        let s = heights(&[0.0, foot, k, 0.3125, p], &[0.0, 0.0, 1.0, 1.0, 0.0]);
        let line = k + -3.0 * p;
        assert_eq!(line, -0.875 - 8.0 * e);
        let v = Ivl::new(0.2, 0.6);
        let read = |lo: f64, hi: f64| {
            let uv = Extent2d::from_bounds(lo, v.lo, hi, v.hi).unwrap();
            let patch = Patch::new(&s, &uv).unwrap();
            let u = Ivl::new(lo, hi);
            let near = patch.near::<1>(u, v).unwrap();
            let by_all = [
                patch.jet(u, v).unwrap().p,
                patch.jet1(u, v).unwrap().p,
                patch.jet_tight(u, v).unwrap().p,
                patch.jet1_tight(u, v).unwrap().p,
                near.jet1(u, v).unwrap().p,
            ];
            by_all.map(|p| p.z)
        };
        let (below, above) = (read(line - 1e-10, line), read(line, line + 0.01));
        let t = line + 2.0 * e;
        let z = s.point(Point2::new(t, 0.4)).z;
        assert!(
            (1.0 - z - scx_num::fmath::powi(2.0, -24)).abs() < 1e-12,
            "{z}"
        );
        for (a, b) in below.iter().zip(&above) {
            assert!(
                a.lo <= z && z <= a.hi || b.lo <= z && z <= b.hi,
                "{z} in neither {a:?} nor {b:?}"
            );
        }
    }

    /// Row `PF8464`: [`Surface::jet1_over_unless`] takes its box into the net's own copy, outward,
    /// before it cuts it at the knots, which do not round there: a box that begins past the
    /// line as written and before the knot holds the slopes of both spans.
    #[test]
    fn a_box_taken_home_before_it_is_cut_holds_both_slopes() {
        let e = 0.25 * f64::EPSILON;
        let (k, p) = (0.25 + e, 0.375 + 2.0 * e);
        let foot = k - scx_num::fmath::powi(2.0, -30);
        let s = heights(&[0.0, foot, k, 0.3125, p], &[0.0, 0.0, 1.0, 1.0, 0.0]);
        let t = k + -3.0 * p + 2.0 * e;
        let uv = Extent2d::from_bounds(t, 0.2, t + 0.01, 0.6).unwrap();
        let steep = scx_num::fmath::powi(2.0, 30);
        for j in [s.jet1_over_unless(uv, |_| false), s.jet1_over(uv)] {
            let su = j.unwrap().su.z;
            assert!(su.lo <= 0.0 && su.hi >= 0.999 * steep, "{su:?}");
        }
    }

    /// Row `PF8464`: the middle of `[1/2 - 2^-54, 1/2]` rounds onto the knot 1/2; the piece of that box is
    /// the climb below it all the same, and of the one from the knot on the fall above it.
    #[test]
    fn the_piece_of_a_box_whose_middle_rounds_onto_a_line_is_the_box_s() {
        let s = heights(&[0.0, 0.5, 1.0], &[0.0, 1.0, 0.0]);
        for at in [0.0, 1.0, -3.0] {
            let k: f64 = at + 0.5;
            // the neighbour whose middle with the knot is the knot
            let slope = |lo: f64, hi: f64| {
                let uv = Extent2d::from_bounds(lo, 0.2, hi, 0.6).unwrap();
                let j = Patch::new(&s, &uv).unwrap();
                j.jet1(Ivl::new(lo, hi), Ivl::new(0.2, 0.6)).unwrap().su.z
            };
            assert!(
                (slope(k.next_down(), k) - Ivl::from(2.0)).mag() < 1e-9,
                "{at}"
            );
            assert!(
                (slope(k, k.next_up()) + Ivl::from(2.0)).mag() < 1e-9,
                "{at}"
            );
        }
    }

    /// Row `PF8464`: a net of period 0.4 whose ends stand 1e-12 apart, as the proof of a period allows.
    /// The cut on turn 2 is written past its place, so a box ending there is on both copies, and its
    /// step is that distance; clear of the cut, and on both sides of an inner knot, there is none.
    #[test]
    fn a_way_over_a_cut_steps_by_what_its_ends_are_apart() {
        let s = |end: f64| {
            let knots = vec![0.0, 0.0, 0.1, 0.2, 0.4, 0.4];
            let points = [0.0, 0.0, 1.0, end]
                .iter()
                .flat_map(|&z| [0.0, 1.0].map(|y| [0.0, y, z]))
                .collect();
            let n = NurbsSurface::new(
                KnotVector::new(1, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 2, points).unwrap(),
                None,
            );
            let n = n.unwrap().with_stated_period(ParamAxis::U).unwrap();
            Surface::Nurbs(Arc::new(n))
        };
        let step = |s: &Surface, u: Ivl| {
            let met = Met::of(s, [u, Ivl::new(0.2, 0.6)], &mut Budget::unlimited());
            let met = met.unwrap().unwrap();
            (met.pieces.len(), met.step().unwrap())
        };
        let cut = 3.0 * 0.4;
        let (apart, joined) = (s(1e-12), s(0.0));
        let (n, by) = step(&apart, Ivl::new(cut - 1e-3, cut));
        assert!(n == 2 && (1e-12..1.001e-12).contains(&by), "{n} {by}");
        assert_eq!(step(&joined, Ivl::new(cut - 1e-3, cut)), (2, 0.0));
        assert_eq!(step(&apart, Ivl::new(cut - 2e-3, cut - 1e-3)), (1, 0.0));
        assert_eq!(step(&apart, Ivl::new(0.05, 0.15)), (2, 0.0));
        // up to the net's own end, one piece and the point of the other row; from the start, none
        let (n, by) = step(&apart, Ivl::new(0.3, 0.4));
        assert!(n == 1 && (1e-12..1.001e-12).contains(&by), "{n} {by}");
        assert_eq!(step(&joined, Ivl::new(0.3, 0.4)), (1, 0.0));
        assert_eq!(step(&apart, Ivl::new(0.0, 0.05)), (1, 0.0));
        // the ends' distance is bounded over the domain across only
        let past = [Ivl::new(0.3, 0.4), Ivl::new(0.5, 1.5)];
        let met = Met::of(&apart, past, &mut Budget::unlimited());
        assert_eq!(met.unwrap().unwrap().step(), None);
    }

    /// t2 1272H: a point next to a cut may be read on the copy beside, by rounding, and the box it
    /// ends is on one copy. Flat at 0 before the cut and at 1e-9 after it, so a box's own pieces
    /// give one height to the bit: with the step they hold the point as it is read, at each `f64`
    /// about each cut. Both ways of rounding over it occur, up on the first net, down on the second.
    #[test]
    fn a_box_holds_its_end_as_the_point_there_is_read() {
        let gap = 1e-9;
        let (mut up, mut down) = (0, 0);
        for (a, b) in [(-4.0, 0.0), (1.1, 4.4)] {
            let w = 0.25 * (b - a);
            let points = [gap, gap, 1.0, 0.0, 0.0]
                .iter()
                .flat_map(|&z| [0.0, 1.0].map(|y| [0.0, y, z]))
                .collect();
            let n = NurbsSurface::new(
                KnotVector::new(1, vec![a, a, a + w, a + 2.0 * w, b - w, b, b]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, points).unwrap(),
                None,
            );
            let n = n.unwrap().with_stated_period(ParamAxis::U).unwrap();
            let s = Surface::Nurbs(Arc::new(n));
            for turn in -6..8 {
                let mut t = a + f64::from(turn) * (b - a);
                for _ in 0..4 {
                    t = t.next_down();
                }
                for _ in 0..9 {
                    let read = s.point(Point2::new(t, 0.5)).z;
                    for (below, u) in [
                        (true, Ivl::new(t - 0.5 * w, t)),
                        (false, Ivl::new(t, t + 0.5 * w)),
                    ] {
                        let ends = [u, Ivl::new(0.2, 0.6)];
                        let off = |met: &Met<'_>| {
                            let [u, v] = met.over;
                            (met.jet1(u, v).unwrap().p.z - Ivl::from(read)).mig()
                        };
                        let met = Met::as_read(&s, ends, &mut Budget::unlimited());
                        let met = met.unwrap().unwrap();
                        let (by, step) = (off(&met), met.step().unwrap());
                        assert!(by <= step, "{a} {turn} {t:e} {below}: {by:e} {step:e}");
                        let alone = Met::of(&s, ends, &mut Budget::unlimited());
                        if off(&alone.unwrap().unwrap()) > 0.0 {
                            *(if below { &mut up } else { &mut down }) += 1;
                        }
                    }
                    t = t.next_up();
                }
            }
        }
        assert!(up > 0 && down > 0, "{up} {down}");
    }

    /// t2 1264B: so many periods out that a number of turns and the next are one `f64`, no copy's
    /// spans can be told. The box is refused, at no cost, and no piece holds it; nearer, on both
    /// sides, it is read.
    #[test]
    fn a_box_too_many_periods_out_is_refused() {
        let s = heights(&[0.0, 0.5, 1.0], &[0.0, 1.0, 0.0]);
        let v = Ivl::new(0.2, 0.6);
        let over = |u: Ivl| {
            let mut budget = Budget::new(100);
            Patch::jet1_over_pieces(&s, u, v, &mut budget).unwrap()
        };
        let far = (1_u64 << 53) as f64;
        for at in [far + 2.0, -far - 2.0, 2.0 * far, 1e300, -1e300] {
            assert!(over(Ivl::from(at)).is_none(), "{at}");
            assert!(Patch::at(&s, Point2::new(at, 0.5)).is_none(), "{at}");
        }
        assert!(over(Ivl::new(far, far + 2.0)).is_none());
        assert!(over(Ivl::new(-far - 2.0, -far)).is_none());
        let near = (1_u64 << 40) as f64;
        for m in [near, -near] {
            let j = over(Ivl::new(m + 0.125, m + 0.25)).unwrap();
            assert!((j.su.z - Ivl::from(2.0)).mag() < 1e-9, "{:?}", j.su.z);
        }
    }

    /// t2 1218y: across two adjacent `f64` knots `a < b = 0.5` the ramp climbs 1 in one
    /// ulp (`z' = 2^54`); a box over `[a, b]` reads that span (the middle of `[a, b]` rounds
    /// to `b`, and a pick by middles read the span above `b` twice and this one never).
    #[test]
    fn a_box_over_a_one_ulp_span_reads_that_span() {
        let b = 0.5_f64;
        let a = b.next_down();
        let s = ramp(
            &[0.0, a, b, 1.0],
            &[(0.0, 0.0), (a, 0.0), (b, 1.0), (1.0, 1.0)],
        );
        let v = Ivl::new(0.25, 0.75);
        let mut budget = Budget::unlimited();
        let j = Patch::jet1_over_pieces(&s, Ivl::new(a, b), v, &mut budget)
            .unwrap()
            .unwrap();
        let slope = 1.0 / (b - a); // 2^54, one ulp below 0.5
        assert!(j.su.z.lo <= slope && slope <= j.su.z.hi, "{:?}", j.su.z);
        // t2 1218zf: the point over `[a, b] x {0.5}` holds both z(a) = 0 and z(b) = 1 (the
        // blend leaver's foot reads it so, `PF5536`); one piece's formula picked at the box's
        // middle, which rounds to `b`, gave z within 4e-15 of 1
        let j = Patch::jet1_over_pieces(&s, Ivl::new(a, b), Ivl::from(0.5), &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.p.z.lo <= 0.0 && 1.0 <= j.p.z.hi, "{:?}", j.p.z);
        // the box reaching from below `a` past `b` reads all three spans, charged two
        let used = budget.used();
        let j = Patch::jet1_over_pieces(&s, Ivl::new(0.25, 0.75), v, &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.su.z.lo <= 0.0 && slope <= j.su.z.hi, "{:?}", j.su.z);
        assert_eq!(budget.used() - used, 2);
        // a box with an end exactly on a knot reads only the span it lies in
        // (a flat piece's `z'` is 0, enclosed; the jump's is 2^54)
        for x in [Ivl::new(0.0, a), Ivl::new(b, 1.0)] {
            let j = Patch::jet1_over_pieces(&s, x, v, &mut budget)
                .unwrap()
                .unwrap();
            assert!(j.su.z.mag() <= 1e-9, "{x:?}: {:?}", j.su.z);
        }
        // a point on a knot reads both sides' one-sided partials
        let j = Patch::jet1_over_pieces(&s, Ivl::from(b), v, &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.su.z.lo <= 0.0 && slope <= j.su.z.hi, "{:?}", j.su.z);
        assert!(j.p.z.lo <= 1.0 && 1.0 <= j.p.z.hi, "{:?}", j.p.z);
        // past the domain's ends the end spans continue
        let j = Patch::jet1_over_pieces(&s, Ivl::new(1.0, 1.5), v, &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.su.z.mag() <= 1e-9, "{:?}", j.su.z);
        // a budget the extra pieces exhaust refuses before reading any
        let mut tight = Budget::new(1);
        assert!(Patch::jet1_over_pieces(&s, Ivl::new(0.25, 0.75), v, &mut tight).is_err());
    }

    /// t2 1218y: on the ramp above, `(r, 0.5, t) - S(u, v) = 0` with `r = 0.5 + 1e-13` has
    /// its only root at `t = 1` (`u = r`, past the jump). Krawczyk's test about
    /// `(0, 0.5 - 1e-13, 0.5)` (a box `|t| <= 1e-12`) proves no root there: before the pick by
    /// span index it certified `|t| <= 2.44e-26`.
    #[test]
    fn no_root_is_proved_beside_a_one_ulp_jump() {
        let b = 0.5_f64;
        let a = b.next_down();
        let s = ramp(
            &[0.0, a, b, 1.0],
            &[(0.0, 0.0), (a, 0.0), (b, 1.0), (1.0, 1.0)],
        );
        let r = 0.5 + 1e-13;
        let got = proved(
            &s,
            |t| [Ivl::from(r), Ivl::from(0.5), t],
            [0.0, 0.0, 1.0],
            [0.0, 0.5 - 1e-13, 0.5],
            [[0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]],
        );
        if let Some(p) = got {
            assert!(p.root[0].lo <= 1.0 && 1.0 <= p.root[0].hi, "{p:?}");
        }
    }

    /// t2 1218y: at `b = 1e9` with `a` the `f64` below, the ramp `z = u - L` up to `a` and
    /// `u - R` from `b` (`L, R = b -+ 0.0002`, the jump between of slope about -3355) meets
    /// the line `(t - b, 0.5, 0)` three times: at `u = L`, `u = R` and inside `[a, b]`.
    /// Started on the root at `L`, Krawczyk's first box (radius about `1e-3`) holds all three,
    /// so no root is proved unique there: before the pick by span index it was.
    #[test]
    fn three_crossings_in_a_box_are_not_proved_one() {
        let b = 1e9_f64;
        let a = b.next_down();
        let (l, r) = (b - 0.0002, b + 0.0002);
        let s = ramp(
            &[b - 1.0, a, b, b + 1.0],
            &[
                (-1.0, b - 1.0 - l),
                (a - b, a - l),
                (0.0, b - r),
                (1.0, b + 1.0 - r),
            ],
        );
        let got = proved(
            &s,
            |t| [t - Ivl::from(b), Ivl::from(0.5), Ivl::from(0.0)],
            [1.0, 0.0, 0.0],
            [l, l, 0.5],
            [[1.0, 0.0, -1.0], [0.0, 0.0, -1.0], [0.0, -1.0, 0.0]],
        );
        if let Some(p) = got {
            let [_, u, _] = p.region;
            assert!(!(u.lo <= l && r <= u.hi), "three roots in {p:?}");
        }
    }

    /// Row `PF6060`: a net with a period is its own piece on every copy. The unit square's
    /// boundary, one side per unit of `u` from the origin (degree 1, period 4), its side at
    /// `u` the same whole periods off: each reader's box there holds the side's point and
    /// direction, on the seam the side each approach lies on, and a box across the seam both
    /// sides. Read on the raw span, a box past the domain met the last side run on.
    #[test]
    fn a_periodic_net_s_patch_is_the_piece_on_every_copy() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let net = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        let half = Ivl::from(0.5);
        let near = |i: Ivl, x: f64| (i.lo - x).abs() < 1e-12 && (i.hi - x).abs() < 1e-12;
        let is = |p: Vec3<Ivl>, [x, y]: [f64; 2]| near(p.x, x) && near(p.y, y);
        for turns in [-2.0, -1.0, 0.0, 1.0, 2.0] {
            let off = 4.0 * turns;
            // a side's inside: on the first side, and on the last
            for (own, p, d) in [
                (0.25, [0.25, 0.0], [1.0, 0.0]),
                (3.25, [0.0, 0.75], [0.0, -1.0]),
            ] {
                let at = Ivl::from(own + off);
                let patch = Patch::at(&s, Point2::new(own + off, 0.5)).unwrap();
                let two = patch.near::<2>(at, half).unwrap();
                for (point, along) in [
                    patch.jet(at, half).map(|j| (j.p, j.su)),
                    patch.jet1(at, half).map(|j| (j.p, j.su)),
                    patch.jet_tight(at, half).map(|j| (j.p, j.su)),
                    patch.jet1_tight(at, half).map(|j| (j.p, j.su)),
                    two.jet(at, half).map(|j| (j.p, j.su)),
                    Patch::jet1_over_pieces(&s, at, half, &mut Budget::unlimited())
                        .unwrap()
                        .map(|j| (j.p, j.su)),
                ]
                .map(Option::unwrap)
                {
                    assert!(
                        is(point, p) && is(along, d),
                        "{turns} {own}: {point:?} {along:?}"
                    );
                }
            }
            // the seam: the last side below it, the first above, both over a box on it
            let seam = Point2::new(off, 0.5);
            for (side, d) in [
                (Approach::Below, [0.0, -1.0]),
                (Approach::Above, [1.0, 0.0]),
            ] {
                let patch = Patch::at_from(&s, seam, [side, Approach::Above]).unwrap();
                let j = patch.jet1(Ivl::from(off), half).unwrap();
                assert!(is(j.p, [0.0, 0.0]) && is(j.su, d), "{turns}: {j:?}");
            }
            for b in [Ivl::from(off), Ivl::new(off - 0.25, off + 0.25)] {
                let j = Patch::jet1_over_pieces(&s, b, half, &mut Budget::unlimited())
                    .unwrap()
                    .unwrap();
                assert!(j.su.x.hi >= 1.0 && j.su.y.lo <= -1.0, "{turns}: {j:?}");
            }
        }
    }
}
