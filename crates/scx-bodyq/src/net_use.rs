// Written for solidcorex. Apache-2.0.
//! A face's normal and bend along an edge read from the edge's use on that face: the use's pcurve
//! `(u(t), v(t))` on the edge's own parameter, and the face's NURBS form at it (the pin's
//! `query::tangent_edge::Use`). It is what [`tangent_all_along`](crate::tangent_all_along)
//! reads where a face has no closed-form normal field ([`crate::along`]): a NURBS face, or a
//! blend, whose surface is its placed net exactly ([`scx_surface::Procedural::exact_net`]).
//! A drafted wall has no such net, and is read the same way on its own definition
//! ([`crate::form`]); what is said of a net and its knot lines below holds of the wall and its
//! generator's breaks.
//!
//! **The normal.** The face's natural normal at the pcurve's point is `S_u x S_v`; the face's
//! orientation across the edge turns it as it turns an analytic face's field. Nothing is
//! sampled: at a parameter the pcurve's point is enclosed and the net's partials over that
//! box ([`NurbsSurface::partials_over_lifted`](scx_nurbs_surface::NurbsSurface::partials_over_lifted));
//! over a piece both are Taylor models.
//!
//! **Over a piece.** The pcurve over the piece is a Taylor model in the piece's variable
//! ([`Span`]), as the edge's curve is. Where its `(u, v)` box meets no interior knot line
//! of the net, the net is one rational polynomial over the box, and `S_u` (and `S_v`) is its
//! Taylor polynomial about the box's middle point `c`, to total order 5 in `(du, dv) =
//! (u - c_u, v - c_v)`, plus the order-6 Lagrange remainder, its partials enclosed over the
//! whole box (the box is convex and holds `c`, so every point between them is in it). The
//! pcurve's `du`, `dv` models substituted give `S_u` and `S_v` along the piece. Where the box
//! does meet an interior knot line (the pcurve crosses it, or runs along it), the piece is
//! bounded directly: the partials over the box, cut at its knot lines, and their hull, as the
//! pin bounds a piece over its cells. Halving a crossing's piece shrinks that box.
//!
//! **The point alone.** A claim on the gap between the faces reads the net's point only
//! ([`Ask::Foot`]): its Taylor sum alone, to the order its own terms take (`N`), no partials
//! and no normal (PF2648).
//!
//! **The bend.** For G2 the use also reads the net's second partials, the same way (the
//! Taylor sum to `N + 2`), and the pcurve's derivative `(u', v')` as a model: the normal
//! section's curvature across the edge is then the pin's `across` ([`NetUse::bend`]).
//!
//! **Along a knot line.** A pcurve that holds a coordinate exactly (a line along an axis, a
//! NURBS curve whose control points share it, a rational one's as stored with their weights: a
//! fillet's end, a face cut at a knot of its net) keeps it exactly, not a rounding either side, so its box lies on the line and in
//! the cell on the face's side of it: the face lies left of its loops in uv, and that side is
//! read from the use's direction. Where the net is only continuous across that line (a
//! blend's net run on past the face), the other side's polynomial is not the face's.
//!
//! **Past the net's domain.** A pcurve may end a rounding past the net's domain (a fillet's
//! end): the end piece is continued there, as the net's evaluator continues it
//! ([`scx_nurbs::KnotVector::span`]). A drafted wall's definition is not: past a range that
//! ends at a quarter turn of its conic it is the next quarter's formula, and is read so.
//!
//! **What the pcurve reaches.** A model's box spills a rounding past the coordinates the pcurve
//! takes, and would bring in the formula past a line the pcurve only ends at. Every box is
//! therefore met with bounds proved on the pcurve itself ([`reach`]): a line's exact ends, a
//! NURBS curve's control points. A pcurve that does run past the line keeps both formulas.
//!
//! **Up to a line, or along it.** Those bounds say on which side of a line a pcurve that comes
//! up to it lies, and nothing of one that runs along it, where the face's side of the edge
//! picks the formula. The two are told apart on each polynomial piece of the pcurve
//! ([`Stretch`]), exactly: a piece runs along a line of `u` where all of its own control points
//! hold that `u`, and otherwise meets it at single parameters only. The pcurve's other pieces
//! say nothing of it. A piece that keeps within a few units in the last place of one
//! coordinate is a run whose control points were rounded: its box holds both sides of a line there.

use core::convert::Infallible;

use scx_curve::Curve2;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{CopySpan, ParamAxis};

use crate::along::{Ask, N, Num, Pay, Span, Tm};
use crate::error::BodyqError;
use crate::form::Form;
use crate::section_rates;

/// The most knots or pieces of a pcurve worked between two asks of the caller ([`stretches`]).
const BLOCK: usize = 256;

/// Calls `visit` with each of `list`, `pay` asked before each block of at most [`BLOCK`] of them.
pub(crate) fn blocks<T: Copy, E>(
    list: &[T],
    pay: &mut (impl FnMut(usize) -> Result<(), E> + ?Sized),
    mut visit: impl FnMut(T),
) -> Result<(), E> {
    for block in list.chunks(BLOCK) {
        pay(block.len())?;
        block.iter().copied().for_each(&mut visit);
    }
    Ok(())
}

/// The total order of the partials a piece's model reads for the point alone: its Taylor
/// polynomial to order `N - 1` at the middle and its order-`N` remainder over the box.
const ORDER0: usize = N;

/// The total order of the partials a piece's model reads for the point and the normal:
/// `S_u` and `S_v` to order `N - 1` at the middle, and their order-`N` remainder over the box.
const ORDER: usize = N + 1;

/// [`ORDER`] for the second partials a bend reads.
const ORDER2: usize = N + 2;

/// The pcurve's jet order a piece reads: its point and derivative as models.
const NP1: usize = N + 1;

/// What a use reads of its net at a parameter (`Ivl`) or along a piece (`Tm`).
pub(crate) struct Reading<T> {
    /// `S` at the pcurve's point.
    point: Vec3<T>,
    /// `S_u`, `S_v` there, where read.
    first: Option<[Vec3<T>; 2]>,
    /// `S_uu`, `S_uv`, `S_vv`, where read.
    second: Option<[Vec3<T>; 3]>,
    /// The pcurve's derivative `(u', v')`.
    d: [T; 2],
}

impl<T: Copy> Reading<T> {
    /// The net's point at the pcurve's point.
    pub(crate) const fn point(&self) -> Vec3<T> {
        self.point
    }
}

/// One use of the edge on a face read through its [`Form`].
pub(crate) struct NetUse<'a> {
    net: Form<'a>,
    pcurve: &'a Curve2,
    /// `1` where the face's oriented normal across the edge is its natural one, `-1` where
    /// it is turned.
    sign: f64,
    /// The side of a line the face lies on at the pcurve's middle: the piece read where the
    /// pcurve crosses a line at the very parameter asked.
    side: [Approach; 2],
    /// The pcurve's polynomial pieces over the edge, in order.
    stretches: Vec<Stretch>,
}

/// What is proved of the pcurve on one polynomial piece of it, or on a few together.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    lo: f64,
    hi: f64,
    /// The coordinates it holds exactly: a line's along an axis, or one the piece's own
    /// control points share ([`Curve2::held_at`]).
    iso: [Option<f64>; 2],
    /// Bounds on its coordinates ([`reach`]).
    reach: [Ivl; 2],
    /// Per coordinate it holds exactly, the side of it the face lies on; `None` where that is
    /// not proved, and for a rounded run ([`Stretch::along`]), which is read on both.
    side: [Option<Approach>; 2],
}

impl Stretch {
    /// Whether the piece runs along a line of coordinate `k`: it holds it exactly, or keeps
    /// within the rounding of its control points of it. A stored `q` is `k w` to half a unit
    /// in the last place, its point `q / w` to as much again, and [`reach`] rounds that out:
    /// two units either side.
    fn along(&self, k: usize) -> bool {
        self.iso.get(k).is_some_and(Option::is_some)
            || self.reach.get(k).is_some_and(|r| {
                r.lo.is_finite() && r.hi <= r.lo.next_up().next_up().next_up().next_up()
            })
    }

    /// `x`, an enclosure of coordinate `k` on the stretch, met with what the stretch reaches;
    /// for a rounded run along a line, both sides of what it reaches.
    fn meet(&self, k: usize, x: Ivl) -> Ivl {
        let Some(&to) = self.reach.get(k) else {
            return x;
        };
        if self.along(k) && self.iso.get(k).is_some_and(Option::is_none) {
            return x.hull(Ivl::new(to.lo.next_down(), to.hi.next_up()));
        }
        let m = Ivl::new(x.lo.max(to.lo), x.hi.min(to.hi));
        if m.lo <= m.hi { m } else { x }
    }
}

impl<'a> NetUse<'a> {
    /// The use of a face on `net` with its pcurve over `interval`, run in `sense` along its
    /// loop, its natural normal times `sign`.
    ///
    /// The face lies on the left of its loops in uv (outer loops counter-clockwise, inner
    /// ones clockwise, seen from the front): left of the pcurve's direction at its middle,
    /// turned by `sense`. Along a knot line, on the stretch that runs along it, that is the side
    /// whose span the net is read on ([`stretches`]): past a line where the net is only
    /// continuous, the other span is not the face's.
    pub(crate) fn new(
        net: Form<'a>,
        pcurve: &'a Curve2,
        interval: Extent1d,
        sense: Sense,
        sign: f64,
    ) -> Self {
        match Self::paid(net, pcurve, interval, sense, sign, &mut |_| {
            Ok::<(), Infallible>(())
        }) {
            Ok(x) => x,
            Err(e) => match e {},
        }
    }

    /// [`NetUse::new`], `pay` asked for each block of the pcurve's pieces before it is worked.
    pub(crate) fn paid<E>(
        net: Form<'a>,
        pcurve: &'a Curve2,
        interval: Extent1d,
        sense: Sense,
        sign: f64,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let j = pcurve.jet_over::<f64, 1>(interval.mid(), Approach::Above);
        let [d] = j.d;
        let s = sense.sign();
        // the left normal of the use's direction (s du, s dv): (-s dv, s du)
        let pick = |x: f64| {
            if x < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        Ok(Self {
            net,
            pcurve,
            sign,
            side: [pick(-s * d.y), pick(s * d.x)],
            stretches: stretches(pcurve, interval, s, pay)?,
        })
    }

    /// What is proved of the pcurve over `[lo, hi]` within one polynomial piece of it, or at
    /// `lo` where they are one parameter: on the piece past a knot there, as the pcurve's own
    /// jets are read ([`NetUse::approach`]). Over a range across a knot, what holds on every
    /// piece it meets; `None` where one of them runs along a line that another does not.
    fn stretch(&self, lo: f64, hi: f64) -> Option<Stretch> {
        let first = (self.stretches)
            .partition_point(|s| s.hi <= lo)
            .min(self.stretches.len().checked_sub(1)?);
        let mut all = *self.stretches.get(first)?;
        for s in self.stretches.iter().skip(first + 1) {
            if s.lo >= hi {
                break;
            }
            for (k, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
                let (a, b) = (all.iso.get(k)?, s.iso.get(k)?);
                let mixed = all.along(k) != s.along(k) || a != b;
                if mixed && (self.runs_on_line(axis, k, &all) || self.runs_on_line(axis, k, s)) {
                    return None;
                }
                if mixed {
                    *all.iso.get_mut(k)? = None;
                    *all.side.get_mut(k)? = None;
                }
                let r = all.reach.get_mut(k)?;
                *r = r.hull(*s.reach.get(k)?);
            }
            all.hi = s.hi;
        }
        Some(all)
    }

    /// Whether `on` runs along a line across `axis`, coordinate `k`, where the net's formula
    /// changes ([`Stretch::along`]).
    fn runs_on_line(&self, axis: ParamAxis, k: usize, on: &Stretch) -> bool {
        on.along(k)
            && on.reach.get(k).is_none_or(|r| {
                (self.net).crossed(axis, Ivl::new(r.lo.next_down(), r.hi.next_up()))
            })
    }

    /// Whether `x` lies on a line across `axis` where the net's formula changes.
    fn on_line(&self, axis: ParamAxis, x: f64) -> bool {
        self.net.span(axis, x, Approach::Below) != self.net.span(axis, x, Approach::Above)
    }

    /// The side the pcurve's jets are read from at `t`: past a knot, but at the edge's end up
    /// to it, where the piece past it is not the edge's.
    fn approach(&self, t: f64) -> Approach {
        if self.stretches.last().is_some_and(|s| t >= s.hi) {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    /// The side of a line the net is read on where the pcurve's point `uv` on `stretch` lies on
    /// one, per axis: the face's where the stretch runs along it (`None` where that is not
    /// proved), the side the pcurve comes from where the coordinate is an end of what the
    /// stretch reaches, and the face's at the pcurve's middle where it crosses the line there.
    fn side_at(&self, stretch: &Stretch, [u, v]: [f64; 2]) -> [Option<Approach>; 2] {
        let [ru, rv] = stretch.reach;
        let [su, sv] = self.side;
        let [au, av] = stretch.side;
        let at = |k: usize, x: f64, r: Ivl, side: Approach, along: Option<Approach>| {
            if stretch.along(k) {
                along
            } else if x == r.hi {
                Some(Approach::Below)
            } else if x == r.lo {
                Some(Approach::Above)
            } else {
                Some(side)
            }
        };
        [at(0, u, ru, su, au), at(1, v, rv, sv, av)]
    }

    /// The piece of the net across `axis` holding `r`, which no line crosses, a single
    /// coordinate on a line read on `side` of it: `None` where it lies on one and the side is
    /// not proved.
    fn holding(&self, axis: ParamAxis, r: Ivl, side: Option<Approach>) -> Option<CopySpan> {
        if side.is_none() && r.lo == r.hi && self.on_line(axis, r.lo) {
            return None;
        }
        self.net.holding(axis, r, side.unwrap_or(Approach::Above))
    }

    /// The pcurve's interior knots strictly inside `(lo, hi)`: where its polynomial changes.
    pub(crate) fn knots(&self, lo: f64, hi: f64) -> Vec<f64> {
        match self.pcurve {
            Curve2::Nurbs(n) => n
                .knots()
                .iter()
                .copied()
                .filter(|&k| k > lo && k < hi)
                .collect(),
            _ => Vec::new(),
        }
    }

    /// The pcurve's knots as stored.
    pub(crate) fn stored_knots(&self) -> &[f64] {
        match self.pcurve {
            Curve2::Nurbs(n) => n.knots(),
            _ => &[],
        }
    }

    /// The parameters where the pcurve crosses an interior knot line of the net, found on
    /// each of `pieces` (each within one polynomial piece of the pcurve) whose ends' values
    /// of the crossing coordinate lie strictly either side of the line: the two adjacent
    /// floats the side changes between, by bisection. A piece's model whose box meets a
    /// knot line is read on its middle's cell, widened by how far the net may be off that
    /// cell's polynomial past the line ([`NetUse::middle_cell`]): the wider the part past
    /// the line, the wider the model, so halving across a line goes on until the part past it
    /// is small (PF2648). Cut at the crossing, the parts either side each lie in one cell up
    /// to their rounding. A crossing the ends do not show (the pcurve turning back within a
    /// piece) is left to the halving, as is a coordinate the pcurve holds exactly. Bisection
    /// on the floats decides only where to cut: every part is still enclosed.
    ///
    /// The lines are read one by one as they are walked ([`Form::steps`]), `pay` asked for each of a
    /// screw's stored stations before it ([`each_line`]). With `walks` it is asked for each piece
    /// too, before the pcurve is read at its ends, as a pcurve of many pieces may meet no line at
    /// all; and for each line of a net before it is bisected, and at every [`BLOCK`] knots walked
    /// without one, on whichever copy of the net.
    ///
    /// # Errors
    ///
    /// `pay`'s.
    pub(crate) fn crossings(
        &self,
        pieces: &[(f64, f64)],
        walks: bool,
        pay: Pay<'_>,
    ) -> Result<Vec<f64>, BodyqError> {
        let coords = |t: f64| {
            let p = self.pcurve.jet_over::<f64, 1>(t, Approach::Above).point;
            [p.x, p.y]
        };
        let mut out = Vec::new();
        for (k, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
            let coord = |t: f64| coords(t).get(k).copied().unwrap_or(f64::NAN);
            for &(lo, hi) in pieces {
                if walks {
                    pay(1)?;
                }
                if self.stretch(lo, hi).is_none_or(|s| s.along(k)) {
                    continue;
                }
                let (a, b) = (coord(lo), coord(hi));
                if !(a.is_finite() && b.is_finite()) {
                    continue;
                }
                let (min, max) = if a < b { (a, b) } else { (b, a) };
                let asks = Asks {
                    lines: walks || self.net.stored(axis),
                    knots: walks,
                };
                each_line(self.net.steps(axis, min, max), asks, pay, |line| {
                    let below = a < line;
                    let (mut l, mut h) = (lo, hi);
                    loop {
                        let m = 0.5 * (l + h);
                        if !(l < m && m < h) {
                            break;
                        }
                        if (coord(m) < line) == below {
                            l = m;
                        } else {
                            h = m;
                        }
                    }
                    out.push(l);
                    out.push(h);
                })?;
            }
        }
        Ok(out)
    }

    /// The net's point and partials at the pcurve's point at `t`, and the pcurve's
    /// derivative there, enclosed (the second partials too for [`Ask::Bend`]); `None` where they
    /// cannot be had.
    pub(crate) fn read_at(&self, t: f64, ask: Ask) -> Option<Reading<Ivl>> {
        let j = self
            .pcurve
            .jet_over::<Ivl, 1>(Ivl::from(t), self.approach(t));
        let [d] = j.d;
        let on = self.stretch(t, t)?;
        let [iu, iv] = on.iso;
        let u = iu.map_or(j.point.x, Ivl::from);
        let v = iv.map_or(j.point.y, Ivl::from);
        // a coordinate held exactly does not move
        let du = if iu.is_some() { Ivl::from(0.0) } else { d.x };
        let dv = if iv.is_some() { Ivl::from(0.0) } else { d.y };
        let uv = [on.meet(0, u), on.meet(1, v)];
        let (low, second) = if ask == Ask::Bend {
            let jet = self.over_box::<2>(&on, uv)?;
            let at = |a: usize, b: usize| jet.get(a, b).map(v3);
            let second = [at(2, 0)?, at(1, 1)?, at(0, 2)?];
            ([at(0, 0)?, at(1, 0)?, at(0, 1)?], Some(second))
        } else {
            // perf: a normal's reading beside a screw costs a fifth less without them (PF11524)
            let jet = self.over_box::<1>(&on, uv)?;
            let at = |a: usize, b: usize| jet.get(a, b).map(v3);
            ([at(0, 0)?, at(1, 0)?, at(0, 1)?], None)
        };
        let [point, su, sv] = low;
        Some(Reading {
            point,
            first: Some([su, sv]),
            second,
            d: [du, dv],
        })
    }

    /// The net's partials to order `K` over the box `uv`, enclosed: on its one cell's
    /// polynomial where it lies in one ([`NetUse::cell`]), else over its cells and their hull.
    /// `None` where the pcurve runs along a line and the face's side of it is not proved.
    fn over_box<const K: usize>(
        &self,
        on: &Stretch,
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], K>> {
        let [u, v] = uv;
        let crossed = [
            self.net.crossed(ParamAxis::U, u),
            self.net.crossed(ParamAxis::V, v),
        ];
        let on_a_line = |axis: ParamAxis, r: Ivl| r.lo == r.hi && self.on_line(axis, r.lo);
        let [su, sv] = self.side_at(on, [u.lo, v.lo]);
        match crossed {
            [false, false] => self.net.over_piece::<K>(self.cell(on, uv)?, uv),
            // along a line of the other axis: the pieces on the face's side of it alone
            [true, false] if on_a_line(ParamAxis::V, v) => {
                let j = self.holding(ParamAxis::V, v, sv)?;
                self.net.hull_of(ParamAxis::U, u, |i, u| {
                    self.net.over_piece::<K>([i, j], [u, v])
                })
            }
            [false, true] if on_a_line(ParamAxis::U, u) => {
                let i = self.holding(ParamAxis::U, u, su)?;
                self.net.hull_of(ParamAxis::V, v, |j, v| {
                    self.net.over_piece::<K>([i, j], [u, v])
                })
            }
            _ => self.net.over_pieces::<K>(uv),
        }
    }

    /// The net's point and partials along the piece `[lo, hi]` and the pcurve's derivative,
    /// as Taylor models in its variable ([`Span`]): the point alone for [`Ask::Foot`], the
    /// first partials too for [`Ask::Normal`], the second ones too for [`Ask::Bend`]. `None`
    /// where they cannot be had.
    pub(crate) fn read_over(&self, lo: f64, hi: f64, ask: Ask) -> Option<Reading<Tm>> {
        self.read_over_with(lo, hi, ask, false)?.into_iter().next()
    }

    /// [`NetUse::read_over`] as readings that together cover the piece: where the piece's box
    /// meets a knot line of the net and each part of it past the middle's cell lies in one
    /// cell of its own, the middle cell's polynomial along the piece (the net wherever the
    /// pcurve stays in that cell) and, for each part past it, its own cell's polynomial along
    /// the piece (the net wherever the pcurve lies in that part). The pcurve's
    /// point at every parameter of the piece lies in the middle cell or in one of the parts,
    /// so a claim that holds on every reading holds on the piece. Unlike the one widened
    /// reading, a part past a line where the net's partials jump (a knot of full
    /// multiplicity, the parametrisation only C0 across it however smooth the face) costs
    /// nothing at a piece cut at the line (26766's R5 round, its G1 edges' proofs open at
    /// such a line however fine the halving, row PF2409). `None` where the box meets no line
    /// or a part meets a second one: [`NetUse::read_over`]'s one reading is all there is.
    pub(crate) fn read_over_cells(&self, lo: f64, hi: f64, ask: Ask) -> Option<Vec<Reading<Tm>>> {
        self.read_over_with(lo, hi, ask, true)
    }

    /// [`NetUse::read_over`] (`split` false) or [`NetUse::read_over_cells`] (true).
    fn read_over_with(&self, lo: f64, hi: f64, ask: Ask, split: bool) -> Option<Vec<Reading<Tm>>> {
        let span = Span::of(lo, hi);
        let on = self.stretch(lo, hi)?;
        // the middle of a piece one unit in the last place wide rounds onto its upper end
        let middle = if span.m < hi {
            Approach::Above
        } else {
            Approach::Below
        };
        let at = self.pcurve.jet_over::<Ivl, NP1>(Ivl::from(span.m), middle);
        let over = self
            .pcurve
            .jet_over::<Ivl, NP1>(Ivl::new(lo, hi), Approach::Above);
        // derivative k of the pcurve at the middle (k = 0 its point), as [u, v]
        let der = |k: usize| -> Option<[Ivl; 2]> {
            if k == 0 {
                Some([at.point.x, at.point.y])
            } else {
                at.d.get(k - 1).map(|d| [d.x, d.y])
            }
        };
        let model = |shift: usize| -> Option<[Tm; 2]> {
            let r = over.d.get(N - 1 + shift)?;
            Some([
                span.model(|k| der(k + shift).map(|[x, _]| x), r.x)?,
                span.model(|k| der(k + shift).map(|[_, y]| y), r.y)?,
            ])
        };
        let [u, v] = model(0)?;
        let [du, dv] = model(1)?;
        // a coordinate the pcurve holds exactly stays on its line, not a rounding either side
        let [iu, iv] = on.iso;
        let (u, v) = (iu.map_or(u, Tm::num), iv.map_or(v, Tm::num));
        let du = if iu.is_some() { Tm::num(0.0) } else { du };
        let dv = if iv.is_some() { Tm::num(0.0) } else { dv };
        let ur = iu.map_or_else(|| u.range(), Ivl::from);
        let vr = iv.map_or_else(|| v.range(), Ivl::from);
        if !(ur.lo.is_finite() && ur.hi.is_finite() && vr.lo.is_finite() && vr.hi.is_finite()) {
            return None;
        }
        let uv = [on.meet(0, ur), on.meet(1, vr)];
        // the box's own cell, or the cell of its middle and its parts past that cell's lines
        let (cell, past) = match self.cell(&on, uv) {
            Some(cell) => (cell, Vec::new()),
            None => self.middle_cell(&on, uv)?,
        };
        // each part past the cell on its own cell's polynomial along the piece (the net
        // wherever the pcurve lies in that part), where each lies in one cell
        let parts: Vec<[CopySpan; 2]> = if split {
            if past.is_empty() {
                return None;
            }
            past.iter()
                .map(|&(part, beyond)| self.part_cell(&on, part, beyond))
                .collect::<Option<_>>()?
        } else {
            Vec::new()
        };
        // the net off the cell's polynomial over the parts past it, per partial read
        let off = if past.is_empty() || split {
            None
        } else {
            let boxes: Vec<[Ivl; 2]> = past.iter().map(|&(part, _)| part).collect();
            Some(self.off_cell(&on, cell, &boxes)?)
        };
        let d = [du, dv];
        let mut out = vec![self.on_cell(&on, cell, u, v, uv, d, ask, off.as_ref())?];
        for c in parts {
            out.push(self.on_cell(&on, c, u, v, uv, d, ask, None)?);
        }
        Some(out)
    }

    /// The reading along the piece on `cell`'s polynomial continued over the box `uv` (the
    /// pcurve's models `u`, `v`, its derivative `d`), each partial widened by `off` where
    /// given ([`NetUse::off_cell`]).
    #[allow(clippy::too_many_arguments)] // the cell, the piece's models and box, the ask
    fn on_cell(
        &self,
        on: &Stretch,
        cell: [CopySpan; 2],
        u: Tm,
        v: Tm,
        uv: [Ivl; 2],
        d: [Tm; 2],
        ask: Ask,
        off: Option<&SurfaceJet<[f64; 3], 2>>,
    ) -> Option<Reading<Tm>> {
        let widen = |p: Vec3<Tm>, a: usize, b: usize| -> Option<Vec3<Tm>> {
            let Some(off) = off else { return Some(p) };
            let [x, y, z] = off.get(a, b)?;
            let by = |m: Tm, d: f64| m + Tm::of(Ivl::new(-d, d));
            Some(Vec3::new(by(p.x, x), by(p.y, y), by(p.z, z)))
        };
        let (point, first, second) = match ask {
            Ask::Foot => {
                let s = self.along_cell::<ORDER0>(on.iso, cell, u, v, uv)?;
                (widen(s(0, 0)?, 0, 0)?, None, None)
            }
            Ask::Normal => {
                let s = self.along_cell::<ORDER>(on.iso, cell, u, v, uv)?;
                (
                    widen(s(0, 0)?, 0, 0)?,
                    Some([widen(s(1, 0)?, 1, 0)?, widen(s(0, 1)?, 0, 1)?]),
                    None,
                )
            }
            Ask::Bend => {
                let s = self.along_cell::<ORDER2>(on.iso, cell, u, v, uv)?;
                (
                    widen(s(0, 0)?, 0, 0)?,
                    Some([widen(s(1, 0)?, 1, 0)?, widen(s(0, 1)?, 0, 1)?]),
                    Some([
                        widen(s(2, 0)?, 2, 0)?,
                        widen(s(1, 1)?, 1, 1)?,
                        widen(s(0, 2)?, 0, 2)?,
                    ]),
                )
            }
        };
        Some(Reading {
            point,
            first,
            second,
            d,
        })
    }

    /// The oriented unit normal of a reading; `None` where its length is not proved positive
    /// (a pole), or without first partials.
    pub(crate) fn normal<T: Num>(&self, r: &Reading<T>) -> Option<Vec3<T>> {
        let [su, sv] = r.first?;
        self.oriented(su.cross(sv))
    }

    /// The curvature of the face's normal section across the edge (the plane of its normal
    /// and the direction square to the edge in it), against its oriented normal: the pin's
    /// G2 `across`. With `N = S_u x S_v`, the use's tangent `T = S_u u' + S_v v'`, and the
    /// first form `E, F, G`, twice the mean curvature is `N . (E S_vv - 2 F S_uv + G S_uu) /
    /// |N|^3` and the curvature along the edge `N . (S_uu u'^2 + 2 S_uv u' v' + S_vv v'^2) /
    /// (|N| |T|^2)`; the one across is their difference. `None` without the partials, or
    /// where `|N|` or `|T|` is not proved positive.
    pub(crate) fn bend<T: Num>(&self, r: &Reading<T>) -> Option<T> {
        let [su, sv] = r.first?;
        let [suu, suv, svv] = r.second?;
        let [du, dv] = r.d;
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let n = su.cross(sv);
        let t = su * du + sv * dv;
        let (n2, t2) = (n.dot(n), t.dot(t));
        let two = T::num(2.0);
        let shape = svv * e - suv * (two * f) + suu * g;
        let along = suu * (du * du) + suv * (two * du * dv) + svv * (dv * dv);
        let v = shape * t2 - along * n2;
        let den = n2.root()? * n2 * t2;
        Some(n.dot(v) * den.inv()? * T::num(self.sign))
    }

    /// `n` made a unit vector and turned to the face's orientation; `None` where its length
    /// is not proved positive.
    fn oriented<T: Num>(&self, n: Vec3<T>) -> Option<Vec3<T>> {
        let inv = n.dot(n).root()?.inv()?;
        Some(n * (inv * T::num(self.sign)))
    }

    /// The normal section across the edge at `t` (the plane of the oriented normal and
    /// `w = n x tangent`, the edge's unit `tangent` there): its curvature and that
    /// curvature's two arc-length rates, from the net's partials to order four at the
    /// pcurve's point, on the face's side of any knot line ([`section_rates::section`]). A
    /// sample at one point (`Owed::SeamRatesSampled`); `None` at a pole, or where the
    /// partials cannot be had.
    pub(crate) fn rates_at(&self, t: f64, tangent: Vec3) -> Option<[f64; 3]> {
        let p = (self.pcurve).jet_over::<f64, 1>(t, self.approach(t)).point;
        let on = self.stretch(t, t)?;
        let ([iu, iv], [ru, rv]) = (on.iso, on.reach);
        // a rounded run along a line is a unit or two to one side of it, not on the face's
        if (iu.is_none() && self.runs_on_line(ParamAxis::U, 0, &on))
            || (iv.is_none() && self.runs_on_line(ParamAxis::V, 1, &on))
        {
            return None;
        }
        let within = |x: f64, r: Ivl| x.max(r.lo).min(r.hi);
        let uv = [
            iu.unwrap_or_else(|| within(p.x, ru)),
            iv.unwrap_or_else(|| within(p.y, rv)),
        ];
        let [u, v] = uv;
        let [su, sv] = self.side_at(&on, uv);
        let side = |axis: ParamAxis, x: f64, side: Option<Approach>| {
            side.or_else(|| (!self.on_line(axis, x)).then_some(Approach::Above))
        };
        let sides = [side(ParamAxis::U, u, su)?, side(ParamAxis::V, v, sv)?];
        let jet = self.net.jet(uv, sides)?;
        let [su, sv] = [jet.get(1, 0)?, jet.get(0, 1)?].map(Vec3::from_array);
        let n = unit_f64(su.cross(sv))? * self.sign;
        let w = unit_f64(n.cross(tangent))?;
        section_rates::section(&jet, n, w)
    }

    /// The spans `[u, v]` of the one cell of the net the box lies in: no interior knot line
    /// strictly inside either range (the end spans continue past the domain); a single
    /// coordinate on a knot line takes the side of it the use is on ([`NetUse::side_at`]).
    /// `None` where the box meets one, or where that side is not proved.
    fn cell(&self, on: &Stretch, uv: [Ivl; 2]) -> Option<[CopySpan; 2]> {
        let span = |axis: ParamAxis, r: Ivl, side: Option<Approach>| -> Option<CopySpan> {
            if self.net.crossed(axis, r) {
                return None;
            }
            self.holding(axis, r, side)
        };
        let [u, v] = uv;
        let [su, sv] = self.side_at(on, [u.lo, v.lo]);
        Some([span(ParamAxis::U, u, su)?, span(ParamAxis::V, v, sv)?])
    }

    /// For a box that meets an interior knot line of the net: the cell its middle lies in (on
    /// the face's side of a line through it) and the parts of the box past that cell's lines.
    /// The cell's polynomial continued over the whole box is the net wherever the pcurve
    /// stays in the cell; over the parts past it, [`NetUse::off_cell`] bounds how far the net
    /// is from it. A piece that ends where its pcurve crosses a knot line has a box past the
    /// line by its rounding only, and halving keeps that end: read on the hull of the
    /// partials over the box, such a piece was split down to the rounding (PF2648).
    /// Each part comes with the side of the cell's lines it lies past, per axis (`None` on
    /// an axis it does not lie past).
    #[allow(clippy::type_complexity)] // the cell, and each part with its sides
    fn middle_cell(
        &self,
        on: &Stretch,
        uv: [Ivl; 2],
    ) -> Option<([CopySpan; 2], Vec<([Ivl; 2], [Option<Approach>; 2])>)> {
        // the span of the range's middle, and its ends where they are interior knot lines
        let bounds = |axis: ParamAxis, r: Ivl, side: Option<Approach>| {
            let span = if self.net.crossed(axis, r) {
                (self.net).span(axis, 0.5 * (r.lo + r.hi), side.unwrap_or(Approach::Above))?
            } else {
                self.holding(axis, r, side)?
            };
            let (lo, hi) = self.net.between(axis, span);
            Some((span, lo, hi))
        };
        let [ur, vr] = uv;
        let [su, sv] = self.side_at(on, [ur.lo, vr.lo]);
        let (iu, ulo, uhi) = bounds(ParamAxis::U, ur, su)?;
        let (iv, vlo, vhi) = bounds(ParamAxis::V, vr, sv)?;
        let mut past = Vec::new();
        if ur.lo < ulo {
            past.push(([Ivl::new(ur.lo, ulo), vr], [Some(Approach::Below), None]));
        }
        if ur.hi > uhi {
            past.push(([Ivl::new(uhi, ur.hi), vr], [Some(Approach::Above), None]));
        }
        let inside = Ivl::new(ur.lo.max(ulo), ur.hi.min(uhi));
        if vr.lo < vlo {
            past.push((
                [inside, Ivl::new(vr.lo, vlo)],
                [None, Some(Approach::Below)],
            ));
        }
        if vr.hi > vhi {
            past.push((
                [inside, Ivl::new(vhi, vr.hi)],
                [None, Some(Approach::Above)],
            ));
        }
        Some(([iu, iv], past))
    }

    /// The spans `[u, v]` of the one cell a part past a cell's line lies in
    /// ([`NetUse::middle_cell`]): on an axis it lies past, the span on that side of the line
    /// it starts from (`beyond`), else as [`NetUse::cell`] reads it. `None` where the part
    /// meets another interior knot line.
    fn part_cell(
        &self,
        on: &Stretch,
        part: [Ivl; 2],
        beyond: [Option<Approach>; 2],
    ) -> Option<[CopySpan; 2]> {
        let span = |axis: ParamAxis, r: Ivl, side: Option<Approach>, past: Option<Approach>| {
            if self.net.crossed(axis, r) {
                return None;
            }
            match past {
                // the part's far end, on the far side of the line it starts from
                Some(Approach::Above) => self.net.span(axis, r.lo, Approach::Above),
                Some(Approach::Below) => self.net.span(axis, r.hi, Approach::Below),
                None => self.holding(axis, r, side),
            }
        };
        let [u, v] = part;
        let [su, sv] = self.side_at(on, [u.lo, v.lo]);
        let [bu, bv] = beyond;
        Some([
            span(ParamAxis::U, u, su, bu)?,
            span(ParamAxis::V, v, sv, bv)?,
        ])
    }

    /// Per partial to order 2, per coordinate: the farthest the net's partial may be from the
    /// partial of `cell`'s polynomial at any point of the boxes `past`, from an enclosure of
    /// each over every box, rounded up. Where the pcurve leaves the cell into one of them, the
    /// net's partial there is the polynomial's within it.
    fn off_cell(
        &self,
        on: &Stretch,
        cell: [CopySpan; 2],
        past: &[[Ivl; 2]],
    ) -> Option<SurfaceJet<[f64; 3], 2>> {
        let mut pairs = Vec::with_capacity(past.len());
        for &part in past {
            let net = self.over_box::<2>(on, part)?;
            let poly = self.net.over_piece::<2>(cell, part)?;
            pairs.push((net, poly));
        }
        let mut finite = true;
        let off = SurfaceJet::<[f64; 3], 2>::from_fn(|a, b| {
            let mut d = [0.0_f64; 3];
            for (net, poly) in &pairs {
                let (Some(n), Some(p)) = (net.get(a, b), poly.get(a, b)) else {
                    finite = false;
                    continue;
                };
                for ((d, x), y) in d.iter_mut().zip(n).zip(p) {
                    let far = (x - y).mag();
                    finite &= far.is_finite();
                    *d = d.max(far);
                }
            }
            d
        });
        finite.then_some(off)
    }

    /// The net's partials along the piece where its pcurve models `u`, `v` stay in the cell
    /// `cell` over the box `uv`, as a function of `(a, b)`: each partial's Taylor polynomial
    /// about the box's middle point in `(du, dv)`, its order-`N` terms over the whole box.
    /// `K` is `N` plus the highest order asked.
    fn along_cell<const K: usize>(
        &self,
        [iu, iv]: [Option<f64>; 2],
        cell: [CopySpan; 2],
        u: Tm,
        v: Tm,
        uv: [Ivl; 2],
    ) -> Option<impl Fn(usize, usize) -> Option<Vec3<Tm>>> {
        let [ur, vr] = uv;
        let c = [0.5 * (ur.lo + ur.hi), 0.5 * (vr.lo + vr.hi)];
        let mid = self
            .net
            .over_piece::<K>(cell, [Ivl::from(c[0]), Ivl::from(c[1])])?;
        let wide = self.net.over_piece::<K>(cell, uv)?;
        let du = u - Tm::num(c[0]);
        let dv = v - Tm::num(c[1]);
        let powers = |d: Tm| -> Vec<Tm> {
            core::iter::successors(Some(Tm::num(1.0)), |p| Some(*p * d))
                .take(N + 1)
                .collect()
        };
        let (pu, pv) = (powers(du), powers(dv));
        // A coordinate the pcurve holds exactly is the box's middle there: its powers past the
        // zeroth are exactly zero, and so are their terms.
        let (most_a, most_b) = (
            if iu.is_some() { 0 } else { N },
            if iv.is_some() { 0 } else { N },
        );
        // the terms' weights du^a dv^b / (a! b!), a + b <= N, once for every partial read
        let mut terms: Vec<(usize, usize, Tm)> = Vec::new();
        for a in 0..=most_a {
            for b in 0..=most_b.min(N - a) {
                let f = Ivl::from(1.0) / (factorial(a) * factorial(b));
                terms.push((a, b, *pu.get(a)? * *pv.get(b)? * Tm::of(f)));
            }
        }
        // S^(a + da, b + db) summed over a + b <= N, each over a! b!
        Some(move |da: usize, db: usize| -> Option<Vec3<Tm>> {
            let zero = Tm::num(0.0);
            let mut sum = Vec3::new(zero, zero, zero);
            for &(a, b, w) in &terms {
                let jet = if a + b < N { &mid } else { &wide };
                let d = v3(jet.get(a + da, b + db)?);
                sum = sum + Vec3::new(w.scale(d.x), w.scale(d.y), w.scale(d.z));
            }
            Some(sum)
        })
    }
}

/// The polynomial pieces of `pcurve` over `interval`, the face on the left of its direction
/// times `s` in uv. The side of a coordinate a piece holds exactly is read from the way the other
/// one goes over the whole run, every piece in a row that holds the same number: an edge does not
/// turn back on itself, so its two ends say it wherever they are proved apart. A rounded piece
/// beside the run is no part of it, however few units off the line it lies: it may come up to the
/// line against the way the run goes along it. It has no side itself, and is read on both.
///
/// `pay` is asked before each block of at most [`BLOCK`] knots or pieces, and for every piece's own
/// control points: an edge's trim may have as many as it likes.
fn stretches<E>(
    pcurve: &Curve2,
    interval: Extent1d,
    s: f64,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<Stretch>, E> {
    let mut cuts = vec![interval.min()];
    let mut each = 1;
    if let Curve2::Nurbs(n) = pcurve {
        each = n.degree() + 1;
        let d = n.knot_vector().domain();
        blocks(n.knots(), pay, |k| {
            let inside = k > d.min() && k < d.max() && k < interval.max();
            if inside && cuts.last().is_some_and(|&l| k > l) {
                cuts.push(k);
            }
        })?;
    }
    let ends = cuts.iter().skip(1).copied().chain([interval.max()]);
    let mut out = Vec::with_capacity(cuts.len());
    for (&lo, hi) in cuts.iter().zip(ends) {
        pay(each)?;
        out.push(Stretch {
            lo,
            hi,
            iso: pcurve.held_at(lo, Approach::Above),
            reach: reach(pcurve, lo, hi),
            side: [None, None],
        });
    }
    let point = |t: f64, side: Approach| {
        let p = pcurve.jet_over::<Ivl, 1>(Ivl::from(t), side).point;
        [p.x, p.y]
    };
    // the left normal of (s du, s dv) is (-s dv, s du)
    for (k, other, turn) in [(0, 1, -s), (1, 0, s)] {
        let mut from = 0;
        while let Some(first) = out.get(from).copied() {
            let (start, mut last) = (from, first);
            while let Some(next) = (out.get(from)).filter(|p| p.iso.get(k) == first.iso.get(k)) {
                last = *next;
                pay(1)?;
                from += 1;
            }
            // a row of pieces that hold no coordinate is no run
            if first.iso.get(k).is_none_or(Option::is_none) {
                continue;
            }
            let begins = point(first.lo, Approach::Above).get(other).copied();
            let ends = point(last.hi, Approach::Below).get(other).copied();
            let way = begins.zip(ends).and_then(|(a, b)| {
                if a.hi < b.lo {
                    Some(1.0)
                } else if b.hi < a.lo {
                    Some(-1.0)
                } else {
                    None
                }
            });
            let side = way.map(|w: f64| {
                if w * turn < 0.0 {
                    Approach::Below
                } else {
                    Approach::Above
                }
            });
            let run = out.get_mut(start..from).unwrap_or_default();
            for block in run.chunks_mut(BLOCK) {
                pay(block.len())?;
                for piece in block {
                    if let Some(to) = piece.side.get_mut(k) {
                        *to = side;
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Bounds proved on `pcurve`'s coordinates over `[lo, hi]`, within one polynomial piece of it,
/// `[u, v]`: a line's from its two ends, exact where an end is a double; a NURBS curve's from
/// that piece's own control points, whose hull holds it over its own domain where its weights
/// are positive (a rational one's read from its stored homogeneous points, as [`Curve2::held`]
/// reads them). The whole line where none is proved.
fn reach(pcurve: &Curve2, lo: f64, hi: f64) -> [Ivl; 2] {
    match pcurve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            let end = |o: f64, d: f64, t: f64| {
                let x = Expansion::of(o).add(&Expansion::of(d).mul(&Expansion::of(t)));
                x.exact_double().map_or_else(|| x.enclosure(), Ivl::from)
            };
            let over = |o: f64, d: f64| end(o, d, lo).hull(end(o, d, hi));
            [over(o.x, d.x), over(o.y, d.y)]
        }
        Curve2::Nurbs(n) => {
            let d = n.knot_vector().domain();
            let span = n.knot_vector().span(lo, Approach::Above);
            let (true, Ok(i)) = (lo >= d.min() && hi <= d.max(), span) else {
                return [Ivl::whole(); 2];
            };
            let own = i.saturating_sub(n.degree())..i + 1;
            let held = |k: usize| -> Option<Ivl> {
                let mut r: Option<Ivl> = None;
                for p in n.points().get(own.clone())? {
                    let x = Ivl::from(*p.get(k)?);
                    r = Some(r.map_or(x, |r| r.hull(x)));
                }
                let r = r?;
                let Some((q, w)) = n.weighted_points().zip(n.weights()) else {
                    return Some(r);
                };
                let (q, w) = (q.get(own.clone())?, w.get(own.clone())?);
                // whether every stored point `q / w` lies at or above `x` (`s` 1) or at or
                // below it (`s` -1), as real numbers
                let past = |x: f64, s: i32| {
                    q.iter().zip(w).all(|(q, &w)| {
                        w > 0.0
                            && q.get(k).is_some_and(|&q| {
                                let on = Expansion::of(x).mul(&Expansion::of(w));
                                Expansion::of(q).sub(&on).sign() * s >= 0
                            })
                    })
                };
                // a point `q / w` read as a double may be a rounding inside the real one
                let lo = [r.lo, r.lo.next_down()].into_iter().find(|&x| past(x, 1))?;
                let hi = [r.hi, r.hi.next_up()].into_iter().find(|&x| past(x, -1))?;
                Some(Ivl::new(lo, hi))
            };
            [0, 1].map(|k| held(k).unwrap_or_else(Ivl::whole))
        }
        _ => [Ivl::whole(); 2],
    }
}

/// `v` made a unit vector, where its length is positive and finite.
pub(crate) fn unit_f64(v: Vec3) -> Option<Vec3> {
    let len = v.dot(v).sqrt();
    (len > 0.0 && len.is_finite()).then(|| v * (1.0 / len))
}

/// `k!` as an exact interval (`k <= N`).
fn factorial(k: usize) -> Ivl {
    Ivl::from((1..=k).fold(1.0, |f, i| f * i as f64))
}

/// A partial's coordinates as a vector.
fn v3(p: [Ivl; 3]) -> Vec3<Ivl> {
    let [x, y, z] = p;
    Vec3::new(x, y, z)
}

#[cfg(test)]
#[path = "net_use_tests.rs"]
mod tests;

/// What [`each_line`] asks its caller for.
#[derive(Clone, Copy)]
struct Asks {
    /// A unit before each line.
    lines: bool,
    /// A unit at every [`BLOCK`] steps in a row that are no line.
    knots: bool,
}

/// Calls `cut` with each line of `steps` ([`Form::steps`]), increasing, once however often it is
/// there. The walk is paid for as it goes, as `asks` says: `pay` is asked before each cut, and no
/// more than a [`BLOCK`] of steps after it was last asked.
fn each_line(
    steps: impl IntoIterator<Item = Option<f64>>,
    asks: Asks,
    pay: Pay<'_>,
    mut cut: impl FnMut(f64),
) -> Result<(), BodyqError> {
    let mut last = f64::NEG_INFINITY;
    let mut passed = 0;
    for step in steps {
        let Some(line) = step else {
            passed += 1;
            if asks.knots && passed == BLOCK {
                pay(1)?;
                passed = 0;
            }
            continue;
        };
        passed = 0;
        if asks.lines {
            pay(1)?;
        }
        if line > last {
            last = line;
            cut(line);
        }
    }
    Ok(())
}

#[cfg(test)]
pub(crate) mod each_line_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;
    use crate::along::metered;

    /// A screw's long list is paid for and the stop looked at line by line: a stop set in the middle
    /// ends it there, and so does a grant that is short; a repeated line is cut at once and paid for
    /// each time.
    #[test]
    fn a_long_list_is_left_where_it_is_stopped() {
        let lines = || (0..5000_u32).map(|k| f64::from(k / 2));
        let walk = |stored: bool, limit: u64, at: Option<usize>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut cuts = Vec::new();
            let watched = lines().enumerate().inspect(|(i, _)| {
                if Some(*i) == at {
                    stop.set();
                }
            });
            let listed = watched.map(|(_, line)| Some(line));
            let asks = Asks {
                lines: stored,
                knots: false,
            };
            let made = each_line(listed, asks, &mut metered(&mut budget, &stop), |l| {
                cuts.push(l);
            });
            (made.is_ok(), cuts.len(), budget.used())
        };
        assert_eq!(walk(true, 5000, None), (true, 2500, 5000));
        assert_eq!(walk(true, 5000, Some(1000)), (false, 500, 1000));
        assert_eq!(walk(true, 100, None), (false, 50, 101));
        assert_eq!(walk(false, 0, None), (true, 2500, 0));
    }

    /// A surface that closes round `u` in [0, 1] in `spans` flat strips: a repeating net.
    pub(crate) fn closed(spans: usize) -> NurbsSurface<3> {
        let at = |i: usize| i as f64 / spans as f64;
        let knots = [0.0].into_iter().chain((0..=spans).map(at)).chain([1.0]);
        let round = KnotVector::new(1, knots.collect()).unwrap();
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = (0..=spans)
            .flat_map(|i| {
                let turn = std::f64::consts::TAU * at(i % spans);
                let (x, y) = (fmath::cos(turn), fmath::sin(turn));
                [[x, y, 0.0], [x, y, 1.0]]
            })
            .collect();
        NurbsSurface::new(round, up, Net::new(spans + 1, 2, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
    }

    /// The lines cut, the steps walked and the units used where `form`'s lines across `u` between
    /// the two ends are walked on a grant, the stop set as step `at` is taken.
    fn counted(
        form: &Form<'_>,
        [from, to]: [f64; 2],
        grant: u64,
        at: Option<usize>,
    ) -> (bool, usize, usize, u64) {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let (mut cuts, mut walked) = (0, 0);
        let steps = form.steps(ParamAxis::U, from, to).inspect(|_| {
            walked += 1;
            if Some(walked) == at {
                stop.set();
            }
        });
        let asks = Asks {
            lines: true,
            knots: true,
        };
        let made = each_line(steps, asks, &mut metered(&mut budget, &stop), |_| cuts += 1);
        (made.is_ok(), cuts, walked, budget.used())
    }

    /// Row `PF11524`: a line over a thousand copies of a net of a thousand spans crosses a million
    /// knots. Each is paid for before it is cut at, on every copy, so a short grant and a late stop
    /// both end the walk where they come, and the knots of a copy that are no line of the range are
    /// paid for in blocks.
    #[test]
    fn a_net_s_lines_on_every_copy_are_paid_for_as_they_are_walked() {
        let net = closed(1000);
        let form = Form::Net(&net);
        let long = [0.25, 1024.25];
        // the own copy's first knot and the 250 to the range's start are no line of it
        let before = 251;
        assert_eq!(
            counted(&form, long, 5000, None),
            (false, 5000, before + 5001 + 5, 5001)
        );
        let (made, cuts, walked, used) = counted(&form, long, u64::MAX, Some(700_000));
        assert!(!made && walked == 700_000, "{made} {walked}");
        assert_eq!(cuts as u64, used);
        assert!((699_000..700_000).contains(&cuts), "{cuts}");
        // within one span: every knot walked, none a line
        let none = [0.25 + 1e-4, 0.25 + 2e-4];
        assert_eq!(counted(&form, none, 100, None), (true, 0, 1001, 3));
        assert_eq!(counted(&form, none, 1, None), (false, 0, 2 * BLOCK, 2));
        assert_eq!(
            counted(&form, none, 100, Some(BLOCK + 1)),
            (false, 0, 2 * BLOCK, 1)
        );
    }

    /// Row `PF11524`: a range over many copies of a repeating net is read on its own copy's pieces,
    /// each once, not on every copy's.
    #[test]
    fn a_range_over_many_copies_has_the_pieces_of_one() {
        let net = closed(8);
        let form = Form::Net(&net);
        for far in [1.0, 5000.0, 1e12] {
            let parts = form.parts(ParamAxis::U, Ivl::new(0.3, 0.3 + far)).unwrap();
            let ends: Vec<_> = parts.iter().map(|(on, r)| (on.turns, r.lo, r.hi)).collect();
            let own: Vec<_> = (0..8_u32)
                .map(|i| (0.0, f64::from(i) / 8.0, f64::from(i + 1) / 8.0))
                .collect();
            assert_eq!(ends, own, "{far}");
        }
        // less than a period, over the cut: the pieces of the two copies it is on
        let parts = form.parts(ParamAxis::U, Ivl::new(0.8, 1.2)).unwrap();
        let turns: Vec<_> = parts.iter().map(|(on, _)| on.turns).collect();
        assert_eq!(turns, [0.0, 0.0, 1.0, 1.0]);
    }
}
