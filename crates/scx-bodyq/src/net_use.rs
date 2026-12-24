// Written for solidcorex. Apache-2.0.
//! A face's normal and bend along an edge read from the edge's use on that face: the use's pcurve
//! `(u(t), v(t))` on the edge's own parameter, and the face's NURBS form at it (the pin's
//! `query::tangent_edge::Use`). It is what [`tangent_all_along`](crate::tangent_all_along)
//! reads where a face has no closed-form normal field ([`crate::along`]): a NURBS face, or a
//! blend, whose surface is its placed net exactly ([`scx_surface::Procedural::exact_net`]).
//!
//! **The normal.** The face's natural normal at the pcurve's point is `S_u x S_v`; the face's
//! orientation across the edge turns it as it turns an analytic face's field. Nothing is
//! sampled: at a parameter the pcurve's point is enclosed and the net's partials over that
//! box ([`NurbsSurface::partials_over_continued`](scx_nurbs_surface::NurbsSurface::partials_over_continued)); over a piece both are Taylor models.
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
//! ([`scx_nurbs::KnotVector::span`]).

use scx_curve::Curve2;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::along::{Ask, N, Num, Span, Tm};
use crate::section_rates;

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

/// One use of the edge on a face read through its NURBS form.
pub(crate) struct NetUse<'a> {
    net: &'a NurbsSurface<3>,
    pcurve: &'a Curve2,
    /// `1` where the face's oriented normal across the edge is its natural one, `-1` where
    /// it is turned.
    sign: f64,
    /// The side of each knot line the face lies on, where its pcurve runs along one: the
    /// span a knot picks ([`KnotVector::span`](scx_nurbs::KnotVector::span)).
    side: [Approach; 2],
    /// The coordinate the pcurve holds exactly, if it holds one (an iso-line: a line along
    /// an axis, or a NURBS curve whose control points share it: [`Curve2::held`]).
    iso: [Option<f64>; 2],
}

impl<'a> NetUse<'a> {
    /// The NURBS form a face's normal is read on: a NURBS surface, or a blend's placed net
    /// (its points are the net's); `None` for any other surface.
    pub(crate) fn net_of(surface: &Surface) -> Option<&NurbsSurface<3>> {
        match surface {
            Surface::Nurbs(n) => Some(n),
            Surface::Procedural(p) => p.exact_net(),
            _ => None,
        }
    }

    /// The use of a face on `net` with its pcurve over `interval`, run in `sense` along its
    /// loop, its natural normal times `sign`.
    ///
    /// The face lies on the left of its loops in uv (outer loops counter-clockwise, inner
    /// ones clockwise, seen from the front): left of the pcurve's direction at its middle,
    /// turned by `sense`. Along a knot line that is the side whose span the net is read on:
    /// past a line where the net is only continuous, the other span is not the face's.
    pub(crate) fn new(
        net: &'a NurbsSurface<3>,
        pcurve: &'a Curve2,
        interval: Extent1d,
        sense: Sense,
        sign: f64,
    ) -> Self {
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
        Self {
            net,
            pcurve,
            sign,
            side: [pick(-s * d.y), pick(s * d.x)],
            iso: pcurve.held(),
        }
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
    pub(crate) fn crossings(&self, pieces: &[(f64, f64)]) -> Vec<f64> {
        let coords = |t: f64| {
            let p = self.pcurve.jet_over::<f64, 1>(t, Approach::Above).point;
            [p.x, p.y]
        };
        let mut out = Vec::new();
        for (axis, (k, held)) in [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .zip([0, 1].into_iter().zip(self.iso))
        {
            if held.is_some() {
                continue;
            }
            let kv = self.net.knot_vector(axis);
            let d = kv.domain();
            let mut lines: Vec<f64> = kv
                .knots()
                .iter()
                .copied()
                .filter(|&x| x > d.min() && x < d.max())
                .collect();
            lines.dedup();
            let coord = |t: f64| coords(t).get(k).copied().unwrap_or(f64::NAN);
            for &(lo, hi) in pieces {
                let (a, b) = (coord(lo), coord(hi));
                if !(a.is_finite() && b.is_finite()) {
                    continue;
                }
                let (min, max) = if a < b { (a, b) } else { (b, a) };
                let first = lines.partition_point(|&x| x <= min);
                for &line in lines.get(first..).unwrap_or(&[]) {
                    if line >= max {
                        break;
                    }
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
                }
            }
        }
        out
    }

    /// The net's point and partials at the pcurve's point at `t`, and the pcurve's
    /// derivative there, enclosed (second partials too); `None` where they cannot be had.
    pub(crate) fn read_at(&self, t: f64) -> Option<Reading<Ivl>> {
        let j = self
            .pcurve
            .jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
        let [d] = j.d;
        let [iu, iv] = self.iso;
        let u = iu.map_or(j.point.x, Ivl::from);
        let v = iv.map_or(j.point.y, Ivl::from);
        // a coordinate held exactly does not move
        let du = if iu.is_some() { Ivl::from(0.0) } else { d.x };
        let dv = if iv.is_some() { Ivl::from(0.0) } else { d.y };
        let jet = self.over_box::<2>([u, v])?;
        let at = |a: usize, b: usize| jet.get(a, b).map(v3);
        Some(Reading {
            point: at(0, 0)?,
            first: Some([at(1, 0)?, at(0, 1)?]),
            second: Some([at(2, 0)?, at(1, 1)?, at(0, 2)?]),
            d: [du, dv],
        })
    }

    /// The net's partials to order `K` over the box `uv`, enclosed: on its one cell's
    /// polynomial where it lies in one ([`NetUse::cell`]), else over its cells and their hull.
    fn over_box<const K: usize>(&self, uv: [Ivl; 2]) -> Option<SurfaceJet<[Ivl; 3], K>> {
        match self.cell(uv) {
            Some(cell) => self.net.partials_over_piece::<K>(cell, uv, About::Middle),
            None => self.net.partials_over_continued::<K>(uv, 0, About::Middle),
        }
        .ok()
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
        let at = self
            .pcurve
            .jet_over::<Ivl, NP1>(Ivl::from(span.m), Approach::Above);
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
        let [iu, iv] = self.iso;
        let (u, v) = (iu.map_or(u, Tm::num), iv.map_or(v, Tm::num));
        let du = if iu.is_some() { Tm::num(0.0) } else { du };
        let dv = if iv.is_some() { Tm::num(0.0) } else { dv };
        let ur = iu.map_or_else(|| u.range(), Ivl::from);
        let vr = iv.map_or_else(|| v.range(), Ivl::from);
        if !(ur.lo.is_finite() && ur.hi.is_finite() && vr.lo.is_finite() && vr.hi.is_finite()) {
            return None;
        }
        let uv = [ur, vr];
        // the box's own cell, or the cell of its middle and its parts past that cell's lines
        let (cell, past) = match self.cell(uv) {
            Some(cell) => (cell, Vec::new()),
            None => self.middle_cell(uv)?,
        };
        // each part past the cell on its own cell's polynomial along the piece (the net
        // wherever the pcurve lies in that part), where each lies in one cell
        let parts: Vec<[usize; 2]> = if split {
            if past.is_empty() {
                return None;
            }
            past.iter()
                .map(|&(part, beyond)| self.part_cell(part, beyond))
                .collect::<Option<_>>()?
        } else {
            Vec::new()
        };
        // the net off the cell's polynomial over the parts past it, per partial read
        let off = if past.is_empty() || split {
            None
        } else {
            let boxes: Vec<[Ivl; 2]> = past.iter().map(|&(part, _)| part).collect();
            Some(self.off_cell(cell, &boxes)?)
        };
        let d = [du, dv];
        let mut out = vec![self.on_cell(cell, u, v, uv, d, ask, off.as_ref())?];
        for c in parts {
            out.push(self.on_cell(c, u, v, uv, d, ask, None)?);
        }
        Some(out)
    }

    /// The reading along the piece on `cell`'s polynomial continued over the box `uv` (the
    /// pcurve's models `u`, `v`, its derivative `d`), each partial widened by `off` where
    /// given ([`NetUse::off_cell`]).
    #[allow(clippy::too_many_arguments)] // the cell, the piece's models and box, the ask
    fn on_cell(
        &self,
        cell: [usize; 2],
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
                let s = self.along_cell::<ORDER0>(cell, u, v, uv)?;
                (widen(s(0, 0)?, 0, 0)?, None, None)
            }
            Ask::Normal => {
                let s = self.along_cell::<ORDER>(cell, u, v, uv)?;
                (
                    widen(s(0, 0)?, 0, 0)?,
                    Some([widen(s(1, 0)?, 1, 0)?, widen(s(0, 1)?, 0, 1)?]),
                    None,
                )
            }
            Ask::Bend => {
                let s = self.along_cell::<ORDER2>(cell, u, v, uv)?;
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
        let p = self.pcurve.point(t);
        let [iu, iv] = self.iso;
        let uv = [iu.unwrap_or(p.x), iv.unwrap_or(p.y)];
        let jet = self.net.jet::<4>(uv, self.side).ok()?;
        let [su, sv] = [jet.get(1, 0)?, jet.get(0, 1)?].map(Vec3::from_array);
        let n = unit_f64(su.cross(sv))? * self.sign;
        let w = unit_f64(n.cross(tangent))?;
        section_rates::section(&jet, n, w)
    }

    /// The spans `[u, v]` of the one cell of the net the box lies in: no interior knot line
    /// strictly inside either range (the end spans continue past the domain); a range on a
    /// knot line takes the face's side of it. `None` where the box meets one.
    fn cell(&self, uv: [Ivl; 2]) -> Option<[usize; 2]> {
        let span = |axis: ParamAxis, r: Ivl, side: Approach| -> Option<usize> {
            let kv = self.net.knot_vector(axis);
            let d = kv.domain();
            let crossed = kv
                .knots()
                .iter()
                .any(|&k| k > d.min() && k < d.max() && k > r.lo && k < r.hi);
            if crossed {
                return None;
            }
            kv.span(0.5 * (r.lo + r.hi), side).ok()
        };
        let [su, sv] = self.side;
        Some([
            span(ParamAxis::U, uv[0], su)?,
            span(ParamAxis::V, uv[1], sv)?,
        ])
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
        uv: [Ivl; 2],
    ) -> Option<([usize; 2], Vec<([Ivl; 2], [Option<Approach>; 2])>)> {
        // the span of the range's middle, and its ends where they are interior knot lines
        let bounds = |axis: ParamAxis, r: Ivl, side: Approach| -> Option<(usize, f64, f64)> {
            let kv = self.net.knot_vector(axis);
            let d = kv.domain();
            let span = kv.span(0.5 * (r.lo + r.hi), side).ok()?;
            let knots = kv.knots();
            let lo = knots
                .get(span)
                .copied()
                .filter(|&k| k > d.min())
                .unwrap_or(f64::NEG_INFINITY);
            let hi = knots
                .get(span + 1)
                .copied()
                .filter(|&k| k < d.max())
                .unwrap_or(f64::INFINITY);
            Some((span, lo, hi))
        };
        let [ur, vr] = uv;
        let [su, sv] = self.side;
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
    fn part_cell(&self, part: [Ivl; 2], beyond: [Option<Approach>; 2]) -> Option<[usize; 2]> {
        let span = |axis: ParamAxis, r: Ivl, side: Approach, past: Option<Approach>| {
            let kv = self.net.knot_vector(axis);
            let d = kv.domain();
            let crossed = kv
                .knots()
                .iter()
                .any(|&k| k > d.min() && k < d.max() && k > r.lo && k < r.hi);
            if crossed {
                return None;
            }
            match past {
                // the part's far end, on the far side of the line it starts from
                Some(Approach::Above) => kv.span(r.lo, Approach::Above).ok(),
                Some(Approach::Below) => kv.span(r.hi, Approach::Below).ok(),
                None => kv.span(0.5 * (r.lo + r.hi), side).ok(),
            }
        };
        let [su, sv] = self.side;
        let [bu, bv] = beyond;
        Some([
            span(ParamAxis::U, part[0], su, bu)?,
            span(ParamAxis::V, part[1], sv, bv)?,
        ])
    }

    /// Per partial to order 2, per coordinate: the farthest the net's partial may be from the
    /// partial of `cell`'s polynomial at any point of the boxes `past`, from an enclosure of
    /// each over every box, rounded up. Where the pcurve leaves the cell into one of them, the
    /// net's partial there is the polynomial's within it.
    fn off_cell(&self, cell: [usize; 2], past: &[[Ivl; 2]]) -> Option<SurfaceJet<[f64; 3], 2>> {
        let mut pairs = Vec::with_capacity(past.len());
        for &part in past {
            let net = self.over_box::<2>(part)?;
            let poly = self
                .net
                .partials_over_piece::<2>(cell, part, About::Middle)
                .ok()?;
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
        cell: [usize; 2],
        u: Tm,
        v: Tm,
        uv: [Ivl; 2],
    ) -> Option<impl Fn(usize, usize) -> Option<Vec3<Tm>>> {
        let [ur, vr] = uv;
        let c = [0.5 * (ur.lo + ur.hi), 0.5 * (vr.lo + vr.hi)];
        let mid = self
            .net
            .partials_over_piece::<K>(cell, [Ivl::from(c[0]), Ivl::from(c[1])], About::Middle)
            .ok()?;
        let wide = self
            .net
            .partials_over_piece::<K>(cell, uv, About::Middle)
            .ok()?;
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
        let [iu, iv] = self.iso;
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

/// `k!` as an exact interval (`k <= N`).
/// `v` made a unit vector, where its length is positive and finite.
pub(crate) fn unit_f64(v: Vec3) -> Option<Vec3> {
    let len = v.dot(v).sqrt();
    (len > 0.0 && len.is_finite()).then(|| v * (1.0 / len))
}

fn factorial(k: usize) -> Ivl {
    Ivl::from((1..=k).fold(1.0, |f, i| f * i as f64))
}

/// A partial's coordinates as a vector.
fn v3(p: [Ivl; 3]) -> Vec3<Ivl> {
    let [x, y, z] = p;
    Vec3::new(x, y, z)
}
