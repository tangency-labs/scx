// Written for solidcorex. Apache-2.0.
//! [`Form`]: what a face's use reads its point and partials on ([`crate::net_use`]) where the
//! face has no closed-form normal field: a NURBS net, or the definition of a drafted wall (row
//! PF7701) or of a screw's sweep, as a thread's flank is (row PF10146). Each is a grid of
//! analytic pieces between lines of constant `u` and `v`, each piece enclosed over a box and
//! continued past its lines. Along a direction a net repeats in, the pieces are the ones of the
//! copy the pcurve is on, and the cut between two copies is a line like another (row PF9189):
//! the end piece carried on past the cut is not the surface.
//!
//! A definition's fitted net is no answer here: it is within a bound of the surface, and the
//! bound says nothing of its normals or bends. The definition is exact, and two walls drawn
//! from one curve at one lean agree on it to rounding wherever they meet.

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, CopySpan, NurbsSurface, ParamAxis};
use scx_surface::{Definition, Lines, Procedural, Surface};

/// A surface read piece by piece (module docs).
pub(crate) enum Form<'a> {
    /// A NURBS surface, or a blend's placed net.
    Net(&'a NurbsSurface<3>),
    /// A procedural surface by its definition.
    Defined {
        surface: &'a Procedural,
        /// The lines of constant `u` and `v` its pieces lie between ([`Procedural::pieces`]):
        /// where its formula changes, not where its range ends.
        ends: [Lines<'a>; 2],
    },
}

/// The most pieces of a definition's stored lines one box is read over: a box over more is not
/// read, and the piece of the edge it is for is halved, at the proof's own charge.
const PIECES: usize = 64;

/// The one of the pair `x` along `axis`.
const fn along<T>([u, v]: &[T; 2], axis: ParamAxis) -> &T {
    match axis {
        ParamAxis::U => u,
        ParamAxis::V => v,
    }
}

impl<'a> Form<'a> {
    /// `surface`'s form; `None` for a surface with none (an analytic one, which has a normal
    /// field, or a revolved, extruded or offset one, or one swept along a path).
    pub(crate) fn of(surface: &'a Surface) -> Option<Self> {
        match surface {
            Surface::Nurbs(n) => Some(Self::Net(n)),
            Surface::Procedural(p) => match p.pieces() {
                Some(ends) => Some(Self::Defined { surface: p, ends }),
                None => p.exact_net().map(Self::Net),
            },
            _ => None,
        }
    }

    /// No fewer than the lines [`Form::of`] lists of `surface` and one reading of the form looks
    /// through: what a caller pays before the two.
    pub(crate) fn lines_most(surface: &Surface) -> usize {
        if let Surface::Procedural(p) = surface
            && p.exact_net().is_none()
        {
            return p.pieces_most();
        }
        (surface.exact_net()).map_or(0, |n| {
            n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len()
        })
    }

    /// Whether a caller that proves or samples ([`crate::proof_reads`]) is to prove along
    /// `surface`: it has a form and is no screw's sweep, whose edges such a caller samples and
    /// owes, as it did before a sweep had one. One that asks for the proof gets it.
    pub(crate) fn reads(surface: &Surface) -> bool {
        match surface {
            Surface::Nurbs(_) => true,
            Surface::Procedural(p) => {
                matches!(p.definition(), Definition::DraftWall(_)) || p.exact_net().is_some()
            }
            _ => false,
        }
    }

    /// The walk along the lines across `axis` where the formula changes strictly between `from` and
    /// `to`, increasing: a definition's lines, each as often as it is stored; a net's distinct knots,
    /// on every copy the range meets where it repeats, `None` for one that is no line in the range.
    /// A net's lines are strictly inside its domain, and where it repeats the cuts between the copies
    /// too; no step at all where its copies cannot be told.
    ///
    /// The walk may be long (thousands of copies, each of every knot): nothing is listed, and a
    /// caller that bounds its work counts the steps.
    pub(crate) fn steps(
        &self,
        axis: ParamAxis,
        from: f64,
        to: f64,
    ) -> Box<dyn Iterator<Item = Option<f64>> + '_> {
        match self {
            Self::Net(net) => {
                let (low, high) = net.knot_vector(axis).ends();
                let repeats = net.period(axis).is_some();
                let steps = net.knot_line_steps(axis, from, to).into_iter().flatten();
                Box::new(steps.map(move |step| {
                    let at = step?.at;
                    (repeats || (at > low && at < high)).then_some(at)
                }))
            }
            Self::Defined { ends, .. } => Box::new(
                along(ends, axis)
                    .between(from, to)
                    .iter()
                    .copied()
                    .map(Some),
            ),
        }
    }

    /// Whether [`Form::steps`] across `axis` walks a definition's stored list, as many as 12 000 for a
    /// turn of a screw, which a caller is to pay for as it walks them.
    pub(crate) const fn stored(&self, axis: ParamAxis) -> bool {
        match self {
            Self::Defined { ends, .. } => along(ends, axis).stored(),
            Self::Net(_) => false,
        }
    }

    /// Whether one of [`Form::steps`] lies strictly inside `r`, or a net's cannot be told.
    pub(crate) fn crossed(&self, axis: ParamAxis, r: Ivl) -> bool {
        let inside = |k: f64| k > r.lo && k < r.hi;
        match self {
            Self::Net(net) => {
                let kv = net.knot_vector(axis);
                let d = kv.domain();
                if net.period(axis).is_some() && !(d.min() <= r.lo && r.hi <= d.max()) {
                    return (net.knot_lines(axis, r.lo, r.hi))
                        .is_none_or(|mut lines| lines.next().is_some());
                }
                (kv.knots().iter()).any(|&k| k > d.min() && k < d.max() && inside(k))
            }
            Self::Defined { ends, .. } => !along(ends, axis).between(r.lo, r.hi).is_empty(),
        }
    }

    /// The piece across `axis` holding `x`, on `side` of a line `x` lies on: a net's end piece
    /// past its domain, or the piece of the copy `x` is on where it repeats. `None` past a
    /// definition's lines, and past the knots of a net whose copies are not known to hold them all
    /// ([`NurbsSurface::period_meets_knots`]).
    pub(crate) fn span(&self, axis: ParamAxis, x: f64, side: Approach) -> Option<CopySpan> {
        let own = |span: usize| CopySpan { span, turns: 0.0 };
        match self {
            Self::Net(net) => {
                let on = net.row_span(axis, x, side)?;
                (on.turns == 0.0 || net.period_meets_knots(axis)).then_some(on)
            }
            Self::Defined { ends, .. } => along(ends, axis).piece(x, side).map(own),
        }
    }

    /// The piece across `axis` holding the range `r`, which no line crosses
    /// ([`Form::crossed`]): a range with room in it lies in one piece whatever its middle
    /// rounds to, and `side` picks only for a single coordinate.
    pub(crate) fn holding(&self, axis: ParamAxis, r: Ivl, side: Approach) -> Option<CopySpan> {
        let side = if r.lo < r.hi { Approach::Above } else { side };
        self.span(axis, r.lo, side)
    }

    /// The lines the piece `span` lies between, infinite where it is an end piece whose
    /// formula goes on past the domain.
    pub(crate) fn between(&self, axis: ParamAxis, on: CopySpan) -> (f64, f64) {
        let span = on.span;
        let (lo, hi) = match self {
            Self::Net(net) if net.period(axis).is_some() => match net.row_lines(axis, on) {
                Some([lo, hi]) => (Some(lo), Some(hi)),
                None => (None, None),
            },
            Self::Net(net) => {
                let kv = net.knot_vector(axis);
                let d = kv.domain();
                let knots = kv.knots();
                (
                    knots.get(span).copied().filter(|&k| k > d.min()),
                    knots.get(span + 1).copied().filter(|&k| k < d.max()),
                )
            }
            Self::Defined { ends, .. } => {
                let ends = along(ends, axis);
                (ends.get(span), ends.get(span + 1))
            }
        };
        (lo.unwrap_or(f64::NEG_INFINITY), hi.unwrap_or(f64::INFINITY))
    }

    /// The pieces across `axis` that `r` meets, in order, each with the part of `r` in it; `None`
    /// where one cannot be told, or a stored list has more than [`PIECES`] there.
    ///
    /// A range a whole period wide or more of a net that repeats meets each piece of the net: those
    /// of its own copy, once each, and not of every copy between the range's ends, of which there
    /// may be more than can be walked.
    pub(crate) fn parts(&self, axis: ParamAxis, r: Ivl) -> Option<Vec<(CopySpan, Ivl)>> {
        if let Self::Defined { ends, .. } = self {
            let lines = along(ends, axis);
            if lines.stored() && lines.between(r.lo, r.hi).len() >= PIECES {
                return None;
            }
        }
        let mut r = r;
        if let Self::Net(net) = self
            && net.period(axis).is_some_and(|p| r.hi - r.lo >= p)
            && net.period_meets_knots(axis)
        {
            // as `NurbsSurface::own_parts` places it: not where it is not finite or too far out
            net.own_parts(axis, r)?;
            let (low, high) = net.knot_vector(axis).ends();
            r = Ivl::new(low, high);
        }
        let mut out = Vec::new();
        let mut from = r.lo;
        loop {
            let on = self.span(axis, from, Approach::Above)?;
            let (_, end) = self.between(axis, on);
            out.push((on, Ivl::new(from, r.hi.min(end))));
            if end >= r.hi || end.is_nan() {
                return Some(out);
            }
            if end <= from {
                return None;
            }
            from = end;
        }
    }

    /// The partials to order `K` over the box `uv` of the piece `cell`, continued past its
    /// lines where the box reaches out; `None` where they cannot be had.
    pub(crate) fn over_piece<const K: usize>(
        &self,
        cell: [CopySpan; 2],
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], K>> {
        let ([i, j], [u, v]) = (cell, uv);
        match self {
            Self::Net(net) => {
                let own = [
                    net.on_row(ParamAxis::U, i, u)?,
                    net.on_row(ParamAxis::V, j, v)?,
                ];
                net.partials_over_piece::<K>([i.span, j.span], own, About::Middle)
                    .ok()
            }
            Self::Defined { surface, ends } => {
                let [us, vs] = ends;
                let piece = |ends: &Lines<'_>, at: usize| Some((ends.get(at)?, ends.get(at + 1)?));
                surface.partials_over_piece::<K>([piece(us, i.span)?, piece(vs, j.span)?], uv)
            }
        }
    }

    /// The partials to order `K` over the box `uv`, cut at the lines inside it, and the hull;
    /// past the domain of a net on its end pieces continued, or on its other copies where it
    /// repeats.
    pub(crate) fn over_pieces<const K: usize>(
        &self,
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], K>> {
        if let Self::Net(net) = self {
            return net.partials_over_lifted::<K>(uv, About::Middle).ok();
        }
        let [u, v] = uv;
        self.hull_of(ParamAxis::V, v, |j, across| {
            self.hull_of(ParamAxis::U, u, |i, along| {
                self.over_piece::<K>([i, j], [along, across])
            })
        })
    }

    /// The hull of what `read` gives on each piece across `axis` that `r` meets, over the part
    /// of `r` in it ([`Form::parts`]).
    pub(crate) fn hull_of<const K: usize>(
        &self,
        axis: ParamAxis,
        r: Ivl,
        read: impl Fn(CopySpan, Ivl) -> Option<SurfaceJet<[Ivl; 3], K>>,
    ) -> Option<SurfaceJet<[Ivl; 3], K>> {
        let mut out: Option<SurfaceJet<[Ivl; 3], K>> = None;
        for (on, part) in self.parts(axis, r)? {
            let jet = read(on, part)?;
            out = Some(match out {
                None => jet,
                Some(held) => SurfaceJet::from_fn(|a, b| {
                    let whole = [Ivl::whole(); 3];
                    let [x0, y0, z0] = held.get(a, b).unwrap_or(whole);
                    let [x1, y1, z1] = jet.get(a, b).unwrap_or(whole);
                    [x0.hull(x1), y0.hull(y1), z0.hull(z1)]
                }),
            });
        }
        out
    }

    /// The point and partials to order 4 at `uv`, on `side` of any line it lies on.
    pub(crate) fn jet(&self, uv: [f64; 2], side: [Approach; 2]) -> Option<SurfaceJet<[f64; 3], 4>> {
        match self {
            Self::Net(net) => net.jet::<4>(uv, side).ok(),
            Self::Defined { surface, .. } => {
                let [u, v] = uv;
                let jet = surface.jet::<4>(Point2::new(u, v), side);
                let mut finite = true;
                let out = SurfaceJet::from_fn(|a, b| {
                    let d = jet.get(a, b).map_or([f64::NAN; 3], Vec3::to_array);
                    finite &= d.iter().all(|x| x.is_finite());
                    d
                });
                finite.then_some(out)
            }
        }
    }
}

#[cfg(test)]
#[path = "form_tests.rs"]
mod tests;
