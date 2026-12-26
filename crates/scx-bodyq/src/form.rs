// Written for solidcorex. Apache-2.0.
//! [`Form`]: what a face's use reads its point and partials on ([`crate::net_use`]) where the
//! face has no closed-form normal field: a NURBS net, or a drafted wall's own definition (row
//! PF7701). Either is a grid of analytic pieces between lines of constant `u` and `v`, each
//! piece enclosed over a box and continued past its lines. Along a direction a net repeats in,
//! the pieces are the ones of the copy the pcurve is on, and the cut between two copies is a
//! line like another (row PF9189): the end piece carried on past the cut is not the surface.
//!
//! A drafted wall's fitted net is no answer here: it is within a bound of the wall, and the
//! bound says nothing of its normals or bends. The definition is exact, and two walls drawn
//! from one curve at one lean agree on it to rounding wherever they meet.

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, CopySpan, NurbsSurface, ParamAxis};
use scx_surface::{Definition, DraftWall, Procedural, Surface};

/// A surface read piece by piece (module docs).
pub(crate) enum Form<'a> {
    /// A NURBS surface, or a blend's placed net.
    Net(&'a NurbsSurface<3>),
    /// A drafted wall by its definition, one piece in `v`.
    Wall {
        surface: &'a Procedural,
        wall: &'a DraftWall,
        /// The lines its pieces in `u` lie between ([`DraftWall::pieces`]): where its formula
        /// changes, not where its range ends.
        ends: Vec<f64>,
    },
}

impl<'a> Form<'a> {
    /// `surface`'s form; `None` for a surface with none (an analytic one, which has a normal
    /// field, or a swept or offset one).
    pub(crate) fn of(surface: &'a Surface) -> Option<Self> {
        match surface {
            Surface::Nurbs(n) => Some(Self::Net(n)),
            Surface::Procedural(p) => match p.definition() {
                Definition::DraftWall(wall) => Some(Self::Wall {
                    surface: p,
                    wall,
                    ends: wall.pieces(),
                }),
                _ => p.exact_net().map(Self::Net),
            },
            _ => None,
        }
    }

    /// Whether `surface` has a form.
    pub(crate) fn reads(surface: &Surface) -> bool {
        match surface {
            Surface::Nurbs(_) => true,
            Surface::Procedural(p) => {
                matches!(p.definition(), Definition::DraftWall(_)) || p.exact_net().is_some()
            }
            _ => false,
        }
    }

    /// The lines across `axis` where the formula changes strictly between `from` and `to`,
    /// increasing, each once: a net's strictly inside its domain, on every copy the range meets
    /// and with the cuts between them where it repeats, a wall's wherever its definition has one.
    /// None of them where a net's copies cannot be told.
    pub(crate) fn lines(&self, axis: ParamAxis, from: f64, to: f64) -> Vec<f64> {
        let inside = |&k: &f64| k > from && k < to;
        match self {
            Self::Net(net) if net.period(axis).is_some() => (net.knot_lines(axis, from, to))
                .map_or_else(Vec::new, |lines| lines.map(|l| l.at).collect()),
            Self::Net(net) => {
                let kv = net.knot_vector(axis);
                let d = kv.domain();
                let mut lines: Vec<f64> = kv
                    .knots()
                    .iter()
                    .copied()
                    .filter(|x| *x > d.min() && *x < d.max() && inside(x))
                    .collect();
                lines.dedup();
                lines
            }
            Self::Wall { ends, .. } => match axis {
                ParamAxis::U => (ends.iter().copied())
                    .filter(|k| k.is_finite() && inside(k))
                    .collect(),
                ParamAxis::V => Vec::new(),
            },
        }
    }

    /// Whether one of [`Form::lines`] lies strictly inside `r`, or a net's cannot be told.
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
            Self::Wall { ends, .. } => axis == ParamAxis::U && ends.iter().any(|&k| inside(k)),
        }
    }

    /// The piece across `axis` holding `x`, on `side` of a line `x` lies on: a net's end piece
    /// past its domain, or the piece of the copy `x` is on where it repeats. `None` past a wall's
    /// lines, and past the knots of a net whose copies are not known to hold them all
    /// ([`NurbsSurface::period_meets_knots`]).
    pub(crate) fn span(&self, axis: ParamAxis, x: f64, side: Approach) -> Option<CopySpan> {
        let own = |span: usize| CopySpan { span, turns: 0.0 };
        match self {
            Self::Net(net) => {
                let on = net.row_span(axis, x, side)?;
                (on.turns == 0.0 || net.period_meets_knots(axis)).then_some(on)
            }
            Self::Wall { ends, .. } => {
                if !x.is_finite() {
                    return None;
                }
                if axis == ParamAxis::V {
                    return Some(own(0));
                }
                let up = match side {
                    Approach::Above => ends.partition_point(|&k| k <= x),
                    Approach::Below => ends.partition_point(|&k| k < x),
                };
                (up < ends.len())
                    .then(|| up.checked_sub(1))
                    .flatten()
                    .map(own)
            }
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
            Self::Wall { ends, .. } => match axis {
                ParamAxis::U => (ends.get(span).copied(), ends.get(span + 1).copied()),
                ParamAxis::V => (None, None),
            },
        };
        (lo.unwrap_or(f64::NEG_INFINITY), hi.unwrap_or(f64::INFINITY))
    }

    /// The pieces across `axis` that `r` meets, in order, each with the part of `r` in it; `None`
    /// where one cannot be told.
    pub(crate) fn parts(&self, axis: ParamAxis, r: Ivl) -> Option<Vec<(CopySpan, Ivl)>> {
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
            Self::Wall { wall, ends, .. } => {
                let piece = (*ends.get(i.span)?, *ends.get(i.span + 1)?);
                wall.partials_over_piece::<K>(piece, u, v)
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
        let j = self.span(ParamAxis::V, v.lo, Approach::Above)?;
        self.hull_of(ParamAxis::U, u, |i, part| {
            self.over_piece::<K>([i, j], [part, v])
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
            Self::Wall { surface, .. } => {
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
