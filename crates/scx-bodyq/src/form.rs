// Written for solidcorex. Apache-2.0.
//! [`Form`]: what a face's use reads its point and partials on ([`crate::net_use`]) where the
//! face has no closed-form normal field: a NURBS net, or a drafted wall's own definition (row
//! PF7701). Either is a grid of analytic pieces between lines of constant `u` and `v`, each
//! piece enclosed over a box and continued past its lines.
//!
//! A drafted wall's fitted net is no answer here: it is within a bound of the wall, and the
//! bound says nothing of its normals or bends. The definition is exact, and two walls drawn
//! from one curve at one lean agree on it to rounding wherever they meet.

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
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

    /// The lines across `axis` where the formula changes, increasing, each once: a net's
    /// strictly inside its domain, a wall's wherever its definition has one.
    pub(crate) fn lines(&self, axis: ParamAxis) -> Vec<f64> {
        match self {
            Self::Net(net) => {
                let kv = net.knot_vector(axis);
                let d = kv.domain();
                let mut lines: Vec<f64> = kv
                    .knots()
                    .iter()
                    .copied()
                    .filter(|&x| x > d.min() && x < d.max())
                    .collect();
                lines.dedup();
                lines
            }
            Self::Wall { ends, .. } => match axis {
                ParamAxis::U => (ends.iter().copied()).filter(|k| k.is_finite()).collect(),
                ParamAxis::V => Vec::new(),
            },
        }
    }

    /// Whether one of [`Form::lines`] lies strictly inside `r`.
    pub(crate) fn crossed(&self, axis: ParamAxis, r: Ivl) -> bool {
        let inside = |k: f64| k > r.lo && k < r.hi;
        match self {
            Self::Net(net) => {
                let kv = net.knot_vector(axis);
                let d = kv.domain();
                (kv.knots().iter()).any(|&k| k > d.min() && k < d.max() && inside(k))
            }
            Self::Wall { ends, .. } => axis == ParamAxis::U && ends.iter().any(|&k| inside(k)),
        }
    }

    /// The piece across `axis` holding `x`, on `side` of a line `x` lies on; a net's end piece
    /// past its domain, and `None` past a wall's lines.
    pub(crate) fn span(&self, axis: ParamAxis, x: f64, side: Approach) -> Option<usize> {
        match self {
            Self::Net(net) => net.knot_vector(axis).span(x, side).ok(),
            Self::Wall { ends, .. } => {
                if !x.is_finite() {
                    return None;
                }
                if axis == ParamAxis::V {
                    return Some(0);
                }
                let up = match side {
                    Approach::Above => ends.partition_point(|&k| k <= x),
                    Approach::Below => ends.partition_point(|&k| k < x),
                };
                (up < ends.len()).then(|| up.checked_sub(1)).flatten()
            }
        }
    }

    /// The piece across `axis` holding the range `r`, which no line crosses
    /// ([`Form::crossed`]): a range with room in it lies in one piece whatever its middle
    /// rounds to, and `side` picks only for a single coordinate.
    pub(crate) fn holding(&self, axis: ParamAxis, r: Ivl, side: Approach) -> Option<usize> {
        let side = if r.lo < r.hi { Approach::Above } else { side };
        self.span(axis, r.lo, side)
    }

    /// The lines the piece `span` lies between, infinite where it is an end piece whose
    /// formula goes on past the domain.
    pub(crate) fn between(&self, axis: ParamAxis, span: usize) -> (f64, f64) {
        let (lo, hi) = match self {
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

    /// The partials to order `K` over the box `uv` of the piece `cell`, continued past its
    /// lines where the box reaches out; `None` where they cannot be had.
    pub(crate) fn over_piece<const K: usize>(
        &self,
        cell: [usize; 2],
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], K>> {
        match self {
            Self::Net(net) => net.partials_over_piece::<K>(cell, uv, About::Middle).ok(),
            Self::Wall { wall, ends, .. } => {
                let [i, _] = cell;
                let [u, v] = uv;
                let piece = (*ends.get(i)?, *ends.get(i + 1)?);
                wall.partials_over_piece::<K>(piece, u, v)
            }
        }
    }

    /// The partials to order `K` over the box `uv`, cut at the lines inside it, and the hull;
    /// past a net's domain on its end pieces continued.
    pub(crate) fn over_pieces<const K: usize>(
        &self,
        uv: [Ivl; 2],
    ) -> Option<SurfaceJet<[Ivl; 3], K>> {
        if let Self::Net(net) = self {
            return net.partials_over_continued::<K>(uv, 0, About::Middle).ok();
        }
        let [u, v] = uv;
        let first = self.span(ParamAxis::U, u.lo, Approach::Above)?;
        let last = self.span(ParamAxis::U, u.hi, Approach::Below)?.max(first);
        let mut out: Option<SurfaceJet<[Ivl; 3], K>> = None;
        for i in first..=last {
            let (lo, hi) = self.between(ParamAxis::U, i);
            let part = Ivl::new(u.lo.max(lo), u.hi.min(hi));
            let jet = self.over_piece::<K>([i, 0], [part, v])?;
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
