// Written for solidcorex. Apache-2.0.
//! A drafted wall read piece by piece from its definition (row PF7701): the pieces its
//! generator's formula changes cut `u` into, and the wall's partials on one of them enclosed over a box,
//! as [`NurbsSurface::partials_over_piece`](scx_nurbs_surface::NurbsSurface::partials_over_piece)
//! gives a net's. A proof along an edge of the wall reads these, never the fitted net, whose
//! second partials say nothing of the wall's.
//!
//! **What is exact.** `S(u, v) = G(u) + v (k + t n(u))` is affine in `v`, so every partial of
//! order two or more in `v` is zero. The others take `G` and its derivatives to one order past
//! the partial's (`n` is the direction of `k x G'`): a NURBS generator's from its own piece's
//! polynomial, a conic's from its quarter arc's formula, each continued past the piece where
//! the box reaches out of it, as a net's piece is.

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use super::super::{Closed, Shape, TURN};
use super::{DraftWall, affine_in_v};
use crate::approximate::BoxJet;

/// The highest total order [`DraftWall::partials_over_piece`] gives: a proof's Taylor sum to
/// order 6 of the second partials.
pub const MAX_WALL_ORDER: usize = 8;

/// The storage of the generator's jet: its derivatives to order [`MAX_WALL_ORDER`]` + 1`.
const V: usize = MAX_WALL_ORDER + 2;

/// The storage of the wall's: its partials to order [`MAX_WALL_ORDER`].
const W: usize = MAX_WALL_ORDER + 1;

impl DraftWall {
    /// The lines of constant `u` the wall's formula changes at, increasing, each once: two
    /// neighbours bound one analytic piece, in all of `v`. They are the definition's own, not
    /// the ends of [`DraftWall::range`]: a conic's formula changes at every quarter turn, so
    /// past a range that ends at one (or just short of one) the wall is the next quarter's;
    /// its lines are given to a turn past either end of the range, where a use on a closed
    /// wall may lie. A NURBS generator's end pieces, and a line's one, go on for ever: the
    /// first and last lines are then infinite. Empty where the generator has no such pieces.
    #[must_use]
    pub fn pieces(&self) -> Vec<f64> {
        let forever = |inner: Vec<f64>| {
            let mut lines = vec![f64::NEG_INFINITY];
            lines.extend(inner);
            lines.push(f64::INFINITY);
            lines
        };
        match &self.profile.shape {
            Shape::Closed(Closed::Line { .. }) => forever(Vec::new()),
            Shape::Closed(Closed::Conic { .. }) => {
                let range = self.profile.range;
                let past = 1.0 + 2.0 * TURN.span();
                TURN.breaks(range.min() - past, range.max() + past)
                    .unwrap_or_default()
            }
            Shape::Nurbs(n) => {
                let kv = n.knot_vector();
                let d = kv.domain();
                forever(
                    kv.breakpoints()
                        .map(|(k, _)| k)
                        .filter(|&k| k > d.min() && k < d.max())
                        .collect(),
                )
            }
            Shape::Meridian(_) => Vec::new(),
        }
    }

    /// The partials `S^(i,j)`, `i + j <= N`, over the box `u` x `v` of the piece `piece` of the
    /// wall (two neighbours of [`DraftWall::pieces`], or a stretch between them), certified:
    /// each interval holds that partial of the piece's formula, continued past the
    /// piece where the box reaches out of it, at every point of the box.
    ///
    /// `None` for `N` above [`MAX_WALL_ORDER`], a box that is not finite or a `piece` the
    /// generator's formula changes inside of. An end of an interval may be infinite where the
    /// generator's tangent may run along the direction over the box.
    #[must_use]
    pub fn partials_over_piece<const N: usize>(
        &self,
        piece: (f64, f64),
        u: Ivl,
        v: Ivl,
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let finite = [u.lo, u.hi, v.lo, v.hi].iter().all(|x| x.is_finite());
        if N > MAX_WALL_ORDER || !finite || piece.0 >= piece.1 {
            return None;
        }
        // The formula is the one above the piece's lower end, exactly: a middle rounded onto
        // the upper end of a piece a unit wide would name the next one's.
        let (lo, hi) = piece;
        let g: Point3<BoxJet<V>> = match &self.profile.shape {
            Shape::Closed(c) => {
                if matches!(c, Closed::Conic { .. })
                    && !(lo.is_finite()
                        && hi.is_finite()
                        && TURN.piece(lo, Approach::Above) == TURN.piece(hi, Approach::Below))
                {
                    return None;
                }
                c.box_jet(u, lo)
            }
            Shape::Nurbs(n) => {
                let kv = n.knot_vector();
                let d = kv.domain();
                let span = kv.span(lo.max(d.min()), Approach::Above).ok()?;
                let end = *kv.knots().get(span + 1)?;
                if hi > end && end < d.max() {
                    return None;
                }
                let (p, d) = n.jet_on_piece::<Ivl, { V - 1 }>(span, u)?;
                let axis = |k: usize| {
                    BoxJet::from_partials(|i, j| {
                        let of = match (i, j) {
                            (0, 0) => p.get(k),
                            (i, 0) => d.get(i - 1).and_then(|d| d.get(k)),
                            _ => return Ivl::from(0.0),
                        };
                        of.copied().unwrap_or_else(Ivl::whole)
                    })
                };
                Point3::new(axis(0), axis(1), axis(2))
            }
            Shape::Meridian(_) => return None,
        };
        let (g, w): (Point3<BoxJet<W>>, _) = self.line_of(g);
        let p = self.at(g, w, BoxJet::variable(v, 1));
        Some(affine_in_v(&BoxJet::partials(&[p.x, p.y, p.z])))
    }
}
