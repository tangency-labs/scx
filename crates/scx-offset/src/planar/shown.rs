// Written for solidcorex. Apache-2.0.
//! A piece the raw offset counts wrong where nothing hides it (row `PF11636`).
//!
//! A pocket's wall moves out beside a roof that folds. The next wall leans, so the edge between the two
//! runs under the fold, and past it the edge comes out the other way round: the moved wall and the next one
//! still end at the planes that ended them. The four planes bound a tetrahedron that the raw offset counts
//! once too often or once too little. Often that does not show: stock counted twice is stock, and air
//! counted less than nothing is air. Where it shows, the body would be off by that piece, and the move is
//! refused.
//!
//! Only an edge of the moved face is looked at, between faces that stay at its two ends. Where a face at the
//! end moves past the edge, the same piece may be what is asked (a tread raised past the next one), and
//! this does not tell the two apart.
//!
//! The piece is read at five places. Where it shows at one of them the body is wrong there. They vouch for
//! no body: a piece that shows at none, or where the number lies too near a half to be told, leaves the
//! move as it was.

use scx_num::vector3d::Vec3;

use super::Pl;
use super::meet3;

/// An edge of the raw offset that comes out the other way round.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turned {
    /// The planes of the two faces at it: the one whose loop is read, and the one across.
    pub sides: [Pl; 2],
    /// The planes at its start and at its end.
    pub ends: [Pl; 2],
    /// Where those are, in the loop's order.
    pub to: [Vec3; 2],
    /// Whether the loop runs the other way round the face's outward normal.
    pub back: bool,
}

/// The tetrahedron counted beside the body.
#[derive(Debug, Clone, Copy)]
pub(super) struct Piece {
    at: [Vec3; 4],
    /// Whether it is counted once more, not once less.
    pub more: bool,
}

impl Turned {
    /// `None` where three of the planes meet in no point, and where the piece is no thicker than `tol`.
    pub(super) fn piece(&self, tol: f64) -> Option<Piece> {
        let ([on, over], [c, d], [p, q]) = (self.sides, self.ends, self.to);
        let end = |a: Pl| meet3((a.n, a.c), (c.n, c.c), (d.n, d.c));
        let (r, s) = (end(on)?, end(over)?);
        let six = (p - r).cross(q - r).dot(s - r);
        let six = if self.back { -six } else { six };
        let sides = [[p, q, r], [p, q, s], [p, r, s], [q, r, s]];
        let twice = sides.map(|[a, b, c]| (b - a).cross(c - a).length());
        let thin = six.abs() / twice.into_iter().fold(0.0, f64::max);
        (thin > tol).then_some(Piece {
            at: [p, q, r, s],
            more: six < 0.0,
        })
    }
}

impl Piece {
    /// The middle, and halfway from there to each corner.
    pub(super) fn places(&self) -> [Vec3; 5] {
        let [a, b, c, d] = self.at;
        let middle = (a + b + c + d) * 0.25;
        [middle, a, b, c, d].map(|x| (middle + x) * 0.5)
    }

    /// Whether counting it changes what is stock where the raw offset winds `w` times.
    pub(super) fn shows(&self, w: f64) -> bool {
        (w - if self.more { 1.0 } else { 0.0 }).abs() < 0.25
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn turned(back: bool) -> Turned {
        let pl = |x, y, z, c| Pl {
            n: Vec3::new(x, y, z),
            c,
        };
        Turned {
            sides: [pl(0.0, 0.0, 1.0, 0.0), pl(0.0, 1.0, 0.0, 0.0)],
            ends: [pl(1.0, 0.0, 0.0, 0.0), pl(1.0, 1.0, 1.0, 3.0)],
            to: [Vec3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)],
            back,
        }
    }

    #[test]
    fn a_loop_read_backwards_counts_its_piece_the_other_way() {
        let [a, b] = [false, true].map(|back| turned(back).piece(1e-5).unwrap());
        assert_ne!(a.more, b.more);
        assert_eq!(a.places()[0], Vec3::new(0.75, 0.75, 0.75));
    }

    #[test]
    fn a_piece_shows_only_where_it_alone_makes_or_takes_stock() {
        let it = turned(false).piece(1e-5).unwrap();
        let [more, less] = [true, false].map(|more| Piece { more, ..it });
        assert_eq!(
            [0.0, 1.0, 2.0, 0.5].map(|w| more.shows(w)),
            [false, true, false, false]
        );
        assert_eq!(
            [-1.0, 0.0, 1.0, 0.5].map(|w| less.shows(w)),
            [false, true, false, false]
        );
    }

    #[test]
    fn a_piece_no_thicker_than_the_resolution_is_none() {
        assert!(turned(false).piece(2.0).is_none());
    }
}
