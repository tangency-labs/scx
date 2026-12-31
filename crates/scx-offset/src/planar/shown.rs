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
//! Where one of the edge's two faces moves alone, the ends are not taken for granted: the roof may fold
//! again, and what ends the piece is then another face. The moved face's own outline tells. Past the edge's
//! other end nothing of that face is left; the raw outline runs there along the edge that turned and back
//! along the folds. Where it goes round what lies between the wrong way, that is less than nothing, and the
//! clean-up drops it. Where it goes round it the right way, a piece of the wall is left that bounds what must
//! not be there. It is asked at the edge itself, beside every stretch of it between two corners or crossings
//! of the outline, from the resolution on; shorter stretches add up. What lies within the resolution of the
//! moved wall is no piece. The tetrahedron is asked only where both faces move.
//!
//! An edge between two faces that stay turns too, where the moved wall that ends it passes its other end: the
//! next wall's edge with the roof, where the wall moves in along it past a fold. The wall trims the whole
//! roof. But the roof's plane before the fold runs on past it, and what lies beyond that plane, a lip under
//! the rest of the roof, stays outside the wall. So both faces are asked for a piece on one side of the edge
//! that they had already and that the wall went past ([`LeftOver`]), and where the result still has it, the
//! move is refused. Often the result has not: the wall took the piece away with all that was behind it. A
//! face on both sides of the edge goes on through and tells nothing. Nor does a wall that moves past a step
//! beside it, a tread past the next one: the step was not asked for and stays ([`Wall::trims`]). Where both
//! faces have a piece past the edge, new or old, nothing turns over there, both go on past where they end,
//! and the move is refused without that.
//!
//! That looks at the pieces beside the edge. The moved wall's plane may also come out of the body again farther
//! off, where the edge's end has left the body by a further face, or run on past the whole of the next wall.
//! The outlines at the edge do not tell that; the result does, by the backs of the edge's two faces
//! ([`Turned::trimmed`], `planar::behind`).
//!
//! None of this proves a body that is made. A wall that passes one end only runs on there and is made; the
//! rules here do not see to it that this is said. The warning is read from the body afterwards
//! (`runs_on`), by its own rule, and depends on how the body was made: where walls and block are one
//! extrusion it may be missing.
//!
//! An edge of a moved face with another moved face at its end is not looked at. An edge with no trimming wall
//! gets no rule; one with two, or with none that stayed, gets only the first. A pinch, a repeated foot and a
//! tiny first piece are not evaluated. Stretches in common count piece by piece, each past one zone.
//!
//! perf: `beyond` is quadratic in the sides of the old face; its cost was not measured.
//!
//! A move that is refused for such an edge is tried again with the raw offset taken along past the edges
//! that close ([`super::again`]), and the edges that did not give way are asked again as here.
//!
//! The tetrahedron is read at five places. Where it shows at one of them the body is wrong there. They vouch for
//! no body: a piece that shows at none, or where the number lies too near a half to be told, leaves the
//! move as it was.

use scx_brep::FaceId;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use super::again::Pair;
use super::{Pl, meet3};

/// A face at an edge that turned, asked whether a piece of it is left there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Asked {
    pub id: FaceId,
    /// The face at the other side of the edge.
    pub across: FaceId,
    /// The way it looks.
    pub out: Vec3,
    /// The way the face across looks.
    pub roof: Vec3,
}

/// A wall that moves, `h` along `n` before and `c` after.
#[derive(Debug, Clone, Copy)]
pub(super) struct Wall {
    pub n: Vec3,
    pub h: f64,
    pub c: f64,
    /// Across the plane at the edge's other end.
    pub next: Vec3,
}

impl Wall {
    /// Whether it went past `p`, or lay there before or after.
    pub(super) fn passed(&self, p: Vec3) -> bool {
        let at = self.n.dot(p);
        self.h.min(self.c) <= at && at <= self.h.max(self.c)
    }

    /// Whether the plane at the edge's other end goes on with the roof `roof` that the wall trims: it leans
    /// less from it than from the wall. Else it is a step of the wall, and stays.
    pub(super) fn trims(&self, roof: Vec3) -> bool {
        trims(self.next, roof, self.n)
    }
}

/// Whether a plane across `next` goes on with the roof across `roof` that a wall across `wall` trims
/// ([`Wall::trims`]).
pub(super) fn trims(next: Vec3, roof: Vec3, wall: Vec3) -> bool {
    next.dot(roof).abs() >= next.dot(wall).abs()
}

/// A piece a face that stays had where a moved wall went past it, and still has in its raw outline.
#[derive(Debug, Clone, Copy)]
pub(super) struct LeftOver {
    /// The way the face looks.
    pub out: Vec3,
    /// The face across the edge that turned: run on, its plane bounds the piece.
    pub across: FaceId,
    /// The edge that turned, by its corners in the raw offset.
    pub edge: Pair,
    pub line: Line,
    /// A point of the piece, on `line`.
    pub at: Point2,
}

/// An edge of the raw offset that comes out the other way round.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turned {
    /// Its corners in the raw offset.
    pub pair: Pair,
    /// The planes of the two faces at it: the one whose loop is read, and the one across.
    pub sides: [Pl; 2],
    /// The planes at its start and at its end, where they are known.
    pub ends: [Option<Pl>; 2],
    /// Where those are, in the loop's order.
    pub to: [Vec3; 2],
    /// Whether the loop runs the other way round the face's outward normal.
    pub back: bool,
    /// Which of its two faces are asked by their outlines; the tetrahedron is, where none.
    pub asked: [Option<Asked>; 2],
    /// Whether one of its two faces moves, or both do.
    pub moves: bool,
    /// The moved walls that end it, where its two faces stay.
    pub walls: [Option<Wall>; 2],
}

/// An edge between two faces that stay, turned where a moved wall at its end trims one of them.
#[derive(Debug, Clone, Copy)]
pub(super) struct Trimmed {
    /// Its corners in the raw offset.
    pub at: Pair,
    pub pair: [FaceId; 2],
    /// Where it lies in the raw offset.
    pub edge: [Vec3; 2],
    /// Its end that stayed, where one did.
    pub foot: Option<Vec3>,
}

/// The plane of a face with an edge of it that comes out the other way round: the edge along the first axis,
/// from 0, the face's outline anticlockwise.
#[derive(Debug, Clone, Copy)]
pub(super) struct Line {
    from: Vec3,
    along: Vec3,
    up: Vec3,
    long: f64,
}

impl Line {
    /// `None` where the edge has no length. `out` is the way the face looks.
    pub(super) fn new([from, to]: [Vec3; 2], out: Vec3) -> Option<Self> {
        let along = (to - from).normalized()?.as_vec();
        let up = out.cross(along).normalized()?.as_vec();
        let long = (to - from).length();
        Some(Self {
            from,
            along,
            up,
            long,
        })
    }

    /// The place `p` of its plane.
    pub(super) fn point(&self, p: Point2) -> Vec3 {
        self.from + self.along * p.x + self.up * p.y
    }

    pub(super) fn at(&self, p: Vec3) -> Point2 {
        let v = p - self.from;
        Point2::new(v.dot(self.along), v.dot(self.up))
    }

    pub(super) fn ends(&self) -> Vec<f64> {
        vec![0.0, self.long]
    }

    /// Adds the sides of the outline `pts`, and where along the edge it turns or crosses the edge's line.
    pub(super) fn sides(&self, pts: &[Point2], sides: &mut Vec<[Point2; 2]>, cuts: &mut Vec<f64>) {
        let next = pts.iter().cycle().skip(1);
        for (&a, &b) in pts.iter().zip(next) {
            sides.push([a, b]);
            let over = (a.y < 0.0) != (b.y < 0.0);
            let over = over.then(|| a.x + (b.x - a.x) * (a.y / (a.y - b.y)));
            let on = |x: &f64| (0.0..=self.long).contains(x);
            cuts.extend([Some(a.x), over].into_iter().flatten().filter(on));
        }
    }
}

/// What an outline goes round immediately beside the edge's line, over the stretch `from..to` between two of
/// its corners and crossings, in which its `sides` run straight and none crosses the line: for the left of the
/// line and for its right, how high what is gone round is at the two ends of the stretch, at most.
///
/// A band beside the line that is nowhere `tol` high is no piece: it is passed over, and what lies beyond it
/// is asked. Such bands on both sides of the line are one, and asked where they come to `tol` together.
pub(super) fn round_beside(
    sides: &[[Point2; 2]],
    [from, to]: [f64; 2],
    tol: f64,
) -> [Option<[f64; 2]>; 2] {
    let mid = 0.5 * (from + to);
    let mut low = Vec::new();
    // The winding there, and the nearest side beyond, by its height amid the stretch.
    let mut above = (0, None::<[f64; 2]>);
    let mut below = (0, None::<[f64; 2]>);
    let sum = |[a, b]: [f64; 2]| a + b;
    for &[a, b] in sides {
        if (a.x < mid) == (b.x < mid) {
            continue;
        }
        // Anticlockwise, what lies under a side that runs back is within, and over one that runs on.
        let way = if b.x < a.x { 1 } else { -1 };
        let at = |x: f64| a.y + (b.y - a.y) * ((x - a.x) / (b.x - a.x));
        let ends = [at(from), at(to)];
        if ends.iter().all(|y| y.abs() < tol) {
            low.push((ends, way));
            continue;
        }
        let (near, way) = if sum(ends) > 0.0 {
            (&mut above, way)
        } else {
            (&mut below, -way)
        };
        near.0 += way;
        if near.1.is_none_or(|n| sum(ends).abs() < sum(n).abs()) {
            near.1 = Some(ends);
        }
    }
    low.sort_by(|(a, _), (b, _)| sum(*b).total_cmp(&sum(*a)));
    let mut round = above.0;
    let mut thick = false;
    for (i, (top, way)) in low.iter().enumerate() {
        round += way;
        if let Some((next, _)) = low.get(i + 1) {
            let high = (top[0] - next[0]).max(top[1] - next[1]);
            thick |= round > 0 && high >= tol;
        }
    }
    let gone = |(round, high): (i32, Option<[f64; 2]>)| {
        if round > 0 {
            Some(high.unwrap_or([f64::INFINITY; 2]))
        } else {
            thick.then_some([tol; 2])
        }
    };
    [gone(above), gone(below)]
}

/// How long a piece has gone on beside the edge, on its left and on its right.
#[derive(Debug, Default, Clone, Copy)]
pub(super) struct Runs([f64; 2]);

impl Runs {
    /// Whether, with the stretch `from..to`, a piece has gone on for `tol`: stretches shorter than that add
    /// up, and one with no piece ends it.
    pub(super) fn reach(&mut self, [from, to]: [f64; 2], piece: [bool; 2], tol: f64) -> bool {
        for (long, piece) in self.0.iter_mut().zip(piece) {
            *long = if piece { *long + (to - from) } else { 0.0 };
        }
        self.0.iter().any(|&long| long >= tol)
    }
}

/// The tetrahedron counted beside the body.
#[derive(Debug, Clone, Copy)]
pub(super) struct Piece {
    at: [Vec3; 4],
    /// Whether it is counted once more, not once less.
    pub more: bool,
}

impl Turned {
    /// `None` unless its two faces stay and a wall at its end trims one of them.
    pub(super) fn trimmed(&self) -> Option<Trimmed> {
        let [Some(f), Some(g)] = &self.asked else {
            return None;
        };
        let trims = |wall: &Wall| wall.trims(f.roof) || wall.trims(g.roof);
        (self.walls.iter().flatten().any(trims)).then_some(Trimmed {
            at: self.pair,
            pair: [f.id, g.id],
            edge: self.to,
            foot: match (self.walls, self.to) {
                ([Some(_), None], [_, foot]) | ([None, Some(_)], [foot, _]) => Some(foot),
                _ => None,
            },
        })
    }

    /// `None` where three of the planes meet in no point, and where the piece is no thicker than `tol`.
    pub(super) fn piece(&self, tol: f64) -> Option<Piece> {
        let ([on, over], [Some(c), Some(d)], [p, q]) = (self.sides, self.ends, self.to) else {
            return None;
        };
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
            pair: (0, 1),
            sides: [pl(0.0, 0.0, 1.0, 0.0), pl(0.0, 1.0, 0.0, 0.0)],
            ends: [pl(1.0, 0.0, 0.0, 0.0), pl(1.0, 1.0, 1.0, 3.0)].map(Some),
            to: [Vec3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)],
            back,
            asked: [None; 2],
            moves: true,
            walls: [None; 2],
        }
    }

    type Beside = ([f64; 2], [Option<[f64; 2]>; 2]);

    /// The stretches of an edge from 0 to 4, and what the outline `pts` goes round beside each.
    fn beside(pts: &[[f64; 2]], tol: f64) -> Vec<Beside> {
        let line = Line::new([Vec3::ZERO, Vec3::X * 4.0], Vec3::Z).unwrap();
        let pts = pts.iter().map(|p| line.at(Vec3::new(p[0], p[1], 0.0)));
        let pts: Vec<_> = pts.collect();
        let (mut sides, mut cuts) = (Vec::new(), line.ends());
        line.sides(&pts, &mut sides, &mut cuts);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let runs = cuts.iter().zip(cuts.iter().skip(1));
        let runs = runs.map(|(&a, &b)| ([a, b], round_beside(&sides, [a, b], tol)));
        runs.collect()
    }

    #[test]
    fn an_outline_is_asked_between_its_corners_and_its_crossings() {
        // Over the edge up to 1, under it from there to 3, over it again.
        let pts = [[0.0, 1.0], [2.0, -1.0], [4.0, 1.0], [4.0, 3.0], [0.0, 3.0]];
        let far = Some([3.0, 3.0]);
        let want = [
            ([0.0, 1.0], [None, None]),
            ([1.0, 2.0], [far, Some([0.0, -1.0])]),
            ([2.0, 3.0], [far, Some([-1.0, 0.0])]),
            ([3.0, 4.0], [None, None]),
        ];
        assert_eq!(beside(&pts, 1e-5), want);
    }

    #[test]
    fn a_strip_along_the_edge_is_seen_from_the_resolution_on() {
        for (high, seen) in [(0.9e-5, false), (1.1e-5, true), (3.9e-5, true), (1.0, true)] {
            for h in [high, -high] {
                // Anticlockwise where it lies under the edge.
                let mut pts = [[4.0, 0.0], [0.0, 0.0], [0.0, -h], [4.0, -h]];
                for right in [h > 0.0, h < 0.0] {
                    let any = beside(&pts, 1e-5)
                        .iter()
                        .any(|r| r.1.iter().any(Option::is_some));
                    assert_eq!(any, seen && right, "{h} {right}");
                    pts.reverse();
                }
            }
        }
    }

    #[test]
    fn short_stretches_of_a_piece_add_up() {
        // `teeth` of a quarter of the resolution each, a unit high, on the edge from 1 on.
        let q = 0.25 / 1024.0;
        for (teeth, seen) in [(3_u8, false), (4, true), (5, true)] {
            let end = 1.0 + q * f64::from(teeth);
            let mut pts = vec![[1.0, 0.0]];
            pts.extend((1..=teeth).map(|i| [1.0 + q * f64::from(i), 0.0]));
            pts.extend(
                (1..=teeth)
                    .rev()
                    .map(|i| [1.0 + q * f64::from(i), 1.0 + 0.1 * f64::from(i % 2)]),
            );
            pts.push([1.0, 1.0]);
            let mut runs = Runs::default();
            let mut last = 1.0;
            let mut any = false;
            for (run, gone) in beside(&pts, 4.0 * q) {
                any |= runs.reach(run, gone.map(|g| g.is_some()), 4.0 * q);
                if gone.iter().any(Option::is_some) {
                    assert!(run[1] - run[0] == q && run[0] == last);
                    last = run[1];
                }
            }
            assert_eq!((any, last), (seen, end), "{teeth}");
        }
    }

    #[test]
    fn a_stretch_with_no_piece_parts_two() {
        let mut runs = Runs::default();
        for (run, piece, seen) in [
            ([0.0, 0.75], [true, false], false),
            ([0.75, 1.5], [false, true], false),
            ([1.5, 1.625], [true, false], false),
            ([1.625, 2.5], [true, false], true),
        ] {
            assert_eq!(runs.reach(run, piece, 1.0), seen, "{run:?}");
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
