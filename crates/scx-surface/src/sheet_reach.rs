// Written for solidcorex. Apache-2.0.
//! How far a piece of one surface strays from another, certified (row PF3987): the largest
//! distance from any point of `s` over a uv box to the surface `g`, enclosed from above, for
//! any pair of kinds whose partials enclose over a box ([`Patch::jet`]), procedural ones
//! included, which no kind's closed form bounds.
//!
//! **The bound.** Over a box `B` of `s`'s with middle `m`, take any map `phi` from `B` into
//! `g`'s parameters: every `s(u)` lies within `|D(u)|` of the point `g(phi(u))` of `g`,
//! `D(u) = s(u) - g(phi(u))`, so within it of `g`. With `phi` affine, `phi(u) = w + A (u - m)`
//! (`w` near the foot of `s(m)` on `g`, `A` the least-squares fit of `g`'s partials at `w` to
//! `s`'s at `m`), the mean value theorem along the segment from `m` gives
//! `|D(u)| <= |D(m)| + |D_u| h_u + |D_v| h_v` over the box, `h` its half widths and `D_u`,
//! `D_v` enclosed by `s`'s partials over `B` less `g`'s over the box `phi(B)` times `A`'s
//! columns. Taylor's theorem to second order gives
//! `|D(m)| + |D_u(m)| h_u + |D_v(m)| h_v + (|D_uu| h_u^2 + 2 |D_uv| h_u h_v + |D_vv| h_v^2) / 2`,
//! the second partials over the box ([`Patch::jet`]); the smaller of the two is the box's.
//! A map that is no foot loosens the bound but never breaks it, so `w` and `A` are plain
//! floating point; every enclosure is in intervals.
//!
//! **The pieces.** The partials' widths shrink with the box, so the bound tends to `|D(m)|`;
//! a box whose bound is over the aim is halved across the side that adds more to it, each half
//! with its own map (one Gauss-Newton step of `w` from the parent's map), up to
//! [`MAX_PIECES`]. Where `g` is procedural the image box must lie in its domain (a point
//! past it is no point of `g`'s); an analytic kind's formula holds everywhere.
//!
//! **Nets** (row PF6815, [`SheetCover`]). A box of a net `s` over one of its knots is cut at
//! the knot, so one span's formula holds over each side. The image box is moved into a net
//! `g`'s domain; one wider than the domain is cut. An image inside one span of `g`'s is read
//! as above. Over knots the mean value bound alone holds: along the mapped segment `g` is
//! continuous and piecewise smooth, so `D` changes by the sum of its pieces' changes, each
//! within the hull of the spans' partials ([`Patch::jet1_over_pieces`], both one-sided
//! derivatives at a knot). A net is one piece: its construction refuses a knot repeated past
//! the degree.

use crate::Surface;
use crate::patch::{Jet1, Patch};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;

/// The most boxes the piece is cut into: past it the largest bound found is returned as it
/// stands.
const MAX_PIECES: usize = 256;

/// The most reads one piece of a net's cover may take ([`SheetCover`]): its boxes, those cut
/// at a knot, each span of the other net's past an image's first, and the tightening's.
const MAX_NET_READS: usize = SheetCover::MAX_READS as usize;

/// The most of those [`SheetCover::tighten`] may take.
const MAX_TIGHTENING: usize = 256;

/// The most Gauss-Newton steps a map's point takes on a net.
const NET_STEPS: usize = 8;

/// The largest distance from any point of `s` over `uv` to the surface `g`, enclosed from
/// above (the module's bound), where it is proved at most `aim`: the box cut until every
/// piece's bound is, within [`MAX_PIECES`] reads. `holds` tells of a box (a point's for the
/// point) whether the piece's trim proves it holds no point of the piece (`Some(false)`) or
/// only points of it (`Some(true)`); `None` where it may hold both. A box holding none is
/// passed over: the piece's own points are bounded, not its uv box's. `near` is a point of `g`'s parameters near the foot of `uv`'s middle on `g`
/// (the caller's foot; any point gives a bound, a far one a loose one). `None` where it is
/// not so proved (a middle in the piece stands past `aim` from its map's point, or the
/// reads ran out), where a surface is NURBS, a jet is not finite, the least-squares fit is singular,
/// or an image box is wider than a procedural `g`'s domain.
// perf: up to `MAX_PIECES` pairs of second-order jets over boxes and three point jets each; asked only
// where no kind's closed form bounds the pair.
#[must_use]
pub fn sheet_reach(
    s: &Surface,
    uv: Extent2d,
    g: &Surface,
    near: Point2,
    aim: f64,
    mut holds: impl FnMut(&Extent2d) -> Option<bool>,
) -> Option<f64> {
    if matches!(s, Surface::Nurbs(_)) || matches!(g, Surface::Nurbs(_)) {
        return None;
    }
    // Procedural and analytic pairs charge nothing, as before nets were read (their one jet
    // each way is no span walk).
    let mut free = Budget::unlimited();
    let mut todo = vec![(uv, near)];
    let mut worst: f64 = 0.0;
    let mut read = 0;
    while let Some((b, w)) = todo.pop() {
        if holds(&b) == Some(false) {
            continue;
        }
        read += 1;
        let piece = Piece::read(s, b, g, w, &mut free).ok()??;
        // A middle of the piece's past the aim from its map's point (its foot to a
        // Gauss-Newton step): the piece stands past the aim there, and no cut proves it
        // within.
        let at_middle = Extent2d::from_corners(b.mid(), b.mid());
        if piece.middle > aim && at_middle.is_some_and(|c| holds(&c) == Some(true)) {
            return None;
        }
        if piece.bound <= aim {
            worst = worst.max(piece.bound);
            continue;
        }
        if read + todo.len() >= MAX_PIECES {
            return None;
        }
        let (lo, hi) = piece.halves(b)?;
        for h in [lo, hi] {
            let m = h.mid();
            let w = piece.step(s, g, m, &mut free).ok()??;
            todo.push((h, w));
        }
    }
    Some(worst)
}

/// Why a cover stopped before an answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CoverError {
    /// The operation's budget ran out.
    Exhausted(Exhausted),
    /// The operation was cancelled.
    Stopped(Stopped),
}

impl From<Exhausted> for CoverError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for CoverError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

/// A complete certified cover of one trimmed piece of a net `s` against a net `g`: boxes
/// that hold every point of the piece, each with its proved distance from `g` (the module's
/// bound), all at most the aim it was asked for. [`SheetCover::bound`] is the largest.
///
/// Its reads (boxes, cuts at knots, spans, trim queries, Newton steps) are each charged to the
/// operation's budget; its own cap is [`MAX_NET_READS`].
#[derive(Debug)]
pub struct SheetCover<'s> {
    s: &'s Surface,
    g: &'s Surface,
    boxes: Vec<(Extent2d, Piece)>,
    reads: usize,
}

/// What one box of a cover came to.
enum Took {
    /// No point of the piece lies in it.
    Empty,
    /// It was read.
    Read(Piece),
    /// It lies over a knot of its own surface: the two sides, with the map's point for each.
    Cut([(Extent2d, Point2); 2]),
}

impl<'s> SheetCover<'s> {
    /// The most reads one cover may take ([`MAX_NET_READS`]): a caller that knows a piece asks
    /// for more need not begin.
    pub const MAX_READS: u16 = 4096;

    /// The cover of the piece of `s` in `uv`, every box proved at most `aim` from the piece of
    /// `g` that `kept` tells of (not from `g` alone: past that piece's rim, in a hole of it or
    /// on another fold, the net is no wall). `holds` tells of a box as [`sheet_reach`]'s does,
    /// `kept` the same of a box of `g`'s parameters and the partner's piece; only a box
    /// proved inside the partner is evidence, one that may meet its rim is charged the way
    /// back inside ([`Piece::placed`]) or cut. `near` is a point of `g`'s parameters near the
    /// foot of `uv`'s middle. `None` where it is not so proved.
    ///
    /// # Errors
    ///
    /// The budget's end and the operation's stop.
    #[expect(
        clippy::too_many_arguments,
        reason = "the piece, its partner and the run"
    )]
    pub fn prove(
        s: &'s Surface,
        (uv, near): (Extent2d, Point2),
        g: &'s Surface,
        aim: f64,
        holds: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        kept: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, CoverError> {
        let mut cover = Self {
            s,
            g,
            boxes: Vec::new(),
            reads: 0,
        };
        let mut todo = vec![(uv, near)];
        while let Some((b, w)) = todo.pop() {
            stop.check()?;
            let piece = match cover.take(b, w, holds, budget)? {
                None => return Ok(None),
                Some(Took::Empty) => continue,
                Some(Took::Cut(sides)) => {
                    todo.extend(sides);
                    continue;
                }
                Some(Took::Read(piece)) => piece,
            };
            if piece.bound <= aim {
                if let Some(piece) = piece.placed(aim, kept, budget)? {
                    cover.boxes.push((b, piece));
                    continue;
                }
                // A box wholly of the piece whose image is wholly off the partner: the map
                // follows a part of the net that is no wall, and so would its halves'.
                if holds(&b) == Some(true) && kept(&piece.image) == Some(false) {
                    return Ok(None);
                }
            }
            if cover.reads + todo.len() >= MAX_NET_READS {
                return Ok(None);
            }
            let Some((lo, hi)) = piece.halves(b) else {
                return Ok(None);
            };
            for h in [lo, hi] {
                let Some(w) = piece.step(s, g, h.mid(), budget)? else {
                    return Ok(None);
                };
                todo.push((h, w));
            }
        }
        Ok((!cover.boxes.is_empty()).then_some(cover))
    }

    /// The largest distance from any point of the piece to `g`, enclosed from above.
    #[must_use]
    pub fn bound(&self) -> f64 {
        self.boxes.iter().fold(0.0, |m, (_, p)| m.max(p.bound))
    }

    /// Cuts the boxes of the largest bounds further while the cover's bound is over twice the
    /// largest distance read at a box's middle (never under `floor`): a heuristic for when to
    /// stop, not a bound. A box goes only when all that replaces it is read and placed on the
    /// partner's piece with no larger a bound, so the cover is complete and
    /// [`SheetCover::bound`] proved at every step. At most [`MAX_TIGHTENING`] reads, within
    /// the cover's cap.
    ///
    /// # Errors
    ///
    /// The budget's end and the operation's stop.
    // perf: up to `MAX_TIGHTENING` more reads on a pair already proved one place, for the
    // accuracy its kept edges record (5e-6 for a film of 1e-8 without it).
    pub fn tighten(
        &mut self,
        floor: f64,
        holds: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        kept: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), CoverError> {
        let end = (self.reads + MAX_TIGHTENING).min(MAX_NET_READS);
        while self.reads < end {
            stop.check()?;
            let middles = self.boxes.iter().fold(0.0_f64, |m, (_, p)| m.max(p.middle));
            let Some((at, (b, piece))) = self
                .boxes
                .iter()
                .enumerate()
                .max_by(|(_, (_, x)), (_, (_, y))| x.bound.total_cmp(&y.bound))
            else {
                return Ok(());
            };
            if piece.bound <= (2.0 * middles).max(floor) {
                return Ok(());
            }
            let (parent, piece) = (piece.bound, piece.clone());
            let Some((lo, hi)) = piece.halves(*b) else {
                return Ok(());
            };
            let mut halves = Vec::with_capacity(2);
            for h in [lo, hi] {
                let Some(w) = piece.step(self.s, self.g, h.mid(), budget)? else {
                    return Ok(());
                };
                match self.take(h, w, holds, budget)? {
                    Some(Took::Empty) => {}
                    Some(Took::Read(p)) if p.bound <= parent => {
                        let Some(p) = p.placed(parent, kept, budget)? else {
                            return Ok(());
                        };
                        halves.push((h, p));
                    }
                    _ => return Ok(()),
                }
            }
            self.boxes.swap_remove(at);
            self.boxes.extend(halves);
        }
        Ok(())
    }

    /// One box asked of the trim, then cut at its own knot or read. `None` where its read
    /// has no answer (a singular fit, a value not finite).
    fn take(
        &mut self,
        b: Extent2d,
        w: Point2,
        holds: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        budget: &mut Budget,
    ) -> Result<Option<Took>, CoverError> {
        budget.charge(2)?;
        self.reads += 1;
        if holds(&b) == Some(false) {
            return Ok(Some(Took::Empty));
        }
        if let Some((axis, k)) = knot_in(self.s, b) {
            let (lo, hi) = (b.min(), b.max());
            let sides = match axis {
                ParamAxis::U => [(lo.x, lo.y, k, hi.y), (k, lo.y, hi.x, hi.y)],
                ParamAxis::V => [(lo.x, lo.y, hi.x, k), (lo.x, k, hi.x, hi.y)],
            }
            .map(|(a, b, c, d)| Extent2d::from_bounds(a, b, c, d));
            let [Some(x), Some(y)] = sides else {
                return Ok(None);
            };
            let mut at = [w; 2];
            for (to, h) in at.iter_mut().zip([x, y]) {
                let Some(v) = foot_from(self.s, self.g, h.mid(), w, NET_STEPS, budget)? else {
                    return Ok(None);
                };
                *to = v;
            }
            return Ok(Some(Took::Cut([(x, at[0]), (y, at[1])])));
        }
        let Some(piece) = Piece::read(self.s, b, self.g, w, budget)? else {
            return Ok(None);
        };
        self.reads += piece.spans.saturating_sub(1);
        Ok(Some(Took::Read(piece)))
    }
}

/// The knot of the net `s` strictly inside `b` nearest its middle, `u`'s first; `None` for
/// another kind or a box inside one span.
fn knot_in(s: &Surface, b: Extent2d) -> Option<(ParamAxis, f64)> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    let near = |axis: ParamAxis, lo: f64, hi: f64| {
        let (kv, mid) = (n.knot_vector(axis), 0.5 * (lo + hi));
        let up = kv.breakpoints_from(mid).next();
        let down = kv.breakpoints_down_from(mid).next();
        [up, down]
            .into_iter()
            .flatten()
            .map(|(k, _)| k)
            .filter(|&k| lo < k && k < hi)
            .min_by(|x, y| (x - mid).abs().total_cmp(&(y - mid).abs()))
            .map(|k| (axis, k))
    };
    near(ParamAxis::U, b.x_min(), b.x_max()).or_else(|| near(ParamAxis::V, b.y_min(), b.y_max()))
}

/// How many spans of the net `g` the box `u x v` meets inside (1 for another kind).
fn spans_met(g: &Surface, u: Ivl, v: Ivl) -> usize {
    let Surface::Nurbs(n) = g else {
        return 1;
    };
    let along = |axis: ParamAxis, x: Ivl| {
        n.knot_vector(axis)
            .breakpoints_from(x.lo)
            .take_while(|&(k, _)| k < x.hi)
            .filter(|&(k, _)| x.lo < k)
            .count()
            + 1
    };
    along(ParamAxis::U, u) * along(ParamAxis::V, v)
}

/// The spans' sides a step from `w` on `g` may leave by: above only, and below too along a
/// direction where `w` is on a knot of a net's (a crease is a foot from one side of it and a
/// slope from the other).
fn sides_at(g: &Surface, w: Point2) -> Vec<[Approach; 2]> {
    let on = |axis: ParamAxis, x: f64| match g {
        Surface::Nurbs(n) => n.knot_vector(axis).multiplicity(x) > 0,
        _ => false,
    };
    let along = |on: bool| if on { &BOTH[..] } else { &BOTH[..1] };
    let (us, vs) = (along(on(ParamAxis::U, w.x)), along(on(ParamAxis::V, w.y)));
    us.iter()
        .flat_map(|&u| vs.iter().map(move |&v| [u, v]))
        .collect()
}

/// The two sides of a knot.
const BOTH: [Approach; 2] = [Approach::Above, Approach::Below];

/// The foot of `s(m)` on `g` by up to `steps` Gauss-Newton steps from `w`, kept in a net `g`'s
/// domain. Plain floating point (any point of `g`'s gives a bound). `None` where a fit is
/// singular or not finite.
fn foot_from(
    s: &Surface,
    g: &Surface,
    m: Point2,
    w: Point2,
    steps: usize,
    budget: &mut Budget,
) -> Result<Option<Point2>, Exhausted> {
    let keep = |q: Point2| match g {
        Surface::Nurbs(n) => n.domain().clamp_point(q),
        _ => q,
    };
    let p = s.point(m);
    let mut w = keep(w);
    for _ in 0..steps {
        let sides = sides_at(g, w);
        budget.charge(sides.len() as u64)?;
        let from = |side: [Approach; 2]| {
            let at = |x: f64| Ivl::from(x);
            let gw = Patch::at_from(g, w, side)?.jet1(at(w.x), at(w.y))?;
            let r = [p.x - gw.p.x.mid(), p.y - gw.p.y.mid(), p.z - gw.p.z.mid()];
            let [[x, y]] = least_squares(&gw, [r])?;
            let next = keep(Point2::new(w.x + x, w.y + y));
            (next.x.is_finite() && next.y.is_finite()).then_some(next)
        };
        // On a knot, the side whose step comes nearest.
        let far = |q: &Point2| g.point(*q).distance(p);
        let next = if let [one] = sides.as_slice() {
            from(*one)
        } else {
            let steps = sides.iter().filter_map(|&side| from(side));
            steps.min_by(|a, b| far(a).total_cmp(&far(b)))
        };
        let Some(next) = next else {
            return Ok(None);
        };
        if next == w {
            break;
        }
        w = next;
    }
    Ok(Some(w))
}

/// One box's read: its map's `w` and `A` (`a[i][j]`: the `i`th parameter of `g`'s along the
/// `j`th of `s`'s), its bound, and what each side adds to it.
#[derive(Debug, Clone)]
struct Piece {
    w: Point2,
    a: [[f64; 2]; 2],
    m: Point2,
    /// `|D(m)|`, rounded up.
    middle: f64,
    bound: f64,
    adds: [f64; 2],
    /// The box of `g`'s parameters the map takes the box into.
    image: Extent2d,
    /// How many spans of a net `g` that meets.
    spans: usize,
    /// The largest lengths of `g`'s first partials over the image.
    speeds: [f64; 2],
}

impl Piece {
    /// `b` read with the map's point near `w`: the outer error is `budget`'s end (spans and
    /// steps are charged to it), the inner `None` a read without an answer.
    fn read(
        s: &Surface,
        b: Extent2d,
        g: &Surface,
        w: Point2,
        budget: &mut Budget,
    ) -> Result<Option<Self>, Exhausted> {
        let Some(map) = Map::of(s, b, g, w) else {
            return Ok(None);
        };
        let spans = spans_met(g, map.image[0], map.image[1]);
        if map.narrow && spans > 1 {
            budget.charge(1)?;
            let [iu, iv] = map.image;
            let over = Patch::jet1_over_pieces(g, iu, iv, budget)?;
            return Ok(over.and_then(|gb| Self::over_knots(s, map, &gb, spans)));
        }
        if !map.narrow {
            return Ok(map.unread(spans));
        }
        Ok(Self::in_one_span(s, g, map))
    }

    /// The mean value bound alone, `gb` the hull of `g`'s partials over the spans the image
    /// meets (the module's note on nets).
    fn over_knots(s: &Surface, map: Map, gb: &Jet1, spans: usize) -> Option<Self> {
        let Map { m, h: [hu, hv], .. } = map;
        let sb = Patch::at(s, m)?.jet1(around(m.x, hu), around(m.y, hv))?;
        let (du, dv) = map.first((sb.su, sb.sv), (gb.su, gb.sv));
        let adds = [up_mul(length(du), hu), up_mul(length(dv), hv)];
        let middle = map.middle();
        let speeds = [length(gb.su), length(gb.sv)];
        map.done(
            middle,
            up_sum(&[middle, adds[0], adds[1]]),
            adds,
            (spans, speeds),
        )
    }

    /// The mean value and the second-order bounds, the smaller.
    fn in_one_span(s: &Surface, g: &Surface, map: Map) -> Option<Self> {
        let Map {
            m,
            w,
            a,
            h: [hu, hv],
            image: [iu, iv],
            ..
        } = map;
        let (sm, gw) = (map.sm, map.gw);
        let wide = around;
        let sb = Patch::at(s, m)?.jet(wide(m.x, hu), wide(m.y, hv))?;
        let gb = Patch::at(g, w)?.jet(iu, iv)?;
        let [[a00, a01], [a10, a11]] = a.map(|r| r.map(Ivl::from));
        let middle = map.middle();
        // The mean value theorem: the first partials over the box.
        let (du, dv) = map.first((sb.su, sb.sv), (gb.su, gb.sv));
        let mean = up_sum(&[middle, up_mul(length(du), hu), up_mul(length(dv), hv)]);
        // Taylor's to second order: the first partials at the middle, the second over the
        // box (`D_ij = s_ij - sum g_kl A_ki A_lj`), half `h^T |D''| h`. Its terms go as the
        // box's square and cube where the mean value's go as its size, so a wide box of two
        // close surfaces closes in fewer cuts.
        let (dum, dvm) = map.first((sm.su, sm.sv), (gw.su, gw.sv));
        let second = |own: Vec3<Ivl>, (x0, x1): (Ivl, Ivl), (y0, y1): (Ivl, Ivl)| {
            let k =
                |uu: Ivl, uv: Ivl, vv: Ivl| uu * x0 * y0 + uv * (x0 * y1 + x1 * y0) + vv * x1 * y1;
            Vec3::new(
                own.x - k(gb.suu.x, gb.suv.x, gb.svv.x),
                own.y - k(gb.suu.y, gb.suv.y, gb.svv.y),
                own.z - k(gb.suu.z, gb.suv.z, gb.svv.z),
            )
        };
        let (cu, cv) = ((a00, a10), (a01, a11));
        let (duu, duv, dvv) = (
            second(sb.suu, cu, cu),
            second(sb.suv, cu, cv),
            second(sb.svv, cv, cv),
        );
        let taylor = up_sum(&[
            middle,
            up_mul(length(dum), hu),
            up_mul(length(dvm), hv),
            up_mul(0.5 * length(duu), up_mul(hu, hu)),
            up_mul(length(duv), up_mul(hu, hv)),
            up_mul(0.5 * length(dvv), up_mul(hv, hv)),
        ]);
        let bound = mean.min(taylor);
        // What each direction adds to the bound beyond the middle's (the mixed term shared):
        // the box is cut across the one that adds more.
        let mixed = 0.5 * length(duv) * hu * hv;
        let adds = [
            (length(du) * hu).min(length(dum) * hu + 0.5 * length(duu) * hu * hu + mixed),
            (length(dv) * hv).min(length(dvm) * hv + 0.5 * length(dvv) * hv * hv + mixed),
        ];
        map.done(middle, bound, adds, (1, [length(gb.su), length(gb.sv)]))
    }

    /// The piece with its bound held to the partner's own piece, at most `aim`: as it is
    /// where the whole image is `kept`. Else the image is narrowed to a box `J` that is: any
    /// point of the image moves into `J` along `u`, then `v`, both inside the image, by at most
    /// `J`'s margins times the net's largest partials there, and that length is added. The
    /// margins tried are a quarter of the bound (an image past the rim by its rounding) and all
    /// the aim leaves. `None` where neither holds.
    // perf: up to three trim queries per box, two of them for a box at the rim.
    fn placed(
        &self,
        aim: f64,
        kept: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        budget: &mut Budget,
    ) -> Result<Option<Self>, Exhausted> {
        budget.charge(1)?;
        if kept(&self.image) == Some(true) {
            return Ok(Some(self.clone()));
        }
        let left = aim - self.bound;
        for d in [(0.25 * self.bound).min(0.5 * left), 0.999 * left] {
            let Some((inner, charge)) = self.narrowed(d) else {
                continue;
            };
            budget.charge(1)?;
            let bound = up_sum(&[self.bound, charge]);
            if bound <= aim && kept(&inner) == Some(true) {
                return Ok(Some(Self {
                    bound,
                    ..self.clone()
                }));
            }
        }
        Ok(None)
    }

    /// The image narrowed all round by up to `d` in space (half along each parameter), and
    /// the most a point of the image moves to reach it, rounded up.
    fn narrowed(&self, d: f64) -> Option<(Extent2d, f64)> {
        let side = |lo: f64, hi: f64, speed: f64| {
            let by = 0.5 * d / speed;
            let mid = 0.5 * (lo + hi);
            let (a, b) = ((lo + by).min(mid), (hi - by).max(mid));
            let moved = (Ivl::from(a) - Ivl::from(lo))
                .hi
                .max((Ivl::from(hi) - Ivl::from(b)).hi);
            (a, b, up_mul(moved.max(0.0), speed))
        };
        let i = self.image;
        let (a, b, du) = side(i.x_min(), i.x_max(), self.speeds[0]);
        let (c, e, dv) = side(i.y_min(), i.y_max(), self.speeds[1]);
        let charge = up_sum(&[du, dv]);
        (d > 0.0 && charge.is_finite()).then_some(())?;
        Some((Extent2d::from_bounds(a, c, b, e)?, charge))
    }

    /// The box halved across the side that adds more to its bound.
    fn halves(&self, b: Extent2d) -> Option<(Extent2d, Extent2d)> {
        let (lo, hi) = (b.min(), b.max());
        let m = self.m;
        if self.adds[0] >= self.adds[1] {
            Some((
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ))
        } else {
            Some((
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ))
        }
    }

    /// The map's `w` for a box about `m`: this one's affine image, then `s(m)`'s foot on `g`
    /// from it, by one Gauss-Newton step ([`NET_STEPS`] on a net). Plain floating point (any
    /// `w` gives a bound).
    fn step(
        &self,
        s: &Surface,
        g: &Surface,
        m: Point2,
        budget: &mut Budget,
    ) -> Result<Option<Point2>, Exhausted> {
        let (du, dv) = (m.x - self.m.x, m.y - self.m.y);
        let w = Point2::new(
            self.w.x + self.a[0][0] * du + self.a[0][1] * dv,
            self.w.y + self.a[1][0] * du + self.a[1][1] * dv,
        );
        let steps = if matches!(g, Surface::Nurbs(_)) {
            NET_STEPS
        } else {
            1
        };
        foot_from(s, g, m, w, steps, budget)
    }
}

/// One box's map `phi(u) = w + A (u - m)` into `g`'s parameters, and what it was fitted from.
struct Map {
    m: Point2,
    /// The box's half widths about `m`, rounded up.
    h: [f64; 2],
    w: Point2,
    a: [[f64; 2]; 2],
    sm: Jet1,
    gw: Jet1,
    /// An enclosure of the image of the box.
    image: [Ivl; 2],
    /// Whether the image lies in `g`'s domain (else it is wider than a net's: the box is cut).
    narrow: bool,
}

impl Map {
    fn of(s: &Surface, b: Extent2d, g: &Surface, w: Point2) -> Option<Self> {
        let m = b.mid();
        let at = |x: f64| Ivl::from(x);
        let sm = Patch::at(s, m)?.jet1(at(m.x), at(m.y))?;
        let gw = Patch::at(g, w)?.jet1(at(w.x), at(w.y))?;
        let a = fit(&gw, &sm)?;
        let half_of = |lo: f64, hi: f64, m: f64| (at(hi) - at(m)).hi.max((at(m) - at(lo)).hi);
        let h = [
            half_of(b.x_min(), b.x_max(), m.x),
            half_of(b.y_min(), b.y_max(), m.y),
        ];
        // The image box `w + A (B - m)`, each row's half width the magnitudes' sum.
        let half = a.map(|[x, y]| up_sum(&[up_mul(x.abs(), h[0]), up_mul(y.abs(), h[1])]));
        // The image box kept in the domain of a procedural `g` or a net: `w` moved in by what
        // the box passes an end by (any `w` gives a bound; a point past the domain is no
        // point of `g`'s, so a piece standing past it is read as far as it is from the edge).
        let domain = match g {
            Surface::Procedural(p) => Some(p.domain()),
            Surface::Nurbs(n) => {
                let d = n.domain();
                Some(UvDomain::new(
                    ParamDomain::Bounded(d.x_interval()),
                    ParamDomain::Bounded(d.y_interval()),
                ))
            }
            _ => None,
        };
        let moved = match domain {
            Some(d) => inside(d.u, w.x, half[0]).zip(inside(d.v, w.y, half[1])),
            None => Some((w.x, w.y)),
        };
        let narrow = moved.is_some();
        // A procedural image wider than the domain has no answer; a net's is cut.
        if !narrow && !matches!(g, Surface::Nurbs(_)) {
            return None;
        }
        let to = moved.map_or(w, |(x, y)| Point2::new(x, y));
        let gw = if to == w {
            gw
        } else {
            Patch::at(g, to)?.jet1(at(to.x), at(to.y))?
        };
        Some(Self {
            m,
            h,
            w: to,
            a,
            sm,
            gw,
            image: [around(to.x, half[0]), around(to.y, half[1])],
            narrow,
        })
    }

    /// `|D(m)|`, rounded up.
    fn middle(&self) -> f64 {
        let (p, q) = (self.sm.p, self.gw.p);
        length(Vec3::new(p.x - q.x, p.y - q.y, p.z - q.z))
    }

    /// `D`'s first partials: `s`'s less `g`'s through `A`'s columns.
    fn first(
        &self,
        (su, sv): (Vec3<Ivl>, Vec3<Ivl>),
        (gu, gv): (Vec3<Ivl>, Vec3<Ivl>),
    ) -> (Vec3<Ivl>, Vec3<Ivl>) {
        let [[a00, a01], [a10, a11]] = self.a.map(|r| r.map(Ivl::from));
        let d = |own: Vec3<Ivl>, x: Ivl, y: Ivl| {
            Vec3::new(
                own.x - (gu.x * x + gv.x * y),
                own.y - (gu.y * x + gv.y * y),
                own.z - (gu.z * x + gv.z * y),
            )
        };
        (d(su, a00, a10), d(sv, a01, a11))
    }

    /// The piece read, `None` for a bound that is not finite.
    fn done(
        self,
        middle: f64,
        bound: f64,
        adds: [f64; 2],
        (spans, speeds): (usize, [f64; 2]),
    ) -> Option<Piece> {
        let piece = self.unread(spans)?;
        bound.is_finite().then_some(Piece {
            middle,
            bound,
            adds,
            speeds,
            ..piece
        })
    }

    /// The box with no bound, to be cut across what makes its image widest for its domain.
    fn unread(self, spans: usize) -> Option<Piece> {
        let [iu, iv] = self.image;
        let [hu, hv] = self.h;
        Some(Piece {
            middle: self.middle(),
            bound: f64::INFINITY,
            adds: [length(self.sm.su) * hu, length(self.sm.sv) * hv],
            image: Extent2d::from_bounds(iu.lo, iv.lo, iu.hi, iv.hi)?,
            spans,
            speeds: [f64::INFINITY; 2],
            w: self.w,
            a: self.a,
            m: self.m,
        })
    }
}

/// The middle `c` of a range `h` either side moved into the domain `d`'s range (a period's
/// for a periodic one) with a margin for the box's rounding; `None` where the range is wider
/// than the domain's.
fn inside(d: ParamDomain, c: f64, h: f64) -> Option<f64> {
    let (lo, hi) = match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
        ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
        ParamDomain::Unbounded => return Some(c),
    };
    let size = |x: f64| if x.is_finite() { x.abs() } else { 0.0 };
    let margin = h + 8.0 * f64::EPSILON * (size(lo) + size(hi) + c.abs() + h);
    if 2.0 * margin >= hi - lo {
        return None;
    }
    Some(c.clamp(lo + margin, hi - margin))
}

/// The interval of half width `h` about `c`, rounded outward.
fn around(c: f64, h: f64) -> Ivl {
    Ivl::from(c) + Ivl::new(-h, h)
}

/// `A`: `g`'s partials at `w` fitted to `s`'s at `m` by least squares.
fn fit(g: &Jet1, s: &Jet1) -> Option<[[f64; 2]; 2]> {
    let mid = |v: Vec3<Ivl>| [v.x.mid(), v.y.mid(), v.z.mid()];
    let [cu, cv] = least_squares(g, [mid(s.su), mid(s.sv)])?;
    Some([[cu[0], cv[0]], [cu[1], cv[1]]])
}

/// For each right-hand side `r`, the `x` least `|G x - r|`, `G` the 3 by 2 of `g`'s partials'
/// middles. `None` where `G^T G` is singular.
fn least_squares<const N: usize>(g: &Jet1, rs: [[f64; 3]; N]) -> Option<[[f64; 2]; N]> {
    let mid = |v: Vec3<Ivl>| [v.x.mid(), v.y.mid(), v.z.mid()];
    let (gu, gv) = (mid(g.su), mid(g.sv));
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (uu, uv, vv) = (dot(gu, gu), dot(gu, gv), dot(gv, gv));
    let det = uu * vv - uv * uv;
    if !(det.is_finite() && det > f64::EPSILON * uu * vv) {
        return None;
    }
    Some(rs.map(|r| {
        let (bu, bv) = (dot(gu, r), dot(gv, r));
        [(vv * bu - uv * bv) / det, (uu * bv - uv * bu) / det]
    }))
}

/// The largest length of a vector of the enclosure, rounded up.
fn length(v: Vec3<Ivl>) -> f64 {
    let sq = |x: Ivl| {
        let m = Ivl::from(x.mag());
        m * m
    };
    (sq(v.x) + sq(v.y) + sq(v.z)).sqrt().hi
}

/// `a b` for non-negative `a`, `b`, rounded up.
fn up_mul(a: f64, b: f64) -> f64 {
    (Ivl::from(a) * Ivl::from(b)).hi
}

/// The sum of non-negative terms, rounded up.
fn up_sum(xs: &[f64]) -> f64 {
    xs.iter().fold(Ivl::from(0.0), |s, &x| s + Ivl::from(x)).hi
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Plane};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    fn frame(o: Point3, z: Vec3<f64>, x: Vec3<f64>) -> Frame {
        Frame::new(o, z, x).unwrap()
    }

    fn cylinder(r: f64) -> Surface {
        let f = frame(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Two coaxial cylinders `1e-6` apart in radius: the bound closes on the gap, and no
    /// aim under it is met.
    #[test]
    fn coaxial_cylinders_bound_their_radii_gap() {
        let (s, g) = (cylinder(1.0), cylinder(1.0 + 1e-6));
        let uv = Extent2d::from_bounds(0.1, 0.0, 0.15, 2.0).unwrap();
        let r = sheet_reach(&s, uv, &g, uv.mid(), 1.5e-6, |_| None).unwrap();
        assert!((1e-6..1.5e-6).contains(&r), "{r}");
        assert!(sheet_reach(&s, uv, &g, uv.mid(), 0.9e-6, |_| None).is_none());
    }

    /// A cylinder's strip against the plane tangent to it along its middle ruling: the
    /// bound holds the farthest point (read at 101 stations) and stays within half again of
    /// it; a box the trim proves empty is passed over.
    #[test]
    fn a_strip_against_its_tangent_plane_holds_the_sagitta() {
        let s = cylinder(2.0);
        // The plane x = 2, tangent along u = 0.
        let g = Surface::Plane(Plane::new(frame(
            Point3::new(2.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )));
        let t = 1e-3;
        let uv = Extent2d::from_bounds(-t, 0.0, t, 1.0).unwrap();
        let far = (0..=100)
            .map(|i| {
                let u = -t + 2.0 * t * f64::from(i) / 100.0;
                (s.point(Point2::new(u, 0.5)).x - 2.0).abs()
            })
            .fold(0.0, f64::max);
        let r = sheet_reach(&s, uv, &g, Point2::new(0.0, 0.5), 1.5 * far, |_| None).unwrap();
        assert!(r >= far && r <= 1.5 * far, "{r} {far}");
        // Only the half u < 0 holds the piece: its far side is the same by symmetry, and a
        // box the trim proves outside is never read.
        let half = sheet_reach(&s, uv, &g, Point2::new(0.0, 0.5), 1.5 * far, |b| {
            (b.min().x >= 0.0).then_some(false)
        })
        .unwrap();
        assert!(half >= far && half <= r, "{half} {r}");
    }

    /// The ruled net over `y` in `[0, 1]` through the profile `(x, z)`, straight between its
    /// points, `x` its parameter.
    fn ribbon(profile: &[(f64, f64)]) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let xs = profile.iter().map(|p| p.0);
        let (first, last) = (profile[0].0, profile[profile.len() - 1].0);
        let ku = std::iter::once(first).chain(xs).chain([last]).collect();
        let points = profile
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let net = Net::new(profile.len(), 2, points).unwrap();
        let ku = KnotVector::new(1, ku).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(ku, kv, net, None).unwrap(),
        ))
    }

    /// The whole of `s` against `g` at `aim`, no trim, the partner as `kept` tells.
    fn cover<'s>(
        s: &'s Surface,
        g: &'s Surface,
        aim: f64,
        kept: &mut dyn FnMut(&Extent2d) -> Option<bool>,
        budget: &mut Budget,
    ) -> Result<Option<SheetCover<'s>>, CoverError> {
        let Surface::Nurbs(n) = s else {
            panic!("a net")
        };
        let uv = n.domain();
        SheetCover::prove(
            s,
            (uv, uv.mid()),
            g,
            aim,
            &mut |_| Some(true),
            kept,
            budget,
            &Stop::new(),
        )
    }

    fn whole<'s>(s: &'s Surface, g: &'s Surface, aim: f64) -> Option<SheetCover<'s>> {
        cover(s, g, aim, &mut |_| Some(true), &mut Budget::unlimited()).unwrap()
    }

    /// Two flat nets a film apart, by the origin and 2000 from it: proved for a film just
    /// under the aim, not for one just over.
    #[test]
    fn two_nets_are_proved_up_to_the_aim_and_not_past_it() {
        for x in [0.0, 2000.0] {
            let flat = |z: f64| ribbon(&[(x, z), (x + 1.0, z)]);
            let (s, under, over) = (flat(0.0), flat(9.9e-6), flat(1.01e-5));
            for (a, b) in [(&s, &under), (&under, &s)] {
                let r = whole(a, b, 1e-5).unwrap().bound();
                assert!((9.899_999e-6..=1e-5).contains(&r), "{r} at {x}");
            }
            assert!(whole(&s, &over, 1e-5).is_none());
            assert!(whole(&over, &s, 1e-5).is_none());
        }
    }

    /// One creased wall as two nets with their other knots apart: proved both ways across
    /// the crease and across a knot of either.
    #[test]
    fn a_crease_and_each_nets_own_knots_are_crossed() {
        let a = ribbon(&[(0.0, 0.0), (0.2, 0.2), (0.5, 0.5), (1.0, 0.0)]);
        let b = ribbon(&[(0.0, 0.0), (0.5, 0.5), (0.7, 0.3), (1.0, 0.0)]);
        assert!(whole(&a, &b, 1e-9).unwrap().bound() <= 1e-9);
        assert!(whole(&b, &a, 1e-9).unwrap().bound() <= 1e-9);
    }

    /// A spike 1e-4 high on a base 1e-6 wide: every point of the floor is within 1e-5 of the
    /// spiked net, but not the spike's tip of the floor. Only the second direction sees it.
    #[test]
    fn a_narrow_spike_is_seen_from_its_own_side() {
        let floor = ribbon(&[(0.0, 0.0), (1.0, 0.0)]);
        let h = 5e-7;
        let spiked = ribbon(&[
            (0.0, 0.0),
            (0.5 - h, 0.0),
            (0.5, 1e-4),
            (0.5 + h, 0.0),
            (1.0, 0.0),
        ]);
        assert!(whole(&spiked, &floor, 1e-5).is_none());
    }

    /// A partner whose trim the image is proved to miss gives no foot, near as its net is.
    #[test]
    fn an_image_off_the_partners_piece_proves_nothing() {
        let (s, g) = (
            ribbon(&[(0.0, 0.0), (1.0, 0.0)]),
            ribbon(&[(0.0, 0.0), (1.0, 0.0)]),
        );
        let mut left = |image: &Extent2d| match (image.x_min() >= 0.5, image.x_max() < 0.5) {
            (true, _) => Some(false),
            (_, true) => Some(true),
            _ => None,
        };
        let r = cover(&s, &g, 1e-5, &mut left, &mut Budget::unlimited());
        assert!(r.unwrap().is_none());
    }

    /// A unit floor against its own copy kept only for `x >= at`: at a rim the image passes by
    /// 1e-6 the way back inside is charged, at one it passes by 1e-3 nothing is proved, however
    /// wide the box that may meet the rim.
    #[test]
    fn an_image_past_the_rim_is_charged_the_way_back_or_refused() {
        let (s, g) = (
            ribbon(&[(0.0, 0.0), (1.0, 0.0)]),
            ribbon(&[(0.0, 0.0), (1.0, 0.0)]),
        );
        let from = |at: f64| {
            move |image: &Extent2d| {
                if image.x_min() > at {
                    Some(true)
                } else if image.x_max() < at {
                    Some(false)
                } else {
                    None
                }
            }
        };
        let near = cover(&s, &g, 1e-5, &mut from(1e-6), &mut Budget::unlimited());
        let bound = near.unwrap().unwrap().bound();
        assert!((1e-6..=1e-5).contains(&bound), "{bound}");
        let far = cover(&s, &g, 1e-5, &mut from(1e-3), &mut Budget::unlimited());
        assert!(far.unwrap().is_none());
    }

    /// A strip that turns back over itself 1e-6 up, the partner its upper leaf alone: a floor
    /// under both is as near the lower leaf, which is no evidence for it, and the bound is that
    /// of the upper; started on the lower leaf the proof is withheld.
    #[test]
    fn a_fold_of_the_same_net_gives_no_nearer_foot() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let points = [[0.0, 0.0], [1.0, 0.0], [1.0, 1e-6], [0.0, 1e-6]]
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let fold = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap(),
        ));
        let floor = ribbon(&[(0.25, 0.0), (0.75, 0.0)]);
        let uv = Extent2d::from_bounds(0.25, 0.0, 0.75, 1.0).unwrap();
        let from = |near: f64| {
            SheetCover::prove(
                &floor,
                (uv, Point2::new(near, 0.5)),
                &fold,
                1e-5,
                &mut |_| Some(true),
                &mut |b| match (b.x_min() >= 2.0, b.x_max() <= 2.0) {
                    (true, _) => Some(true),
                    (_, true) => Some(false),
                    _ => None,
                },
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .map(|c| c.bound())
        };
        assert!(from(2.5).is_some_and(|b| (1e-6..1.01e-6).contains(&b)));
        assert_eq!(from(0.5), None);
    }

    /// The work is the operation's: its budget's end and its stop are errors, not refusals.
    #[test]
    fn a_spent_budget_and_a_stop_are_passed_on() {
        let (s, g) = (
            ribbon(&[(0.0, 0.0), (0.3, 0.0), (1.0, 0.0)]),
            ribbon(&[(0.0, 0.0), (1.0, 0.0)]),
        );
        let r = cover(&s, &g, 1e-5, &mut |_| Some(true), &mut Budget::new(5));
        assert!(matches!(r, Err(CoverError::Exhausted(_))), "{r:?}");
        let stop = Stop::new();
        stop.set();
        let r = SheetCover::prove(
            &s,
            (
                Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
                Point2::new(0.5, 0.5),
            ),
            &g,
            1e-5,
            &mut |_| None,
            &mut |_| Some(true),
            &mut Budget::unlimited(),
            &stop,
        );
        assert!(matches!(r, Err(CoverError::Stopped(_))), "{r:?}");
    }

    /// Two bent sheets 1e-8 apart, their bend unlike: the proof stops within the aim, and the
    /// tightening brings the bound down without passing under the farthest point read.
    #[test]
    fn tightening_keeps_a_proved_bound() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let arch = |up: f64| {
            let z = [0.0, 0.3 + up, 0.2 - up, 0.0];
            let points = (0..4)
                .flat_map(|i| {
                    let x = f64::from(i) / 3.0;
                    [0.0, 1.0].map(|y| [x, y, z[i as usize]])
                })
                .collect();
            let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap(),
            ))
        };
        let (s, g) = (arch(0.0), arch(1e-8));
        let mut c = whole(&s, &g, 1e-5).unwrap();
        let before = c.bound();
        c.tighten(
            1e-12,
            &mut |_| Some(true),
            &mut |_| Some(true),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // The largest height between them: `3 t (1 - t) (1 - 2 t) 1e-8`, at most
        // `1e-8 / (2 * 3^(1/2))` = 2.89e-9, less by the slope's cosine (over 0.7).
        assert!(c.bound() < 0.25 * before, "{} {before}", c.bound());
        assert!(c.bound() >= 0.7 * 2.88e-9, "{}", c.bound());
    }
}
