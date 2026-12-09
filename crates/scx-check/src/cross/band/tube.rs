// Written for solidcorex. Apache-2.0.
//! A band along a pcurve that is not a side of the face's box (row `PF1603`; the `band`
//! module doc, "Tubes").
//!
//! The band is a chain of uv boxes along the pcurve, one per piece of the edge's cut. Each
//! piece `k` has a cross direction `d` (uv), whose image at the piece's middle is the
//! surface's direction across the edge into the face, scaled to unit length. Its box is
//! the hull of the pcurve's enclosure over the piece moved `w d` into the face and `w d` out
//! of it: the outer half holds no face point (below), so it drops out of every ask. With `l(x) = x × d` and `g(t) = σ l(p(t))` for the use's sense `σ`:
//!
//! - **Every point of the box is `p(t) + s d`** for one `t` inside a range `T` of whole
//!   pieces about the piece: `σ (p' × d) > 0` over `T` and one piece past each end (so `g`
//!   is strictly increasing there), and `g` of the box lies strictly between `g` at `T`'s
//!   ends. Then `l(q) = l(p(t))` has one root `t` in `T` for each `q` of the box, and
//!   `q - p(t)` is along `d`: exactly, with no slack.
//! - **Every face point of the box has `s >= 0`.** The loops run counter-clockwise about the
//!   surface's natural normal, so the face lies left of `σ p'`, and `σ (p' × d) > 0` puts
//!   `d` on that side at every `t` of `T`. The segment from `p(t)` to `q` lies in the hull
//!   `H` of the box and the pcurve's enclosures over `T`, and keeps `l = l(q)`. No other
//!   piece of the face's boundary, as its tree (scx-brep `boundary`) reads it, meets it:
//!   every other use's pcurve piece, collapsed point and gap piece between consecutive uses,
//!   and the edge's own outside `T` and the pieces past its ends, is proved off `H`
//!   or off `l`'s range over the box (the own pieces past `T`'s ends have `g` outside it by
//!   the monotony). So a segment with `s < 0` meets the boundary only at `p(t)`, not at a
//!   vertex (`t` is inside `T`), and leaves on the side away from the face. The face's own
//!   point test must answer Outside at a point of the far half, or the piece is not banded.
//! - **Closed surfaces** (row `PF1541`, rig 23077's sphere patch beside its seam). On a
//!   surface closed in `u` or `v` the face's region is read with lifts by whole periods: in
//!   the plane of the parameters it is the union of the loops' region moved by every whole
//!   period, bounded by the moved boundary. So the claim above is made on that cover: every
//!   boundary piece, the edge's own pieces in `T` too, moved by each whole period that brings
//!   its box to meet `H`, must be proved off `H` or off `l`'s range as well. The moves are
//!   counted from the boxes, so the check is finite and exact (each moved box widened by the
//!   rounding of its move); where `H` spans a whole period the piece is not banded.
//! - **The proof's data**: the partial into the band, `J d`, enclosed over `H` (the mean
//!   value theorem along the segment); the edge parameters `T`; slack 0. The band module's
//!   Cramer and sided bounds then hold for the face points as they do for a side band.
//!
//! A piece whose box fails either claim is not banded. Pieces may drop only in a run at
//! each end of the edge (where another edge of the loop comes in at the vertex), each at
//! most the span of [`END_RUN`] of the cut's even pieces; otherwise the tube is not taken at
//! this cut. A dropped run is left to the asks, and its reach from the vertex (the image's
//! distance from the vertex's image where the first kept piece begins) sizes the corner ball
//! there, whose hole takes it out of the asks where the ball is proved (row `PF1653`,
//! `corner`). On a graded cut (the band module's `Cut`, row `PF1983`) the pieces at an end
//! are halved toward it; the face's other boundary pieces are cut so too at their ends,
//! which meet the edge's vertices, so a piece near the vertex is not held off by a whole
//! even piece of another edge there.
//!
//! **Narrow tubes** (row `PF2563`). The box's width is cut to [`WIDEST`] of the face's box,
//! and does not shrink as the pieces do. Where another edge of the face meets the pcurve at
//! a shallow angle near a vertex (rig `pt-127d6db7`'s plane beside a round's foot, its other
//! edge 40 degrees off in uv), the wide box runs into that edge's pieces over more than an end
//! run at every count, and where the pieces clear it, the partial across enclosed over the wide
//! `H` is too loose for the Cramer and sided bounds at any count. So where no count proves the
//! band at the full width (the `band` module's search over counts), the search is made once
//! more with narrow tubes: each piece's width is also cut to half its axis gap to every other
//! boundary piece beside it, and to [`NARROW`] times the piece's own uv length, so the boxes
//! and their enclosures tighten with the cut. A proof search over a stated sizing, as the count
//! doubling is: the claims and the proof are those above, at every width; the full width is
//! taken wherever it proves (a narrower box fails some claims the wide one passes: an end
//! piece's `T`, a run the narrow box drops past [`END_RUN`]).
//!
//! For the asks the pieces' boxes are merged into a few boxes inside their union ([`merged`],
//! row `PF1617`): the face less them and the band's part against the other face are then
//! asked in far fewer boxes than one per piece and its fragments.

use scx_brep::{EdgeUse, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::{Cut, Piece, WIDEST, axes};

/// The most pieces, as a share of the count, that may drop from the tube at each end of the
/// edge. A choice of method: the dropped ends are asked with the rest of the box.
pub(super) const END_RUN: usize = 8;

/// The margin a merged box of the asks keeps about the pcurve, as a share of the narrowest
/// piece's box across it less its enclosure (both bands): an eighth of one side's band. A
/// choice of method, measured on rig 1207 r0-5 (row `PF1617`): a half kept runs of two or
/// three pieces; no margin left the rest of the face asked up to the pcurve, slower than
/// the unmerged tube.
const MARGIN: f64 = 0.0625;

/// A narrow tube's widest uv reach across the pcurve, as a multiple of its piece's uv length
/// (module doc, "Narrow tubes"). A choice of method, as [`WIDEST`] is: measured on the pin
/// tests of row `PF2563` (`pt-127d6db7` proves at 32 and below, fails at 64 without the
/// clearance cut); 16 proves the twelve bodies the full width leaves warned.
const NARROW: f64 = 16.0;

/// A tube's kept pieces for the proof, and each one's uv box with the pcurve's enclosure over
/// it ([`Tube::pieces`]), for [`merged`] to lay the asks' boxes once the band knows which
/// pieces it keeps (row `PF2297`: pieces whose pairs fail in an end run drop too, `band`
/// module doc, "Failing ends").
pub(super) type Laid = (Vec<Piece>, Vec<(Extent2d, Extent2d)>);

/// The budget ran out.
pub(super) struct Spent;

/// One face's tube: its surface and pcurve, as the pair is asked.
pub(super) struct Tube<'a> {
    pub(super) face: Face<'a>,
    pub(super) surface: &'a Surface,
    pub(super) pcurve: &'a Curve2,
    /// The shared edge's use on the face.
    pub(super) own: &'a EdgeUse,
    /// `+1` for a forward use, `-1` for a reversed one.
    pub(super) sense: f64,
    /// The band's reach from the edge, in mm.
    pub(super) reach: f64,
    /// The face's uv box.
    pub(super) bx: Extent2d,
    /// Whether the pieces are narrowed (module doc, "Narrow tubes").
    pub(super) narrow: bool,
}

fn uv_box(p: Point2<Ivl>) -> Option<Extent2d> {
    Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
}

/// `σ (x × d)` over the box `b`.
fn g_of(b: Extent2d, d: Vec2, sense: f64) -> Ivl {
    let (x, y) = (
        Ivl::new(b.x_min(), b.x_max()),
        Ivl::new(b.y_min(), b.y_max()),
    );
    (x * Ivl::from(d.y) - y * Ivl::from(d.x)) * Ivl::from(sense)
}

/// `b`'s range along `axis` (0 for `u`, 1 for `v`).
fn span(b: Extent2d, axis: usize) -> (f64, f64) {
    if axis == 0 {
        (b.x_min(), b.x_max())
    } else {
        (b.y_min(), b.y_max())
    }
}

/// The box `along` x `cross`, `along` taken on `axis`.
fn boxed(axis: usize, along: (f64, f64), cross: (f64, f64)) -> Option<Extent2d> {
    if axis == 0 {
        Extent2d::from_bounds(along.0, cross.0, along.1, cross.1)
    } else {
        Extent2d::from_bounds(cross.0, along.0, cross.1, along.1)
    }
}

/// The copies of `x` moved by whole periods on the closed axes (`periods`, `u` then `v`), all
/// but `x` itself, that meet `h` (module doc, "Closed surfaces"); `None` where `h` spans a
/// period or more on a closed axis (a lift of every piece in it would meet it). Each copy is
/// widened by the rounding of its move, so it holds the exact lift.
fn lifts(x: Extent2d, h: Extent2d, periods: [Option<f64>; 2]) -> Option<Vec<Extent2d>> {
    // The whole periods `k` on one axis whose move of `[a0, a1]` can meet `[h0, h1]`, one more
    // each side for the rounding (the meet is tested exactly below).
    let ks = |(a0, a1): (f64, f64), (h0, h1): (f64, f64), p: Option<f64>| match p {
        None => Some(0..=0),
        Some(p) if p > 0.0 && h1 - h0 < p => {
            let lo = ((h0 - a1) / p).ceil() - 1.0;
            let hi = ((h1 - a0) / p).floor() + 1.0;
            let ok = |k: f64| k.is_finite() && k.abs() < f64::from(i32::MAX);
            (ok(lo) && ok(hi)).then_some((lo as i64)..=(hi as i64))
        }
        Some(_) => None,
    };
    let (ku, kv) = (
        ks(span(x, 0), span(h, 0), periods[0])?,
        ks(span(x, 1), span(h, 1), periods[1])?,
    );
    let moved = |(a0, a1): (f64, f64), k: i64, p: Option<f64>| {
        let s = p.map_or(0.0, |p| k as f64 * p);
        let r = 2.0 * f64::EPSILON * (s.abs() + a0.abs().max(a1.abs()));
        (a0 + s - r, a1 + s + r)
    };
    let mut out = Vec::new();
    for i in ku {
        for j in kv.clone() {
            if i == 0 && j == 0 {
                continue;
            }
            let (u, v) = (
                moved(span(x, 0), i, periods[0]),
                moved(span(x, 1), j, periods[1]),
            );
            if let Some(b) = Extent2d::from_bounds(u.0, v.0, u.1, v.1)
                && !b.are_disjoint(&h, 0.0)
            {
                out.push(b);
            }
        }
    }
    Some(out)
}

/// The tube's boxes for the asks (row `PF1617`): a few boxes inside the union of the pieces'
/// boxes, made disjoint, from the pieces' boxes and their pcurve enclosures in order.
///
/// A run of consecutive pieces `j..k` is taken as one box `A x C`: along an axis, `A` the hull
/// of the boxes' ranges, each overlapping the hull of those before it (so their union is the
/// hull); across it, `C` the meet of their ranges. Every point `(a, c)` of it has `a` in some
/// box's range along and `c` in that box's range across, so lies in that box: inside the
/// union, proved as the boxes are. A run grows while `C` holds the pcurve's enclosures over
/// it with a margin ([`MARGIN`]): what the merged box leaves of a piece's box lies that far
/// from the pcurve, and is asked with the rest of the face. Of the two axes the longer run is
/// taken; a run of one piece is its own box. The pieces' proof is unchanged: the asks leave
/// out less (only the merged boxes), never more.
pub(super) fn merged(laid: &[(Extent2d, Extent2d)]) -> Vec<Extent2d> {
    let hull = |x: (f64, f64), y: (f64, f64)| (x.0.min(y.0), x.1.max(y.1));
    // The margin across `across`, from the piece's box and enclosure.
    let margin = |(b, e): (Extent2d, Extent2d), across: usize| {
        let (b, e) = (span(b, across), span(e, across));
        (MARGIN * ((b.1 - b.0) - (e.1 - e.0))).max(0.0)
    };
    let mut runs: Vec<Extent2d> = Vec::new();
    let mut k = 0;
    while let Some(&start) = laid.get(k) {
        let (mut best, mut end) = (start.0, k + 1);
        for axis in [0, 1] {
            let (mut along, mut cross) = (span(start.0, axis), span(start.0, 1 - axis));
            let mut curve = span(start.1, 1 - axis);
            let mut room = margin(start, 1 - axis);
            let mut last = k + 1;
            for &piece in laid.get(k + 1..).unwrap_or_default() {
                let a = span(piece.0, axis);
                if a.0 > along.1 || a.1 < along.0 {
                    break;
                }
                let c = span(piece.0, 1 - axis);
                let c = (cross.0.max(c.0), cross.1.min(c.1));
                let p = hull(curve, span(piece.1, 1 - axis));
                let r = room.min(margin(piece, 1 - axis));
                if c.0 > p.0 - r || c.1 < p.1 + r {
                    break;
                }
                (along, cross, curve, room) = (hull(along, a), c, p, r);
                last += 1;
            }
            if last > end
                && let Some(b) = boxed(axis, along, cross)
            {
                (best, end) = (b, last);
            }
        }
        runs.push(best);
        k = end;
    }
    // perf: the union laid disjoint by one sweep, about one box a run where cutting each run
    // by those before left up to three (row `SD249`).
    super::super::corner::union_of(&runs)
}

/// A narrow tube's width for the piece with pcurve enclosure `e` and cross direction `d`,
/// from the full width `w` (module doc, "Narrow tubes"): cut to half the gap, along `d`, to
/// every other boundary piece of `others` that meets the box grown `w` across and the range of
/// `l` over it, and to [`NARROW`] times the piece's uv length. Sizing only: the claims are
/// proved at whatever width this gives; `None` where the grown box cannot be formed.
fn narrowed(w: f64, e: Extent2d, d: Vec2, sense: f64, others: &[Extent2d]) -> Option<f64> {
    let (du, dv) = (d.x.abs(), d.y.abs());
    let grown = Extent2d::from_bounds(
        e.x_min() - w * du,
        e.y_min() - w * dv,
        e.x_max() + w * du,
        e.y_max() + w * dv,
    )?;
    let gg = g_of(grown, d, sense);
    // How far the box may move along `d` before it meets `x` on one axis, the larger of the
    // two (apart on either axis is apart); 0 where they already meet on both.
    let gap = |x: &Extent2d| {
        let apart = |(lo, hi): (f64, f64), (xlo, xhi): (f64, f64), dk: f64| {
            let g = (xlo - hi).max(lo - xhi);
            if dk > 0.0 && g > 0.0 { g / dk } else { 0.0 }
        };
        apart(span(e, 0), span(*x, 0), du).max(apart(span(e, 1), span(*x, 1), dv))
    };
    let w = others
        .iter()
        .filter(|x| {
            let gx = g_of(**x, d, sense);
            gx.hi >= gg.lo && gx.lo <= gg.hi && !x.are_disjoint(&grown, 0.0)
        })
        .fold(w, |w, x| w.min(0.5 * gap(x)));
    let len = e.x_length().max(e.y_length());
    let dl = du.max(dv);
    Some(if dl > 0.0 {
        w.min(NARROW * len / dl)
    } else {
        w
    })
}

impl Tube<'_> {
    /// The cross direction at parameter `m` (module doc), scaled so its image is of unit
    /// length; `None` where the surface's first form is singular there. Point evaluation:
    /// any direction would do, the claims about it are proved.
    fn cross_at(&self, m: f64) -> Option<Vec2> {
        let at = self.pcurve.point(m);
        let pd = self.pcurve.enclose_jet_over(m, m).d[0];
        let pd = Vec2::new(pd.x.mid(), pd.y.mid());
        let uv = Extent2d::from_point(at)?;
        let [ax, ay, az] = axes().map(|a| self.surface.along(a, uv));
        let (ax, ay, az) = (ax?, ay?, az?);
        let su = Vec3::new(ax.du.mid(), ay.du.mid(), az.du.mid());
        let sv = Vec3::new(ax.dv.mid(), ay.dv.mid(), az.dv.mid());
        let tangent = su * pd.x + sv * pd.y;
        let across = su.cross(sv).cross(tangent);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        let (ru, rv) = (su.dot(across), sv.dot(across));
        let d = Vec2::new((g * ru - f * rv) / det, (e * rv - f * ru) / det);
        let len = (su * d.x + sv * d.y).length();
        let d = Vec2::new(d.x / len, d.y / len);
        if !(d.x.is_finite() && d.y.is_finite()) || (d.x == 0.0 && d.y == 0.0) {
            return None;
        }
        // Into the face: left of the use's direction.
        let left = self.sense * (pd.x * d.y - pd.y * d.x);
        Some(if left < 0.0 { Vec2::new(-d.x, -d.y) } else { d })
    }

    /// The tube's pieces for the edge's cut `cuts` over `span` (module doc) and their uv
    /// boxes, made disjoint for the asks; `Ok(None)` when the tube is not taken at this cut,
    /// `Err` when the budget runs out.
    pub(super) fn pieces(
        &self,
        span: (f64, f64),
        cuts: Cut,
        far: &mut f64,
        budget: &mut Budget,
    ) -> Result<Option<Laid>, Spent> {
        let points = cuts.points(span);
        let n = points.len() - 1;
        let cut = |k: usize| points.get(k).copied().unwrap_or(span.1);
        // The pcurve's enclosure over each piece, and the derivative's.
        let mut encl = Vec::with_capacity(n);
        let mut jets = Vec::with_capacity(n);
        for k in 0..n {
            budget.charge(1).map_err(|_| Spent)?;
            let Some(e) = uv_box(self.pcurve.enclose_over(cut(k), cut(k + 1))) else {
                return Ok(None);
            };
            encl.push(e);
            jets.push(self.pcurve.enclose_jet_over(cut(k), cut(k + 1)).d[0]);
        }
        // The rest of the face's boundary as its tree reads it (scx-brep `boundary`): the
        // other uses' pcurves cut into pieces of their own, collapsed points, and the
        // straight gap pieces joining one use's end to the next one's start.
        let mut others: Vec<Extent2d> = Vec::new();
        for l in self.face.loops() {
            let ends: Vec<[Point2<Ivl>; 2]> = l
                .uses()
                .map(|u| match u.geom() {
                    UseGeom::Point(p) => {
                        let p = Point2::new(Ivl::from(p.x), Ivl::from(p.y));
                        [p, p]
                    }
                    UseGeom::Pcurve { curve, interval } => {
                        let (a, b) = (interval.min(), interval.max());
                        let (pa, pb) = (curve.enclose_over(a, a), curve.enclose_over(b, b));
                        if u.sense() == scx_num::frame::Sense::Forward {
                            [pa, pb]
                        } else {
                            [pb, pa]
                        }
                    }
                })
                .collect();
            for (k, [_, end]) in ends.iter().enumerate() {
                let Some(&[start, _]) = ends.get((k + 1) % ends.len()) else {
                    return Ok(None);
                };
                let gap = uv_box(*end).zip(uv_box(start)).map(|(x, y)| x.union(y));
                let Some(gap) = gap else {
                    return Ok(None);
                };
                others.push(gap);
            }
            for u in l.uses() {
                if core::ptr::eq(u.record(), self.own) {
                    continue;
                }
                match u.geom() {
                    UseGeom::Point(p) => others.extend(Extent2d::from_point(*p)),
                    UseGeom::Pcurve { curve, interval } => {
                        // Graded at both ends as the edge's cut is, where it meets the
                        // edge's vertices (module doc).
                        let c = cuts.both_ends().points((interval.min(), interval.max()));
                        for (&a, &b) in c.iter().zip(c.iter().skip(1)) {
                            budget.charge(1).map_err(|_| Spent)?;
                            let Some(e) = uv_box(curve.enclose_over(a, b)) else {
                                return Ok(None);
                            };
                            others.push(e);
                        }
                    }
                }
            }
        }
        let at = |k: usize| self.pcurve.enclose_over(cut(k), cut(k));
        let mut kept: Vec<Option<(Piece, Extent2d)>> = Vec::with_capacity(n);
        for k in 0..n {
            budget.charge(1).map_err(|_| Spent)?;
            kept.push(self.piece(k, n, &cut, &encl, &jets, &others, &at, far));
        }
        let first = kept.iter().position(Option::is_some);
        let last = kept.iter().rposition(Option::is_some);
        let (Some(first), Some(last)) = (first, last) else {
            return Ok(None);
        };
        // At most a share of the even cut's pieces at each end (graded pieces inside it).
        let (lo, hi) = cuts.run_ends(span, cuts.n().div_ceil(END_RUN));
        if cut(first) > lo
            || cut(last + 1) < hi
            || kept
                .get(first..=last)
                .is_none_or(|k| k.iter().any(Option::is_none))
        {
            return Ok(None);
        }
        let mut pieces = Vec::with_capacity(last + 1 - first);
        let mut laid = Vec::with_capacity(last + 1 - first);
        for (k, kept) in kept.into_iter().enumerate() {
            if let (Some((p, b)), Some(&e)) = (kept, encl.get(k)) {
                laid.push((b, e));
                pieces.push(p);
            }
        }
        Ok(Some((pieces, laid)))
    }

    /// Piece `k`'s proof data and box (module doc); `None` when a claim fails.
    #[allow(clippy::too_many_arguments)]
    fn piece(
        &self,
        k: usize,
        n: usize,
        cut: &impl Fn(usize) -> f64,
        encl: &[Extent2d],
        jets: &[Vec2<Ivl>],
        others: &[Extent2d],
        at: &impl Fn(usize) -> Point2<Ivl>,
        far: &mut f64,
    ) -> Option<(Piece, Extent2d)> {
        let d = self.cross_at(0.5 * (cut(k) + cut(k + 1)))?;
        // The band's width along `d`, cut to the widest share of the face's box.
        let mut w = self.reach;
        if d.x != 0.0 {
            w = w.min(WIDEST * self.bx.x_length() / d.x.abs());
        }
        if d.y != 0.0 {
            w = w.min(WIDEST * self.bx.y_length() / d.y.abs());
        }
        let w = w * (1.0 - 8.0 * f64::EPSILON);
        let e = *encl.get(k)?;
        // The box's hull of the oblique strip reaches `2 w |d_u d_v|` further along `l` than
        // the piece: kept within the piece's own reach along it, so `T` stays a few pieces.
        let reach_l = g_of(e, d, self.sense);
        let skew = 2.0 * (d.x * d.y).abs();
        let w = if skew > 0.0 {
            w.min((reach_l.hi - reach_l.lo) / skew)
        } else {
            w
        };
        let w = if self.narrow {
            narrowed(w, e, d, self.sense, others)?
        } else {
            w
        };
        // Both sides of the pcurve: the far side holds no face point (module doc).
        let shift = |t: f64| {
            Extent2d::from_bounds(
                e.x_min() + t * d.x,
                e.y_min() + t * d.y,
                e.x_max() + t * d.x,
                e.y_max() + t * d.y,
            )
        };
        let b = shift(w)?.union(shift(-w)?);
        let gb = g_of(b, d, self.sense);
        let g =
            |p: Point2<Ivl>| (p.x * Ivl::from(d.y) - p.y * Ivl::from(d.x)) * Ivl::from(self.sense);
        // `T` = pieces `lo..hi`, grown a piece at a time on the side that falls short.
        let (mut lo, mut hi) = (k, k + 1);
        loop {
            let low_ok = g(at(lo)).hi < gb.lo;
            let high_ok = gb.hi < g(at(hi)).lo;
            if low_ok && high_ok {
                break;
            }
            if (!low_ok && lo == 0) || (!high_ok && hi == n) {
                return None;
            }
            if !low_ok {
                lo -= 1;
            }
            if !high_ok {
                hi += 1;
            }
        }
        // `g` strictly increasing over `T` and a piece past each end.
        let (lo1, hi1) = (lo.saturating_sub(1), (hi + 1).min(n));
        for j in lo1..hi1 {
            let p = jets.get(j)?;
            let c = (p.x * Ivl::from(d.y) - p.y * Ivl::from(d.x)) * Ivl::from(self.sense);
            if c.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
        }
        // `H`: the box and the pcurve over `T`.
        let h = encl.get(lo..hi)?.iter().fold(b, |h, x| h.union(*x));
        // No other piece of the boundary meets a segment (module doc).
        let clear = |x: &Extent2d| {
            let gx = g_of(*x, d, self.sense);
            x.are_disjoint(&h, 0.0) || gx.hi < gb.lo || gx.lo > gb.hi
        };
        if !encl
            .iter()
            .enumerate()
            .filter(|(j, _)| *j < lo1 || *j >= hi1)
            .all(|(_, x)| clear(x))
            || !others.iter().all(clear)
        {
            return None;
        }
        // On a closed surface, the lifts of the whole boundary by whole periods, the pcurve's
        // own pieces in `T` included (module doc, "Closed surfaces").
        let dom = self.surface.domain();
        let periods = [dom.u.period(), dom.v.period()];
        if periods.iter().any(Option::is_some) {
            for x in encl.iter().chain(others) {
                if !lifts(*x, h, periods)?.iter().all(clear) {
                    return None;
                }
            }
        }
        // The face's own point test agrees that the far side holds no face point.
        let m = self.pcurve.point(0.5 * (cut(k) + cut(k + 1)));
        let off = Point2::new(m.x - 0.5 * w * d.x, m.y - 0.5 * w * d.y);
        if self.face.contains_uv(off) != Some(scx_brep::UvSide::Outside) {
            return None;
        }
        // The partial into the band over `H`, and the piece's box in space.
        let mut across = [Ivl::from(0.0); 3];
        for (a, axis) in across.iter_mut().zip(axes()) {
            let s = self.surface.along(axis, h)?;
            *a = s.du * Ivl::from(d.x) + s.dv * Ivl::from(d.y);
        }
        let bx = self.surface.box_over(b)?;
        for c in [bx.min(), bx.max()] {
            *far = far.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
        }
        Some((
            Piece {
                bx,
                across: Some(Vec3::new(across[0], across[1], across[2])),
                t: (cut(lo), cut(hi)),
                own: (cut(k), cut(k + 1)),
                slack: 0.0,
                uv: b,
            },
            b,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn b(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
    }

    fn left_of(x: Extent2d, holes: &[Extent2d]) -> Vec<Extent2d> {
        holes.iter().fold(vec![x], |left, &h| {
            left.into_iter()
                .flat_map(|y| super::super::super::corner::less(y, h))
                .collect()
        })
    }

    /// On a surface closed in `u` with period 1 (row PF1541), a boundary piece beside
    /// `u = 1` lies a period from a tube piece's hull `H` beside `u = 0`: its lift by `-1`
    /// meets `H` and is checked; a piece in the middle has no lift meeting it, and `H` that
    /// spans a period is not taken. With no closed axis there is no lift.
    #[test]
    fn a_boundary_piece_a_period_away_is_lifted_onto_the_tube() {
        let h = b(-0.01, 0.4, 0.02, 0.6);
        let near = b(0.995, 0.45, 1.005, 0.55);
        let lifted = lifts(near, h, [Some(1.0), None]).unwrap_or_default();
        assert_eq!(lifted.len(), 1, "{lifted:?}");
        assert!(lifted[0].x_min() <= -0.005 && lifted[0].x_max() >= 0.005);
        let middle = b(0.4, 0.45, 0.6, 0.55);
        assert!(lifts(middle, h, [Some(1.0), None]).is_some_and(|l| l.is_empty()));
        assert!(lifts(near, b(-0.5, 0.4, 0.6, 0.6), [Some(1.0), None]).is_none());
        assert!(lifts(near, h, [None, None]).is_some_and(|l| l.is_empty()));
    }

    /// A narrow tube's width (row PF2563): cut to half the gap along `d` to a boundary piece
    /// beside the piece, ignoring one off `l`'s range over the grown box, and to `NARROW`
    /// times the piece's uv length; never past the full width.
    #[test]
    fn a_narrow_tube_clears_the_boundary_beside_it_and_shrinks_with_its_piece() {
        let (d, w) = (Vec2::new(0.0, 1.0), 1.0);
        let e = b(0.0, 0.0, 0.01, 0.001);
        let cap = NARROW * 0.01;
        let near = |x: Option<f64>| x.is_some_and(|x| (x - 0.0245).abs() < 1e-12);
        // Alone: the cap from the piece's length.
        assert_eq!(narrowed(w, e, d, 1.0, &[]), Some(cap));
        // Beside the piece across `d`, 0.049 away: half that.
        let beside = b(0.0, 0.05, 0.01, 0.06);
        assert!(near(narrowed(w, e, d, 1.0, &[beside])));
        // Off `l`'s range over the grown box (further along the pcurve): not read.
        let along = b(2.0, 0.05, 3.0, 0.06);
        assert_eq!(narrowed(w, e, d, 1.0, &[along]), Some(cap));
        // A full width under both stays.
        assert_eq!(narrowed(0.01, e, d, 1.0, &[beside, along]), Some(0.01));
    }

    /// A tube's boxes along a sloped pcurve (row PF1617) merge into a few for the asks: each
    /// inside the union of the pieces' boxes, disjoint, and holding the pcurve.
    #[test]
    fn a_tubes_boxes_merge_into_a_few_inside_their_union() {
        // Pieces along `v = u / 10`, one long, enclosures 0.1 high, bands 1 each side.
        let laid: Vec<_> = (0..16)
            .map(|k| {
                let (x, y) = (f64::from(k), 0.1 * f64::from(k));
                (b(x, y - 1.0, x + 1.0, y + 1.1), b(x, y, x + 1.0, y + 0.1))
            })
            .collect();
        let pieces: Vec<_> = laid.iter().map(|l| l.0).collect();
        let m = merged(&laid);
        assert!((2..=4).contains(&m.len()), "{m:?}");
        for x in &m {
            assert!(left_of(*x, &pieces).is_empty(), "{x:?} outside the pieces");
        }
        for (i, x) in m.iter().enumerate() {
            for y in m.iter().skip(i + 1) {
                assert!(
                    x.intersect(*y)
                        .is_none_or(|z| z.x_length() * z.y_length() == 0.0)
                );
            }
        }
        for (_, e) in &laid {
            assert!(left_of(*e, &m).is_empty(), "{e:?} not held");
        }
        // A run of one piece is its own box.
        assert_eq!(merged(laid.get(..1).unwrap_or_default()).len(), 1);
    }
}
