// Written for solidcorex. Apache-2.0.
//! Where a rail first passes through an end face's surface, proved on the surface as it is
//! written (row `PF7438`).
//!
//! A round's rail that leaves its face past the edge's end is ended by the end face where it
//! crosses that face's surface first (row `BL23`). For a plane the two ends' sides decide. For
//! any other surface they do not: it may stop short or bend round between them, or be crossed
//! three times. The pin finds a crossing by intersecting the rail with the end face's extended
//! surface (`calc_rail_int_end_surface`, `fillet_geom/p4.rs`); here the first one is isolated,
//! and what is found is carried to the cut ([`SheetExit`]).
//!
//! **The graph.** Take the surface's partials `a`, `b` at the vertex's foot, `o` its point
//! there, `n` its unit normal. Every point of space has the linear coordinates `w` (its
//! place along `a` and `b`, by their dual pair, in lengths) and `h` (its height along `n`).
//! Over a uv box `Q` holding the foot, `G` is the surface's `w` as a function of `q`, the
//! parameters from the foot scaled by `|a|`, `|b|`, so `DG` is near `I` there. With `k` a bound
//! on `|DG - I|` over `Q` from the partials' enclosure, `g` one on `|G(0)|`, and `k < 1`:
//!
//! - `|G(q) - G(r)| >= (1 - k) |q - r|`: one point of the surface over each `w`, so it is the
//!   graph of a height `H(w)`, of slope at most `L = sup |Dh| / (1 - k)`;
//! - `|G(q) - q| <= g + k |q|`: for a `w` further than that inside `Q`, `q -> w - (G(q) - q)`
//!   maps `Q` into itself and shrinks by `k`, so the graph stands over it.
//!
//! The whole rail, with its error round it, is held over that smaller rectangle. The relative
//! height `F(t) = h - H(w)` of its point at `t` is then a continuous function of `t`.
//!
//! **The first exit.** `F` is walked from the station on the edge toward the leave in pieces
//! that share their ends, halved where a piece decides nothing. The rail starts proved on one
//! side, the kept one. A piece is passed where `F` is proved on that side all over it. Else it
//! must be proved to fall strictly toward the other side, and so must every piece after it,
//! until a piece's end is proved on the other side: over that stretch `F` has one root, and
//! none before it. The rate is `N . R' / N . m` for `m` straight up (`w` still, `h` rising by
//! 1), `R'` the rail's velocity and `N` the surface's
//! normal over the part of `Q` the piece can stand over. A touch, a pair of roots nearer than
//! the rail is known and a piece too bowed to halve apart are not decided.
//!
//! **The kept side** is the one the edge's own middle is proved on, over the same graph: the rail
//! starts there or nothing is decided.
//!
//! **The rest of the end face.** The graph speaks of `Q` alone: a face that folds may stand
//! over the same `w` again from parameters outside it, and be met earlier there. So the face's
//! own net, over its region's uv box less `Q`, is held off the rail up to the crossing, boxes of
//! the one against boxes of the other, the larger halved where they meet ([`apart`]). The net
//! carried on past the face is not asked: only the sheet at the vertex is continued. Where the
//! boxes do not come apart nothing is proved.
//!
//! **The place.** The crossing is stored with an interval that holds the stored rail's root: the
//! relative height left at the parameter found, over the least rate proved on the stretch. The
//! rail over it must reach no further than the rail is known, and another reading of the
//! crossing is the same one only where the rail between the two is short ([`SheetExit::is`]): a
//! small gap to the sheet says little of the place along a shallow rail.
//!
//! Every bound is outward interval arithmetic on the stored rail and surface. The stored rail's
//! distance from the exact one is the run's bound, charged at both ends of the stretch and over
//! every piece passed: where that bound is certified the exact rail too is on the kept side up to
//! the stretch and past the surface at its end, so it first leaves within it (how often it
//! crosses there is not said). A sampled run's bound is no enclosure, and what is said of its
//! exact rail owes what the run owes ([`crate::Run::sampled`]). The surface is read as no other
//! kind.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Support;
use scx_surface::{Surface, SurfaceError};

use crate::runout::Missed;

/// Pieces the rail is boxed in to choose `Q` and to hold it over the graph: more only
/// tighten the boxes.
const PIECES: u32 = 8;
/// Steps of the solve for the parameters over a point's `w`: each shrinks the error by `k`,
/// and what is left is charged to the height.
const STEPS: u32 = 40;
/// The most times a piece is halved: a stretch of 1/4096 of the rail that still decides
/// nothing is a touch or a pair of roots as near as that.
const HALVINGS: u32 = 12;
/// The most pairs of boxes [`apart`] reads: past it the rest of the face is not settled.
const PAIRS: u32 = 4096;

/// Where a rail first passes through an end face's surface ([`first_exit`]): what the cut there
/// is held to.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SheetExit {
    /// The end face's surface carried on past the face, as written.
    sheet: Surface,
    /// Rail parameters in order that hold the stored rail's crossing.
    place: [f64; 2],
    /// The crossing, in [`SheetExit::place`].
    at: f64,
}

impl SheetExit {
    /// The end face's surface carried on past the face, as written.
    pub(crate) const fn sheet(&self) -> &Surface {
        &self.sheet
    }

    /// The rail's parameter at the crossing.
    pub(crate) const fn at(&self) -> f64 {
        self.at
    }

    /// Whether `t`, where `s`'s rail was found to meet the end face another way (on the face's
    /// own edge), is this crossing: the rail over both, and all between, reaches no further
    /// than `reach`.
    pub(crate) fn is(&self, s: &Support, t: f64, reach: f64) -> bool {
        let [a, b] = self.place;
        rail_over(s, a.min(t), b.max(t)).is_some_and(|(p, _)| extent(p) <= reach)
    }
}

/// The linear coordinates of space about the vertex's foot (module docs).
#[derive(Debug, Clone, PartialEq)]
struct Chart {
    o: Point3,
    at: Point2,
    /// The dual pair of the partials, scaled to lengths.
    dual: [Vec3; 2],
    n: Vec3,
    /// The partials' lengths.
    len: [f64; 2],
}

impl Chart {
    fn about(s: &Surface, at: Point2) -> Option<Self> {
        let jet = s.jet::<1>(at, [Approach::Above; 2]);
        let (o, a, b) = (jet.get(0, 0)?, jet.get(1, 0)?, jet.get(0, 1)?);
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = aa * bb - ab * ab;
        if !(det.is_finite() && det > 0.0) {
            return None;
        }
        let len = [aa.sqrt(), bb.sqrt()];
        let n = a.cross(b);
        Some(Self {
            o: Point3::ORIGIN + o,
            at,
            dual: [
                (a * bb - b * ab) * (len[0] / det),
                (b * aa - a * ab) * (len[1] / det),
            ],
            n: n / n.length(),
            len,
        })
    }

    fn uv(&self, q: [f64; 2]) -> Point2 {
        Point2::new(
            self.at.x + q[0] / self.len[0],
            self.at.y + q[1] / self.len[1],
        )
    }

    /// `w` of the points of the box `p`.
    fn w(&self, p: Vec3<Ivl>) -> [Ivl; 2] {
        let d = p - ivl(self.o - Point3::ORIGIN);
        self.dual.map(|x| along(x, d))
    }

    /// The scaled parameters of the uv box `e`.
    fn q(&self, e: Extent2d) -> [Ivl; 2] {
        let one = |lo: f64, hi: f64, at: f64, len: f64| {
            (Ivl::new(lo, hi) - Ivl::from(at)) * Ivl::from(len)
        };
        let (lo, hi) = (e.min(), e.max());
        [
            one(lo.x, hi.x, self.at.x, self.len[0]),
            one(lo.y, hi.y, self.at.y, self.len[1]),
        ]
    }

    /// The uv box over the scaled parameters `q`.
    fn uv_box(&self, q: [Ivl; 2]) -> Option<Extent2d> {
        let one = |q: Ivl, at: f64, len: f64| Ivl::from(at) + q / Ivl::from(len);
        let (u, v) = (
            one(q[0], self.at.x, self.len[0]),
            one(q[1], self.at.y, self.len[1]),
        );
        Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
    }

    /// The uv near the surface's point over `p`'s `w`, on `over`: an estimate, which its user
    /// charges for what is left.
    fn under(&self, s: &Surface, over: Extent2d, p: Point3) -> Option<Point2> {
        let w = |p: Point3| self.dual.map(|d| d.dot(p - self.o));
        let to = w(p);
        let mut q = to;
        let mut left = f64::INFINITY;
        for _ in 0..STEPS {
            let uv = self.uv(q);
            if !over.contains_point(uv, 0.0) {
                return None;
            }
            let is = w(s.point(uv));
            let step = [to[0] - is[0], to[1] - is[1]];
            let size = fmath::hypot(step[0], step[1]);
            // (no nearer than the step before: rounding's end of it)
            if size.is_nan() || size >= left || size == 0.0 {
                break;
            }
            left = size;
            q = [q[0] + step[0], q[1] + step[1]];
        }
        let uv = self.uv(q);
        over.contains_point(uv, 0.0).then_some(uv)
    }
}

fn ivl(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `v . d` for every `d` of the enclosure.
fn along(v: Vec3, d: Vec3<Ivl>) -> Ivl {
    ivl(v).dot(d)
}

/// An upper bound on the length of the vectors of the box `v`.
fn length(v: &[Ivl]) -> f64 {
    v.iter()
        .fold(Ivl::from(0.0), |s, x| s + x.square())
        .sqrt()
        .hi
}

/// An upper bound on how far apart two points of the box `p` stand.
fn extent(p: Vec3<Ivl>) -> f64 {
    length(&p.to_array().map(|x| Ivl::from(x.hi) - Ivl::from(x.lo)))
}

/// Whether the boxes `p` and `q` have no point in common.
fn disjoint(p: Vec3<Ivl>, q: Vec3<Ivl>) -> bool {
    p.to_array()
        .into_iter()
        .zip(q.to_array())
        .any(|(a, b)| a.hi < b.lo || b.hi < a.lo)
}

/// Whether the net `sheet` over `face` less `q` is proved further than `clear` from `s`'s rail
/// over `[a, b]`: boxes of the one against boxes of the other, the larger halved where they
/// meet. `false` where that is not proved in [`PAIRS`] pairs, an earlier crossing or a place
/// too near among them.
fn apart(
    s: &Support,
    [a, b]: [f64; 2],
    clear: f64,
    (sheet, face, q): (&Surface, Extent2d, Extent2d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let within = |e: Extent2d| {
        q.x_min() <= e.x_min()
            && q.y_min() <= e.y_min()
            && e.x_max() <= q.x_max()
            && e.y_max() <= q.y_max()
    };
    let mut left = vec![(face, [a, b])];
    for _ in 0..PAIRS {
        let Some((e, [a, b])) = left.pop() else {
            return Ok(true);
        };
        if within(e) {
            continue;
        }
        stop.check().map_err(|_| Missed::Stopped)?;
        budget.charge(1).map_err(Missed::Exhausted)?;
        let (Some(net), Some((rail, _))) = (sheet.jet1_over(e), rail_over(s, a, b)) else {
            return Ok(false);
        };
        if disjoint(net.p, rail.map(|x| wider(x, clear))) {
            continue;
        }
        let m = 0.5 * (a + b);
        if extent(rail) > extent(net.p) && m != a && m != b {
            left.extend([(e, [a, m]), (e, [m, b])]);
            continue;
        }
        // the net's longer way, by its partials
        let across = |d: Vec3<Ivl>, by: f64| length(&d.to_array()) * by;
        let (lo, hi, mid) = (e.min(), e.max(), e.mid());
        let halves = if across(net.su, hi.x - lo.x) >= across(net.sv, hi.y - lo.y) {
            [
                Extent2d::from_bounds(lo.x, lo.y, mid.x, hi.y),
                Extent2d::from_bounds(mid.x, lo.y, hi.x, hi.y),
            ]
        } else {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, mid.y),
                Extent2d::from_bounds(lo.x, mid.y, hi.x, hi.y),
            ]
        };
        for half in halves {
            let Some(half) = half.filter(|h| *h != e) else {
                return Ok(false);
            };
            left.push((half, [a, b]));
        }
    }
    Ok(left.is_empty())
}

/// `x` moved by at most `by` either way.
fn wider(x: Ivl, by: f64) -> Ivl {
    x + Ivl::new(-by, by)
}

/// The points and velocities of `s`'s stored rail over `[a, b]` (one point where equal).
fn rail_over(s: &Support, a: f64, b: f64) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
    let c = s
        .rail()
        .enclose_derivs_over::<1>(Ivl::new(a.min(b), a.max(b)));
    let (at, [d]) = (c.point, c.d);
    let over = Extent2d::from_bounds(at.x.lo, at.y.lo, at.x.hi, at.y.hi)?;
    let j = s.surface().jet1_over(over)?;
    Some((j.p, j.su * d.x + j.sv * d.y))
}

/// The end face's sheet proved the graph of a height over `w`, about a rail (module docs).
struct Graph<'a> {
    chart: Chart,
    sheet: &'a Surface,
    q: Extent2d,
    /// `1 / (1 - k)`: how far apart in `q` two points one apart in `w` may stand.
    spread: f64,
    /// `sup |Dh|` over `Q` by [`Graph::spread`]: the height's slope.
    slope: f64,
    /// How far a point moved by 1 moves its relative height.
    per: f64,
}

impl<'a> Graph<'a> {
    /// The graph over a `Q` about the foot and every `w` of `rail`, each within `clear` of
    /// one of its boxes; `None` where it is not proved to stand over them all.
    fn about(
        sheet: &'a Surface,
        over: Extent2d,
        foot: Point2,
        rail: &[Vec3<Ivl>],
        clear: f64,
    ) -> Option<Self> {
        let chart = Chart::about(sheet, foot)?;
        // a move of 1 in space moves each `w` by at most this, and both by `turn`
        let turns = chart.dual.map(|d| Ivl::from(length(&ivl(d).to_array())));
        let turn = length(&turns);
        let mut w = [Ivl::from(0.0); 2];
        for p in rail {
            for ((w, x), turn) in w.iter_mut().zip(chart.w(*p)).zip(turns) {
                *w = w.hull(wider(x, (Ivl::from(clear) * turn).hi));
            }
        }
        let [x, y] = w;
        // as much again on every side, on the sheet
        let grow = (x.hi - x.lo).max(y.hi - y.lo);
        let q = chart.uv_box([wider(x, grow), wider(y, grow)])?;
        let q = Extent2d::from_bounds(
            q.x_min().max(over.x_min()),
            q.y_min().max(over.y_min()),
            q.x_max().min(over.x_max()),
            q.y_max().min(over.y_max()),
        )?;
        if !q.contains_point(foot, 0.0) {
            return None;
        }
        let j = sheet.jet1_over(q)?;
        // `DG - I` and `Dh`, a column per scaled parameter
        let mut off = Vec::with_capacity(4);
        let mut heights = Vec::with_capacity(2);
        for (col, (d, len)) in [j.su, j.sv].into_iter().zip(chart.len).enumerate() {
            for (row, dual) in chart.dual.iter().enumerate() {
                let one = if row == col { 1.0 } else { 0.0 };
                off.push(along(*dual, d) / Ivl::from(len) - Ivl::from(one));
            }
            heights.push(along(chart.n, d) / Ivl::from(len));
        }
        let k = length(&off);
        if k.is_nan() || k >= 1.0 {
            return None;
        }
        let spread = (Ivl::from(1.0) / (Ivl::from(1.0) - Ivl::from(k))).hi;
        let slope = (Ivl::from(length(&heights)) * Ivl::from(spread)).hi;
        // the rectangle the graph stands over holds every `w` of the rail
        let zero = length(&chart.w(sheet.jet1_over(Extent2d::from_corners(foot, foot)?)?.p));
        let sides = chart.q(q);
        let (lows, highs) = (
            chart.q(Extent2d::from_corners(q.min(), q.min())?),
            chart.q(Extent2d::from_corners(q.max(), q.max())?),
        );
        let inset = (Ivl::from(zero) + Ivl::from(k) * Ivl::from(length(&sides))).hi;
        let stands = lows.into_iter().zip(highs).zip(w).all(|((lo, hi), w)| {
            w.lo > (lo + Ivl::from(inset)).hi && w.hi < (hi - Ivl::from(inset)).lo
        });
        if !stands {
            return None;
        }
        let per =
            (Ivl::from(length(&ivl(chart.n).to_array())) + Ivl::from(slope) * Ivl::from(turn)).hi;
        Some(Self {
            chart,
            sheet,
            q,
            spread,
            slope,
            per,
        })
    }

    /// The relative height of every point within `clear` of the box `p`, whose middle is
    /// `mid`.
    fn height(&self, p: Vec3<Ivl>, mid: Point3, clear: f64) -> Option<(Ivl, Point2)> {
        let uv = self.chart.under(self.sheet, self.q, mid)?;
        let on = self.sheet.jet1_over(Extent2d::from_corners(uv, uv)?)?.p;
        let [x, y] = self.chart.w(p);
        let [u, v] = self.chart.w(on);
        // what the solve left over, by the slope
        let off = Ivl::from(length(&[x - u, y - v])) * Ivl::from(self.slope);
        let err = (off + Ivl::from(clear) * Ivl::from(self.per)).hi;
        let h = wider(along(self.chart.n, p - on), err);
        h.is_finite().then_some((h, uv))
    }

    /// The relative height's rate over a piece of rail (its points `p`, velocities `v`), `uv`
    /// the sheet's parameters under its middle point.
    fn rate(&self, p: Vec3<Ivl>, v: Vec3<Ivl>, uv: Point2) -> Option<Ivl> {
        let at = Extent2d::from_corners(uv, uv)?;
        let on = self.sheet.jet1_over(at)?.p;
        let ([x, y], [a, b]) = (self.chart.w(p), self.chart.w(on));
        // the piece's points stand over parameters no further than this from `uv`
        let by = (Ivl::from(length(&[x - a, y - b])) * Ivl::from(self.spread)).hi;
        let near = self.chart.uv_box(self.chart.q(at).map(|q| wider(q, by)))?;
        let near = Extent2d::from_bounds(
            near.x_min().max(self.q.x_min()),
            near.y_min().max(self.q.y_min()),
            near.x_max().min(self.q.x_max()),
            near.y_max().min(self.q.y_max()),
        )?;
        let j = self.sheet.jet1_over(near)?;
        let n = j.su.cross(j.sv);
        // straight up is where neither `w` moves, `n` itself only to rounding
        let [a, b] = self.chart.dual.map(ivl);
        let m = a.cross(b);
        let up = n.dot(m);
        let rate = n.dot(v) * along(self.chart.n, m) / up;
        (up.is_positive() && rate.is_finite()).then_some(rate)
    }
}

/// The end face's sheet a rail is walked to ([`first_exit`]).
pub(crate) struct Sheet<'a> {
    /// The face's surface carried on past the face.
    pub net: &'a Surface,
    /// The uv box it is carried on over.
    pub over: Extent2d,
    /// The uv box of the face's own region.
    pub face: Extent2d,
    /// The uv of the end's vertex on it.
    pub foot: Point2,
}

/// Where support `s`'s rail first passes through `sheet` between its parameters `inside` and
/// `out` (module docs), the edge's middle at `edge`. The rail is known to `clear` between them.
/// `None` where the rail is not proved to start on `edge`'s side of the sheet, or to end
/// on the other, `clear` or more off it each, its crossing is not
/// isolated, or the rest of the face is not proved off the rail before it ([`apart`]).
///
/// # Errors
///
/// [`Missed::Exhausted`] or [`Missed::Stopped`] where the budget runs out or the call is
/// stopped.
pub(crate) fn first_exit(
    s: &Support,
    [inside, out]: [f64; 2],
    (edge, clear): (Point3, f64),
    sheet: &Sheet<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SheetExit>, Missed> {
    if !(inside.is_finite() && out.is_finite() && inside != out && clear >= 0.0) {
        return Ok(None);
    }
    stop.check().map_err(|_| Missed::Stopped)?;
    budget
        .charge(u64::from(PIECES))
        .map_err(Missed::Exhausted)?;
    // the pieces' ends, each shared by the two beside it, the first and last the rail's own
    let end = |i: u32| {
        if i == 0 {
            inside
        } else if i == PIECES {
            out
        } else {
            inside + (out - inside) * (f64::from(i) / f64::from(PIECES))
        }
    };
    let middle_of_edge = ivl(edge - Point3::ORIGIN);
    let mut boxes = Vec::with_capacity(PIECES as usize + 1);
    boxes.push(middle_of_edge);
    for i in 0..PIECES {
        let Some((p, _)) = rail_over(s, end(i), end(i + 1)) else {
            return Ok(None);
        };
        boxes.push(p);
    }
    let Some(graph) = Graph::about(sheet.net, sheet.over, sheet.foot, &boxes, clear) else {
        return Ok(None);
    };
    let kept = graph
        .height(middle_of_edge, edge, clear)
        .and_then(|(h, _)| sided(h));
    let Some(kept) = kept else {
        return Ok(None);
    };
    let mut walk = Walk {
        s,
        graph,
        clear,
        kept,
        budget,
        stop,
    };
    let (Some(from), Some(to)) = (walk.at(inside)?, walk.at(out)?) else {
        return Ok(None);
    };
    if sided(from.0) != Some(kept) || sided(to.0) != Some(!kept) {
        return Ok(None);
    }
    let Some((bracket, fall)) = walk.first([inside, out])? else {
        return Ok(None);
    };
    let Some((at, place)) = walk.root(bracket, fall)? else {
        return Ok(None);
    };
    let last = if out > inside { place[1] } else { place[0] };
    let rest = (sheet.net, sheet.face, walk.graph.q);
    if !apart(s, [inside, last], clear, rest, walk.budget, stop)? {
        return Ok(None);
    }
    Ok(Some(SheetExit {
        sheet: sheet.net.clone(),
        place,
        at,
    }))
}

/// Row `PF9698`: rail parameters that hold the place where support `s`'s stored rail crosses the
/// cylinder `c`, the one next to `inside` first, where it is proved to cross it once and no more
/// between its parameters `inside` and `out`, from the side `edge` (the edge's middle) is on to the
/// other. `None` where that is not proved.
///
/// The rail is known to `clear`: at the two parameters given back all of that is proved on the kept
/// side and on the other, so a rail that near the stored one crosses between them too (how often is
/// said of the stored one alone). They are narrowed on those proofs only, so where the rail is
/// shallow, or rounding is coarse, they stay as far apart as the place is unknown.
///
/// The height is the distance from the axis less the radius, read on the whole cylinder: no
/// graph is wanted, and no part of the wall is left out. The rail is walked in pieces that share
/// their ends, each halved until its height is proved on one side or proved to change one way all
/// along it. The crossing is one where the pieces come as those on the kept side, then those that
/// go to the other side, then those on it.
///
/// # Errors
///
/// [`Missed::Exhausted`] or [`Missed::Stopped`] where the budget runs out or the call is
/// stopped.
pub(crate) fn crosses_once(
    s: &Support,
    [inside, out]: [f64; 2],
    (edge, clear): (Point3, f64),
    c: &scx_surface::Cylinder,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, Missed> {
    let (o, z) = (c.frame().origin(), ivl(c.frame().z().into()));
    let radius = Ivl::from(c.radius().mm());
    // from the axis square to it, and the height there
    let off = |p: Vec3<Ivl>| {
        let d = p - ivl(o - Point3::ORIGIN);
        let across = d - z * d.dot(z);
        let far = across.x.square() + across.y.square() + across.z.square();
        (across, wider(far.sqrt() - radius, clear))
    };
    let at = |t: f64| rail_over(s, t, t).and_then(|(p, _)| sided(off(p).1));
    let Some(kept) = sided(off(ivl(edge - Point3::ORIGIN)).1) else {
        return Ok(None);
    };
    if !(inside.is_finite() && out.is_finite() && inside != out)
        || at(inside) != Some(kept)
        || at(out) != Some(!kept)
    {
        return Ok(None);
    }
    // the pieces still to walk, the next last; whether the rail has begun to cross
    let mut ahead = vec![([inside, out], 0)];
    let mut crossing = false;
    while let Some(([a, b], halved)) = ahead.pop() {
        stop.check().map_err(|_| Missed::Stopped)?;
        budget.charge(1).map_err(Missed::Exhausted)?;
        let Some((p, v)) = rail_over(s, a, b) else {
            return Ok(None);
        };
        let (across, height) = off(p);
        match sided(height) {
            Some(side) if side == kept && !crossing => continue,
            Some(side) if side != kept => {
                crossing = true;
                continue;
            }
            _ => {}
        }
        // the height's rate has this one's sign: toward the other side all along the piece
        let rate = across.dot(if b > a { v } else { -v });
        if sided(rate) == Some(!kept) {
            crossing = true;
            continue;
        }
        let m = 0.5 * (a + b);
        if halved == HALVINGS || m == a || m == b {
            return Ok(None);
        }
        ahead.push(([m, b], halved + 1));
        ahead.push(([a, m], halved + 1));
    }
    // the place, from either side, on proved sides alone
    let (mut before, mut after) = (inside, out);
    for near in [true, false] {
        let mut open = if near { after } else { before };
        for _ in 0..STEPS {
            stop.check().map_err(|_| Missed::Stopped)?;
            budget.charge(1).map_err(Missed::Exhausted)?;
            let from = if near { &mut before } else { &mut after };
            let m = 0.5 * (*from + open);
            if m == *from || m == open {
                break;
            }
            if at(m) == Some(near == kept) {
                *from = m;
            } else {
                open = m;
            }
        }
    }
    Ok(Some([before, after]))
}

/// The edge an end face has on a rail's support: its curve, the stretch of it, and whether its far
/// end, the one that is not the blend's, is at the stretch's upper parameter.
pub(crate) type OwnEdge<'a> = (&'a Curve, Extent1d, bool);

/// How square to a cylinder's axis a plane is, as the cosine between its normal and the axis, whose
/// section [`ends_on_cylinder`] measures by the turn about the axis. A plane less square cuts two rulings,
/// or an ellipse ten or more times as long as wide, and there only the edge's own side counts.
const ROUND: f64 = 0.1;

/// Row `PF9698`: whether support `s`'s rail is ended by the cylinder `c`: it is proved to cross `c`
/// once ([`crosses_once`], whose arguments these are), and not past the far end of the end face's
/// own edge on the support, where another face goes on from the cylinder and ends the rail.
///
/// Asked on a plane support alone: there the edge is a stretch of the plane's section of the
/// cylinder, however it is written, and the crossing lies on that section too. This is proved
/// of all of the rail over the parameters that hold the crossing, with what it is known to:
///
/// - It is behind the plane through the edge's far end square to the edge there, the end and the
///   direction enclosed from the stored curve.
/// - Where the support is as square to the axis as [`ROUND`], it is within half a turn about the axis
///   from the far end, the way back along the edge. The first does not say so: the plane square to
///   an ellipse need not pass through its centre, and leaves some of what is ahead behind it.
/// - On any other support it is on the edge's side of the plane through the axis square to the
///   support, and so is all of the edge. That plane parts the two rulings of a support along the
///   axis, and the two long sides of an ellipse.
///
/// So the crossing is on the edge, or on the cylinder carried on at the blend's own end. `false`
/// where that is not proved, and on every other support, on which a cylinder may have a second curve
/// near the edge that nothing here tells from the edge's own.
///
/// # Errors
///
/// Those of [`crosses_once`].
pub(crate) fn ends_on_cylinder(
    s: &Support,
    ts: [f64; 2],
    (middle_of_edge, clear): (Point3, f64),
    c: &scx_surface::Cylinder,
    (curve, over, far_up): OwnEdge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let Surface::Plane(on) = s.surface() else {
        return Ok(false);
    };
    let Some([a, b]) = crosses_once(s, ts, (middle_of_edge, clear), c, budget, stop)? else {
        return Ok(false);
    };
    let Some((p, _)) = rail_over(s, a, b) else {
        return Ok(false);
    };
    // `d . v` over all `d` within `clear` of the box
    let reach = |d: Vec3<Ivl>, v: Vec3<Ivl>| wider(d.dot(v), clear * length(&v.to_array()));
    let (t, side) = if far_up {
        (over.max(), Approach::Below)
    } else {
        (over.min(), Approach::Above)
    };
    let end = curve.jet_over::<Ivl, 1>(Ivl::from(t), side);
    let past = reach(p - end.point.to_vec(), end.d[0]);
    if sided(past) != Some(!far_up) {
        return Ok(false);
    }
    let (axis, normal) = (ivl(c.frame().z().into()), ivl(on.frame().z().into()));
    let square = axis.dot(normal);
    let o = ivl(c.frame().origin() - Point3::ORIGIN);
    if square.lo > ROUND || square.hi < -ROUND {
        // the way round the axis at the far end: what is within half a turn that way is ahead
        let round = axis.cross(end.point.to_vec() - o);
        let on = sided(round.dot(if far_up { end.d[0] } else { -end.d[0] }));
        let at = sided(reach(p - end.point.to_vec(), round));
        return Ok(on.is_some() && at == on.map(|x| !x));
    }
    let across = axis.cross(normal);
    let edge = curve.enclose_over(over.min(), over.max()).to_vec();
    let of = sided(reach(edge - o, across));
    Ok(of.is_some() && of == sided(reach(p - o, across)))
}

/// The side of the sheet a height is proved on: whether it is above.
fn sided(h: Ivl) -> Option<bool> {
    if h.is_positive() {
        Some(true)
    } else if (-h).is_positive() {
        Some(false)
    } else {
        None
    }
}

/// The walk along a rail from the kept side to its first crossing ([`first_exit`]).
struct Walk<'a> {
    s: &'a Support,
    graph: Graph<'a>,
    /// How far the stored rail may stand from the exact one, and the tolerance.
    clear: f64,
    /// Whether the kept side is above the sheet.
    kept: bool,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// What a piece of the rail is proved to do.
enum Piece {
    /// It stays on the kept side.
    Stays,
    /// It falls strictly toward the other side, and its end is on neither side or the other.
    /// `by` is the least rate it falls at, over the rail's parameter.
    Falls { past: bool, by: f64 },
    /// Neither is proved.
    Open,
}

impl Walk<'_> {
    /// The relative height of the rail's point at `t`, charged [`Walk::clear`], and the
    /// sheet's parameters under it.
    fn at(&mut self, t: f64) -> Result<Option<(Ivl, Point2)>, Missed> {
        self.stop.check().map_err(|_| Missed::Stopped)?;
        self.budget
            .charge(u64::from(STEPS))
            .map_err(Missed::Exhausted)?;
        Ok(rail_over(self.s, t, t).and_then(|(p, _)| self.graph.height(p, middle(p), self.clear)))
    }

    /// `h` with the kept side above.
    fn up(&self, h: Ivl) -> Ivl {
        if self.kept { h } else { -h }
    }

    /// The first stretch of `[inside, out]` proved to hold a crossing, and one only, with the
    /// kept side proved before it, and the least rate the height falls at over it.
    fn first(&mut self, [inside, out]: [f64; 2]) -> Result<Option<([f64; 2], f64)>, Missed> {
        // the pieces still to walk, the next last; each begins where the one before ended
        let mut ahead = vec![([inside, out], 0)];
        // where the stretch that falls began, and its least rate
        let mut falls: Option<(f64, f64)> = None;
        while let Some(([a, b], halved)) = ahead.pop() {
            match self.piece([a, b])? {
                // (a stretch that falls has not been proved to come back to the kept side:
                // what is proved there of all of `[a, b]` holds of its start)
                Piece::Stays => falls = None,
                Piece::Falls { past, by } => {
                    let (from, least) =
                        falls.map_or((a, by), |(from, least)| (from, by.min(least)));
                    if past {
                        return Ok(Some(([from, b], least)));
                    }
                    falls = Some((from, least));
                }
                Piece::Open => {
                    let m = 0.5 * (a + b);
                    if halved == HALVINGS || m == a || m == b {
                        return Ok(None);
                    }
                    ahead.push(([m, b], halved + 1));
                    ahead.push(([a, m], halved + 1));
                }
            }
        }
        Ok(None)
    }

    fn piece(&mut self, [a, b]: [f64; 2]) -> Result<Piece, Missed> {
        let m = 0.5 * (a + b);
        let (Some((mid, uv)), Some((end, _))) = (self.at(m)?, self.at(b)?) else {
            return Ok(Piece::Open);
        };
        let Some(rate) = rail_over(self.s, a, b).and_then(|(p, v)| self.graph.rate(p, v, uv))
        else {
            return Ok(Piece::Open);
        };
        // the height's change over the way to the end, the kept side up
        let rate = self.up(if b > a { rate } else { -rate });
        let half = [a, b]
            .map(|x| (Ivl::from(x) - Ivl::from(m)).mag())
            .into_iter()
            .fold(0.0, f64::max);
        let all = self.up(mid) + rate * Ivl::new(-half, half);
        if all.is_positive() {
            return Ok(Piece::Stays);
        }
        if rate.hi < 0.0 {
            let (end, by) = (self.up(end), -rate.hi);
            return Ok(if (-end).is_positive() {
                Piece::Falls { past: true, by }
            } else if end.is_positive() {
                // it falls to an end on the kept side, so all of it is
                Piece::Stays
            } else {
                Piece::Falls { past: false, by }
            });
        }
        Ok(Piece::Open)
    }

    /// The stored rail's crossing in `bracket`, by the side of its middle as read, and
    /// parameters in order proved to hold it: what is left of the height there, over the least
    /// rate `fall` it falls at. `None` where the rail over those reaches further than it is
    /// known.
    fn root(&mut self, [from, to]: [f64; 2], fall: f64) -> Result<Option<(f64, [f64; 2])>, Missed> {
        let [mut a, mut b] = [from, to];
        let at = loop {
            let m = 0.5 * (a + b);
            if m == a || m == b {
                break m;
            }
            self.budget.charge(1).map_err(Missed::Exhausted)?;
            let (g, p) = (&self.graph, self.s.surface().point(self.s.rail().point(m)));
            let Some(uv) = g.chart.under(g.sheet, g.q, p) else {
                return Ok(None);
            };
            let h = g.chart.n.dot(p - g.sheet.point(uv));
            if (h > 0.0) == self.kept {
                a = m;
            } else {
                b = m;
            }
        };
        let g = &self.graph;
        let left = rail_over(self.s, at, at).and_then(|(p, _)| g.height(p, middle(p), 0.0));
        let Some((left, _)) = left else {
            return Ok(None);
        };
        let by = (Ivl::from(left.mag()) / Ivl::from(fall)).hi;
        let near = wider(Ivl::from(at), by);
        let place = [near.lo.max(from.min(to)), near.hi.min(from.max(to))];
        let short = by.is_finite()
            && rail_over(self.s, place[0], place[1]).is_some_and(|(p, _)| extent(p) <= self.clear);
        Ok(short.then_some((at, place)))
    }
}

fn middle(p: Vec3<Ivl>) -> Point3 {
    Point3::new(p.x.mid(), p.y.mid(), p.z.mid())
}

/// The uv of `p`'s foot on `sheet`, where `p` lies within `tol` of it.
///
/// # Errors
///
/// [`Missed::Exhausted`] or [`Missed::Stopped`], as [`crosses`].
pub(crate) fn foot_of(
    sheet: &Surface,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, Missed> {
    match sheet.invert(p, None, None, budget, stop) {
        Ok(i) => Ok(Some(i.into_foot())
            .filter(|f| f.distance <= tol)
            .map(|f| f.at)),
        Err(SurfaceError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(Missed::Stopped),
        Err(_) => Ok(None),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::blend::{Side, Support};
    use scx_surface::{Plane, Surface};

    use super::{Sheet, SheetExit, crosses_once, first_exit};
    use scx_curve::{Circle, Curve, Ellipse, Line};
    use scx_num::extent1d::Extent1d;

    /// Where everything is moved by `by`.
    fn moved(p: Point3, by: Vec3) -> Point3 {
        p + by
    }

    /// The net over `[x0, x1] x [-5, 5]`, uv the place across, whose height is the polynomial
    /// of degree 3 at most with the polar form `f` (`f(x, x, x)` its value): exact in its poles.
    fn bowed(f: impl Fn(f64, f64, f64) -> f64, [x0, x1]: [f64; 2], by: Vec3) -> Surface {
        let u = KnotVector::new(3, vec![x0, x0, x0, x0, x1, x1, x1, x1]).unwrap();
        let v = KnotVector::new(1, vec![-5.0, -5.0, 5.0, 5.0]).unwrap();
        let mut poles = Vec::new();
        for [a, b, c] in [[x0; 3], [x0, x0, x1], [x0, x1, x1], [x1; 3]] {
            for y in [-5.0, 5.0] {
                let p = moved(Point3::new((a + b + c) / 3.0, y, f(a, b, c)), by);
                poles.push([p.x, p.y, p.z]);
            }
        }
        let n = NurbsSurface::new(u, v, Net::new(4, 2, poles).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// The straight rail from `a` to `b` (x and z), on the plane y = 0 moved by `by`.
    fn rail(a: [f64; 2], b: [f64; 2], by: Vec3) -> Support {
        // the plane y = 0, its parameters x and z
        let plane = Frame::new(moved(Point3::ORIGIN, by), -Vec3::Y, Vec3::X).unwrap();
        let line =
            Line2::new(Point2::new(a[0], a[1]), Vec2::new(b[0] - a[0], b[1] - a[1])).unwrap();
        let s = Support::new(
            Arc::new(Surface::Plane(Plane::new(plane))),
            Side::Front,
            Curve2::Line(line),
        );
        let at = |t: f64| s.surface().point(s.rail().point(t));
        assert!((at(0.0) - moved(Point3::new(a[0], 0.0, a[1]), by)).length() < 1e-12);
        assert!((at(1.0) - moved(Point3::new(b[0], 0.0, b[1]), by)).length() < 1e-12);
        s
    }

    /// [`first_exit`] on the face over `over` of `sheet`, the edge's middle at `edge`.
    fn found(
        s: &Support,
        ts: [f64; 2],
        (edge, clear): (Point3, f64),
        (sheet, over, foot): (&Surface, [f64; 2], f64),
    ) -> Option<SheetExit> {
        let over = Extent2d::from_bounds(over[0], -5.0, over[1], 5.0).unwrap();
        first_exit(
            s,
            ts,
            (edge, clear),
            &Sheet {
                net: sheet,
                over,
                face: over,
                foot: Point2::new(foot, 0.0),
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn at(s: &Support, t: f64) -> Point3 {
        s.surface().point(s.rail().point(t))
    }

    /// [`found`]'s first crossing, the edge's middle where the rail starts.
    fn exit(
        s: &Support,
        ts: [f64; 2],
        clear: f64,
        sheet: (&Surface, [f64; 2], f64),
    ) -> Option<SheetExit> {
        found(s, ts, (at(s, ts[0]), clear), sheet)
    }

    /// Where the straight rail from `a` to `b` is proved to pass first through the bowed end
    /// `z = c x^2`, on the sheet over `|x| <= over`, the end's vertex at its origin, the rail
    /// known to `clear`.
    fn crosses(c: f64, a: [f64; 2], b: [f64; 2], clear: f64, over: f64) -> Option<f64> {
        let square = |x: f64, y: f64, z: f64| c * (x * y + y * z + z * x) / 3.0;
        let sheet = bowed(square, [-5.0, 5.0], Vec3::ZERO);
        let s = rail(a, b, Vec3::ZERO);
        exit(&s, [0.0, 1.0], clear, (&sheet, [-over, over], 0.0)).map(|e| e.at())
    }

    /// Row `PF9698`: a straight rail against a cylinder of radius 5 about the y axis. It ends past
    /// the wall where it crosses it once; not where it comes in and goes out again, passes it
    /// by, stops short of it, or ends no further past it than the rail is known.
    #[test]
    fn a_rail_past_a_cylinder_crosses_it_once() {
        let axis = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let wall = scx_surface::Cylinder::new(axis, Length::from_mm(5.0), Sense::Forward).unwrap();
        let once = |a: [f64; 2], b: [f64; 2], clear: f64| {
            let s = rail(a, b, Vec3::ZERO);
            let from = (at(&s, 0.0), clear);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            crosses_once(&s, [0.0, 1.0], from, &wall, &mut budget, &stop).unwrap()
        };
        // held about 4 of the 9 along it, and 5 of the 9 back, as near as the rail is known
        let at = |held: Option<[f64; 2]>, x: f64| {
            let [a, b] = held.unwrap();
            a < x / 9.0 && x / 9.0 < b && b - a < 1e-5
        };
        assert!(at(once([0.0, 3.0], [9.0, 3.0], 1e-5), 4.0));
        assert!(at(once([9.0, 3.0], [0.0, 3.0], 1e-5), 5.0));
        assert_eq!(once([-9.0, 3.0], [9.0, 3.0], 1e-5), None);
        assert_eq!(once([0.0, 5.5], [9.0, 5.5], 1e-5), None);
        assert_eq!(once([0.0, 3.0], [3.9, 3.0], 1e-5), None);
        assert_eq!(once([0.0, 0.0], [5.0 + 1e-6, 0.0], 1e-5), None);
    }

    /// The rail from `a` to `b` in the plane with the frame `on`, ended or not by the cylinder of
    /// radius 5 about the axis `axis`, whose edge on that plane is `own`.
    fn ended(on: Frame, [a, b]: [[f64; 2]; 2], axis: Frame, own: super::OwnEdge<'_>) -> bool {
        let line = Line2::new(Point2::new(a[0], a[1]), Vec2::new(b[0] - a[0], b[1] - a[1]));
        let plane = Arc::new(Surface::Plane(Plane::new(on)));
        let s = Support::new(plane, Side::Front, Curve2::Line(line.unwrap()));
        let wall = scx_surface::Cylinder::new(axis, Length::from_mm(5.0), Sense::Forward).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let from = (at(&s, 0.0), 1e-5);
        super::ends_on_cylinder(&s, [0.0, 1.0], from, &wall, own, &mut budget, &stop).unwrap()
    }

    /// Row `PF9698` (review 1319M): the end face's edge is 0.4995 long from the blend's end. A rail
    /// that crosses the cylinder on it, or before it, is ended there; one that crosses past its far
    /// end is not, nor one so shallow that where it crosses is not known to be short of it. The same
    /// near the origin and 2^30 out, where a point read off the rail is on the cylinder 0.001 too soon.
    #[test]
    fn a_rail_past_the_far_end_of_a_cylinders_edge_is_not_ended_there() {
        for h in [0.0, f64::from(1_u32 << 30)] {
            let on = Frame::new(Point3::new(h, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
            let axis = Frame::new(Point3::new(h - 5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            for up in [true, false] {
                let way = if up { Vec3::Z } else { -Vec3::Z };
                let edge = Curve::Line(Line::new(Point3::new(h, 0.0, 0.0), way).unwrap());
                let over = if up { [0.0, 0.4995] } else { [-0.4995, 0.0] };
                let over = Extent1d::new(over[0], over[1]).unwrap();
                let ends = |rail| ended(on, rail, axis, (&edge, over, up));
                let across = |z: f64| ends([[2.0, z - 0.1], [-2.0, z + 0.1]]);
                assert!(across(0.3) && across(0.499) && across(-0.2), "{h} {up}");
                assert!(!across(0.5) && !across(0.6) && !across(3.0), "{h} {up}");
                // crosses at 0.5
                assert!(!ends([[0.000_05, 0.0], [-0.000_05, 1.0]]), "{h} {up}");
            }
        }
    }

    /// Row `PF9698` (review 1320X): the edge's far end is at z = 0.499969482421875 exactly, read off
    /// a line that starts 3 * 2^37 below as 0.5. A rail that crosses at 0.499985 is past it.
    #[test]
    fn a_far_end_read_off_a_line_from_afar_is_not_rounded_past_the_crossing() {
        let on = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let axis = Frame::new(Point3::new(-5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        for h in [0.0, f64::from(1_u32 << 31) * 64.0] {
            for up in [true, false] {
                let k = if up { 1.0 } else { -1.0 };
                let from = Point3::new(0.0, 0.0, -3.0 * h);
                let edge = Curve::Line(Line::new(from, Vec3::Z * (3.0 * k)).unwrap());
                let far = h + 5461.0 / 32768.0;
                let over = if up { [h, far] } else { [-far, -h] };
                let over = Extent1d::new(over[0], over[1]).unwrap();
                let across = |z: f64| {
                    let rail = [[2.0, z - 0.1], [-2.0, z + 0.1]];
                    ended(on, rail, axis, (&edge, over, up))
                };
                assert!(!across(0.499_985), "{h} {up}");
                assert!(across(0.49), "{h} {up}");
            }
        }
    }

    /// Row `PF9698` (review 1320X): a plane along the axis cuts the cylinder in two rulings 0.04
    /// apart, and the edge is on the one at x = 0. A rail along them that crosses the other one is
    /// not ended there, however long the stretch that holds its crossing; one that crosses the
    /// edge's own is. The same where the plane leans 1e-6 and the two are sides of one ellipse.
    #[test]
    fn a_rail_that_crosses_the_other_ruling_is_not_ended_there() {
        let deep = (25.0_f64 - 0.0004).sqrt();
        for lean in [0.0, 1e-6] {
            let on = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
            let up = Vec3::new(0.0, lean, 1.0);
            let axis = Frame::new(Point3::new(-0.02, deep, 0.0), up, Vec3::X).unwrap();
            for up in [true, false] {
                let way = if up { Vec3::Z } else { -Vec3::Z };
                let edge = Curve::Line(Line::new(Point3::ORIGIN, way).unwrap());
                let over = if up { [0.0, 1.0] } else { [-1.0, 0.0] };
                let over = Extent1d::new(over[0], over[1]).unwrap();
                let ends = |rail| ended(on, rail, axis, (&edge, over, up));
                for dz in [0.3, 0.01] {
                    assert!(!ends([[-0.044, 0.0], [-0.036, dz]]), "{lean} {up} {dz}");
                    assert!(ends([[0.004, 0.0], [-0.004, dz]]), "{lean} {up} {dz}");
                }
            }
        }
    }

    /// Row `PF9698` (review 1319M): on an arc of 100 degrees the crossing may be anywhere up to half
    /// a turn back from the far end: on the arc, or on the circle carried on at the blend's end. At
    /// -100 degrees it is nearer that end, but no more than 160 past the far one.
    #[test]
    fn a_rail_round_a_cylinder_from_its_arc_is_not_ended_there() {
        let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let circle =
            Curve::Circle(Circle::new(flat, Length::from_mm(5.0), Sense::Forward).unwrap());
        let arc = Extent1d::new(0.0, 100.0_f64.to_radians()).unwrap();
        let ends = |degrees: f64| {
            let (y, x) = scx_num::fmath::sin_cos(degrees.to_radians());
            let rail = [[3.0 * x, 3.0 * y], [7.0 * x, 7.0 * y]];
            ended(flat, rail, flat, (&circle, arc, true))
        };
        assert!([-79.0, -10.0, 50.0, 99.0].into_iter().all(ends));
        assert!(![101.0, 180.0, 230.0, 260.0].into_iter().any(ends));
    }

    /// Row `PF9698` (review 1322D): a plane oblique to the axis cuts an ellipse of semi-axes 13 and 5,
    /// `(13 cos t, 5 sin t)`, and the edge runs on it from -90 degrees to its far end at -30. At 90,
    /// 120 degrees ahead, and at 67.38 the rail is behind the plane square to the edge at that end,
    /// but past the end. On the edge, and round past the blend's end, it is not. The same with the
    /// ellipse, and with the axis, the other way round.
    #[test]
    fn a_rail_ahead_on_an_oblique_ellipse_is_not_ended_there() {
        let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let [long, short] = [13.0, 5.0].map(Length::from_mm);
        for lean in [1.0, -1.0] {
            let lean = Vec3::new(12.0, 0.0, 5.0) * lean;
            let axis = Frame::new(Point3::ORIGIN, lean, Vec3::Y).unwrap();
            for up in [true, false] {
                let sense = if up { Sense::Forward } else { Sense::Reversed };
                let edge = Curve::Ellipse(Ellipse::new(flat, long, short, sense).unwrap());
                let over = if up { [-90.0, -30.0] } else { [30.0, 90.0] };
                let over = over.map(f64::to_radians);
                let over = Extent1d::new(over[0], over[1]).unwrap();
                let ends = |degrees: f64| {
                    let (y, x) = scx_num::fmath::sin_cos(degrees.to_radians());
                    let rail = [0.6, 1.4].map(|k| [13.0 * k * x, 5.0 * k * y]);
                    ended(flat, rail, axis, (&edge, over, up))
                };
                for (degrees, back) in [
                    (90.0, false),
                    (67.38, false),
                    (-20.0, false),
                    (-60.0, true),
                    (-120.0, true),
                ] {
                    assert_eq!(ends(degrees), back, "{degrees} {up} {lean:?}");
                }
            }
        }
    }

    /// Row `PF7438`: a rail along `z = 0.1 - 0.2 x` meets the bowed end `z = 0.1 x^2` at
    /// `x = sqrt(2) - 1` (the root of `x^2 + 2 x - 1`), between its ends at -0.5 and 1.
    #[test]
    fn a_rail_through_a_bowed_end_is_cut_there() {
        let z = |x: f64| 0.1 - 0.2 * x;
        let root = 2.0_f64.sqrt() - 1.0;
        let at = |got: Option<f64>, a: f64, b: f64, x: f64| {
            let t = got.unwrap();
            assert!((a + (b - a) * t - x).abs() < 1e-12, "{t}");
        };
        let ends = |a: f64, b: f64| ([a, z(a)], [b, z(b)]);
        let (a, b) = ends(-0.5, 1.0);
        at(crosses(0.1, a, b, 1e-5, 5.0), -0.5, 1.0, root);
        // the same the other way round, and through a flat net
        at(crosses(0.1, b, a, 1e-5, 5.0), 1.0, -0.5, root);
        at(crosses(0.0, a, b, 1e-5, 5.0), -0.5, 1.0, 0.5);
        // stopped short of the root: no crossing
        assert_eq!(crosses(0.1, a, [0.4, z(0.4)], 1e-5, 5.0), None);
    }

    /// Row `PF7438`: what is not a proved crossing is none. The tangent at the bottom touches
    /// at one point; the chord `z = 0.1` leaves and comes back (roots -1 and 1), its ends on
    /// one side.
    #[test]
    fn a_touch_and_two_roots_are_no_exit() {
        assert_eq!(crosses(0.1, [-0.5, 0.0], [0.5, 0.0], 1e-5, 5.0), None);
        assert_eq!(crosses(0.1, [-1.2, 0.1], [1.2, 0.1], 1e-5, 5.0), None);
        // the plane through the vertex has these ends on opposite sides, the surface has not
        assert_eq!(crosses(0.1, [-1.0, 0.05], [1.0, -0.05], 1e-5, 5.0), None);
    }

    /// Row `PF7438`: a rail is on a side where it stands further off than it is known to. Over
    /// the flat end its height is its distance, 1e-4 at the far end.
    #[test]
    fn an_end_nearer_than_the_rail_is_known_is_on_no_side() {
        let to = |clear: f64| crosses(0.0, [0.0, 0.5], [0.0, -1e-4], clear, 5.0);
        assert!(to(0.99e-4).is_some());
        assert_eq!(to(1.01e-4), None);
    }

    /// Row `PF7438`: a surface that stops within the rail's reach proves nothing, and the reach
    /// is the rail's with its error round it: here to x = 1 and 1e-5 more.
    #[test]
    fn a_surface_that_stops_short_decides_nothing() {
        let z = |x: f64| 0.1 - 0.2 * x;
        let to = |c: f64, over: f64| crosses(c, [-0.5, z(-0.5)], [1.0, z(1.0)], 1e-5, over);
        assert_eq!(to(0.1, 0.9), None);
        assert_eq!(to(0.0, 1.0 + 0.9e-5), None);
        assert!(to(0.0, 1.0 + 1.1e-5).is_some());
    }

    /// The end `z = 0.5 (x - 0.252)(x - 0.274)(x - 0.75)` (review 1229D), in its polar form.
    fn cubic(x: f64, y: f64, z: f64) -> f64 {
        let r = [0.252, 0.274, 0.75];
        let (s1, s2, s3) = (
            r[0] + r[1] + r[2],
            r[0] * r[1] + r[1] * r[2] + r[2] * r[0],
            r[0] * r[1] * r[2],
        );
        0.5 * (x * y * z - s1 * (x * y + y * z + z * x) / 3.0 + s2 * (x + y + z) / 3.0 - s3)
    }

    /// Row `PF7438` (review 1229D): the straight rail `z = 0` passes the cubic end three times
    /// between its ends, whose sides are opposite. The first exit is at 0.252, 2.9e-5 deep at
    /// most, and is the one found; from the other end it is the one at 0.75. A rail known no
    /// better than that depth has no first exit to find. The same where it all stands a metre
    /// and more off.
    #[test]
    fn the_first_of_three_crossings_is_the_exit() {
        assert!(cubic(0.25, 0.25, 0.25) < -1.1e-5 && cubic(0.263, 0.263, 0.263) > 2.9e-5);
        for by in [Vec3::ZERO, Vec3::new(1300.0, -2700.0, 900.0)] {
            let sheet = bowed(cubic, [-1.0, 2.0], by);
            let s = rail([0.0, 0.0], [1.0, 0.0], by);
            let to = |ts: [f64; 2], clear: f64| exit(&s, ts, clear, (&sheet, [-1.0, 2.0], 0.263));
            // (its slope there is 0.0055, so rounding a metre off moves it by 1e-10)
            let first = to([0.0, 1.0], 1e-6).unwrap();
            assert!((first.at() - 0.252).abs() < 1e-9, "{first:?}");
            let [a, b] = first.place;
            assert!(
                a <= first.at() && first.at() <= b && b - a < 1e-6,
                "{first:?}"
            );
            assert!(first.is(&s, 0.252, 1e-6));
            assert!(!first.is(&s, 0.274, 1e-6) && !first.is(&s, 0.75, 1e-6));
            let back = to([1.0, 0.0], 1e-6).unwrap();
            assert!((back.at() - 0.75).abs() < 1e-9, "{back:?}");
            assert_eq!(to([0.0, 1.0], 1e-4), None);
        }
    }

    /// Row `PF7438` (review 1229D): pieces that share their ends leave no gap, whichever way
    /// the rail is walked and wherever in it the crossing is: at 0.3 in [0.1, 0.9], where a
    /// step added to a piece's start falls short of the next one's.
    #[test]
    fn a_crossing_where_two_pieces_meet_is_found() {
        let sheet = bowed(|_, _, _| 0.0, [-5.0, 5.0], Vec3::ZERO);
        for i in 1..8 {
            let x = 0.1 + 0.8 * (f64::from(i) / 8.0);
            let s = rail([0.0, x], [1.0, x - 1.0], Vec3::ZERO);
            for ts in [[0.1, 0.9], [0.9, 0.1]] {
                let e = exit(&s, ts, 1e-5, (&sheet, [-5.0, 5.0], 0.0)).unwrap();
                assert!((e.at() - x).abs() < 1e-12, "{e:?}");
            }
        }
    }

    /// The net extruded along y over `v` in [-5, 5], its section the Bezier curve of the poles
    /// `xz` over `u` in `[u0, u1]`.
    fn folded(xz: &[[f64; 2]], [u0, u1]: [f64; 2]) -> Surface {
        let p = xz.len() - 1;
        let u = KnotVector::new(p, [vec![u0; p + 1], vec![u1; p + 1]].concat()).unwrap();
        let v = KnotVector::new(1, vec![-5.0, -5.0, 5.0, 5.0]).unwrap();
        let poles = xz
            .iter()
            .flat_map(|&[x, z]| [[x, -5.0, z], [x, 5.0, z]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(p + 1, 2, poles).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// Row `PF7438` (review 1233S): the end `(u (u - 1) (u - 2) / 2, v, u^2)` folds over its
    /// vertex at `u = 0`, and the rail `(0, 0, 5 - 6 t)` meets it at `u` 2, 1 and 0 (t 1/6, 2/3,
    /// 5/6). The sheet at the vertex holds the last alone, and the rest of the face is met
    /// before it: nothing is proved. The same end cut off at `u = 0.5` is met there only, and that is
    /// proved.
    #[test]
    fn a_fold_of_the_end_met_before_the_sheet_at_the_vertex_is_no_first_exit() {
        let sheet = folded(
            &[
                [-0.9375, 0.25],
                [1.9375, -0.75],
                [-1.9375, 1.25],
                [0.9375, 6.25],
            ],
            [-0.5, 2.5],
        );
        for (u, z) in [(0.0, 0.0), (1.0, 1.0), (2.0, 4.0)] {
            let p = sheet.point(Point2::new(u, 0.0));
            assert!((p - Point3::new(0.0, 0.0, z)).length() < 1e-14, "{p:?}");
        }
        let s = rail([0.0, 5.0], [0.0, -1.0], Vec3::ZERO);
        let on = |over: [f64; 2]| {
            let net = (&sheet, over, 0.0);
            found(&s, [0.0, 1.0], (at(&s, 0.0), 1e-5), net)
        };
        assert_eq!(on([-0.5, 2.5]), None);
        let cut = on([-0.5, 0.5]).unwrap();
        assert!((cut.at() - 5.0 / 6.0).abs() < 1e-12, "{cut:?}");
    }

    /// Row `PF7438` (review 1233S): along the rail `(t, 0, 1.5e-5 (1 - 2 t))`, which crosses the
    /// flat end at t 0.5, a point 0.25 mm short of the crossing is 0.75e-5 off the end. The
    /// place along the rail tells them apart.
    #[test]
    fn a_point_near_the_end_but_not_at_the_crossing_is_not_it() {
        let sheet = bowed(|_, _, _| 0.0, [-5.0, 5.0], Vec3::ZERO);
        let s = rail([0.0, 1.5e-5], [1.0, -1.5e-5], Vec3::ZERO);
        let e = exit(&s, [0.0, 1.0], 1e-5, (&sheet, [-5.0, 5.0], 0.0)).unwrap();
        assert!((e.at() - 0.5).abs() < 1e-9, "{e:?}");
        assert!(e.is(&s, 0.5, 2e-5) && e.is(&s, 0.5 + 1.9e-5, 2e-5));
        for t in [0.25, 0.5 - 2.1e-5, 0.5 + 2.1e-5, 0.75] {
            assert!(!e.is(&s, t, 2e-5), "{t}");
        }
    }

    /// Row `PF7438` (review 1233S): 2^22 mm up, a rail that falls 2^-14 mm over 8 mm crosses the
    /// flat end where the heights' rounding hides it for 6e-5 mm of the way, further than the
    /// rail is known: no place is given.
    #[test]
    fn a_crossing_lost_in_rounding_along_a_shallow_rail_is_none() {
        let up = Vec3::new(0.0, 0.0, 4_194_304.0);
        let sheet = bowed(|_, _, _| 0.0, [-8.0, 16.0], up);
        let fall = 1.0 / 32_768.0;
        let to = |by: Vec3, fall: f64| {
            let s = rail([0.0, fall], [8.0, -fall], by);
            exit(&s, [0.0, 1.0], 1e-5, (&sheet, [-8.0, 16.0], 4.0))
        };
        assert_eq!(to(up, fall), None);
        // a steep one is placed there
        assert!(to(up, 4.0).is_some());
    }

    /// Row `PF7438` (review 1233S): the kept side is the edge's. A rail that starts on the other
    /// side of the end than the edge's middle, or whose edge is on neither, has no exit.
    #[test]
    fn a_rail_that_starts_past_the_end_has_no_exit() {
        let sheet = bowed(|_, _, _| 0.0, [-5.0, 5.0], Vec3::ZERO);
        let s = rail([0.0, 1.0], [1.0, -1.0], Vec3::ZERO);
        let from = |z: f64| {
            let edge = Point3::new(0.5, 0.5, z);
            found(&s, [0.0, 1.0], (edge, 1e-5), (&sheet, [-5.0, 5.0], 0.0))
        };
        assert!(from(0.5).is_some());
        assert_eq!(from(-0.5), None);
        assert_eq!(from(0.0), None);
    }
}
