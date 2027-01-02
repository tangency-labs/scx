// Written for solidcorex. Apache-2.0.
//! Where a way through a face's uv lies against the face's region, asked of the way itself and not of
//! a box around it ([`crate::CellSides::side_of_way_by`]).
//!
//! A cell beside a boundary curve is as wide as the way bends in it, so a way that runs a hair beside a
//! curved edge is told from it by boxes only in pieces as short as the hair is thin. Here the two curves
//! are compared along each other. Over a piece of the way, in the frame of its chord (`x` along it, `y`
//! across), the pcurve is taken at a parameter `t0(s)`, a cubic near the foot abreast. The difference
//! `D(s) = c(s) - p(t0(s))` is expanded about the piece's middle, its last derivative enclosed
//! ([`ORDER`]): what the two bend alike cancels in it.
//!
//! **Why that proves them apart.** Let the pcurve's `x'` keep off zero over a window that holds every
//! `t0`, and let its slope `|y' / x'|` be at most `k` there. Were a point `c(s) + d` of the tube about the
//! way the pcurve's point at some `t` of the window, the mean value over `t0..t` would give
//! `D_y + d_y = m (D_x + d_x)` with `|m| <= k`, so `|D_y| <= |d_y| + k (|D_x| + |d_x|)`. Where `|D_y|` is
//! more than that all along the piece, the tube meets the pcurve nowhere in the window. The rest of the
//! pcurve is told apart by boxes. The way is halved where neither shows it.
//!
//! No piece of the boundary meets the tube then, so all of it is on one side, and its middle's side is
//! the answer. What is not shown is [`UvSide::Near`].

use core::f64::consts::TAU;

use scx_curve::{Curve, Curve2, OnChart};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::CurveJet2;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::id::EdgeId;
use crate::record::EdgeUse;

use super::{
    Boundary, Enclosed, Extent2d, FaceRecord, Lifts, P, Payer, READ_PER_UNIT, Src, UseGeom, UvSide,
    axis_side, box_ivl, part_work,
};

/// The most steps of one question: a way not told by then is read as near the boundary.
const STEPS: u32 = 256;
/// How many times a way is halved toward a corner it passes.
const HALVINGS: u32 = 12;
/// The order of the derivative that is enclosed over a piece, and how many below it are read at its middle.
/// What two arcs of radius `r` a gap apart leave of a piece `h` long at the last is about `h^6 / r^5`, so a
/// piece grows with the sixth root of the gap.
const ORDER: usize = 5;
const BELOW: usize = ORDER - 1;
/// How far from abreast a foot may be, as a share of the piece: the way is cut beside a pcurve's end then.
/// What is left of it is a length along the piece that counts across it by the slope, so it has to be well
/// under the gaps told.
const SLACK: f64 = 1e-9;
/// How many times a way is halved to show it on the boundary.
const ON_HALVINGS: u32 = 4;
/// A rounding of a parameter, as a share of it: a stretch of one formula is held in by twice this.
const ROUNDED: f64 = 5e-14;
/// Newton's steps to a foot. A foot only steers what is compared.
const FOOT_STEPS: usize = 12;
/// Newton's steps to a crossing, and the sine of the angle from which on two ways are said to cross.
const CROSS_STEPS: usize = 6;
const ACROSS: f64 = 0.05;

/// A cubic in a face's uv and how far from it the way it stands for may lie.
#[derive(Debug, Clone, Copy)]
pub struct UvWay {
    /// The cubic's Bezier points.
    pub controls: [Point2; 4],
    /// The part of the cubic asked for, within `[0, 1]`.
    pub over: [f64; 2],
    /// How far the way may lie from the cubic in `u` and in `v`.
    pub off: [f64; 2],
    /// The most `u` and the most `v` change over a unit of length on the surface near the way: what a
    /// pcurve's own recorded bound comes to in uv.
    pub per_length: [f64; 2],
}

/// Edges whose pcurves a way is told from as they stand ([`crate::CellSides::side_of_way_beside_by`]).
#[derive(Clone, Copy)]
pub struct AsDrawn<'a> {
    /// Whether an edge is one of them.
    pub edges: &'a dyn Fn(EdgeId) -> bool,
    /// The largest recorded bound of a use of one, a length: a use with a larger one is kept clear of by it,
    /// as any other.
    pub most: f64,
}

impl AsDrawn<'_> {
    /// Whether the way is told from the pcurve of `u` as it stands.
    fn takes(&self, u: &EdgeUse) -> bool {
        own_bound(u) <= self.most && (self.edges)(u.edge)
    }
}

/// How near the boundary a way is asked to be ([`crate::CellSides::is_way_on_boundary_by`]).
#[derive(Debug, Clone, Copy)]
pub struct OnBoundary {
    /// The most any point may lie from the boundary on the surface, a length.
    pub most: f64,
    /// How far on the surface the way may lie from its cubic, a length.
    pub off: f64,
    /// The most a length on the surface changes over a unit of `u` and of `v`, at every place within
    /// `reach` of the way in `u` and in `v`.
    pub length_per: [f64; 2],
    /// See [`Self::length_per`].
    pub reach: [f64; 2],
}

/// The way as one lift of it is compared: its cubic moved by `shift`.
struct Lifted<'a> {
    curve: &'a Curve2,
    shift: [Ivl; 2],
    off: [f64; 2],
}

/// A piece of the way compared with a pcurve along it.
struct Compared {
    /// The chord's direction.
    along: Vec2,
    /// How far the way lies from the pcurve at the parameter that runs with it, along and across.
    off: [Ivl; 2],
    /// Those parameters, where the piece starts, near its middle and where it ends.
    feet: [f64; 3],
    /// All the parameters compared at: a rounding past the feet.
    reach: Ivl,
    /// The points the piece starts and ends at, moved with the lift.
    ends: [Point2; 2],
    /// Where those two lie along the chord, enclosed.
    spread: [Ivl; 2],
    /// Whether the way is proved to run on along its chord all over the piece.
    onward: bool,
}

/// What the comparison of a piece of the way with a stretch of a pcurve shows.
enum Beside {
    /// Apart from all of the pcurve over this window.
    Clear([f64; 2]),
    /// The tube is met, or as good as met: no halving will show it apart.
    Met,
    /// Not shown; the way is best cut at the place named.
    Open(Option<f64>),
}

impl Boundary {
    /// Where all of `way` lies ([`crate::CellSides::side_of_way_by`]); `None` too where `pay` ends it.
    pub(super) fn side_way_paid(
        &self,
        rec: &FaceRecord,
        (way, as_drawn): (&UvWay, Option<AsDrawn<'_>>),
        kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Option<UvSide> {
        let tree = self.tree.as_ref().filter(|_| self.decided)?;
        let [a, b] = way.over;
        let [du, dv] = way.off;
        let sizes = [du, dv, way.per_length[0], way.per_length[1]];
        if !(0.0 <= a && a < b && b <= 1.0 && sizes.iter().all(|x| x.is_finite() && *x >= 0.0)) {
            return None;
        }
        if !pay.takes(|| 1) {
            return None;
        }
        let curve = way.curve()?;
        let drawn = curve.enclose_over(a, b);
        if !(drawn.x.is_finite() && drawn.y.is_finite()) {
            return None;
        }
        // the middle read for the side is a rounded point of the cubic
        let round = |x: Ivl| 16.0 * f64::EPSILON * x.mag();
        let off = [round_up(du + round(drawn.x)), round_up(dv + round(drawn.y))];
        let boxed = grown(drawn, off);
        let dom = rec.surface.domain();
        if tree.w_in == 0 {
            for (d, x) in [(dom.u, boxed.x), (dom.v, boxed.y)] {
                if axis_side(d, x.lo) != UvSide::Inside || axis_side(d, x.hi) != UvSide::Inside {
                    return Some(UvSide::Near);
                }
            }
        }
        let Some(hull) = tree.hull else {
            return Some(UvSide::Inside);
        };
        let ends = |x: Ivl| [x.lo, x.hi];
        let us = Lifts::over(dom.u, ends(boxed.x), [hull.min().x, hull.max().x])?;
        let vs = Lifts::over(dom.v, ends(boxed.y), [hull.min().y, hull.max().y])?;
        if !pay.stores(|| 1 + (us.len() + vs.len()) / READ_PER_UNIT) {
            return None;
        }
        let zero = Ivl::from(0.0);
        let turns = |l: Lifts| {
            let of = Lifts { of: zero, ..l };
            of.list()
        };
        let (us, vs) = (turns(us), turns(vs));
        let mut steps = STEPS;
        for &u in &us {
            for &v in &vs {
                let lifted = Lifted {
                    curve: &curve,
                    shift: [u, v],
                    off,
                };
                if !self.lift_clear(rec, &lifted, (way, as_drawn), &mut steps, pay)? {
                    return Some(UvSide::Near);
                }
            }
        }
        self.side_paid(rec, curve.point(0.5 * (a + b)), kept, pay)
    }

    /// Whether one lift of the way is proved apart from every piece of the boundary; `None` where `pay`
    /// ends it.
    fn lift_clear(
        &self,
        rec: &FaceRecord,
        lifted: &Lifted<'_>,
        (way, drawn): (&UvWay, Option<AsDrawn<'_>>),
        steps: &mut u32,
        pay: &mut impl Payer,
    ) -> Option<bool> {
        let tree = self.tree.as_ref()?;
        let per = way.per_length;
        // the widest tube of all, for the walk down the boxes: each pcurve's own bound is on it
        for run in &tree.runs {
            // the largest bound of the loop, a read of its uses
            let uses = &rec.loops.get(run.lp as usize)?.uses;
            if !pay.stores(|| 1 + uses.len() / READ_PER_UNIT) {
                return None;
            }
            let most = uses.iter().map(own_bound).fold(0.0, f64::max);
            let boxed = lifted.boxed(way.over, widened(lifted.off, most, per));
            let mut nodes = vec![run.root];
            // the parts met, use by use: a loop's pieces are in its uses' order
            let mut met: Vec<(u32, Vec<[f64; 2]>)> = Vec::new();
            while let Some(at) = nodes.pop() {
                if !pay.stores(|| 1) {
                    return None;
                }
                let n = tree.nodes.get(at as usize)?;
                if apart(ivls(n.bx), boxed) {
                    continue;
                }
                if n.right != 0 {
                    nodes.push(n.right);
                    nodes.push(at + 1);
                    continue;
                }
                for i in n.first..n.end {
                    if !pay.stores(|| 1) {
                        return None;
                    }
                    let piece = tree.pieces.get(i as usize)?;
                    if apart(ivls(piece.bx), boxed) {
                        continue;
                    }
                    match piece.src {
                        Src::Gap => {
                            let tube = widened(lifted.off, most, per);
                            if !lifted.clear_of_box(way.over, tube, ivls(piece.bx), steps, pay)? {
                                return Some(false);
                            }
                        }
                        Src::Part { us, lo, hi, .. } => match met.last_mut() {
                            Some((u, parts)) if *u == us => parts.push([lo, hi]),
                            _ => met.push((us, vec![[lo, hi]])),
                        },
                    }
                }
            }
            for (us, parts) in met {
                let u = uses.get(us as usize)?;
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    return Some(false);
                };
                if drawn.is_some() && !pay.stores(|| 1) {
                    return None;
                }
                let tube = if drawn.is_some_and(|d| d.takes(u)) {
                    lifted.off
                } else {
                    widened(lifted.off, own_bound(u), per)
                };
                let whole = ran_on(curve, [interval.min(), interval.max()]);
                if !lifted.clear_of(way.over, tube, (curve, whole), parts, steps, pay)? {
                    return Some(false);
                }
            }
        }
        Some(true)
    }
}

impl Boundary {
    /// Whether every point `way` stands for is proved within `within.most` of the boundary on the surface
    /// ([`crate::CellSides::is_way_on_boundary_by`]); `None` where `pay` ends it.
    pub(super) fn way_on_paid(
        &self,
        rec: &FaceRecord,
        way: &UvWay,
        within: &OnBoundary,
        pay: &mut impl Payer,
    ) -> Option<bool> {
        let Some(tree) = self.tree.as_ref().filter(|_| self.decided) else {
            return Some(false);
        };
        let (Some(curve), Some(hull)) = (way.curve(), tree.hull) else {
            return Some(false);
        };
        if !pay.takes(|| 1) {
            return None;
        }
        let dom = rec.surface.domain();
        let mut steps = STEPS;
        let [u_room, v_room] = within.reach;
        // a foot this far from abreast adds as much to the distance, no more
        let slack = 0.1 * u_room.min(v_room);
        let mut left = vec![(way.over, ON_HALVINGS)];
        'pieces: while let Some(([a, b], depth)) = left.pop() {
            if !step(&mut steps, 1, pay)? {
                return Some(false);
            }
            // the parts of the boundary at the piece's middle, each a place to compare it with
            let m = 0.5 * (a + b);
            let p = curve.point(m);
            let about = |x: f64, d: f64| [round_down(x - d), round_up(x + d)];
            let (bu, bv) = (about(p.x, u_room), about(p.y, v_room));
            let (Some(us), Some(vs)) = (
                Lifts::over(dom.u, bu, [hull.min().x, hull.max().x]),
                Lifts::over(dom.v, bv, [hull.min().y, hull.max().y]),
            ) else {
                return Some(false);
            };
            if !pay.stores(|| 1 + (us.len() + vs.len()) / READ_PER_UNIT) {
                return None;
            }
            let zero = Ivl::from(0.0);
            let (us, vs) = (
                Lifts { of: zero, ..us }.list(),
                Lifts { of: zero, ..vs }.list(),
            );
            let mut cut = None;
            for shift in us.iter().flat_map(|&u| vs.iter().map(move |&v| [u, v])) {
                let [u, v] = shift;
                let lifted = Lifted {
                    curve: &curve,
                    shift,
                    off: way.off,
                };
                let boxed = Point2::new(Ivl::new(bu[0], bu[1]) + u, Ivl::new(bv[0], bv[1]) + v);
                for run in &tree.runs {
                    let mut nodes = vec![run.root];
                    while let Some(at) = nodes.pop() {
                        if !pay.stores(|| 1) {
                            return None;
                        }
                        let Some(n) = tree.nodes.get(at as usize) else {
                            return Some(false);
                        };
                        if apart(ivls(n.bx), boxed) {
                            continue;
                        }
                        if n.right != 0 {
                            nodes.push(n.right);
                            nodes.push(at + 1);
                            continue;
                        }
                        for i in n.first..n.end {
                            if !pay.stores(|| 1) {
                                return None;
                            }
                            let Some(piece) = tree.pieces.get(i as usize) else {
                                return Some(false);
                            };
                            let Src::Part { us, lo, hi, .. } = piece.src else {
                                continue;
                            };
                            if apart(ivls(piece.bx), boxed) {
                                continue;
                            }
                            let Some(u) = (rec.loops.get(run.lp as usize))
                                .and_then(|l| l.uses.get(us as usize))
                            else {
                                return Some(false);
                            };
                            let UseGeom::Pcurve { curve: p, interval } = &u.geom else {
                                continue;
                            };
                            if !step(
                                &mut steps,
                                part_work(p, lo, hi) + compare_work(p, lo, hi),
                                pay,
                            )? {
                                return Some(false);
                            }
                            let whole = ran_on(p, [interval.min(), interval.max()]);
                            match lifted.compared([a, b], (p, whole), [lo, hi], slack) {
                                Ok(c) => {
                                    if within.holds(&c, (p, whole), own_bound(u), pay)? {
                                        continue 'pieces;
                                    }
                                }
                                Err(at) => cut = cut.or(at),
                            }
                        }
                    }
                }
            }
            let m = cut.unwrap_or(m);
            if depth == 0 || !(a < m && m < b) {
                return Some(false);
            }
            left.push(([m, b], depth - 1));
            left.push(([a, m], depth - 1));
        }
        Some(true)
    }
}

impl OnBoundary {
    /// Whether the way compared in `c` is this near the pcurve `p` all along, whose own bound is `bound`.
    ///
    /// How far the two are apart along the chord is no distance where the pcurve has a point abreast:
    /// while its speed along the chord keeps off zero over a window that reaches far enough to both
    /// sides, it has one, and lies no farther across from it than `|D_y| + k |D_x|` (module docs).
    /// `None` where `pay` ends it.
    fn holds(
        &self,
        c: &Compared,
        (p, [first, last]): (&Curve2, [f64; 2]),
        bound: f64,
        pay: &mut impl Payer,
    ) -> Option<bool> {
        let [x, y] = c.off.map(|x| Ivl::from(x.mag()));
        let near = |x: Ivl, y: Ivl| {
            let (cx, cy) = (Ivl::from(c.along.x.abs()), Ivl::from(c.along.y.abs()));
            // the chord's direction is a rounding off a unit long
            let unit = cx.square() + cy.square();
            let (u, v) = ((x * cx + y * cy) / unit, (x * cy + y * cx) / unit);
            let [per_u, per_v] = self.length_per.map(Ivl::from);
            let [reach_u, reach_v] = self.reach;
            u.hi <= reach_u
                && v.hi <= reach_v
                && (u * per_u + v * per_v + Ivl::from(self.off) + Ivl::from(bound)).hi <= self.most
        };
        if near(x, y) {
            return Some(true);
        }
        let [t0, _, t1] = c.feet;
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let speed = (c.ends[1] - c.ends[0]).length() / (hi - lo);
        let more = 2.0 * x.hi / speed;
        // past the pcurve's own end there is no point of it: what the way runs on by there is added
        let window = [
            round_down(lo - more).max(first),
            round_up(hi + more).min(last),
        ];
        if !(more.is_finite() && window[0] < window[1]) {
            return Some(false);
        }
        let Some(past) = c.past(p, window) else {
            return Some(false);
        };
        let [run, rise] = c.runs(p, window, pay)?;
        Some(
            run.mig() > 0.0
                && (x / Ivl::from(run.mig())).hi <= round_down(more)
                && near(Ivl::from(past), y + Ivl::from((rise / run).mag()) * x),
        )
    }
}

impl Compared {
    /// How `p` runs along the chord and across it per unit of its parameter, over `window` and every
    /// parameter compared at. All of it is paid for before it is read, for a window goes on past the
    /// stretch the piece was met over, to any number of knots; `None` where `pay` ends it.
    fn runs(&self, p: &Curve2, window: [f64; 2], pay: &mut impl Payer) -> Option<[Ivl; 2]> {
        let (lo, hi) = (window[0].min(self.reach.lo), window[1].max(self.reach.hi));
        if !pay.takes(|| part_work(p, lo, hi)) {
            return None;
        }
        let [d] = p.enclose_jet_over(lo, hi).d;
        Some(turned(self.along, d.x, d.y))
    }

    /// How far the way runs on along its chord past the points of `p` at the two ends of `window`, at
    /// most; `None` where the way may turn back along the chord.
    fn past(&self, p: &Curve2, window: [f64; 2]) -> Option<f64> {
        if !self.onward {
            return None;
        }
        let along = |q: P| turned(self.along, q.x, q.y)[0];
        let at = window.map(|t| along(p.point_over(Ivl::from(t))));
        let (low, high) = (at[0].lo.min(at[1].lo), at[0].hi.max(at[1].hi));
        let (low, high) = (
            Ivl::new(low, at[0].hi.min(at[1].hi)),
            Ivl::new(at[0].lo.max(at[1].lo), high),
        );
        let [from, to] = self.spread;
        Some((low - from).hi.max((to - high).hi).max(0.0))
    }
}

/// The bound a use records for its pcurve, a length.
fn own_bound(u: &EdgeUse) -> f64 {
    (u.bound.as_deref()).map_or(0.0, |r| r.acc.length().mm())
}

impl UvWay {
    fn curve(&self) -> Option<Curve2> {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).ok()?;
        let points = self.controls.map(|c| [c.x, c.y]).to_vec();
        Some(Curve2::from(NurbsCurve::new(knots, points, None).ok()?))
    }
}

impl Lifted<'_> {
    /// The box of the tube of half widths `tube` about the way over `over`.
    fn boxed(&self, [a, b]: [f64; 2], tube: [f64; 2]) -> P {
        let p = self.curve.enclose_over(a, b);
        let [u, v] = self.shift;
        grown(Point2::new(p.x + u, p.y + v), tube)
    }

    /// Whether the tube over `over` is proved off the box `bx`; `None` where `pay` ends it.
    fn clear_of_box(
        &self,
        over: [f64; 2],
        tube: [f64; 2],
        bx: P,
        steps: &mut u32,
        pay: &mut impl Payer,
    ) -> Option<bool> {
        let mut left = vec![(over, HALVINGS)];
        while let Some(([a, b], depth)) = left.pop() {
            if !step(steps, 1, pay)? {
                return Some(false);
            }
            if apart(self.boxed([a, b], tube), bx) {
                continue;
            }
            let m = 0.5 * (a + b);
            if depth == 0 || !(a < m && m < b) {
                return Some(false);
            }
            left.push(([m, b], depth - 1));
            left.push(([a, m], depth - 1));
        }
        Some(true)
    }

    /// Whether the tube over `over` is proved apart from the pcurve `with` over its stretches `parts`;
    /// `None` where `pay` ends it.
    fn clear_of(
        &self,
        over: [f64; 2],
        tube: [f64; 2],
        with: (&Curve2, [f64; 2]),
        parts: Vec<[f64; 2]>,
        steps: &mut u32,
        pay: &mut impl Payer,
    ) -> Option<bool> {
        let (pcurve, _) = with;
        let mut left = vec![(over, parts, HALVINGS)];
        while let Some(([a, b], mut parts, depth)) = left.pop() {
            if !step(steps, 1, pay)? {
                return Some(false);
            }
            let boxed = self.boxed([a, b], tube);
            let long = size(boxed);
            let (mut open, mut cut) = (Vec::new(), None);
            // where the pcurve is shown clear of this piece already
            let mut clear: Vec<[f64; 2]> = Vec::new();
            'parts: while let Some([lo, hi]) = parts.pop() {
                if !step(steps, part_work(pcurve, lo, hi), pay)? {
                    return Some(false);
                }
                for &[from, to] in &clear {
                    if from <= lo && hi <= to {
                        continue 'parts;
                    }
                    if lo < to && from < hi {
                        if lo < from {
                            parts.push([lo, from]);
                        }
                        if to < hi {
                            parts.push([to, hi]);
                        }
                        continue 'parts;
                    }
                }
                let part = pcurve.enclose_over(lo, hi);
                if apart(part, boxed) {
                    continue;
                }
                let m = 0.5 * (lo + hi);
                if size(part) > 2.0 * long && lo < m && m < hi {
                    parts.push([lo, m]);
                    parts.push([m, hi]);
                    continue;
                }
                if !step(steps, part_work(pcurve, lo, hi), pay)? {
                    return Some(false);
                }
                if self.crosses([a, b], tube, with, m) {
                    return Some(false);
                }
                if !step(steps, compare_work(pcurve, lo, hi), pay)? {
                    return Some(false);
                }
                match self.beside([a, b], tube, with, [lo, hi], pay)? {
                    Beside::Clear(window) => clear.push(window),
                    Beside::Met => return Some(false),
                    Beside::Open(at) => {
                        cut = cut.or(at);
                        open.push([lo, hi]);
                    }
                }
            }
            if open.is_empty() {
                continue;
            }
            let m = cut.unwrap_or(0.5 * (a + b));
            if depth == 0 || !(a < m && m < b) {
                return Some(false);
            }
            left.push(([m, b], open.clone(), depth - 1));
            left.push(([a, m], open, depth - 1));
        }
        Some(true)
    }

    /// Whether the way over `a..b` is found to meet the pcurve where the two run across each other, or to
    /// end within the tube `tube` of it: nothing will show them apart then. Read from the points
    /// themselves by Newton's steps from the middle and from `t`, a guess only toward the answer that proves
    /// nothing.
    ///
    /// perf: a rail mostly ends on the edge across its way, and was halved toward it to the last piece.
    fn crosses(
        &self,
        [a, b]: [f64; 2],
        tube: [f64; 2],
        (p, [first, last]): (&Curve2, [f64; 2]),
        t: f64,
    ) -> bool {
        let by = Vec2::new(self.shift[0].mid(), self.shift[1].mid());
        let (mut s, mut t) = (0.5 * (a + b), t);
        for _ in 0..CROSS_STEPS {
            let CurveJet2 { point: c, d: [dc] } = self.curve.jet::<1>(s, Approach::Above);
            let CurveJet2 { point: q, d: [dp] } = p.jet::<1>(t, Approach::Above);
            let gap = c + by - q;
            let turn = dc.x * dp.y - dc.y * dp.x;
            // side by side they are compared along each other
            if turn.abs() <= ACROSS * dc.length() * dp.length() {
                return false;
            }
            // how far past its end either may stop
            let (fast, pace) = (dc.length(), dp.length());
            let wide = tube[0].min(tube[1]);
            let (s_room, t_room) = (wide / fast, wide / pace);
            if !(s_room.is_finite() && t_room.is_finite()) {
                return false;
            }
            let near = gap.x.abs() <= tube[0] && gap.y.abs() <= tube[1];
            if near && (a - s_room..=b + s_room).contains(&s) {
                return (first - t_room..=last + t_room).contains(&t);
            }
            let (ds, dt) = (
                (gap.y * dp.x - gap.x * dp.y) / turn,
                (gap.y * dc.x - gap.x * dc.y) / turn,
            );
            // a step past an end goes a little further than it, no more
            s = (s + ds).clamp(a - 2.0 * s_room, b + 2.0 * s_room);
            t = (t + dt).clamp(first - 2.0 * t_room, last + 2.0 * t_room);
            if !(s.is_finite() && t.is_finite()) {
                return false;
            }
        }
        false
    }

    /// The way over `a..b` and the pcurve `p` about its stretch `near`, compared along each other (module
    /// docs). `within` is all of the pcurve's use, and `slack` how far from abreast a foot may be without a cut
    /// there. Where that cannot be done, the place the way is best
    /// cut at.
    fn compared(
        &self,
        [a, b]: [f64; 2],
        (p, within): (&Curve2, [f64; 2]),
        near: [f64; 2],
        slack: f64,
    ) -> Result<Compared, Option<f64>> {
        let [shift_u, shift_v] = self.shift;
        let moved = |s: f64| self.curve.point(s) + Vec2::new(shift_u.mid(), shift_v.mid());
        let (from, to) = (moved(a), moved(b));
        let chord = to - from;
        let length = chord.length();
        if !(length > 0.0 && length.is_finite()) {
            return Err(None);
        }
        let along = Vec2::new(chord.x / length, chord.y / length);
        let abreast = |q: Point2| along.x * q.x + along.y * q.y;
        let [first, last] = within;
        let middle = 0.5 * (a + b);
        let start = foot(
            p,
            along,
            abreast(moved(middle)),
            0.5 * (near[0] + near[1]),
            within,
        );
        let Some([lo, hi]) = smooth(p, start) else {
            return Err(None);
        };
        let mut one = [lo.max(first), hi.min(last)];
        if one[0].partial_cmp(&one[1]) != Some(core::cmp::Ordering::Less) {
            return Err(None);
        }
        let start = start.clamp(one[0], one[1]);
        let mut feet = [from, to].map(|q| foot(p, along, abreast(q), start, one));
        if let Curve2::OnChart(on) = p {
            one = one_arc(on, p, start, feet, one).ok_or(None)?;
            feet = feet.map(|t| t.clamp(one[0], one[1]));
        }
        let [lo, hi] = one;
        // where the pcurve ends or changes its formula abreast of the inside of the piece, the way is
        // cut there: each side has one formula beside it
        let slack = slack.max(SLACK * length);
        for (t, q) in feet.into_iter().zip([from, to]) {
            let at = abreast(p.point(t));
            if (t == lo || t == hi) && (at - abreast(q)).abs() > slack {
                let s = place(
                    self.curve,
                    along,
                    at - (abreast(from) - abreast(self.curve.point(a))),
                    [a, b],
                );
                let inside = SLACK * (b - a);
                if s - a > inside && b - s > inside {
                    return Err(Some(s));
                }
            }
        }
        let [t0, t1] = feet;
        // the piece is `middle + u hs` for `u` in `[-1, 1]`, and the pcurve's parameter a cubic in `u`
        let hs = round_up((middle - a).max(b - middle));
        let half = foot(p, along, abreast(moved(middle + 0.5 * hs)), start, one);
        let pace = Pace::through(start, [t0, half, t1]);
        let Some(reach) = pace.reach([lo, hi]) else {
            return Err(None);
        };
        if let Curve2::OnChart(on) = p
            && !one_formula(on, reach)
        {
            return Err(None);
        }
        let turned = |x: Ivl, y: Ivl| turned(along, x, y);
        let c: CurveJet2<BELOW, Ivl> = self.curve.jet_over(Ivl::from(middle), Approach::Above);
        let q: CurveJet2<BELOW, Ivl> = p.jet_over(Ivl::from(start), Approach::Above);
        let c_all = self.curve.enclose_derivs_over::<ORDER>(Ivl::new(a, b));
        let q_all = derivs_over(p, reach);
        let straight = [Ivl::from(hs), Ivl::from(0.0), Ivl::from(0.0)];
        let both = Ivl::new(-1.0, 1.0);
        let less = |c: &[Vec2<Ivl>], along: [Ivl; 3], q: &[Vec2<Ivl>], pace: [Ivl; 3]| {
            let (x, y) = (composed(c, along), composed(q, pace));
            x.into_iter()
                .zip(y)
                .map(|(x, y)| turned(x.x - y.x, x.y - y.y))
        };
        // the terms about the middle, and the last one enclosed over the piece
        let about = less(&c.d, straight, &q.d, pace.taylor(Ivl::from(0.0)));
        let last = less(&c_all.d, straight, &q_all.d, pace.taylor(both));
        let [mut off_x, mut off_y] = turned(
            c.point.x + shift_u - q.point.x,
            c.point.y + shift_v - q.point.y,
        );
        for (k, [dx, dy]) in (1_usize..).zip(about.take(BELOW).chain(last.skip(BELOW))) {
            let power = Ivl::new(if k % 2 == 0 { 0.0 } else { -1.0 }, 1.0);
            off_x = off_x + dx * power;
            off_y = off_y + dy * power;
        }
        Ok(Compared {
            along,
            off: [off_x, off_y],
            feet: [t0, start, t1],
            reach,
            ends: [from, to],
            spread: [a, b].map(|s| {
                let q = self.curve.point_over(Ivl::from(s));
                turned(q.x + shift_u, q.y + shift_v)[0]
            }),
            onward: {
                let [d] = self.curve.enclose_jet_over(a, b).d;
                turned(d.x, d.y)[0].lo > 0.0
            },
        })
    }

    /// Whether the way, which runs on past an end of the pcurve `p`'s stretch `window`, is clear of it there.
    /// Both run one way along the chord, `p` no steeper than `slope`, so they can only meet over the places
    /// along it that both have. From an end of each, neither gets farther across than its slope lets it
    /// over those.
    fn passes_end(
        &self,
        c: &Compared,
        [a, b]: [f64; 2],
        (p, window, slope): (&Curve2, [f64; 2], f64),
        [tube_x, tube_y]: [Ivl; 2],
    ) -> bool {
        if !c.onward {
            return false;
        }
        let [d] = self.curve.enclose_jet_over(a, b).d;
        let [run, rise] = turned(c.along, d.x, d.y);
        let own_slope = (rise / run).mag();
        let [u, v] = self.shift;
        let way = [a, b].map(|s| {
            let q = self.curve.point_over(Ivl::from(s));
            turned(c.along, q.x + u, q.y + v)
        });
        let ends = window.map(|t| {
            let q = p.point_over(Ivl::from(t));
            turned(c.along, q.x, q.y)
        });
        let least = |of: &[[Ivl; 2]; 2]| of[0][0].lo.min(of[1][0].lo);
        let most = |of: &[[Ivl; 2]; 2]| of[0][0].hi.max(of[1][0].hi);
        // the places along the chord that the tube and the pcurve both have
        let lo = round_down(least(&way) - tube_x.hi).max(least(&ends));
        let hi = round_up(most(&way) + tube_x.hi).min(most(&ends));
        if lo > hi {
            return true;
        }
        // the way's own point of the tube's at one of them lies within the tube's width of it
        let far = |x: Ivl, more: Ivl| {
            let over = Ivl::new(lo, hi) - x;
            Ivl::from(over.mag()) + more
        };
        let zero = Ivl::from(0.0);
        way.iter().any(|q| {
            ends.iter().any(|e| {
                let need = Ivl::from(own_slope) * far(q[0], tube_x)
                    + Ivl::from(slope) * far(e[0], zero)
                    + tube_y;
                (q[1] - e[1]).mig() > need.hi
            })
        })
    }

    /// Whether the way over `over`, its tube `tube` about it, is proved clear of the pcurve `p` near its
    /// stretch `near` (module docs); `None` where `pay` ends it.
    fn beside(
        &self,
        [a, b]: [f64; 2],
        [du, dv]: [f64; 2],
        (p, within): (&Curve2, [f64; 2]),
        near: [f64; 2],
        pay: &mut impl Payer,
    ) -> Option<Beside> {
        let compared = match self.compared([a, b], (p, within), near, 0.0) {
            Ok(c) => c,
            Err(at) => return Some(Beside::Open(at)),
        };
        let Compared {
            along,
            off: [off_x, off_y],
            feet: [t0, start, t1],
            ends: [from, to],
            ..
        } = compared;
        let [first, last] = within;
        let tube_x =
            Ivl::from(along.x.abs()) * Ivl::from(du) + Ivl::from(along.y.abs()) * Ivl::from(dv);
        let tube_y =
            Ivl::from(along.y.abs()) * Ivl::from(du) + Ivl::from(along.x.abs()) * Ivl::from(dv);
        // the window: a piece's length more at either end, so that what is left stands off the way
        let more = (t1 - t0).abs().max(near[1] - near[0]);
        let window = [
            (t0.min(t1).min(near[0]) - more).max(first),
            (t0.max(t1).max(near[1]) + more).min(last),
        ];
        let [run, rise] = compared.runs(p, window, pay)?;
        if run.mig() > 0.0 {
            let slope = (rise / run).mag();
            let need = Ivl::from(slope) * (Ivl::from(off_x.mag()) + tube_x) + tube_y;
            if off_y.mig() > need.hi
                || self.passes_end(&compared, [a, b], (p, window, slope), [tube_x, tube_y])
            {
                return Some(Beside::Clear(window));
            }
        }
        // the ways cross, or their tubes touch: halving shows nothing. Read from the points themselves, and
        // a guess only toward the answer that proves nothing
        let by = Vec2::new(self.shift[0].mid(), self.shift[1].mid());
        let gaps = [
            (from, t0),
            (self.curve.point(0.5 * (a + b)) + by, start),
            (to, t1),
        ]
        .map(|(c, t)| {
            let d = c - p.point(t);
            [along.x * d.x + along.y * d.y, along.x * d.y - along.y * d.x]
        });
        let slack = SLACK * (to - from).length();
        // one place where they touch is enough, or two with the pcurve on either side between them
        let level = || gaps.iter().filter(|[x, _]| x.abs() <= slack).map(|g| g[1]);
        let touched = level().any(|y| y.abs() <= tube_y.lo);
        let crossed = level().any(|y| y > 0.0) && level().any(|y| y < 0.0);
        if touched || crossed {
            return Some(Beside::Met);
        }
        Some(Beside::Open(None))
    }
}

/// How a pcurve's parameter runs with the way's: `start + a u + b u^2 + c u^3` for `u` in `[-1, 1]`. A spline
/// does not run evenly along its own shape, and what it is out of step by counts across by the slope.
struct Pace {
    start: f64,
    by: [f64; 3],
}

impl Pace {
    /// The cubic that is at `start` in the middle and at `at` at `u = -1`, `1/2` and `1`. Any cubic will do for
    /// the proof; this one is near the feet.
    fn through(start: f64, at: [f64; 3]) -> Self {
        let [from, half, to] = at.map(|t| t - start);
        let b = 0.5 * (to + from);
        let odd = 0.5 * (to - from);
        let c = (0.5 * odd - (half - 0.25 * b)) * (8.0 / 3.0);
        Self {
            start,
            by: [odd - c, b, c],
        }
    }

    /// Its Taylor coefficients about `u`, the value left out.
    fn taylor(&self, u: Ivl) -> [Ivl; 3] {
        let [a, b, c] = self.by.map(Ivl::from);
        let (two, three) = (Ivl::from(2.0), Ivl::from(3.0));
        [
            a + two * b * u + three * c * u.square(),
            b + three * c * u,
            c,
        ]
    }

    /// The parameters it takes, where it is proved to run one way and to stay in `lo..hi` but for a rounding.
    fn reach(&self, [lo, hi]: [f64; 2]) -> Option<Ivl> {
        if self.by == [0.0; 3] {
            return Some(Ivl::from(self.start));
        }
        let [speed, ..] = self.taylor(Ivl::new(-1.0, 1.0));
        if !(speed.lo > 0.0 || speed.hi < 0.0) {
            return None;
        }
        let [a, b, c] = self.by.map(Ivl::from);
        let start = Ivl::from(self.start);
        let all = (start + a + b + c).hull(start - a + b - c);
        let slack = |x: f64| ROUNDED * (1.0 + x.abs());
        (all.lo >= lo - slack(lo) && all.hi <= hi + slack(hi)).then_some(all)
    }
}

/// The Taylor coefficients, from the first to [`ORDER`], of a curve of derivatives `d` read at a parameter of
/// the coefficients `t` (each without its value).
fn composed(d: &[Vec2<Ivl>], t: [Ivl; 3]) -> [Vec2<Ivl>; ORDER] {
    let zero = Ivl::from(0.0);
    let mut out = [Vec2::new(zero, zero); ORDER];
    // `t`'s powers, by the power of `u` less one
    let mut power = [zero; ORDER];
    for (x, t) in power.iter_mut().zip(t) {
        *x = t;
    }
    let first = power;
    let mut over = Ivl::from(1.0);
    for (k, d) in (1_u32..).zip(d) {
        over = over / Ivl::from(f64::from(k));
        for (o, x) in out.iter_mut().zip(power) {
            o.x = o.x + d.x * over * x;
            o.y = o.y + d.y * over * x;
        }
        let mut next = [zero; ORDER];
        for (i, x) in power.iter().enumerate() {
            for (n, f) in next.iter_mut().skip(i + 1).zip(first) {
                *n = *n + *x * f;
            }
        }
        power = next;
    }
    out
}

/// A vector along `along` and across it.
fn turned(along: Vec2, x: Ivl, y: Ivl) -> [Ivl; 2] {
    let (cx, cy) = (Ivl::from(along.x), Ivl::from(along.y));
    [x * cx + y * cy, y * cx - x * cy]
}

/// One step of `work` units: `None` where it is not paid, `false` where the question has had its
/// [`STEPS`].
fn step(steps: &mut u32, work: usize, pay: &mut impl Payer) -> Option<bool> {
    let Some(left) = steps.checked_sub(1) else {
        return Some(false);
    };
    *steps = left;
    pay.takes(|| work).then_some(true)
}

/// The tube `off` with a pcurve's own bound `more`, a length, on it.
fn widened(off: [f64; 2], more: f64, per: [f64; 2]) -> [f64; 2] {
    let [du, dv] = off;
    let [pu, pv] = per;
    [
        round_up(du + round_up(more * pu)),
        round_up(dv + round_up(more * pv)),
    ]
}

fn ivls(bx: Extent2d) -> P {
    let (x, y) = box_ivl(bx);
    Point2::new(x, y)
}

fn grown(p: P, [du, dv]: [f64; 2]) -> P {
    let wide = |x: Ivl, d: f64| Ivl::new(round_down(x.lo - d), round_up(x.hi + d));
    Point2::new(wide(p.x, du), wide(p.y, dv))
}

fn apart(p: P, q: P) -> bool {
    let off = |a: Ivl, b: Ivl| a.hi < b.lo || b.hi < a.lo;
    off(p.x, q.x) || off(p.y, q.y)
}

fn size(p: P) -> f64 {
    (p.x.hi - p.x.lo).max(p.y.hi - p.y.lo)
}

/// The parameter of `p` in `lo..hi` where it lies at `at` along `along`, by Newton's steps from `start`.
fn foot(p: &Curve2, along: Vec2, at: f64, start: f64, [lo, hi]: [f64; 2]) -> f64 {
    let mut t = start.clamp(lo, hi);
    for _ in 0..FOOT_STEPS {
        let CurveJet2 { point, d: [d] } = p.jet::<1>(t, Approach::Above);
        let speed = along.x * d.x + along.y * d.y;
        let next = (t - (along.x * point.x + along.y * point.y - at) / speed).clamp(lo, hi);
        if !next.is_finite() {
            break;
        }
        let done = (next - t).abs() <= 4.0 * f64::EPSILON * (1.0 + t.abs());
        t = next;
        if done {
            break;
        }
    }
    t
}

/// The place in `a..b` where the way lies at `at` along `along`.
fn place(way: &Curve2, along: Vec2, at: f64, over: [f64; 2]) -> f64 {
    foot(way, along, at, 0.5 * (over[0] + over[1]), over)
}

/// All of a use's stretch `within`, or a turn more at either end for a whole circle or ellipse: it goes on
/// past its own start as the same curve, so that start is no end to stop the comparison at.
fn ran_on(p: &Curve2, within: [f64; 2]) -> [f64; 2] {
    let [a, b] = within;
    match p {
        Curve2::Circle(_) | Curve2::Ellipse(_) if b - a >= TAU => [a - TAU, b + TAU],
        _ => within,
    }
}

/// What one comparison with `p` about its stretch `[lo, hi]` comes to ([`Lifted::compared`]): a curve seen
/// through a chart is read twice more, for where the chart changes its formula.
fn compare_work(p: &Curve2, lo: f64, hi: f64) -> usize {
    let reads = if matches!(p, Curve2::OnChart(_)) {
        5
    } else {
        3
    };
    reads * part_work(p, lo, hi)
}

/// The derivatives of `p` over `over`. Of a spline seen through a chart by the spline's hulls: what interval
/// arithmetic alone makes of a high derivative on a short span is many times its size.
fn derivs_over(p: &Curve2, over: Ivl) -> CurveJet2<ORDER, Ivl> {
    match p {
        Curve2::OnChart(on) if matches!(on.curve(), Curve::Nurbs(_)) => {
            on.jet_through(over, Approach::Above, |t| {
                on.curve().enclose_derivs_over::<ORDER>(t)
            })
        }
        _ => p.enclose_derivs_over::<ORDER>(over),
    }
}

/// The part of `one` about `start` in which the chart of `p`, `on` itself, keeps to the formula it has there,
/// as far as the `feet` reach: held in from where `p` crosses to the next, found by Newton's steps. A guess,
/// which [`one_formula`] checks. `None` where the formula changes at `start`.
fn one_arc(
    on: &OnChart,
    p: &Curve2,
    start: f64,
    feet: [f64; 2],
    one: [f64; 2],
) -> Option<[f64; 2]> {
    let [t0, t1] = feet;
    let all = p.enclose_over(t0.min(t1).min(start), t0.max(t1).max(start));
    let at = p.point(start);
    let [mut lo, mut hi] = one;
    let axes = [Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)];
    let reads = axes.into_iter().zip(on.chart().breaks());
    for ((axis, apart), (x, over)) in reads.zip([(at.x, all.x), (at.y, all.y)]) {
        let Some(apart) = apart else {
            continue;
        };
        let below = (x / apart).floor() * apart;
        for (place, met) in [
            (below, over.lo <= below),
            (below + apart, over.hi >= below + apart),
        ] {
            if !met {
                continue;
            }
            let t = foot(p, axis, place, start, one);
            let in_by = held_in(t);
            if (t - start).abs() <= in_by {
                return None;
            }
            if t > start {
                hi = hi.min(t - in_by);
            } else {
                lo = lo.max(t + in_by);
            }
        }
    }
    (lo < hi && (lo..=hi).contains(&start)).then_some([lo, hi])
}

/// Whether `on` is proved one formula over `over`: no knot of its curve lies in it, nor a place where its
/// chart changes. An analytic curve has one formula throughout.
fn one_formula(on: &OnChart, over: Ivl) -> bool {
    if on.spans_over(over.lo, over.hi) > 1 {
        return false;
    }
    let all = on.enclose_over(over.lo, over.hi);
    let breaks = on.chart().breaks();
    breaks.into_iter().zip([all.x, all.y]).all(|(apart, x)| {
        apart.is_none_or(|apart| {
            let k = (x.mid() / apart).floor();
            // the break itself is rounded, by less than this
            let off = 8.0 * f64::EPSILON * (1.0 + k.abs()) * apart;
            x.lo > k * apart + off && x.hi < (k + 1.0) * apart - off
        })
    })
}

/// How far a stretch of one formula is held in from its end at the parameter `x`.
fn held_in(x: f64) -> f64 {
    2.0 * ROUNDED * (1.0 + x.abs())
}

/// The stretch about `t` over which `p` is one formula, held a rounding in from the places where it
/// changes; `None` where they are not known. Of a curve seen through a chart it is its own curve's, a guess
/// ([`one_formula`]): the chart's are found where they are met ([`one_arc`]).
fn smooth(p: &Curve2, t: f64) -> Option<[f64; 2]> {
    let held = |lo: f64, hi: f64| [lo + held_in(lo), hi - held_in(hi)];
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    let quarters = |angle: f64, forward: bool| {
        let quarter = core::f64::consts::FRAC_PI_2;
        let k = (angle / quarter).floor();
        let (below, above) = (angle - k * quarter, (k + 1.0) * quarter - angle);
        if forward {
            held(t - below, t + above)
        } else {
            held(t - above, t + below)
        }
    };
    match p {
        Curve2::Line(_)
        | Curve2::Circle(_)
        | Curve2::Ellipse(_)
        | Curve2::Parabola(_)
        | Curve2::Hyperbola(_) => Some(all),
        Curve2::Nurbs(n) => {
            let [lo, hi] = span_about(n.knots(), t)?;
            Some(held(lo, hi))
        }
        Curve2::OnChart(on) => match on.curve() {
            Curve::Nurbs(n) => {
                let shift = on.shift();
                let [a, b] = span_about(n.knots(), shift.unapply(t))?.map(|k| shift.apply(k));
                Some(held(a.min(b), a.max(b)))
            }
            _ => Some(all),
        },
        Curve2::AngleLine(l) if l.arcs().mobius_span().is_some() => Some(all),
        Curve2::AngleWave(w) if w.arcs().mobius_span().is_some() => Some(all),
        Curve2::AngleLine(l) => Some(quarters(l.angle(t), l.angle(t + 1.0) > l.angle(t))),
        Curve2::AngleWave(w) => Some(quarters(w.angle(t), w.angle(t + 1.0) > w.angle(t))),
        _ => None,
    }
}

/// The two of the knots `ks` about `t`; at its very end a curve is read on its last span.
fn span_about(ks: &[f64], t: f64) -> Option<[f64; 2]> {
    let i = ks.partition_point(|&k| k <= t);
    let last = *ks.last()?;
    let i = if i == ks.len() {
        ks.partition_point(|&k| k < last)
    } else {
        i
    };
    Some([*ks.get(i.checked_sub(1)?)?, *ks.get(i)?])
}

#[cfg(test)]
mod tests;
