// Written for solidcorex. Apache-2.0.
//! A partial wall's boundary read exactly in wall coordinates (arc length `x` round the wall
//! from the line of contact, height `y` along the axis), so a profile on a wall that a
//! slanted flat, a slot or a notch bounds is checked against the cut's own edges (PF114,
//! #24713; the pin's `WallEdge`, `WallLoop`, `wall_outline`, `on_face` and `holds`).
//!
//! The edges a cut leaves on a wall are graphs over `x` or stand along `y`: a line along the
//! axis, a circle round it (one height), and the ellipse of a plane across it, kept as the
//! cosine it unrolls to ([`Wave`]), not as chords. A point's side of any of them is decided by
//! comparing heights at its `x`.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_bodyq::{
    BodyqError, Near, Wave, angle_about, circle_round_axis, ellipse_on_wall, line_along_axis,
};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Loop};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Place, Region, Segment};

use super::{Laid, Pay, Wall, segments};

/// The most edge uses a wall's boundary is read over (the pin's).
const MAX_EDGES: usize = 4096;
/// The steps an arc or an ellipse is followed round the axis by, each well under half a turn
/// for any edge of a wall in one piece (the pin's).
const SWEEP_STEPS: u32 = 16;
/// The halvings a profile segment and an edge are compared by before they are taken to meet
/// (the pin's).
const MEET_HALVINGS: usize = 256;
/// The halvings one edge of another face is placed against a loop by before its place is given up as not
/// known: a limit on the work alone, met by an edge that runs beside the loop closer than about a thousandth of its length.
const PLACE_HALVINGS: usize = 4096;
/// The turns of the wall a profile is looked for on before how it lies is given up as not known: a limit on
/// the work alone, met only by a profile this many times as wide as the wall is round.
const MAX_TURNS: u32 = 256;
/// The rounding errors, each half a unit in the last place of the largest number met, that laying a point
/// and moving it by whole turns can add up to, with room to spare.
const ROUNDINGS: f64 = 16.0;

/// One edge of a wall's boundary in wall coordinates.
#[derive(Debug, Clone, Copy)]
pub(super) enum WallEdge {
    /// A line along the axis (`a.x == b.x`) or a circle round it (one height).
    Line(Vec2, Vec2),
    /// A plane's cut across the wall from `xa` to `xb` (either order).
    Wave { xa: f64, xb: f64, wave: Wave },
}

impl WallEdge {
    fn height(&self, x: f64) -> f64 {
        match *self {
            Self::Line(a, b) => a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x),
            Self::Wave { wave, .. } => wave.height(x),
        }
    }

    /// One of its ends.
    fn start(&self) -> Vec2 {
        match *self {
            Self::Line(a, _) => a,
            Self::Wave { xa, wave, .. } => Vec2::new(xa, wave.height(xa)),
        }
    }

    fn xs(&self) -> (f64, f64) {
        let (a, b) = match *self {
            Self::Line(a, b) => (a.x, b.x),
            Self::Wave { xa, xb, .. } => (xa, xb),
        };
        (a.min(b), a.max(b))
    }

    /// Whether a ray up from `p` crosses it.
    fn over(&self, p: Vec2) -> bool {
        let (lo, hi) = self.xs();
        lo <= p.x && p.x < hi && self.height(p.x) > p.y
    }

    /// Whether it and `other` are the two uses of one line, a whole `turn` apart: the wall goes on across it.
    fn is_seam_with(&self, other: &Self, turn: f64, tol: f64) -> bool {
        let (&Self::Line(a, b), &Self::Line(c, d)) = (self, other) else {
            return false;
        };
        let apart =
            |p: Vec2, q: Vec2| ((p.x - q.x).abs() - turn).abs() <= tol && (p.y - q.y).abs() <= tol;
        (apart(a, c) && apart(b, d)) || (apart(a, d) && apart(b, c))
    }

    fn shifted(&self, dx: f64) -> Self {
        match *self {
            Self::Line(a, b) => Self::Line(a + Vec2::new(dx, 0.0), b + Vec2::new(dx, 0.0)),
            // the height repeats every turn: a whole turn's shift keeps the wave
            Self::Wave { xa, xb, wave } => Self::Wave {
                xa: xa + dx,
                xb: xb + dx,
                wave,
            },
        }
    }

    /// The box round the edge, exact: a wave's extremes are where its derivative is zero.
    pub(super) fn bounds(&self) -> (Vec2, Vec2) {
        match *self {
            Self::Line(a, b) => (
                Vec2::new(a.x.min(b.x), a.y.min(b.y)),
                Vec2::new(a.x.max(b.x), a.y.max(b.y)),
            ),
            Self::Wave { xa, xb, wave } => {
                let [lo, hi, zl, zh] = wave.bounds(xa, xb);
                (Vec2::new(lo, zl), Vec2::new(hi, zh))
            }
        }
    }

    /// The edge cut in two at the middle of its `x` (a line at its middle).
    fn halves(&self) -> (Self, Self) {
        match *self {
            Self::Line(a, b) => {
                let m = (a + b) * 0.5;
                (Self::Line(a, m), Self::Line(m, b))
            }
            Self::Wave { xa, xb, wave } => {
                let m = 0.5 * (xa + xb);
                (
                    Self::Wave { xa, xb: m, wave },
                    Self::Wave { xa: m, xb, wave },
                )
            }
        }
    }
}

/// A loop of a wall's boundary.
#[derive(Debug, Clone)]
pub(super) struct WallLoop {
    pub(super) edges: Vec<WallEdge>,
}

impl WallLoop {
    /// Whether `p` is inside: a ray up from it crosses an odd number of edges.
    fn contains(&self, p: Vec2) -> bool {
        self.edges.iter().filter(|e| e.over(p)).count() % 2 == 1
    }
}

/// A piece of an edge in wall coordinates: a box that holds it.
#[derive(Debug, Clone, Copy)]
struct Shade {
    mid: Vec2,
    half: Vec2,
}

impl Shade {
    /// The box of `curve` over `[a, b]` as it stands on the wall `w`, its angle on the turn nearest the arc
    /// length `about`; `None` where the piece is too long to be told from the axis, or has no box.
    fn of(curve: &Curve, (a, b): (f64, f64), w: &Wall, about: f64) -> Option<Self> {
        let p = curve.enclose_tight_over(a, b);
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            return None;
        }
        let mid = Point3::new(p.x.mid(), p.y.mid(), p.z.mid());
        let reach =
            [(p.x, mid.x), (p.y, mid.y), (p.z, mid.z)].map(|(i, m)| (i.hi - m).max(m - i.lo));
        let along = |d: Vec3| {
            let [x, y, z] = reach;
            d.x.abs() * x + d.y.abs() * y + d.z.abs() * z
        };
        let off = mid - w.o;
        let across = off - w.axis * off.dot(w.axis);
        let far = across.length();
        // How far the box reaches from its middle, square to the axis.
        let spread = fmath::hypot(along(w.radial), along(w.round));
        let turn = TAU * w.r;
        let x = angle(w, mid) * w.r;
        (spread < far).then(|| Self {
            mid: Vec2::new(x + ((about - x) / turn).round() * turn, off.dot(w.axis)),
            // The angle the spread is seen under from the axis: `asin t <= t pi / 2`.
            half: Vec2::new(0.25 * TAU * (spread / far) * w.r, along(w.axis)),
        })
    }

    fn shifted(&self, dx: f64) -> Self {
        Self {
            mid: self.mid + Vec2::new(dx, 0.0),
            ..*self
        }
    }

    /// Whether the part of `edge` within `gap` of the box's arc lengths comes within `gap` of its heights. Then, as
    /// that part takes every height between its least and greatest, each point of the box is within the box's
    /// width and `gap` of the edge, each way.
    fn beside(&self, edge: &WallEdge, gap: f64) -> bool {
        let pad = self.half + Vec2::new(gap, gap);
        let (lo, hi) = (self.mid - pad, self.mid + pad);
        let (from, to) = edge.xs();
        let (from, to) = (from.max(lo.x), to.min(hi.x));
        if from > to {
            return false;
        }
        let (least, most) = match *edge {
            WallEdge::Line(a, b) => (a.y.min(b.y), a.y.max(b.y)),
            WallEdge::Wave { wave, .. } => {
                let [_, _, least, most] = wave.bounds(from, to);
                (least, most)
            }
        };
        least <= hi.y && most >= lo.y
    }
}

/// Whether `face`, on the same cylinder as the wall `w`, lies inside the loop `lp` of the wall's face or outside it:
/// proved of the whole of every edge of it, up to `tol` of the loop. `own` is the loop's edges: one that only
/// `face` shares has the wall on its other side. A profile that keeps clear of the loop by `tol` keeps clear of a face inside it.
/// `None` where neither is proved: an edge on both sides, one that follows the loop, or one of no curve.
pub(super) fn inside(
    face: Face<'_>,
    (lp, own): (&WallLoop, &BTreeSet<EdgeId>),
    w: &Wall,
    tol: f64,
) -> Option<bool> {
    // A piece this near the loop and no wider lies within `2 sqrt 2` of it, below `tol`.
    let near = 0.25 * tol;
    let turn = TAU * w.r;
    let ((lo, hi), _) = extent(core::slice::from_ref(lp));
    let about = 0.5 * (lo + hi);
    let mut side = None;
    for u in face.uses() {
        let e = u.edge();
        if own.contains(&e.id()) && e.fins().count() == 2 {
            if side == Some(false) {
                return None;
            }
            side = Some(true);
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let mut halvings = PLACE_HALVINGS;
        let mut left = vec![(interval.min(), interval.max())];
        while let Some((a, b)) = left.pop() {
            if let Some(piece) = Shade::of(curve, (a, b), w, about) {
                // The loop is no longer than a turn round its middle, but a piece can hang over the end of that turn.
                let turns = [-turn, 0.0, turn].map(|k| piece.shifted(k));
                let beside = |p: &Shade| lp.edges.iter().any(|e| p.beside(e, near));
                if !turns.iter().any(beside) {
                    let here = turns.iter().any(|p| lp.contains(p.mid));
                    if side.is_some_and(|s| s != here) {
                        return None;
                    }
                    side = Some(here);
                    continue;
                }
                if 2.0 * piece.half.x.max(piece.half.y) <= near {
                    continue;
                }
            }
            let m = 0.5 * (a + b);
            if halvings == 0 || !(a < m && m < b) {
                return None;
            }
            halvings -= 1;
            left.extend([(a, m), (m, b)]);
        }
    }
    side
}

/// Whether wall point `p` is on the face whose loops are `loops` (the outer loop first).
fn on_face(loops: &[WallLoop], p: Vec2) -> bool {
    loops.first().is_some_and(|o| o.contains(p)) && !loops.iter().skip(1).any(|h| h.contains(p))
}

/// The edges of an outline, as the work of one walk over it.
fn count(loops: &[WallLoop]) -> u64 {
    loops.iter().map(|l| l.edges.len() as u64).sum()
}

/// Where a pick is to a wall's face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Held {
    /// On the face.
    Face,
    /// In a window of it.
    Window,
    /// Outside its outer loop, or on its very ends.
    Off,
    /// Not known: the face's outline is not read.
    Unread,
}

/// Where the point `at` of the wall `w` is to its face of the outline `loops`, on whichever turn that is. One that
/// is not clear of the outer loop by `tol` is off it: within `tol` of its least or greatest height, or with a part
/// of one of its edges within `tol` of the point both along and up, a corner included whichever way it points. A
/// seam of a wall that runs all the way round is no end of it.
///
/// # Errors
///
/// `pay`'s, asked before each edge is read.
// perf: a unit an edge for the box, one for each edge of the outer loop on the turns it comes to the point on, no edge
// being longer than a turn, and one an edge for the loops within; an edge beside the point is looked for once more
pub(super) fn held(
    loops: &[WallLoop],
    w: &Wall,
    at: Point3,
    tol: f64,
    pay: &mut Pay<'_>,
) -> Result<Held, BodyqError> {
    let Some(outer) = loops.first() else {
        return Ok(Held::Off);
    };
    let turn = TAU * w.r;
    let p = Vec2::new(angle(w, at) * w.r, (at - w.o).dot(w.axis));
    pay(count(loops))?;
    let (_, (low, high)) = extent(loops);
    if p.y <= low + tol || p.y >= high - tol {
        return Ok(Held::Off);
    }
    // the turns on which an edge is over the point, once for each such edge, and the edges beside it
    let (mut over, mut beside) = (Vec::new(), Vec::new());
    for e in &outer.edges {
        pay(1)?;
        let (mut k, to) = turns((p.x, p.x), e.xs(), tol, turn);
        while k <= to {
            let there = Vec2::new(p.x - k * turn, p.y);
            if e.over(there) {
                over.push(k);
            }
            let point = Shade {
                mid: there,
                half: Vec2::new(0.0, 0.0),
            };
            if point.beside(e, tol) {
                beside.push(e);
            }
            k += 1.0;
        }
    }
    over.sort_by(f64::total_cmp);
    let inside = over.chunk_by(|a, b| a == b).find(|on| on.len() % 2 == 1);
    let Some(k) = inside.and_then(|on| on.first()) else {
        return Ok(Held::Off);
    };
    for e in beside {
        pay(outer.edges.len() as u64)?;
        if !outer.edges.iter().any(|f| e.is_seam_with(f, turn, tol)) {
            return Ok(Held::Off);
        }
    }
    pay(count(loops))?;
    Ok(if on_face(loops, Vec2::new(p.x - k * turn, p.y)) {
        Held::Face
    } else {
        Held::Window
    })
}

/// The angle of `p` about the wall's axis, from its line of contact towards `round`.
pub(super) fn angle(w: &Wall, p: Point3) -> f64 {
    angle_about(p, w.o, w.axis, w.radial, w.round)
}

/// `d` taken into `(-pi, pi]`.
fn wrapped(d: f64) -> f64 {
    let d = d.rem_euclid(TAU);
    if d > TAU / 2.0 { d - TAU } else { d }
}

/// The wall face's boundary in wall coordinates, one loop per loop, the angle followed
/// continuously round each so a seam used twice closes it. `None` (the wall's shape is not
/// read) for an edge that is neither along the axis, round it, nor a plane's cut across it,
/// a pole, an ellipse whose cosine misses its own ends, or a boundary that winds round the
/// axis (no seam).
///
/// # Errors
///
/// `pay`'s, asked before each edge use is read: a wall whose reading was cut short is not one of no shape.
// perf: a unit a use, which reads an edge at 17 points
pub(super) fn read(
    body: &Brep,
    face: FaceId,
    w: &Wall,
    near: &Near,
    pay: &mut Pay<'_>,
) -> Result<Option<Vec<WallLoop>>, BodyqError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let mut out = Vec::new();
    for lp in f.loops() {
        let Some(lp) = read_loop(lp, w, near, pay)? else {
            return Ok(None);
        };
        out.push(lp);
    }
    on_one_turn(&mut out, TAU * w.r);
    Ok(Some(out))
}

/// One loop of [`read`].
fn read_loop(
    lp: Loop<'_>,
    w: &Wall,
    near: &Near,
    pay: &mut Pay<'_>,
) -> Result<Option<WallLoop>, BodyqError> {
    let r = Length::from_mm(w.r);
    let tol = near.coincidence().mm();
    if lp.len() > MAX_EDGES {
        return Ok(None);
    }
    let mut points: Vec<Vec2> = Vec::new();
    let mut waves: Vec<Option<Wave>> = Vec::new();
    let mut running: Option<f64> = None;
    let mut first = None;
    for u in lp.uses() {
        pay(1)?;
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(None);
        };
        let (pa, pb) = (u.start().point(), u.end().point());
        let at = angle(w, pa);
        let start = running.map_or(at, |t| t + wrapped(at - t));
        let mut wave = None;
        let sweep = match curve {
            Curve::Line(_) => {
                if !line_along_axis(pa, pb, w.axis, near).unwrap_or(false) {
                    return Ok(None);
                }
                0.0
            }
            Curve::Circle(_) | Curve::Ellipse(_) => {
                match curve {
                    Curve::Circle(c) => {
                        if !circle_round_axis(c, w.o, w.axis, r, near) {
                            return Ok(None);
                        }
                    }
                    Curve::Ellipse(el) => {
                        wave = ellipse_on_wall(el, w.o, w.axis, w.radial, w.round, r, near);
                        if wave.is_none() {
                            return Ok(None);
                        }
                    }
                    _ => {}
                }
                let (t0, t1) = (interval.min(), interval.max());
                let mut sum = 0.0;
                let mut prev = angle(w, curve.point(t0));
                for k in 1..=SWEEP_STEPS {
                    let t = t0 + (t1 - t0) * f64::from(k) / f64::from(SWEEP_STEPS);
                    let a = angle(w, curve.point(t));
                    sum += wrapped(a - prev);
                    prev = a;
                }
                match u.sense() {
                    Sense::Forward => sum,
                    Sense::Reversed => -sum,
                }
            }
            _ => return Ok(None),
        };
        first.get_or_insert(start);
        points.push(Vec2::new(start * w.r, (pa - w.o).dot(w.axis)));
        waves.push(wave);
        running = Some(start + sweep);
    }
    let (Some(f0), Some(end)) = (first, running) else {
        return Ok(None);
    };
    // a loop that winds round the axis has no seam to unroll at
    if ((end - f0) * w.r).abs() > tol {
        return Ok(None);
    }
    let n = points.len();
    let mut edges = Vec::new();
    for i in 0..n {
        let (Some(&a), Some(&c)) = (points.get(i), points.get((i + 1) % n)) else {
            continue;
        };
        match waves.get(i).copied().flatten() {
            Some(wave) => {
                let edge = WallEdge::Wave {
                    xa: a.x,
                    xb: c.x,
                    wave,
                };
                // the cosine runs through both ends of its edge, or it is not this edge's
                let miss = (edge.height(a.x) - a.y)
                    .abs()
                    .max((edge.height(c.x) - c.y).abs());
                if miss > tol {
                    return Ok(None);
                }
                if c.x != a.x {
                    edges.push(edge);
                }
            }
            None if a != c => edges.push(WallEdge::Line(a, c)),
            None => {}
        }
    }
    if edges.len() < 3 {
        return Ok(None);
    }
    Ok(Some(WallLoop { edges }))
}

/// Each loop's angle starts within half a turn of the line of contact, so a hole can be read on another
/// turn, `turn` long, than the outer loop it is in: it is moved by the whole turns that bring its middle
/// nearest that loop's (the pin's `wall_outline`).
fn on_one_turn(loops: &mut [WallLoop], turn: f64) {
    let Some((outer, holes)) = loops.split_first_mut() else {
        return;
    };
    let middle = |l: &WallLoop| {
        let ((lo, hi), _) = extent(core::slice::from_ref(l));
        0.5 * (lo + hi)
    };
    let at = middle(outer);
    for hole in holes {
        let k = ((at - middle(hole)) / turn).round();
        if k != 0.0 {
            hole.edges = hole.edges.iter().map(|e| e.shifted(k * turn)).collect();
        }
    }
}

/// How a profile lies to a wall's face.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Lies {
    /// On the face, clear of all its edges by the tolerance.
    On {
        /// The whole turns it is moved back by to be there.
        turn: f64,
        /// The loops of the face inside it, by their place among the face's: windows it is drawn round.
        round: Vec<usize>,
    },
    /// It comes within the tolerance of an edge of the face, or the face lies inside it.
    Crosses,
    /// Clear of the face by the tolerance, on every turn.
    Off,
    /// None of these is known: the halvings or the turns looked at ran out, or its place is too large a
    /// number to be read to the tolerance.
    Unknown,
}

/// How `region`, laid by `laid`, lies to the face of the outline `loops` on a wall of radius `r`. The wall
/// repeats every `tau r`, and each turn of it that comes to the region's box is looked at.
///
/// # Errors
///
/// `pay`'s: how a region whose test was cut short lies is not one of the answers.
// perf: a unit an edge and a segment for the boxes, then on each turn one for each pair of the two and
// for each halving of one
pub(super) fn lies(
    loops: &[WallLoop],
    region: &Region,
    laid: &Laid,
    tol: f64,
    r: f64,
    pay: &mut Pay<'_>,
) -> Result<Lies, BodyqError> {
    pay(count(loops) + region.outer().segments().len() as u64)?;
    let (face, own) = (extent(loops), [0, 1].map(|w| laid.region_extent(region, w)));
    let [across, up] = own;
    if !readable(own, laid, tol) {
        return Ok(Lies::Unknown);
    }
    if up.0 > face.1.1 + tol || up.1 < face.1.0 - tol {
        return Ok(Lies::Off);
    }
    let turn = TAU * r;
    let (from, to) = turns(across, face.0, tol, turn);
    let mut known = true;
    for k in 0..=MAX_TURNS {
        let k = from + f64::from(k);
        if k > to {
            return Ok(if known { Lies::Off } else { Lies::Unknown });
        }
        let there = laid.moved(-k * turn);
        match on_turn(loops, region, &there, tol, pay)? {
            // No two turns of the face overlap, so a profile inside one is clear of the rest.
            Some(Lies::On { round, .. }) => return Ok(Lies::On { turn: k, round }),
            Some(Lies::Crosses) => return Ok(Lies::Crosses),
            Some(_) => {}
            None => known = false,
        }
    }
    Ok(Lies::Unknown)
}

/// Whether a profile of the extents `own`, laid by `laid`, can be moved by whole turns and read to `tol`:
/// its place is no number too large for that.
pub(super) fn readable(own: [(f64, f64); 2], laid: &Laid, tol: f64) -> bool {
    // The laying keeps lengths, so no number it adds up is past this.
    let far = own
        .iter()
        .flat_map(|&(lo, hi)| [lo, hi])
        .fold(0.0, |m: f64, v| m.max(v.abs()))
        + laid.at.length();
    // `far` is not finite for a curve with no box.
    far.is_finite() && ROUNDINGS * f64::EPSILON * far <= tol
}

/// The first and the last whole turn, `turn` long, that can bring `region` within `tol` of `face`, both
/// extents of arc length.
fn turns(region: (f64, f64), face: (f64, f64), tol: f64, turn: f64) -> (f64, f64) {
    (
        ((region.0 - tol - face.1) / turn).floor(),
        ((region.1 + tol - face.0) / turn).ceil(),
    )
}

/// [`lies`] on the one turn `laid` lays the region on, [`Lies::On`] with a turn of nought; `None` where it is
/// not known.
fn on_turn(
    loops: &[WallLoop],
    region: &Region,
    laid: &Laid,
    tol: f64,
    pay: &mut Pay<'_>,
) -> Result<Option<Lies>, BodyqError> {
    let mut clear = true;
    for s in segments(region) {
        match crosses(loops, s, laid, tol, pay)? {
            Some(true) => return Ok(Some(Lies::Crosses)),
            Some(false) => {}
            None => clear = false,
        }
    }
    if !clear {
        return Ok(None);
    }
    // Clear of every edge, its boundary is on the face or off it as a whole, and each loop of the face is
    // inside it or outside it as a whole.
    let Some(first) = region.outer().segments().first() else {
        return Ok(None);
    };
    pay(count(loops))?;
    let on = on_face(loops, laid.point(first.start()));
    let mut round = Vec::new();
    let mut known = true;
    let around = segments(region).count() as u64;
    for (i, l) in loops.iter().enumerate() {
        let Some(edge) = l.edges.first() else {
            return Ok(None);
        };
        pay(around)?;
        match region.classify(laid.back(edge.start())) {
            Ok(Place::Outside) => {}
            Ok(Place::Inside) => round.push(i),
            _ => known = false,
        }
    }
    Ok(if on {
        known.then_some(Lies::On { turn: 0.0, round })
    } else if round.is_empty() {
        known.then_some(Lies::Off)
    } else {
        // It is drawn round the face, or some of it.
        Some(Lies::Crosses)
    })
}

/// The outline's box: its arc length and height extents.
pub(super) fn extent(loops: &[WallLoop]) -> ((f64, f64), (f64, f64)) {
    let mut x = (f64::INFINITY, f64::NEG_INFINITY);
    let mut y = x;
    for (lo, hi) in loops.iter().flat_map(|l| &l.edges).map(WallEdge::bounds) {
        x = (x.0.min(lo.x), x.1.max(hi.x));
        y = (y.0.min(lo.y), y.1.max(hi.y));
    }
    (x, y)
}

/// A piece `[s0, s1]` of a profile segment, laid on the wall.
#[derive(Clone, Copy)]
struct Piece<'a> {
    seg: &'a Segment,
    s0: f64,
    s1: f64,
}

impl Piece<'_> {
    /// A box round the piece on the wall: its middle point padded by the most the segment's
    /// parameter can carry a point in half the piece (a bound on its speed: the length for
    /// an arc, a circle or an ellipse arc, three times the control polygon's for a
    /// cubic and `n` times for a Bezier of degree `n`, `2 (w + 1/4)` times for a hyperbola arc
    /// of weight `w`, `8 / (1 + w)^2` times for a held ellipse arc), through the laying's map.
    fn bounds(&self, laid: &Laid) -> (Vec2, Vec2) {
        // A straight piece's own box: beside an edge it runs level with, no halving parts the padded ones.
        if let Segment::Line { .. } = self.seg {
            let [a, b] = [self.s0, self.s1].map(|s| laid.point(self.seg.point_at(s)));
            return (
                Vec2::new(a.x.min(b.x), a.y.min(b.y)),
                Vec2::new(a.x.max(b.x), a.y.max(b.y)),
            );
        }
        let speed = match self.seg {
            Segment::Cubic { .. } => 3.0 * self.seg.length_bound(),
            // the hodograph's control points are `n` times the legs
            Segment::Bezier(b) => b.degree() as f64 * self.seg.length_bound(),
            // `C' = 2 (w (1-t)^2 a + w t^2 b + t (1-t) (a + b)) / D^2` for legs `a`, `b` and
            // `D = 1 + 2 (w - 1) t (1 - t)`. Above weight 1, `D >= 1`: at most `2 (w + 1/4)`
            // times the legs' sum. Below 1 (a held ellipse arc, PF1614), `D >= (1 + w) / 2`
            // and each leg's coefficient `w (1-t)^2 + t (1-t) <= 1 - t <= 1`: at most
            // `8 / (1 + w)^2` times the legs' sum.
            Segment::Conic { weight, .. } if *weight > 1.0 => {
                2.0 * (weight + 0.25) * self.seg.length_bound()
            }
            Segment::Conic { weight, .. } => {
                8.0 / ((1.0 + weight) * (1.0 + weight)) * self.seg.length_bound()
            }
            _ => self.seg.length_bound(),
        };
        let half = 0.5 * speed * (self.s1 - self.s0);
        let mid = laid.point(self.seg.point_at(0.5 * (self.s0 + self.s1)));
        let pad = Vec2::new(
            half * (laid.x.x.abs() + laid.y.x.abs()),
            half * (laid.x.y.abs() + laid.y.y.abs()),
        );
        (mid - pad, mid + pad)
    }

    fn halves(&self) -> (Self, Self) {
        let m = 0.5 * (self.s0 + self.s1);
        (Self { s1: m, ..*self }, Self { s0: m, ..*self })
    }
}

/// Whether the piece crosses `edge` or comes within `tol` of it: both boxes halved, the
/// larger first, until they part or are both within `tol`; out of `budget` halvings it is
/// taken to meet. `pay` is asked before each pair of boxes is compared.
fn meets(
    edge: WallEdge,
    piece: Piece<'_>,
    laid: &Laid,
    tol: f64,
    budget: &mut usize,
    pay: &mut Pay<'_>,
) -> Result<bool, BodyqError> {
    pay(1)?;
    let ((sl, sh), (el, eh)) = (piece.bounds(laid), edge.bounds());
    if sl.x > eh.x + tol || el.x > sh.x + tol || sl.y > eh.y + tol || el.y > sh.y + tol {
        return Ok(false);
    }
    let (ss, es) = ((sh - sl).length(), (eh - el).length());
    if (ss <= tol && es <= tol) || *budget == 0 {
        return Ok(true);
    }
    *budget -= 1;
    if ss >= es {
        let (a, b) = piece.halves();
        Ok(meets(edge, a, laid, tol, budget, pay)? || meets(edge, b, laid, tol, budget, pay)?)
    } else {
        let (a, b) = edge.halves();
        Ok(meets(a, piece, laid, tol, budget, pay)? || meets(b, piece, laid, tol, budget, pay)?)
    }
}

/// Whether profile segment `seg` comes within `tol` of an edge of the face; `None` where the halvings ran
/// out before that was known of one, and it comes to no other.
fn crosses(
    loops: &[WallLoop],
    seg: &Segment,
    laid: &Laid,
    tol: f64,
    pay: &mut Pay<'_>,
) -> Result<Option<bool>, BodyqError> {
    let whole = Piece {
        seg,
        s0: 0.0,
        s1: 1.0,
    };
    let mut known = Some(false);
    for &e in loops.iter().flat_map(|l| &l.edges) {
        let mut budget = MEET_HALVINGS;
        if meets(e, whole, laid, tol, &mut budget, pay)? {
            if budget > 0 {
                return Ok(Some(true));
            }
            known = None;
        }
    }
    Ok(known)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_boolean::{Imprint, imprint};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, Use};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_surface::Surface;
    use scx_testkit::bodies::made;

    const TOL: f64 = 1e-5;

    fn lies(loops: &[WallLoop], region: &Region, laid: &Laid, tol: f64, r: f64) -> Lies {
        super::lies(loops, region, laid, tol, r, &mut |_| Ok(())).unwrap()
    }

    const R: f64 = 10.0;
    const BADGE: [(f64, f64); 4] = [(-2.0, 5.0), (2.0, 5.0), (2.0, 10.0), (-2.0, 10.0)];

    fn polygon(c: &[(f64, f64)]) -> Region {
        let at = |i: usize| Point2::new(c[i % c.len()].0, c[i % c.len()].1);
        let sides = (0..c.len()).map(|i| Segment::line(at(i), at(i + 1)));
        Region::new(
            sides.collect(),
            Vec::new(),
            Document::default().resolution(),
        )
        .unwrap()
    }

    /// A band that climbs round the wall 300 times, a step up at each turn.
    fn climbing() -> ([WallLoop; 1], Wall) {
        let turn = TAU * R;
        let step = |k: i32, up: f64| {
            [0.0, 1.0].map(|j| Vec2::new(turn * (f64::from(k) + j), f64::from(k) + up))
        };
        let below = (0..300).flat_map(|k| step(k, 0.0));
        let above = (0..300).rev().flat_map(|k| step(k, 0.5).into_iter().rev());
        let at: Vec<Vec2> = below.chain(above).collect();
        let ends = at.iter().zip(at.iter().cycle().skip(1));
        let edges = ends.map(|(a, b)| WallEdge::Line(*a, *b)).collect();
        let loops = [WallLoop { edges }];
        let w = Wall {
            face: FaceId::from_raw(0),
            o: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            r: R,
            outside: true,
            radial: Vec3::new(1.0, 0.0, 0.0),
            round: Vec3::new(0.0, 1.0, 0.0),
            angles: (-TAU, TAU),
        };
        (loops, w)
    }

    /// Whether `p` is on the face or in a window of it.
    fn within_outer(loops: &[WallLoop], w: &Wall, p: Point3) -> bool {
        let held = held(loops, w, p, TOL, &mut |_| Ok(())).unwrap();
        matches!(held, Held::Face | Held::Window)
    }

    /// A point is found inside an outline on whichever turn it is there: a band that climbs round
    /// the wall 300 times, a step up at each turn.
    #[test]
    fn a_point_is_looked_for_on_every_turn_of_an_outline() {
        let (loops, w) = climbing();
        for k in [0, 1, 128, 255, 256, 257, 299] {
            for (up, on) in [(0.25, true), (0.75, false)] {
                let p = Point3::new(-R, 0.0, f64::from(k) + up);
                assert_eq!(within_outer(&loops, &w, p), on, "{k} and {up} up");
            }
        }
    }

    /// Each edge of a long climb is paid for before it is looked at, with a look at the stop: a short grant
    /// and a stop part of the way end the search at the next edge, and are no point off the wall. Whichever turn
    /// the point is on, the price is that of the edges.
    #[test]
    fn every_turn_of_a_climb_is_paid_for() {
        use scx_num::budget::{Budget, Stop};
        let (loops, w) = climbing();
        let edges = count(&loops);
        let ask = |k: i32, limit: u64, after: usize| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut asked = 0;
            let mut pay = super::super::paying(&mut budget, &stop);
            let p = Point3::new(-R, 0.0, f64::from(k) + 0.25);
            let got = held(&loops, &w, p, TOL, &mut |units| {
                asked += 1;
                pay(units)?;
                if asked == after {
                    stop.set();
                }
                Ok(())
            });
            drop(pay);
            (got, budget.used(), asked)
        };
        let (near, first, _) = ask(299, u64::MAX, usize::MAX);
        let (far, whole, asked) = ask(0, u64::MAX, usize::MAX);
        assert_eq!((near, far), (Ok(Held::Face), Ok(Held::Face)));
        assert_eq!((first, whole), (3 * edges, 3 * edges));
        for limit in [0, edges, whole / 2, whole - 1] {
            let (got, used, _) = ask(0, limit, usize::MAX);
            assert_eq!(got, Err(BodyqError::Exhausted { limit }));
            assert!(used <= limit + edges, "{limit}: {used}");
        }
        assert_eq!(ask(0, whole, usize::MAX).0, Ok(Held::Face));
        for after in [1, 2, asked / 2, asked - 1] {
            let (got, _, n) = ask(0, u64::MAX, after);
            assert_eq!((got, n), (Err(BodyqError::Cancelled), after + 1));
        }
    }

    /// A point beside the tip of a notch is not clear of the outline, whichever way the tip points; one twice the
    /// tolerance off it is. Beside the seam of a band all the way round a point is on the face, but not at the
    /// foot of a notch there.
    #[test]
    fn a_point_beside_a_corner_is_off_the_face() {
        let turn = TAU * R;
        let tip = |along: Vec2, up: Vec2| {
            // a narrow notch with its tip at a height of 10 opposite the line of contact, and a frame round it
            let (at, side) = (Vec2::new(0.5 * turn, 10.0), up * 0.05);
            let (a, b) = (at - along * 5.0 - side, at - along * 5.0 + side);
            let corners = [
                along * -5.0 - up * 5.0,
                along * 5.0 - up * 5.0,
                along * 5.0 + up * 5.0,
                along * -5.0 + up * 5.0,
            ]
            .map(|c| at + c);
            let c = [corners[0], corners[1], corners[2], corners[3], b, at, a];
            let edges = (0..7).map(|i| WallEdge::Line(c[i], c[(i + 1) % 7]));
            [WallLoop {
                edges: edges.collect(),
            }]
        };
        let (_, w) = climbing();
        let on = |loops: &[WallLoop], q: Vec2| {
            let (s, c) = fmath::sin_cos(q.x / R);
            within_outer(loops, &w, Point3::new(R * c, R * s, q.y))
        };
        let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        for (along, up) in [(x, y), (-x, y), (y, x), (-y, x)] {
            let loops = tip(along, up);
            let at = Vec2::new(0.5 * turn, 10.0);
            for (off, want) in [(-0.5, false), (0.5, false), (2.0, true), (-2.0, false)] {
                assert_eq!(
                    on(&loops, at + along * (off * TOL)),
                    want,
                    "{along:?} {off}"
                );
            }
        }
        // a band from 0 to 20 with a notch 2 wide and 3 high in its foot beside its seam
        let c = [
            (0.0, 3.0),
            (2.0, 3.0),
            (2.0, 0.0),
            (turn, 0.0),
            (turn, 3.0),
            (turn, 20.0),
            (0.0, 20.0),
        ]
        .map(|(x, y)| Vec2::new(x, y));
        let edges = (0..7).map(|i| WallEdge::Line(c[i], c[(i + 1) % 7]));
        let loops = [WallLoop {
            edges: edges.collect(),
        }];
        for (x, y, want) in [
            (0.0, 10.0, true),
            (0.5 * TOL, 10.0, true),
            (-0.5 * TOL, 10.0, true),
            (0.0, 3.0 + 0.5 * TOL, false),
            (-0.5 * TOL, 1.0, false),
            (-2.0 * TOL, 1.0, true),
            (1.0, 1.0, false),
        ] {
            assert_eq!(on(&loops, Vec2::new(x, y)), want, "{x} {y}");
        }
    }

    fn laid(at: f64) -> Laid {
        Laid {
            x: Vec2::new(1.0, 0.0),
            y: Vec2::new(0.0, 1.0),
            at: Vec2::new(at, 0.0),
        }
    }

    /// A face from -8 to 8 round the wall and 0 to 20 up it.
    fn face() -> Vec<WallLoop> {
        let c = [(-8.0, 0.0), (8.0, 0.0), (8.0, 20.0), (-8.0, 20.0)].map(|(x, y)| Vec2::new(x, y));
        let edges = (0..4)
            .map(|i| WallEdge::Line(c[i], c[(i + 1) % 4]))
            .collect();
        vec![WallLoop { edges }]
    }

    /// A profile is found on whichever turn it is laid, and off the face only between two of them.
    #[test]
    fn every_turn_that_reaches_a_profile_is_looked_at() {
        let on = polygon(&BADGE);
        for k in [-1000.0, -7.0, -2.0, 0.0, 1.0, 3.0, 10.0, 12345.0] {
            let at = |x: f64| lies(&face(), &on, &laid(k * TAU * R + x), TOL, R);
            let on = Lies::On {
                turn: k,
                round: Vec::new(),
            };
            assert_eq!(at(0.0), on);
            assert_eq!(at(5.99), on);
            assert_eq!(at(6.0), Lies::Crosses);
            assert_eq!(at(9.0), Lies::Crosses);
            assert_eq!(at(10.01), Lies::Off);
            assert_eq!(at(0.5 * TAU * R), Lies::Off);
        }
    }

    /// The windows a profile is drawn round are named, on whichever turn: not one beside it, nor one in a hole
    /// of its own.
    #[test]
    fn the_windows_inside_a_profile_are_named() {
        let window = |x: f64| {
            let c = [(x, 6.0), (x + 1.0, 6.0), (x + 1.0, 9.0), (x, 9.0)];
            let c = c.map(|(x, y)| Vec2::new(x, y));
            let edges = (0..4)
                .map(|i| WallEdge::Line(c[i], c[(i + 1) % 4]))
                .collect();
            WallLoop { edges }
        };
        let mut loops = face();
        loops.extend([-1.5, 5.0, 0.5].map(window));
        let ring = {
            let hole = polygon(&[(0.3, 5.5), (1.7, 5.5), (1.7, 9.5), (0.3, 9.5)]);
            let hole = hole.outer().segments().iter().rev().map(Segment::reversed);
            Region::new(
                polygon(&BADGE).outer().segments().to_vec(),
                vec![hole.collect()],
                Document::default().resolution(),
            )
            .unwrap()
        };
        for turn in [0.0, 1.0, -7.0] {
            for (region, round) in [(polygon(&BADGE), vec![1, 3]), (ring.clone(), vec![1])] {
                let got = lies(&loops, &region, &laid(turn * TAU * R), TOL, R);
                assert_eq!(got, Lies::On { turn, round });
            }
        }
    }

    /// What cannot be read to the tolerance, or goes further round than the turns looked at, is not known.
    #[test]
    fn a_profile_too_far_or_too_wide_is_not_known() {
        let on = polygon(&BADGE);
        assert_eq!(lies(&face(), &on, &laid(1e12), TOL, R), Lies::Unknown);
        // a bar above the face, with a leg down to it at the bar's far end, `turns` further round
        let legged = |turns: f64, foot: f64| {
            let x = turns * TAU * R;
            let c = [
                (0.0, 21.0),
                (x, 21.0),
                (x, foot),
                (x + 1.0, foot),
                (x + 1.0, 25.0),
                (0.0, 25.0),
            ];
            lies(&face(), &polygon(&c), &laid(0.0), TOL, R)
        };
        assert_eq!(legged(10.0, 5.0), Lies::Crosses);
        assert_eq!(legged(300.0, 5.0), Lies::Unknown);
        assert_eq!(legged(300.0, 20.5), Lies::Off);
    }

    /// Another face of the wall is inside a loop only where all of its boundary is, on whichever turn the loop was
    /// read: one that crosses it is not told by a corner that lies inside, and one that follows the loop is told
    /// by the edges it shares alone.
    #[test]
    fn a_face_is_placed_by_all_of_its_boundary() {
        let up = |x: f64, y: f64, z: f64| {
            let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
            (at, Document::default())
        };
        let mm = Length::from_mm;
        let (at, doc) = up(0.0, 0.0, 0.0);
        let rod = made::cylinder(&at, mm(R), mm(20.0), &doc).unwrap().body;
        let (at, doc) = up(0.5, 5.0, 6.0);
        let tool = made::block(&at, [mm(1.0), mm(10.0), mm(3.0)], &doc)
            .unwrap()
            .body;
        let printed = imprint(&rod, &tool, Imprint::Edges, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        // the arc lengths run towards -x
        let (left, right) = (-R * fmath::asin(0.15), -R * fmath::asin(0.05));
        let on_patch = |f: &Face<'_>| {
            matches!(f.surface(), Surface::Cylinder(_)) && f.uses().count() == 4 && {
                let b = f.bounding_box().unwrap();
                b.max().z - b.min().z < 4.0
            }
        };
        let patch = printed.faces().find(on_patch).unwrap();
        let w = Wall {
            face: patch.id(),
            o: Point3::ORIGIN,
            axis: Vec3::Z,
            r: R,
            outside: true,
            radial: Vec3::Y,
            round: Vec3::Z.cross(Vec3::Y),
            angles: (0.0, 0.0),
        };
        let edges: Vec<EdgeId> = patch.uses().map(|u| u.edge().id()).collect();
        let side = patch.uses().map(Use::edge).find(|e| {
            let b = e.bounding_box().unwrap();
            b.min().x > 1.4
        });
        let side = side.unwrap().id();
        for (what, x, y, own, want) in [
            ("inside", (-2.0, 2.0), (5.0, 10.0), &[][..], Some(true)),
            ("beside", (0.0, 2.0), (5.0, 10.0), &[], Some(false)),
            ("round it", (-1.2, -0.8), (7.0, 8.0), &[], Some(false)),
            ("one corner in", (-1.0, 2.0), (8.0, 10.0), &[], None),
            ("across", (-1.0, 2.0), (5.0, 10.0), &[], None),
            (
                "a side shared",
                (left, 2.0),
                (5.0, 10.0),
                &[side],
                Some(true),
            ),
            ("all shared", (left, right), (6.0, 9.0), &edges, Some(true)),
            ("followed", (left, right), (6.0, 9.0), &[], None),
            // beside it all round, with no edge of its own in it
            (
                "near",
                (left - 2e-5, right + 2e-5),
                (5.999_98, 9.000_02),
                &[],
                Some(true),
            ),
            (
                "too near",
                (left - 1e-6, right + 1e-6),
                (5.999_999, 9.000_001),
                &[],
                None,
            ),
        ] {
            let own: BTreeSet<EdgeId> = own.iter().copied().collect();
            for turn in [0.0, 1.0, -3.0] {
                let dx = turn * TAU * R;
                let c = [(x.0, y.0), (x.1, y.0), (x.1, y.1), (x.0, y.1)];
                let c = c.map(|(x, y)| Vec2::new(x + dx, y));
                let edges = (0..4)
                    .map(|i| WallEdge::Line(c[i], c[(i + 1) % 4]))
                    .collect();
                let got = inside(patch, (&WallLoop { edges }, &own), &w, TOL);
                assert_eq!(got, want, "{what}, turn {turn}");
            }
        }
    }
}
