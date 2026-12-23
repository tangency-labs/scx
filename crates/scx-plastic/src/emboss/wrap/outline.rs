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

use scx_bodyq::{Near, Wave, angle_about, circle_round_axis, ellipse_on_wall, line_along_axis};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Point3;
use scx_planar::{Place, Region, Segment};

use super::{Laid, Wall, segments};

/// The most edge uses a wall's boundary is read over (the pin's).
const MAX_EDGES: usize = 4096;
/// The steps an arc or an ellipse is followed round the axis by, each well under half a turn
/// for any edge of a wall in one piece (the pin's).
const SWEEP_STEPS: u32 = 16;
/// The halvings a profile segment and an edge are compared by before they are taken to meet
/// (the pin's).
const MEET_HALVINGS: usize = 256;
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
        self.edges
            .iter()
            .filter(|e| {
                let (lo, hi) = e.xs();
                lo <= p.x && p.x < hi && e.height(p.x) > p.y
            })
            .count()
            % 2
            == 1
    }
}

/// Whether wall point `p` is on the face whose loops are `loops` (the outer loop first).
fn on_face(loops: &[WallLoop], p: Vec2) -> bool {
    loops.first().is_some_and(|o| o.contains(p)) && !loops.iter().skip(1).any(|h| h.contains(p))
}

/// The angle of `p` about the wall's axis, from its line of contact towards `round`.
fn angle(w: &Wall, p: Point3) -> f64 {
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
pub(super) fn read(body: &Brep, face: FaceId, w: &Wall, near: &Near) -> Option<Vec<WallLoop>> {
    let f = body.face(face)?;
    let r = Length::from_mm(w.r);
    let tol = near.coincidence().mm();
    let mut out = Vec::new();
    for lp in f.loops() {
        if lp.len() > MAX_EDGES {
            return None;
        }
        let mut points: Vec<Vec2> = Vec::new();
        let mut waves: Vec<Option<Wave>> = Vec::new();
        let mut running: Option<f64> = None;
        let mut first = None;
        for u in lp.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let (pa, pb) = (u.start().point(), u.end().point());
            let at = angle(w, pa);
            let start = running.map_or(at, |t| t + wrapped(at - t));
            let mut wave = None;
            let sweep = match curve {
                Curve::Line(_) => {
                    if !line_along_axis(pa, pb, w.axis, near).ok()? {
                        return None;
                    }
                    0.0
                }
                Curve::Circle(_) | Curve::Ellipse(_) => {
                    match curve {
                        Curve::Circle(c) => {
                            if !circle_round_axis(c, w.o, w.axis, r, near) {
                                return None;
                            }
                        }
                        Curve::Ellipse(el) => {
                            wave = Some(ellipse_on_wall(
                                el, w.o, w.axis, w.radial, w.round, r, near,
                            )?);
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
                _ => return None,
            };
            first.get_or_insert(start);
            points.push(Vec2::new(start * w.r, (pa - w.o).dot(w.axis)));
            waves.push(wave);
            running = Some(start + sweep);
        }
        let (Some(f0), Some(end)) = (first, running) else {
            return None;
        };
        // a loop that winds round the axis has no seam to unroll at
        if ((end - f0) * w.r).abs() > tol {
            return None;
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
                        return None;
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
            return None;
        }
        out.push(WallLoop { edges });
    }
    on_one_turn(&mut out, TAU * w.r);
    Some(out)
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
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Lies {
    /// On the face, clear of all its edges by the tolerance, once moved back this many whole turns.
    On(f64),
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
pub(super) fn lies(loops: &[WallLoop], region: &Region, laid: &Laid, tol: f64, r: f64) -> Lies {
    let (face, own) = (extent(loops), [0, 1].map(|w| laid.region_extent(region, w)));
    let [across, up] = own;
    // The laying keeps lengths, so no number it adds up is past this.
    let far = own
        .iter()
        .flat_map(|&(lo, hi)| [lo, hi])
        .fold(0.0, |m: f64, v| m.max(v.abs()))
        + laid.at.length();
    // `far` is not finite for a curve with no box.
    if !far.is_finite() || ROUNDINGS * f64::EPSILON * far > tol {
        return Lies::Unknown;
    }
    if up.0 > face.1.1 + tol || up.1 < face.1.0 - tol {
        return Lies::Off;
    }
    let turn = TAU * r;
    let (from, to) = turns(across, face.0, tol, turn);
    let mut known = true;
    for k in 0..=MAX_TURNS {
        let k = from + f64::from(k);
        if k > to {
            return if known { Lies::Off } else { Lies::Unknown };
        }
        let there = laid.moved(-k * turn);
        match on_turn(loops, region, &there, tol) {
            // No two turns of the face overlap, so a profile inside one is clear of the rest.
            Some(Lies::On(_)) => return Lies::On(k),
            Some(Lies::Crosses) => return Lies::Crosses,
            Some(_) => {}
            None => known = false,
        }
    }
    Lies::Unknown
}

/// The first and the last whole turn, `turn` long, that can bring `region` within `tol` of `face`, both
/// extents of arc length.
fn turns(region: (f64, f64), face: (f64, f64), tol: f64, turn: f64) -> (f64, f64) {
    (
        ((region.0 - tol - face.1) / turn).floor(),
        ((region.1 + tol - face.0) / turn).ceil(),
    )
}

/// [`lies`] on the one turn `laid` lays the region on, [`Lies::On`] with no turn; `None` where it is not known.
fn on_turn(loops: &[WallLoop], region: &Region, laid: &Laid, tol: f64) -> Option<Lies> {
    let mut clear = true;
    for s in segments(region) {
        match crosses(loops, s, laid, tol) {
            Some(true) => return Some(Lies::Crosses),
            Some(false) => {}
            None => clear = false,
        }
    }
    if !clear {
        return None;
    }
    // Clear of every edge, it is on the face or off it as a whole.
    let first = region.outer().segments().first()?;
    if on_face(loops, laid.point(first.start())) {
        return Some(Lies::On(0.0));
    }
    // It is off the face unless a loop of the face lies inside it.
    let mut inside = Some(Lies::Off);
    for e in loops.iter().filter_map(|l| l.edges.first()) {
        match region.classify(laid.back(e.start())) {
            Ok(Place::Outside) => {}
            Ok(Place::Inside) => return Some(Lies::Crosses),
            _ => inside = None,
        }
    }
    inside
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
/// taken to meet.
fn meets(edge: WallEdge, piece: Piece<'_>, laid: &Laid, tol: f64, budget: &mut usize) -> bool {
    let ((sl, sh), (el, eh)) = (piece.bounds(laid), edge.bounds());
    if sl.x > eh.x + tol || el.x > sh.x + tol || sl.y > eh.y + tol || el.y > sh.y + tol {
        return false;
    }
    let (ss, es) = ((sh - sl).length(), (eh - el).length());
    if (ss <= tol && es <= tol) || *budget == 0 {
        return true;
    }
    *budget -= 1;
    if ss >= es {
        let (a, b) = piece.halves();
        meets(edge, a, laid, tol, budget) || meets(edge, b, laid, tol, budget)
    } else {
        let (a, b) = edge.halves();
        meets(a, piece, laid, tol, budget) || meets(b, piece, laid, tol, budget)
    }
}

/// Whether profile segment `seg` comes within `tol` of an edge of the face; `None` where the halvings ran
/// out before that was known of one, and it comes to no other.
fn crosses(loops: &[WallLoop], seg: &Segment, laid: &Laid, tol: f64) -> Option<bool> {
    let whole = Piece {
        seg,
        s0: 0.0,
        s1: 1.0,
    };
    let mut known = Some(false);
    for &e in loops.iter().flat_map(|l| &l.edges) {
        let mut budget = MEET_HALVINGS;
        if meets(e, whole, laid, tol, &mut budget) {
            if budget > 0 {
                return Some(true);
            }
            known = None;
        }
    }
    known
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::vector2d::Point2;

    const TOL: f64 = 1e-5;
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
            assert_eq!(at(0.0), Lies::On(k));
            assert_eq!(at(5.99), Lies::On(k));
            assert_eq!(at(6.0), Lies::Crosses);
            assert_eq!(at(9.0), Lies::Crosses);
            assert_eq!(at(10.01), Lies::Off);
            assert_eq!(at(0.5 * TAU * R), Lies::Off);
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
}
