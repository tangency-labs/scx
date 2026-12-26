// Written for solidcorex. Apache-2.0.
//! Which curves a net read as a plane ([`crate::reading`]) is proved to have a point beside all
//! along (row PF8605).
//!
//! Every point of the net over the face's uv box is within the reading's bound of the plane. Drop the
//! net onto the plane there: a continuous map of the box, whose four sides go round a closed outline.
//! Where the winding number of that outline about a point off it is not zero, the map takes that point
//! (were it missed, the outline could be drawn together without crossing it, and would wind about it no
//! times). So the net has a point straight over it, within the bound. The degree alone says so: nothing
//! is read of which way the net faces, of folds, or of the net past the box.
//!
//! The net is the face's surface, so a point over a hole cut in the face counts as any other: what is
//! proved is how far a curve is from the surface, not from the face's region of it.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::bezier::{Hb, Patch, at, mid, patches_within};
use scx_surface::{Aim, GapError, NEAR, Plane, Surface, curve_surface_gap};

/// How often a piece of a side is halved at most.
const HALVINGS: u32 = 6;

/// The pieces of a curve looked at before it is left unanswered.
const PIECES: u32 = 2_000;

/// A share of the sizes met for the rounding of distances measured in the plane, and of the plane's
/// frame, whose axes are square and of length one to a few units of the last place.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The evaluations a curve's distance from the plane may take: one a point of a closed form's few, and
/// a fitted curve's search; short of them its upper end holds all the same.
const PLANE_GAP: u64 = 2_000;

/// How finely a distance is asked for at best, in mm: a side within it of its chord is straight.
const FINEST: f64 = 1e-11;

/// The sides of a net's uv box on the plane it is read as: a closed chain of segments, each side's
/// piece within its `reach` of its own.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Outline {
    plane: Plane,
    /// The net's proved distance from the plane over the box, with the frame's rounding.
    gap: f64,
    segments: Vec<Segment>,
    /// What a distance measured here may be off by.
    slack: f64,
    /// The farthest past a side that is answered.
    zone: f64,
}

/// A piece of the outline: it stays within `reach` of the straight segment `from..to`, as that
/// convex strip holds its Bezier points.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Segment {
    from: Point2,
    to: Point2,
    reach: f64,
}

/// A disc of the plane holding what was asked of it.
#[derive(Debug, Clone, Copy)]
struct Disc {
    at: Point2,
    radius: f64,
}

/// A piece of a curve dropped onto the plane: within `bow` of the chord between its ends, and in the
/// disc `whole`.
#[derive(Debug, Clone, Copy)]
struct Piece {
    ends: [Disc; 2],
    bow: f64,
    whole: Disc,
}

impl Piece {
    const fn point(d: Disc) -> Self {
        Self {
            ends: [d, d],
            bow: 0.0,
            whole: d,
        }
    }

    /// Whether the net's side along `s` comes nowhere near the piece, nor the chord between its ends: each
    /// is in the disc and in the strip about the chord. The allowances and `slack` are off the distance.
    /// Two segments that do not cross are nearest at an end of one of them; that they do not is read off
    /// both ends of one lying on one side of the other's line.
    fn clear_of(&self, s: &Segment, slack: f64) -> bool {
        let whole = self.whole;
        if distance(whole.at, s.from, s.to) > s.reach + whole.radius + slack {
            return true;
        }
        let [p, q] = self.ends;
        let apart = |a: Point2, b: Point2, c: Point2, d: Point2| {
            let [e, f] = [c, d].map(|x| turn(a, b, x));
            (e.lo > 0.0 && f.lo > 0.0) || (e.hi < 0.0 && f.hi < 0.0)
        };
        if !(apart(p.at, q.at, s.from, s.to) || apart(s.from, s.to, p.at, q.at)) {
            return false;
        }
        let nearest = distance(p.at, s.from, s.to)
            .min(distance(q.at, s.from, s.to))
            .min(distance(s.from, p.at, q.at))
            .min(distance(s.to, p.at, q.at));
        nearest > s.reach + self.bow + p.radius.max(q.radius) + slack
    }
}

impl Outline {
    /// The outline of `net` over `uv`, the box over which its points are within `gap` of `plane`.
    /// Its curved sides are cut to within `zone`, and no curve farther than that past a side is
    /// answered. `None` where a side has no bound: a weight not proved
    /// positive, or no number.
    // perf: PF8605: the net's Bezier patches over the box, once a face, and only for a face whose
    // section is asked about ([`Outline::within`]).
    pub(crate) fn new(
        net: &NurbsSurface<3>,
        uv: &Extent2d,
        plane: &Plane,
        gap: f64,
        zone: f64,
    ) -> Option<Self> {
        let sides = sides(&patches_within(net, uv)?)?;
        let mut pieces = Vec::new();
        for side in sides {
            cut(plane, side, zone, HALVINGS, &mut pieces)?;
        }
        let starts: Vec<Disc> = pieces
            .iter()
            .map(|p| p.first().copied())
            .collect::<Option<_>>()?;
        let ends = starts.iter().cycle().skip(1);
        // A net is continuous (`NurbsSurface::new`): each piece ends where the next starts, a point
        // within that one's bound.
        let segments: Vec<Segment> = pieces
            .iter()
            .zip(starts.iter().zip(ends))
            .map(|(p, (from, to))| Segment {
                from: from.at,
                to: to.at,
                reach: strip(p, from.at, to.at).max(to.radius),
            })
            .collect();
        let o = plane.frame().origin();
        let size = starts
            .iter()
            .fold(o.x.abs().max(o.y.abs()).max(o.z.abs()), |m, p| {
                m.max(p.at.x.abs()).max(p.at.y.abs())
            });
        let slack = ROUNDING * size;
        let finite = slack.is_finite() && gap.is_finite();
        (finite && segments.iter().all(|s| s.reach.is_finite())).then_some(Self {
            plane: *plane,
            gap: gap + slack,
            segments,
            slack,
            zone,
        })
    }

    /// The distance `curve` over `interval` is proved to stay within of the net over its box: its own
    /// from the plane, the net's, and how far it runs from the part of the plane the net is proved over
    /// ([`Self::past`]). `None` where that is not shown: a curve near a bowed side, which is known no
    /// nearer than its bow, or past the resolution.
    pub(crate) fn within(&self, curve: &Curve, interval: &Extent1d, stop: &Stop) -> Option<f64> {
        let past = self.past(curve, interval)?;
        let plane = Surface::Plane(self.plane);
        let aim = Aim::Width(self.slack.max(FINEST));
        let budget = &mut Budget::new(PLANE_GAP);
        let off = match curve_surface_gap(curve, interval, &plane, aim, budget, stop) {
            Ok(g) | Err(GapError::Undecided { reached: g, .. }) => g.upper(),
            Err(_) => return None,
        };
        // The net's point straight over a covered one: across the plane they are one but for the
        // frame's rounding, a share of the distance itself.
        Some((off + self.gap + past) * (1.0 + ROUNDING)).filter(|d| d.is_finite())
    }

    /// The most a point of `curve` dropped onto the plane is from a point the net takes there. A piece
    /// clear of the outline is on one side of it, so one point's winding number is all its points': not
    /// zero, and they are covered. The whole of any other is as far as from a straight side at most
    /// ([`Self::off_straight`]). Pieces are halved until that says no more than some point of the curve
    /// shows, but for the finest width or a share of it. `None` past `zone`: the straight side is then not
    /// the near one, or the curve is no section of the net.
    // perf: PF8605: a piece asks every segment; the pieces run down to where the curve meets the rim, a
    // few a halving.
    fn past(&self, curve: &Curve, interval: &Extent1d) -> Option<f64> {
        // what a point alone shows
        let shown = |d: Disc| {
            let point = Piece::point(d);
            if self.over(&point) {
                0.0
            } else {
                self.off_straight(&point)
            }
        };
        let (lo, hi) = (interval.min(), interval.max());
        let ends = [self.disc(curve, lo, lo)?, self.disc(curve, hi, hi)?];
        let mut seen = ends.map(shown).into_iter().fold(0.0, f64::max);
        let (mut most, mut left) = (0.0_f64, PIECES);
        let mut open = vec![([lo, hi], ends)];
        while let Some(([lo, hi], ends)) = open.pop() {
            if seen > self.zone {
                return None;
            }
            left = left.checked_sub(1)?;
            let whole = self.disc(curve, lo, hi)?;
            let bow = bow(curve, [lo, hi]).min(2.0 * whole.radius);
            let piece = Piece { ends, bow, whole };
            if self.over(&piece) {
                continue;
            }
            let far = self.off_straight(&piece);
            let t = 0.5 * lo + 0.5 * hi;
            if far <= seen * (1.0 + NEAR) + FINEST || !(lo < t && t < hi) {
                most = most.max(far);
                continue;
            }
            let m = self.disc(curve, t, t)?;
            seen = seen.max(shown(m));
            let [p, q] = ends;
            open.extend([([t, hi], [m, q]), ([lo, t], [p, m])]);
        }
        (most <= self.zone).then_some(most)
    }

    /// Whether `piece` is clear of the outline and the outline goes round it.
    fn over(&self, piece: &Piece) -> bool {
        let [p, _] = piece.ends;
        self.segments.iter().all(|s| piece.clear_of(s, self.slack))
            && self.winding(p.at).is_some_and(|n| n != 0)
    }

    /// How far any point of `piece` is at most from a point of the net's straight sides, infinite where
    /// there is none: the distance from a segment is convex, so along the piece's chord it is greatest at
    /// an end. The net's side runs from the one end of its segment to the other and stays within `reach`
    /// of it, so by continuity each point of the segment (not of its line) has one of the side's within
    /// `reach`.
    fn off_straight(&self, piece: &Piece) -> f64 {
        self.segments
            .iter()
            .filter(|s| s.reach <= self.slack.max(FINEST))
            .map(|s| strip(&piece.ends, s.from, s.to) + s.reach + piece.bow + self.slack)
            .fold(f64::INFINITY, f64::min)
    }

    /// The disc of the plane holding `curve` between `a` and `b`.
    fn disc(&self, curve: &Curve, a: f64, b: f64) -> Option<Disc> {
        let p = curve.enclose_over(a, b);
        dropped(&self.plane, [p.x, p.y, p.z])
    }

    /// How often the outline goes round `q`, a point clear of it: the crossings of the ray from `q`
    /// along x, up less down. `None` where a crossing's side is within its rounding.
    fn winding(&self, q: Point2) -> Option<i32> {
        let mut n = 0;
        for s in &self.segments {
            let up = s.from.y <= q.y && q.y < s.to.y;
            let down = s.to.y <= q.y && q.y < s.from.y;
            if !(up || down) {
                continue;
            }
            let left = turn(s.from, s.to, q);
            if left.lo > 0.0 {
                n += i32::from(up);
            } else if left.hi < 0.0 {
                n -= i32::from(down);
            } else {
                return None;
            }
        }
        Some(n)
    }
}

/// Which side of the line from `a` to `b` the point `q` is on: left of it above nought.
fn turn(a: Point2, b: Point2, q: Point2) -> Ivl {
    let less = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    less(b.x, a.x) * less(q.y, a.y) - less(q.x, a.x) * less(b.y, a.y)
}

/// How far `curve` between `lo` and `hi` is at most from its chord: an eighth of its second derivative's
/// bound over the square of the range. Infinite where it may turn a corner between them, at a knot.
fn bow(curve: &Curve, [lo, hi]: [f64; 2]) -> f64 {
    match curve {
        Curve::Line(_) => return 0.0,
        Curve::Nurbs(n) if n.knots().iter().any(|&k| lo < k && k < hi) => return f64::INFINITY,
        _ => {}
    }
    let [_, c] = curve.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d;
    let width = (Ivl::from(hi) - Ivl::from(lo)).mag();
    let bent = scx_num::interval::norm3_upper([c.x.mag(), c.y.mag(), c.z.mag()]);
    0.125 * bent * width * width * (1.0 + ROUNDING)
}

/// The Bezier points of the box's sides, in order round it.
fn sides(patches: &[Patch]) -> Option<Vec<Vec<Hb>>> {
    let lo = patches.first()?.lo.x;
    let nv = patches.iter().take_while(|p| p.lo.x == lo).count();
    let row = |p: &Patch, along_u: bool, last: bool| -> Option<Vec<Hb>> {
        let (m, n) = p.degrees;
        let index = |k: usize| match (along_u, last) {
            (true, false) => k * (n + 1),
            (true, true) => k * (n + 1) + n,
            (false, false) => k,
            (false, true) => m * (n + 1) + k,
        };
        (0..=if along_u { m } else { n })
            .map(|k| p.net.get(index(k)).copied())
            .collect()
    };
    let columns = || patches.chunks(nv);
    let low = columns().map(|c| row(c.first()?, true, false));
    let right = columns().next_back()?.iter().map(|p| row(p, false, true));
    let high = columns()
        .rev()
        .map(|c| row(c.last()?, true, true).map(turned));
    let left = columns().next()?.iter().rev();
    let left = left.map(|p| row(p, false, false).map(turned));
    low.chain(right).chain(high).chain(left).collect()
}

fn turned(mut row: Vec<Hb>) -> Vec<Hb> {
    row.reverse();
    row
}

/// The Bezier points `row` on `plane`, halved until each piece is within `fine` of its chord.
fn cut(
    plane: &Plane,
    row: Vec<Hb>,
    fine: f64,
    halvings: u32,
    out: &mut Vec<Vec<Disc>>,
) -> Option<()> {
    let discs: Vec<Disc> = row.iter().map(|h| point(plane, h)).collect::<Option<_>>()?;
    let (from, to) = (discs.first()?.at, discs.last()?.at);
    if halvings == 0 || strip(&discs, from, to) <= fine {
        out.push(discs);
        return Some(());
    }
    // de Casteljau's halves
    let (mut level, mut low, mut high) = (row, Vec::new(), Vec::new());
    while let (Some(&a), Some(&b)) = (level.first(), level.last()) {
        low.push(a);
        high.push(b);
        level = level
            .iter()
            .zip(level.iter().skip(1))
            .map(|(a, b)| mid(a, b))
            .collect();
    }
    high.reverse();
    cut(plane, low, fine, halvings - 1, out)?;
    cut(plane, high, fine, halvings - 1, out)
}

/// A Bezier point with its bound on `plane`; `None` where its weight is not proved positive.
fn point(plane: &Plane, h: &Hb) -> Option<Disc> {
    let held = |k: usize| Ivl::from(at(&h.0, k)) + Ivl::new(-at(&h.1, k), at(&h.1, k));
    let w = held(3);
    if !(w.is_finite() && w.lo > 0.0) {
        return None;
    }
    dropped(plane, [held(0) / w, held(1) / w, held(2) / w])
}

/// The box `p` dropped onto `plane`: a disc in the plane's own coordinates.
fn dropped(plane: &Plane, p: [Ivl; 3]) -> Option<Disc> {
    let f = plane.frame();
    let o: Point3 = f.origin();
    let [x, y, z] = p;
    let d = [x - Ivl::from(o.x), y - Ivl::from(o.y), z - Ivl::from(o.z)];
    let along = |a: scx_num::vector3d::Vec3| {
        let [x, y, z] = d;
        x * Ivl::from(a.x) + y * Ivl::from(a.y) + z * Ivl::from(a.z)
    };
    let (a, b) = (along(f.x().as_vec()), along(f.y().as_vec()));
    let at = Point2::new(a.mid(), b.mid());
    let half = |i: Ivl, m: f64| (i - Ivl::from(m)).mag();
    let radius = scx_num::interval::norm3_upper([half(a, at.x), half(b, at.y), 0.0]);
    (at.x.is_finite() && at.y.is_finite() && radius.is_finite()).then_some(Disc { at, radius })
}

/// How far the discs of `row` reach from the segment `from..to` at most.
fn strip(row: &[Disc], from: Point2, to: Point2) -> f64 {
    row.iter()
        .map(|d| distance(d.at, from, to) + d.radius)
        .fold(0.0, f64::max)
}

fn distance(p: Point2, from: Point2, to: Point2) -> f64 {
    let (d, e) = (to - from, p - from);
    let length = d.dot(d);
    let t = if length > 0.0 {
        (e.dot(d) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    scx_num::fmath::hypot(e.x - t * d.x, e.y - t * d.y)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_curve::{Circle, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    const ZONE: f64 = 1e-5;

    /// The quadratic net of three rows of three points, over the unit square.
    fn net(rows: [[[f64; 3]; 3]; 3]) -> NurbsSurface<3> {
        let ends = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = Net::new(3, 3, rows.concat()).unwrap();
        NurbsSurface::new(ends(), ends(), points, None).unwrap()
    }

    /// The square of side 2 about the origin, its side at `x = 1` bowed out by `bow` in its middle
    /// and the whole lifted by `lift` there.
    fn square(bow: f64, lift: f64) -> NurbsSurface<3> {
        let row = |x: f64, mid: f64, z: f64| [[x, -1.0, 0.0], [mid, 0.0, z], [x, 1.0, 0.0]];
        let (first, last) = (row(-1.0, -1.0, 0.0), row(1.0, 1.0 + 2.0 * bow, 0.0));
        net([first, row(0.0, 0.0, 4.0 * lift), last])
    }

    fn outline(n: &NurbsSurface<3>, gap: f64) -> Outline {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        Outline::new(n, &uv, &Plane::new(f), gap, ZONE).unwrap()
    }

    /// The figure for the arc of radius `r` about `(x, y, z)`, square to z, over `turn`.
    fn arc(o: &Outline, [x, y, z]: [f64; 3], r: f64, turn: [f64; 2]) -> Option<f64> {
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let over = Extent1d::new(turn[0], turn[1]).unwrap();
        o.within(&Curve::Circle(c), &over, &Stop::new())
    }

    /// Clear of the rim a curve is as far from the net as from the plane, and the net's bound more.
    #[test]
    fn a_curve_over_the_net_states_the_planes_distance_and_the_nets() {
        let (lift, off) = (3e-6, 2e-6);
        let o = outline(&square(0.0, lift), lift);
        let got = arc(&o, [0.1, 0.0, off], 0.5, [0.0, 1.0]).unwrap();
        assert!(got >= lift + off && got < lift + off + 1e-10, "{got:e}");
        // whichever way round the net runs: its rows turned about
        let mut back = [[[0.0; 3]; 3]; 3];
        for (row, x) in back.iter_mut().zip([1.0, 0.0, -1.0]) {
            *row = [[x, -1.0, 0.0], [x, 0.0, 0.0], [x, 1.0, 0.0]];
        }
        assert!(arc(&outline(&net(back), 0.0), [0.1, 0.0, 0.0], 0.5, [0.0, 1.0]).unwrap() < 1e-10);
    }

    /// A curve that ends on a straight side of the net is over it whole; one that runs past states how
    /// far it does, wherever along it that is, and no less.
    #[test]
    fn a_curve_past_a_straight_side_states_how_far_it_runs() {
        let o = outline(&square(0.0, 0.0), 0.0);
        // from its farthest point along x inwards, and through that point
        for turn in [[0.0, 1.0], [-1.0, 1.0]] {
            for past in [0.0, 1e-7, 3.4e-6] {
                let got = arc(&o, [0.5 + past, 0.0, 0.0], 0.5, turn).unwrap();
                assert!(near(got, past), "{past:e} {got:e}");
            }
            // past the resolution nothing is said
            assert_eq!(arc(&o, [0.6, 0.0, 0.0], 0.5, turn), None);
            let within = arc(&o, [0.5 - 1e-6, 0.0, 0.0], 0.5, turn).unwrap();
            assert!(within < 1e-10, "{within:e}");
        }
    }

    /// `got` is no less than `truth`, and no more than the search for it leaves.
    fn near(got: f64, truth: f64) -> bool {
        got >= truth && got <= truth * (1.0 + 4.0 * NEAR) + 1e-10
    }

    /// Past a corner a curve is as far as the corner, not as either side's line; along a side but
    /// outside it, as far as it lies out, and its distance from the plane is added.
    #[test]
    fn a_line_past_a_corner_or_beside_a_side_states_its_distance() {
        let o = outline(&square(0.0, 0.0), 0.0);
        let line = |from: [f64; 3], to: [f64; 3]| {
            let [p, q] = [from, to].map(|[x, y, z]| Point3::new(x, y, z));
            let line = Line::through(p, q).unwrap();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            o.within(&Curve::Line(line), &over, &Stop::new()).unwrap()
        };
        let e = 1e-6;
        // through the corner (1, 1), and along the side x = 1, on its line, past that corner
        let got = line([0.5, 0.5, 0.0], [1.0 + e, 1.0 + e, 0.0]);
        assert!(near(got, e * 2.0_f64.sqrt()), "{got:e}");
        let got = line([1.0, 0.0, 0.0], [1.0, 1.0 + e, 0.0]);
        assert!(near(got, e), "{got:e}");
        for off in [0.0, 5e-7] {
            let got = line([1.0 + e, -0.5, off], [1.0 + e, 0.5, off]);
            assert!(near(got, e + off), "{got:e}");
        }
    }

    /// A bowed side is known to its pieces' bend: a curve in the bow, past the side's chord, is
    /// over the net; one past the bow, or ending on it, is not answered, however slight the bow.
    #[test]
    fn a_bowed_side_is_followed() {
        let o = outline(&square(0.2, 0.0), 0.0);
        let near = |x: f64| arc(&o, [x - 0.1, 0.0, 0.0], 0.1, [-0.1, 0.1]);
        assert!(near(1.19).is_some());
        assert_eq!(near(1.21), None);
        // a side bowed in leaves the chord's own strip bare
        let o = outline(&square(-0.2, 0.0), 0.0);
        let near = |x: f64| arc(&o, [x - 0.1, 0.0, 0.0], 0.1, [-0.1, 0.1]);
        assert!(near(0.79).is_some());
        assert_eq!(near(0.81), None);
        for (bow, answered) in [(4e-12, true), (6e-12, false)] {
            let o = outline(&square(bow, 0.0), 0.0);
            let got = arc(&o, [0.5, 0.0, 0.0], 0.5, [0.0, 1.0]);
            assert_eq!(got.is_some(), answered, "{bow:e}: {got:?}");
        }
    }

    /// A net folded back over itself: where the fold passes the outline the outline goes round no
    /// point, and nothing is said; where one sheet lies, it is.
    #[test]
    fn a_fold_past_the_outline_is_not_claimed() {
        // x runs from -1 out to 5/3 and back to 1: past 1 it lies double
        let row = |x: f64| [[x, -1.0, 0.0], [x, 0.0, 0.0], [x, 1.0, 0.0]];
        let o = outline(&net([row(-1.0), row(3.0), row(1.0)]), 0.0);
        assert!(arc(&o, [0.0, 0.0, 0.0], 0.5, [0.0, 1.0]).is_some());
        assert_eq!(arc(&o, [0.8, 0.0, 0.0], 0.5, [0.0, 0.5]), None);
    }
}
