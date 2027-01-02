// Written for solidcorex. Apache-2.0.
//! At which heights a section is filled, by how far a point of it stands beside the path.
//!
//! Where a sweep's lines run beside each other a point of space can stand `d` beside one of them and
//! `e` beside another. That the other sweeps over it takes more than reaching `e`: the section has to be
//! filled at `e` at the very height. [`Heights`] cuts the section between the places where its outline
//! turns back or bends, so that between two of them it is a stack of [`Cell`]s whose lower and upper
//! edge each run one way, and [`Heights::holds`] says at which `e` all of a cell's heights are filled.

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, Segment};

use crate::error::MakeError;

/// What is asked before work of so many steps.
pub(super) type Pay<'a> = &'a mut dyn FnMut(usize) -> Result<(), MakeError>;

/// A piece of the outline along which neither the distance nor the height turns back.
struct Edge<'a> {
    seg: &'a Segment,
    /// Its part of the segment's parameter, and `(distance, height)` at both ends, the nearer first.
    on: [f64; 2],
    ends: [Vec2; 2],
}

/// One stack's part of the section between two breaks: its lower and its upper edge there, each at the
/// nearer break and at the farther.
#[derive(Clone, Copy, Debug)]
pub(super) struct Cell {
    pub(super) band: usize,
    lower: [f64; 2],
    upper: [f64; 2],
}

/// One limit of the distances beside a second line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Limit {
    At(f64),
    /// The point's distance beside the first line.
    Same,
}

/// The section's cells to one side and the other of the path.
pub(super) struct Heights {
    /// The distances of the breaks, ascending.
    pub(super) breaks: Vec<f64>,
    /// By band, between one break and the next, its cells upwards; `None` where they do not pair up.
    cells: Vec<Option<Vec<Cell>>>,
    /// The heights at which an edge ends, ascending.
    levels: Vec<f64>,
    /// Less than this apart is one.
    slack: f64,
}

impl Heights {
    /// Those of `profile`, whose point `(u, v)` stands `u across.x + v across.y` beside the path and
    /// `u up.x + v up.y` high.
    pub(super) fn of(
        profile: &Region,
        across: Vec2,
        up: Vec2,
        zone: f64,
        pay: Pay<'_>,
    ) -> Result<Self, MakeError> {
        let slack = zone * 1e-3;
        let mut edges = Vec::new();
        for l in core::iter::once(profile.outer()).chain(profile.holes()) {
            for seg in l.segments() {
                one_way(seg, across, up, zone, &mut edges, pay)?;
            }
        }
        let apart = |mut v: Vec<f64>| {
            v.sort_by(f64::total_cmp);
            let mut out: Vec<f64> = Vec::with_capacity(v.len());
            for x in v {
                if out.last().is_none_or(|l| x > l + slack) {
                    out.push(x);
                }
            }
            out
        };
        pay(edges.len())?;
        let breaks = apart(edges.iter().flat_map(|e| e.ends).map(|p| p.x).collect());
        let levels = apart(edges.iter().flat_map(|e| e.ends).map(|p| p.y).collect());
        let mut through: Vec<Vec<[f64; 2]>> = vec![Vec::new(); breaks.len().saturating_sub(1)];
        for e in &edges {
            let [a, b] = e.ends;
            let first = breaks.partition_point(|x| *x < a.x - slack);
            let last = breaks.partition_point(|x| *x <= b.x + slack);
            let within = breaks.get(first..last).unwrap_or_default();
            pay(within.len())?;
            for (w, band) in within.windows(2).zip(through.iter_mut().skip(first)) {
                if let &[from, to] = w {
                    band.push([e.height(from, across, up), e.height(to, across, up)]);
                }
            }
        }
        let cells = through.into_iter().enumerate().map(|(band, mut at)| {
            at.sort_by(|a, b| (a[0] + a[1]).total_cmp(&(b[0] + b[1])));
            at.len().is_multiple_of(2).then(|| {
                let (pairs, _) = at.as_chunks::<2>();
                let pairs = pairs
                    .iter()
                    .map(|&[lower, upper]| Cell { band, lower, upper });
                pairs.collect()
            })
        });
        Ok(Self {
            cells: cells.collect(),
            breaks,
            levels,
            slack,
        })
    }

    /// The band between breaks that `d` lies in.
    pub(super) fn band(&self, d: f64) -> Option<usize> {
        let k = self.breaks.partition_point(|x| *x <= d).checked_sub(1)?;
        (k + 1 < self.breaks.len()).then_some(k)
    }

    /// The cells of a band; `None` where the outline there could not be told.
    pub(super) fn cells(&self, band: usize) -> Option<&[Cell]> {
        self.cells.get(band)?.as_deref()
    }

    /// `cell` cut at every height an edge ends, where both its edges are level.
    pub(super) fn levels(&self, cell: &Cell) -> Vec<Cell> {
        let level = |e: [f64; 2]| (e[1] - e[0]).abs() <= self.slack;
        if !(level(cell.lower) && level(cell.upper)) {
            return vec![*cell];
        }
        let (low, high) = (cell.lower[0], cell.upper[0]);
        let from = self.levels.partition_point(|z| *z <= low + self.slack);
        let to = self.levels.partition_point(|z| *z < high - self.slack);
        let inner = self.levels.get(from..to).unwrap_or_default();
        let floors = core::iter::once(low).chain(inner.iter().copied());
        let roofs = inner.iter().copied().chain([high]);
        floors
            .zip(roofs)
            .map(|(a, b)| Cell {
                band: cell.band,
                lower: [a; 2],
                upper: [b; 2],
            })
            .collect()
    }

    /// Between which distances the section is filled at every height `cell` has at a point's own.
    pub(super) fn holds(&self, cell: &Cell, pay: Pay<'_>) -> Result<Vec<[Limit; 2]>, MakeError> {
        let (low, high) = (
            cell.lower[0].min(cell.lower[1]) + self.slack,
            cell.upper[0].max(cell.upper[1]) - self.slack,
        );
        let mut filled = Vec::with_capacity(self.cells.len());
        for (band, cells) in self.cells.iter().enumerate() {
            let cells = cells.as_deref().unwrap_or_default();
            pay(cells.len() + 1)?;
            filled.push(
                band != cell.band
                    && cells.iter().any(|c| {
                        c.lower[0].max(c.lower[1]) <= low && c.upper[0].min(c.upper[1]) >= high
                    }),
            );
        }
        let (floor, roof) = (cell.lower[1] - cell.lower[0], cell.upper[1] - cell.upper[0]);
        // no lower and no less high towards the path, or away from it
        let nearer = floor >= -self.slack && roof <= self.slack;
        let farther = floor <= self.slack && roof >= -self.slack;
        let mut out: Vec<[Limit; 2]> = Vec::new();
        let mut open: Option<Limit> = None;
        for (band, filled) in filled.iter().enumerate() {
            let Some(&[from, to]) = self.breaks.get(band..band + 2) else {
                break;
            };
            if band == cell.band {
                let lo = open.take();
                match (nearer, farther) {
                    (true, true) => open = lo.or(Some(Limit::At(from))),
                    (true, false) => {
                        out.push([lo.unwrap_or(Limit::At(from)), Limit::Same]);
                    }
                    (false, up) => {
                        out.extend(lo.map(|lo| [lo, Limit::At(from)]));
                        open = up.then_some(Limit::Same);
                    }
                }
                if open.is_none() {
                    continue;
                }
            } else if *filled {
                open = open.or(Some(Limit::At(from)));
            } else if let Some(lo) = open.take() {
                out.push([lo, Limit::At(from)]);
            }
            if band + 2 == self.breaks.len()
                && let Some(lo) = open.take()
            {
                out.push([lo, Limit::At(to)]);
            }
        }
        Ok(out)
    }
}

impl Edge<'_> {
    /// How high it is at the distance `d`, which it reaches.
    fn height(&self, d: f64, across: Vec2, up: Vec2) -> f64 {
        let [a, b] = self.ends;
        if d <= a.x {
            return a.y;
        }
        if d >= b.x {
            return b.y;
        }
        if matches!(self.seg, Segment::Line { .. }) {
            return a.y + (b.y - a.y) * ((d - a.x) / (b.x - a.x));
        }
        let points = self.seg.points();
        let at = |s: f64| {
            let p = points.point(s);
            Vec2::new(p.x * across.x + p.y * across.y, p.x * up.x + p.y * up.y)
        };
        let [mut near, mut far] = self.on;
        for _ in 0..60 {
            let mid = 0.5 * (near + far);
            if at(mid).x <= d {
                near = mid;
            } else {
                far = mid;
            }
        }
        at(0.5 * (near + far)).y.clamp(a.y.min(b.y), a.y.max(b.y))
    }
}

/// A spline or a held conic seen from its start, its distance along x and its height along y; `None` for
/// any other segment.
fn in_place(seg: &Segment, across: Vec2, up: Vec2) -> Option<Segment> {
    let seen = |p: &Point2, from: &Point2| {
        let on = *p - *from;
        Point2::new(on.dot(across), on.dot(up))
    };
    match seg {
        Segment::Cubic { start, c1, c2, end } => {
            let at = |p| seen(p, start);
            Some(Segment::cubic(at(start), at(c1), at(c2), at(end)))
        }
        Segment::Bezier(b) => {
            let from = b.controls().first()?;
            let at: Vec<_> = b.controls().iter().map(|p| seen(p, from)).collect();
            Segment::bezier(&at)
        }
        // one that bows by a hair is level at a slant too
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            let at = |p| seen(p, start);
            Segment::rational(at(start), at(apex), at(end), *weight)
        }
        _ => None,
    }
}

/// How the distance or the height runs along a part of a segment.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    Up,
    Down,
    /// It stays the same: it changes by no more than [`LEVEL`] of the part's length, and by no more than
    /// the slack.
    Level,
    /// Not told.
    Open,
}

/// The change along a part, of its length, that is none. An ordinary turn is cut much shorter than where
/// it is this flat, and so stays where it is. Parts that are level add up to no more than this of their
/// own length together, so an edge that takes them in strays from one way by no more than that.
const LEVEL: f64 = 1e-9;

impl Way {
    /// How the two parts together run; `None` where they turn between them, or one is not told. Level
    /// goes with either.
    fn with(self, next: Self) -> Option<Self> {
        match (self, next) {
            (Self::Open, _) | (_, Self::Open) => None,
            (Self::Level, w) | (w, Self::Level) => Some(w),
            (a, b) => (a == b).then_some(a),
        }
    }
}

/// `seg` cut where its distance or its height turns back. What cannot be told apart from a turn is
/// shorter than a hundredth of `zone`.
fn one_way<'a>(
    seg: &'a Segment,
    across: Vec2,
    up: Vec2,
    zone: f64,
    out: &mut Vec<Edge<'a>>,
    pay: Pay<'_>,
) -> Result<(), MakeError> {
    // a spline by its distance and height: enclosed one after the other and then put together, a
    // straight side at a slant has a height that changes both ways, however little it is cut to
    pay(match seg {
        Segment::Bezier(b) => b.controls().len(),
        Segment::Cubic { .. } => 4,
        Segment::Conic { .. } => 3,
        _ => 0,
    })?;
    let points = seg.points();
    let place = |s: f64| {
        let p = points.point(s);
        Vec2::new(p.x * across.x + p.y * across.y, p.x * up.x + p.y * up.y)
    };
    let turned = in_place(seg, across, up);
    let (read, across, up) = turned.as_ref().map_or((seg, across, up), |t| {
        (t, Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0))
    });
    // between what a combination of two enclosed numbers stays
    let within = |v: [[f64; 2]; 2], by: Vec2| {
        let term = |[lo, hi]: [f64; 2], k: f64| {
            if k < 0.0 {
                [hi * k, lo * k]
            } else {
                [lo * k, hi * k]
            }
        };
        let ([a, b], [c, d]) = (term(v[0], by.x), term(v[1], by.y));
        [a + c, b + d]
    };
    // cut in two until each part runs one way, in order along the segment
    let mut parts: Vec<([f64; 2], [Way; 2])> = Vec::new();
    let mut left = vec![[0.0, 1.0]];
    while let Some([a, b]) = left.pop() {
        pay(1)?;
        let ways = if matches!(seg, Segment::Line { .. }) {
            [Way::Up; 2]
        } else {
            let (p, v) = read.enclose_over(a, b);
            let size = fmath::hypot(p.x.hi - p.x.lo, p.y.hi - p.y.lo);
            let p = [[p.x.lo, p.x.hi], [p.y.lo, p.y.hi]];
            let v = [[v.x.lo, v.x.hi], [v.y.lo, v.y.hi]];
            let ways = [across, up].map(|by| {
                let ([from, to], [low, high]) = (within(p, by), within(v, by));
                if to - from <= (size * LEVEL).min(zone * 1e-3) {
                    Way::Level
                } else if low > 0.0 {
                    Way::Up
                } else if high < 0.0 {
                    Way::Down
                } else {
                    Way::Open
                }
            });
            if ways.contains(&Way::Open) && size > zone * 1e-2 && b - a > 1e-12 {
                let mid = 0.5 * (a + b);
                left.push([mid, b]);
                left.push([a, mid]);
                continue;
            }
            ways
        };
        if let Some((on, w)) = parts.last_mut()
            && let (Some(x), Some(y)) = (w[0].with(ways[0]), w[1].with(ways[1]))
        {
            (on[1], *w) = (b, [x, y]);
        } else {
            parts.push(([a, b], ways));
        }
    }
    for ([a, b], _) in parts {
        let (p, q) = (place(a), place(b));
        out.push(if p.x <= q.x {
            Edge {
                seg,
                on: [a, b],
                ends: [p, q],
            }
        } else {
            Edge {
                seg,
                on: [b, a],
                ends: [q, p],
            }
        });
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::frame::Sense;
    use scx_num::units::Resolution;

    fn filled(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, d: f64) -> Vec<Vec<[Limit; 2]>> {
        let r = Region::new(outer, holes, Resolution::default()).unwrap();
        let mut pay = |_: usize| Ok(());
        let h = Heights::of(&r, Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0), 1e-5, &mut pay).unwrap();
        let cells = h.cells(h.band(d).unwrap()).unwrap().to_vec();
        let cells = cells.iter().flat_map(|c| h.levels(c));
        cells.map(|c| h.holds(&c, &mut pay).unwrap()).collect()
    }

    fn lines(p: &[[f64; 2]]) -> Vec<Segment> {
        let at = |i: usize| Point2::from(p[i % p.len()]);
        (0..p.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect()
    }

    /// How many parts `seg` is cut into that are longer than 1e-6, and how many were asked for.
    fn parts(seg: &Segment, turn: f64) -> (usize, usize) {
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        let (across, up) = (Vec2::new(cos, sin), Vec2::new(-sin, cos));
        let (mut out, mut asked) = (Vec::new(), 0);
        let mut pay = |n: usize| {
            asked += n;
            assert!(asked < 10_000, "{seg:?} turned by {turn}");
            Ok(())
        };
        one_way(seg, across, up, 1e-5, &mut out, &mut pay).unwrap();
        let long = |e: &&Edge<'_>| (e.ends[1] - e.ends[0]).length() > 1e-6;
        (out.iter().filter(long).count(), asked)
    }

    /// Sides drawn as splines, by how they stand to the path. A straight one of degree 4 is one part, level,
    /// upright or at a slant, also where it bows by 5e-9, and where its points fall back along it: there
    /// its distance grows at `4 (8 (1 - t)^3 - 12 t (1 - t)^2 + 21 t^2 (1 - t) + t^3)`, never under 4.
    /// One of degree 9 that is `3 t^9` high leaves the level so late that its first stretch can't be told
    /// from level, and never falls: one part. One that bows by 1e-6 turns once: two.
    #[test]
    fn a_side_drawn_as_a_spline_is_cut_where_it_turns() {
        let side = |turn: f64, at: &[(f64, f64)]| {
            let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
            let at = at
                .iter()
                .map(|&(x, y)| Point2::new(100.0 + x * cos - y * sin, 40.0 + x * sin + y * cos));
            Segment::bezier(&at.collect::<Vec<_>>()).unwrap()
        };
        let bowed = |by: f64| [(0.0, 0.0), (1.0, 0.0), (4.0, by), (11.0, 0.0), (12.0, 0.0)];
        let folded = [(0.0, 0.0), (8.0, 0.0), (4.0, 0.0), (11.0, 0.0), (12.0, 0.0)];
        let late: Vec<_> = (0..10_u8)
            .map(|k| (f64::from(k) * 12.0 / 9.0, if k == 9 { 3.0 } else { 0.0 }))
            .collect();
        let quarter = core::f64::consts::FRAC_PI_2;
        for turn in [0.0, 0.3, core::f64::consts::FRAC_PI_4, 2.0] {
            for (at, name) in [
                (&bowed(0.0)[..], "straight"),
                (&bowed(5e-9)[..], "bowed a little"),
                (&folded[..], "folded"),
                (&late[..], "late"),
            ] {
                assert_eq!(parts(&side(turn, at), turn).0, 1, "{name}, {turn}");
            }
            for at in [bowed(0.0), folded] {
                assert_eq!(parts(&side(turn, &at), 0.0).0, 1, "slanted, {turn}");
                let upright = parts(&side(turn, &at), turn - quarter);
                assert_eq!(upright.0, 1, "upright, {turn}");
            }
            assert_eq!(parts(&side(turn, &bowed(1e-6)), turn).0, 2, "turns, {turn}");
        }
    }

    /// A conic whose middle point is 1e-14 off its chord is one part however it stands, as is the same
    /// side run backwards.
    #[test]
    fn a_straight_conic_is_one_part() {
        for weight in [0.5, 0.999, 2.0] {
            for turn in [0.3, 0.7, 1.1, 2.0, 2.9] {
                let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
                let at = |x: f64, y: f64| Point2::new(31.0 + x * cos - y * sin, x * sin + y * cos);
                let (a, m, b) = (at(0.0, 0.0), at(3.7, 1e-14), at(12.0, 0.0));
                for (a, b) in [(a, b), (b, a)] {
                    let side = Segment::rational(a, m, b, weight).unwrap();
                    for stand in [turn, 0.0, turn - core::f64::consts::FRAC_PI_2] {
                        let (n, asked) = parts(&side, stand);
                        assert_eq!(n, 1, "{weight}, {turn}, {stand}");
                        assert!(asked < 100, "{weight}, {turn}, {stand}: {asked}");
                    }
                }
            }
        }
    }

    /// What is asked for is asked before it is done: every grant that is short stops there, and a side
    /// of many points costs in proportion.
    #[test]
    fn reading_a_side_is_paid_for() {
        let asked_for = |degree: u8, grant: usize| {
            let n = f64::from(degree);
            let at: Vec<_> = (0..=degree)
                .map(|k| Point2::new(f64::from(k) * 12.0 / n, 5.0))
                .collect();
            let (mut out, mut asked) = (Vec::new(), 0);
            let mut pay = |n: usize| {
                asked += n;
                if asked > grant {
                    return Err(MakeError::Stopped(scx_num::budget::Stopped));
                }
                Ok(())
            };
            let side = Segment::bezier(&at).unwrap();
            let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
            let done = one_way(&side, x, y, 1e-5, &mut out, &mut pay).is_ok();
            (done, asked)
        };
        for degree in [4, 8] {
            // its points, and each part that is read
            let (_, whole) = asked_for(degree, usize::MAX);
            assert!(
                (usize::from(degree) + 2..40).contains(&whole),
                "{degree}: {whole}"
            );
            assert_eq!(asked_for(degree, whole), (true, whole));
            for short in 0..whole {
                assert!(!asked_for(degree, short).0, "{degree}, {short}");
            }
        }
    }

    /// A step: the lower half is filled to 6, the upper to 12. A hole: its own heights are filled on
    /// either side of it only. A round one: from as far on the other side to the point's own distance.
    #[test]
    fn a_height_is_filled_where_the_outline_says() {
        let at = Limit::At;
        let step = [
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 0.5],
            [12.0, 0.5],
            [12.0, 1.0],
            [0.0, 1.0],
        ];
        assert_eq!(
            filled(lines(&step), vec![], 5.0),
            [vec![[at(0.0), at(6.0)]], vec![[at(0.0), at(12.0)]]]
        );
        let tube = [[-3.0, 0.0], [9.0, 0.0], [9.0, 5.0], [-3.0, 5.0]];
        let mut bore = lines(&[[-1.0, 1.0], [-1.0, 4.0], [7.0, 4.0], [7.0, 1.0]]);
        bore.rotate_left(1);
        let wall = vec![[at(-3.0), at(-1.0)], [at(7.0), at(9.0)]];
        assert_eq!(
            filled(lines(&tube), vec![bore], 8.0),
            [vec![[at(-3.0), at(9.0)]], wall, vec![[at(-3.0), at(9.0)]]]
        );
        let round = Segment::circle(Point2::new(0.0, 0.0), 9.0, Sense::Forward);
        let round = filled(vec![round], vec![], 5.0);
        assert_eq!(round.len(), 1);
        assert_eq!(round[0].last().unwrap()[1], Limit::Same, "{round:?}");
        let Limit::At(from) = round[0][0][0] else {
            panic!("{round:?}")
        };
        assert!(from.abs() < 1e-5, "{round:?}");
    }
}
