// Written for solidcorex. Apache-2.0.
//! At which heights a section is filled, by how far a point of it stands beside the path.
//!
//! Where a sweep's lines run beside each other a point of space can stand `d` beside one of them and
//! `e` beside another. That the other sweeps over it takes more than reaching `e`: the section has to be
//! filled at `e` at the very height. [`Heights`] cuts the section between the places where its outline
//! turns back or bends, so that between two of them it is a stack of [`Cell`]s whose lower and upper
//! edge each run one way, and [`Heights::holds`] says at which `e` all of a cell's heights are filled.

use scx_num::fmath;
use scx_num::vector2d::Vec2;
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
    let points = seg.points();
    let place = |s: f64| {
        let p = points.point(s);
        Vec2::new(p.x * across.x + p.y * across.y, p.x * up.x + p.y * up.y)
    };
    // the sign a combination of two enclosed numbers has throughout, 0 for none
    let sign = |v: [[f64; 2]; 2], by: Vec2| {
        let term = |[lo, hi]: [f64; 2], k: f64| {
            if k < 0.0 {
                [hi * k, lo * k]
            } else {
                [lo * k, hi * k]
            }
        };
        let ([a, b], [c, d]) = (term(v[0], by.x), term(v[1], by.y));
        i8::from(a + c > 0.0) - i8::from(b + d < 0.0)
    };
    // cut in two until each part runs one way, in order along the segment
    let mut parts: Vec<([f64; 2], [i8; 2])> = Vec::new();
    let mut left = vec![[0.0, 1.0]];
    while let Some([a, b]) = left.pop() {
        pay(1)?;
        let ways = if matches!(seg, Segment::Line { .. }) {
            [1, 1]
        } else {
            let (p, v) = seg.enclose_over(a, b);
            let v = [[v.x.lo, v.x.hi], [v.y.lo, v.y.hi]];
            let ways = [sign(v, across), sign(v, up)];
            let size = fmath::hypot(p.x.hi - p.x.lo, p.y.hi - p.y.lo);
            if ways.contains(&0) && size > zone * 1e-2 && b - a > 1e-12 {
                let mid = 0.5 * (a + b);
                left.push([mid, b]);
                left.push([a, mid]);
                continue;
            }
            ways
        };
        match parts.last_mut() {
            Some((on, w)) if *w == ways && !ways.contains(&0) => on[1] = b,
            _ => parts.push(([a, b], ways)),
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
    use scx_num::vector2d::Point2;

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
