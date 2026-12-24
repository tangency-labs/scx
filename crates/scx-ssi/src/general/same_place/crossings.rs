// Written for solidcorex. Apache-2.0.
//! Where two patches that are one place over a piece may cross in it, each place on its own (rows
//! PF4990 and PF6815): what an answer owes for a piece whose normals are not proved parallel
//! ([`Proof::Turned`](super::Proof::Turned)).
//!
//! With the pairing `M` of the module above, `D = A - B o M` and a unit direction `n`, a cell is
//! read by the Bernstein coefficients of `D . n`. Where the patches meet at a point of the first,
//! `A(p) = B(q)`, `D(p) = B(q) - B(M(p))` is a chord of `B`, no longer than the cell's bound of
//! `|D|`. A `q` this piece answers for is joined to `M(p)` by points of `B` no farther off than
//! that; all such points are in the box [`Read::about`], by the least length `B`'s partials give
//! a step of its parameters. Any other `q` is of another sheet and not this piece's. So `|D . n|`
//! is at most the chord's length across `n` times the tangent of the largest angle between `n`
//! and `B`'s normals over that box: the cell's **band**.
//!
//! - **A cell where `D . n` keeps clear of the band holds no crossing.**
//! - **Nor does one whose normals are proved parallel**: the film between two readings of one
//!   wall changes its sign there, which is no curve.
//! - The other cells are taken row by row, one way along the piece and then the other. A **run** of
//!   them over which `D . n` rises, or falls, all the way is crossed at most once by each line
//!   along it (within the band over the slope, which is held to a fraction of the limit). Where
//!   its two ends stand on opposite sides, each line is crossed: one crossing the whole breadth
//!   of the row. On one side, none. Where an end is not told, but `D . n` is steady the other way
//!   too, the crossing is one arc between two points of the run's outline, or there is none where
//!   the bounds of its lowest and highest corners say so.
//!
//! Each such arc is one debt, however short. A curve found pays for the stretches of it that it
//! is traced along, piece by piece of the curve: the piece is within the limit of the arc's own
//! root at every point (by the size of `D . n` along it over the least slope of the run), and its
//! line on the second patch is on the sheet of `M` there. What is left between the stretches
//! paid, the arc's ends counted, is paid only where the arc is shorter than the limit there, by
//! the most it can lean over the run. A piece where some run is none of these at the finest grid
//! is undecided there.
//!
//! Read at points, and not bounded: where on a run's outline an arc that does not cross the row
//! ends, looked for by halving a function that is monotone there; and that a curve's two lines
//! are of the same points between the ends of a piece of it, which is its own fit's claim.

use scx_algo::bernstein::binomial;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::super::net::up;
use super::super::rims::{Cut, normal};
use super::{
    Apart, Asked, Bounded, Cell, DEPTH, Difference, Poly3, Within, each_span, is_one_sheet,
    least_cross, pay,
};

/// The widest angle of `B`'s normals from the direction the distance is read along.
const LEAN: f64 = 1.2;

/// The part of the limit a piece of a curve may bow off its chord, and the gap at an end of a
/// row, with the next row's its like.
const PART: f64 = 0.5;

/// The part of the limit under which a piece of a curve not proved to follow a crossing is not
/// halved again, but left out.
const LEAST: f64 = 0.0625;

/// How often a piece of a curve that follows a crossing is halved for its line on the second
/// patch to be proved on the pairing's sheet. A cap of the cost.
const SHEET_HALVINGS: u8 = 10;

/// A crossing not answered for, or a place not told.
#[derive(Clone, Copy, Debug)]
pub(in super::super) struct Debt {
    /// Where, in the piece.
    pub(in super::super) at: Point2,
    /// Whether the patches are proved to cross there and no curve follows it; else it is not
    /// told whether they do.
    pub(in super::super) is_lost: bool,
}

/// A curve found: its line on the first patch and on the second, and its range.
pub(in super::super) type Along<'c> = ([&'c Curve2; 2], Extent1d);

/// A crossing the two have in the piece that no one of `curves` follows, or a place not told;
/// `None` where each is followed (module docs). `near`, `within` and `feet` are
/// [`paired`](super::paired)'s.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
// perf: a grid of up to 16 by 16 cells, for a piece not proved parallel only. Each depth reads every
// cell again, those it had cleared before too.
#[allow(clippy::too_many_arguments)] // the pair, the piece, the limits and the curves
pub(in super::super) fn uncovered(
    s: [&Surface; 2],
    piece: &Extent2d,
    eb: &Extent2d,
    near: Point2,
    within: Within,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    curves: &[Along<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Debt>, Cut> {
    let untold = |at| Debt { at, is_lost: false };
    let mut place = untold(piece.mid());
    let Some(asked) = Asked::of(s, piece, eb, near, within.gap, feet) else {
        return Ok(Some(place));
    };
    let most = within.turn.unwrap_or(0.0);
    for depth in 0..=DEPTH {
        let Some(field) = Field::of(&asked, depth, most, budget, stop)? else {
            continue;
        };
        match field.owed(curves, budget, stop)? {
            Owing::Nothing => return Ok(None),
            Owing::Curve(at) => return Ok(Some(Debt { at, is_lost: true })),
            Owing::Unknown(at) => place = untold(at),
        }
    }
    Ok(Some(place))
}

/// What is left of the debts.
#[derive(Clone, Copy)]
enum Owing {
    Nothing,
    /// A crossing no curve is.
    Curve(Point2),
    /// A place not told at this grid.
    Unknown(Point2),
}

/// A cell and the differences over it.
struct Read {
    cell: Cell,
    spans: Vec<Difference>,
    gap: f64,
    /// Whether it is proved to hold no crossing by the distance.
    clear: bool,
    /// Whether its normals are not proved parallel.
    steep: bool,
}

/// The cells of the piece at one depth, `cells[i][j]` the `i`-th along `u` and `j`-th along `v`.
struct Field<'a, 'x> {
    asked: &'a Asked<'x>,
    cells: Vec<Vec<Read>>,
}

/// Cells `from..to` of row `row` along `axis`.
#[derive(Clone, Copy)]
struct Run {
    axis: ParamAxis,
    row: usize,
    from: usize,
    to: usize,
}

impl<'a, 'x> Field<'a, 'x> {
    /// `None` where the cells are not all proved one place at this depth.
    fn of(
        asked: &'a Asked<'x>,
        depth: usize,
        most: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Cut> {
        let Some(read) = asked.reading(depth, budget, stop)? else {
            return Ok(None);
        };
        let [a, b] = asked.s;
        let [us, vs] = &read.cuts;
        let mut sense = None;
        let mut cells = Vec::with_capacity(us.len());
        for i in 0..us.len() - 1 {
            let mut line = Vec::with_capacity(vs.len());
            for j in 0..vs.len() - 1 {
                pay(budget, stop)?;
                let Some(cell) = asked.cell(&read, i, j).filter(|c| read.steady.holds(c)) else {
                    return Ok(None);
                };
                let mut bound = Apart {
                    gap: 0.0,
                    slopes: [0.0; 2],
                };
                let mut spans = Vec::new();
                let whole = each_span(asked, &cell, true, budget, stop, |d| {
                    bound.widen(&d.bounds(true)?);
                    spans.push(d);
                    Some(())
                })?;
                let here = cell.sense(a, b);
                if whole.is_none()
                    || bound.gap > asked.gap
                    || here.is_none()
                    || *sense.get_or_insert(here) != here
                {
                    return Ok(None);
                }
                let steep = !cell.turns_at_most(a, &bound, most);
                let mut read = Read {
                    cell,
                    spans,
                    gap: bound.gap,
                    clear: false,
                    steep,
                };
                read.clear = normal(a, read.cell.uv.mid())
                    .and_then(|n| read.is_clear(asked, n))
                    .unwrap_or(false);
                line.push(read);
            }
            cells.push(line);
        }
        Ok(Some(Self { asked, cells }))
    }

    fn at(&self, axis: ParamAxis, along: usize, row: usize) -> Option<&Read> {
        let [i, j] = turned(axis, [along, row]);
        self.cells.get(i)?.get(j)
    }

    /// What the piece owes: each patch of touching cells not clear, by the runs along the one
    /// axis or along the other.
    fn owed(&self, curves: &[Along<'_>], budget: &mut Budget, stop: &Stop) -> Result<Owing, Cut> {
        let mut unknown = Owing::Nothing;
        for patch in self.patches(budget, stop)? {
            let first = self.by_runs(ParamAxis::U, &patch, curves, budget, stop)?;
            if matches!(first, Owing::Nothing) {
                continue;
            }
            match (
                first,
                self.by_runs(ParamAxis::V, &patch, curves, budget, stop)?,
            ) {
                (_, Owing::Nothing) => {}
                (Owing::Curve(at), _) | (_, Owing::Curve(at)) => return Ok(Owing::Curve(at)),
                (at @ Owing::Unknown(_), _) => unknown = at,
                (Owing::Nothing, _) => {}
            }
        }
        Ok(unknown)
    }

    /// The patches of cells not clear that touch, corners too, each the places `[i, j]` of its
    /// cells; those with no steep cell left out.
    fn patches(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Vec<[usize; 2]>>, Cut> {
        let mut seen: Vec<Vec<bool>> = self
            .cells
            .iter()
            .map(|line| line.iter().map(|c| c.clear).collect())
            .collect();
        let mut take = |[i, j]: [usize; 2]| {
            let seen = seen.get_mut(i).and_then(|line| line.get_mut(j));
            seen.is_some_and(|s| !std::mem::replace(s, true))
        };
        let mut out = Vec::new();
        for (i, line) in self.cells.iter().enumerate() {
            for j in 0..line.len() {
                if !take([i, j]) {
                    continue;
                }
                let (mut patch, mut steep, mut next) = (Vec::new(), false, vec![[i, j]]);
                while let Some([i, j]) = next.pop() {
                    pay(budget, stop)?;
                    steep |= self
                        .cells
                        .get(i)
                        .and_then(|c| c.get(j))
                        .is_some_and(|c| c.steep);
                    patch.push([i, j]);
                    let about = (i.saturating_sub(1)..=i + 1)
                        .flat_map(|p| (j.saturating_sub(1)..=j + 1).map(move |q| [p, q]));
                    next.extend(about.filter(|&at| take(at)));
                }
                if steep {
                    out.push(patch);
                }
            }
        }
        Ok(out)
    }

    fn by_runs(
        &self,
        axis: ParamAxis,
        patch: &[[usize; 2]],
        curves: &[Along<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Owing, Cut> {
        let mut places: Vec<_> = patch
            .iter()
            .map(|&at| {
                let [along, row] = turned(axis, at);
                [row, along]
            })
            .collect();
        places.sort_unstable();
        let mut unknown = Owing::Nothing;
        for part in places.chunk_by(|&[r, k], &[s, l]| r == s && k + 1 == l) {
            let (Some(&[row, from]), Some(&[_, last])) = (part.first(), part.last()) else {
                continue;
            };
            let run = Run {
                axis,
                row,
                from,
                to: last + 1,
            };
            pay(budget, stop)?;
            match self.by_run(run, curves, budget, stop)? {
                Owing::Nothing => {}
                Owing::Curve(at) => return Ok(Owing::Curve(at)),
                Owing::Unknown(at) => unknown = Owing::Unknown(at),
            }
        }
        Ok(unknown)
    }

    fn by_run(
        &self,
        run: Run,
        curves: &[Along<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Owing, Cut> {
        let cells: Vec<&Read> = (run.from..run.to)
            .filter_map(|k| self.at(run.axis, k, run.row))
            .collect();
        if !cells.iter().any(|c| c.steep) {
            return Ok(Owing::Nothing);
        }
        let (Some(first), Some(last)) = (cells.first(), cells.last()) else {
            return Ok(Owing::Nothing);
        };
        let over = first.cell.uv.union(last.cell.uv);
        let arc = match self.arc(run.axis, &cells, over) {
            None => return Ok(Owing::Unknown(over.mid())),
            Some(Meeting::Never) => return Ok(Owing::Nothing),
            Some(Meeting::Along(arc)) => arc,
        };
        let Some(root) = Root::of(self.asked, run.axis, cells, arc) else {
            return Ok(Owing::Unknown(over.mid()));
        };
        let mut paid = Vec::new();
        for c in curves {
            root.follow(c, &mut paid, budget, stop)?;
        }
        Ok(root.unpaid(paid).map_or(Owing::Nothing, Owing::Curve))
    }

    /// Whether the patches cross in a run over `over`, and where; `None` where it is not told.
    fn arc(&self, axis: ParamAxis, cells: &[&Read], over: Extent2d) -> Option<Meeting> {
        let ([a, b], zone) = (self.asked.s, self.asked.gap);
        let n = normal(a, over.mid())?;
        let mut band = 0.0_f64;
        for c in cells {
            band = band.max(c.band(self.asked, n)?);
        }
        let rising = steady(cells, axis, a, n, band, zone)?;
        let (low, high) = (cells.first()?, cells.last()?);
        let side = |[lo, hi]: [f64; 2]| {
            if lo > band {
                1
            } else if hi < -band {
                -1
            } else {
                0
            }
        };
        let ends = [
            side(low.rise(n, ends_of(axis, Some(false), None))?),
            side(high.rise(n, ends_of(axis, Some(true), None))?),
        ];
        let height = |p: Point2| {
            let c = cells.iter().find(|c| c.cell.uv.contains_point(p, 0.0))?;
            Some((a.point(p) - b.point(c.cell.at(p)?.mid())).dot(n))
        };
        let (lo, hi) = (over.min(), over.max());
        let corner = |along: bool, across: bool| match axis {
            ParamAxis::U => Point2::new(
                if along { hi.x } else { lo.x },
                if across { hi.y } else { lo.y },
            ),
            ParamAxis::V => Point2::new(
                if across { hi.x } else { lo.x },
                if along { hi.y } else { lo.y },
            ),
        };
        match ends {
            [1, 1] | [-1, -1] => Some(Meeting::Never),
            [1, -1] | [-1, 1] => {
                let end = |across| root(&[corner(false, across), corner(true, across)], &height);
                Some(Meeting::Along(Arc {
                    n,
                    ends: [end(false)?, end(true)?],
                }))
            }
            _ => {
                let across = steady(cells, other(axis), a, n, band, zone)?;
                // From the lowest corner of the run to the highest, round either way.
                // The bounds of `D . n` at the two, no values read there, say it has no zero.
                let bound = |along: bool, across: bool| {
                    let cell = if along { cells.last()? } else { cells.first()? };
                    cell.rise(n, ends_of(axis, Some(along), Some(across)))
                };
                let (least, most) = (bound(!rising, !across)?, bound(rising, across)?);
                if side(least) == 1 || side(most) == -1 {
                    return Some(Meeting::Never);
                }
                let (low, high) = (corner(!rising, !across), corner(rising, across));
                let end = |by| root(&[low, by, high], &height);
                Some(Meeting::Along(Arc {
                    n,
                    ends: [end(corner(rising, !across))?, end(corner(!rising, across))?],
                }))
            }
        }
    }
}

/// How the patches meet in a run.
enum Meeting {
    Never,
    /// On one arc.
    Along(Arc),
}

/// The crossing of a run.
#[derive(Clone, Copy)]
struct Arc {
    /// The direction the distance is read along.
    n: Vec3,
    ends: [Point2; 2],
}

/// The crossing of a run as the zero of `D . n`, one point of each line along the run from one
/// end of the arc to the other, and what tells how far a curve is from it.
struct Root<'a, 'x> {
    asked: &'a Asked<'x>,
    axis: ParamAxis,
    /// The cells of the run in order, and `D . n`'s numerators over each, one for each span.
    cells: Vec<(&'a Read, Vec<Bounded>)>,
    /// The arc's ends, the lower across the row first.
    ends: [Point2; 2],
    /// The least of `D . n`'s slope along the run, a parameter.
    pitch: f64,
    /// The longest the partials of the first patch are over the run, along it and across.
    speeds: [f64; 2],
    /// The longest the root goes for a parameter across the row.
    pace: f64,
}

/// A piece of a curve's chord between two of a run's grid lines, drawn onto one cell of it.
struct Part {
    /// The cell, by its place in the run.
    cell: usize,
    ends: [Point2; 2],
    /// The longest way it was drawn, in length.
    off: f64,
}

impl<'a, 'x> Root<'a, 'x> {
    /// `None` where a bound of it is not finite.
    fn of(asked: &'a Asked<'x>, axis: ParamAxis, cells: Vec<&'a Read>, arc: Arc) -> Option<Self> {
        let (n, [a, _]) = (arc.n, asked.s);
        let (mut pitch, mut climb, mut speeds) = (f64::INFINITY, 0.0_f64, [0.0_f64; 2]);
        for c in &cells {
            let uv = c.cell.uv;
            let [along, across] = turned(axis, [uv.x_length(), uv.y_length()]);
            let [lo, hi] = c.slope(n, axis)?;
            pitch = pitch.min(lo.max(-hi) / along * (1.0 - gamma(2)));
            let [lo, hi] = c.slope(n, other(axis))?;
            climb = climb.max(up(hi.max(-lo) / across));
            let jet = a.jet1_over(uv)?;
            let size = |d: Vec3<Ivl>| norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]);
            let [su, sv] = turned(axis, [size(jet.su), size(jet.sv)]);
            speeds = [speeds[0].max(su), speeds[1].max(sv)];
        }
        let pace = up(speeds[1] + up(speeds[0] * up(climb / pitch)));
        let [p, q] = arc.ends;
        let across = |p: Point2| turned(axis, [p.x, p.y])[1];
        let read = |c: &'a Read| {
            let own: Option<Vec<_>> = c.spans.iter().map(|d| dot(&d.e, n)).collect();
            Some((c, own?))
        };
        let cells: Option<Vec<_>> = cells.into_iter().map(read).collect();
        (pitch > 0.0 && pace > 0.0 && pace.is_finite()).then_some(Self {
            asked,
            axis,
            cells: cells?,
            ends: if across(p) <= across(q) {
                [p, q]
            } else {
                [q, p]
            },
            pitch,
            speeds,
            pace,
        })
    }

    /// `[along, across]` the run of a point, or of a pair of values on the axes; and back.
    const fn turned(&self, p: Point2) -> Point2 {
        let [x, y] = turned(self.axis, [p.x, p.y]);
        Point2::new(x, y)
    }

    /// The arc's range across the row.
    fn range(&self) -> [f64; 2] {
        self.ends.map(|p| self.turned(p).y)
    }

    /// Adds to `paid` the ranges across the row over which the curve is proved within the limit
    /// of the root, on the pairing's sheet (module docs).
    // perf: a curve is halved until its pieces bow less than the limit off their chords, so their
    // count goes with the length over the square root of the limit times the radius; each costs one
    // enclosure a line and one of the second patch.
    fn follow(
        &self,
        &([own, other], range): &Along<'_>,
        paid: &mut Vec<[f64; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Cut> {
        let zone = self.asked.gap;
        let [first, last] = self.range();
        // The curve may end, or the arc be shorter, by a part of the limit.
        let room = PART * zone / self.pace;
        let mut next = vec![(range.min(), range.max(), SHEET_HALVINGS)];
        while let Some((lo, hi, left)) = next.pop() {
            pay(budget, stop)?;
            let jet = own.enclose_jet_over(lo, hi);
            let [box_x, box_y] = turned(self.axis, [jet.point.x, jet.point.y]);
            let [near, far] = self.along();
            let wide = zone / self.speeds[0];
            if box_y.hi < first - room
                || box_y.lo > last + room
                || box_x.hi < near - wide
                || box_x.lo > far + wide
            {
                continue;
            }
            let halve = |next: &mut Vec<_>, left: u8| {
                let mid = 0.5 * (lo + hi);
                if lo < mid && mid < hi {
                    next.extend([(mid, hi, left), (lo, mid, left)]);
                }
            };
            let [p, q] = [lo, hi].map(|t| self.turned(own.point(t)));
            let length =
                up(self.speeds[0] * (q.x - p.x).abs() + self.speeds[1] * (q.y - p.y).abs());
            // A curve is within a quarter of its derivative's own spread of its chord.
            let bow = |d: Ivl| up(0.25 * (d.hi - d.lo) * (hi - lo));
            let [bow_x, bow_y] = turned(self.axis, [jet.d[0].x, jet.d[0].y]).map(bow);
            // The curve to its chord, and the root at the one's place across the row to the other's.
            let bow = up(up(self.speeds[0] * bow_x) + up(up(self.speeds[1] + self.pace) * bow_y));
            if bow.is_nan() || bow > PART * zone {
                if length > LEAST * zone || (bow > zone && bow.is_finite()) {
                    halve(&mut next, left);
                }
                continue;
            }
            let Some([p, q]) = clipped([p, q], [first - room, last + room]) else {
                continue;
            };
            let parts = self.parts([p, q]);
            if !parts.is_empty() && parts.iter().all(|x| up(self.off(x) + bow) <= zone) {
                if !self.is_paired([own, other], [lo, hi], &parts) {
                    if let Some(left) = left.checked_sub(1) {
                        halve(&mut next, left);
                    }
                    continue;
                }
                let within = |y: f64| y.clamp(first, last);
                let [y, z] = [within(p.y), within(q.y)];
                paid.push([y.min(z), y.max(z)]);
                continue;
            }
            // Where no point of it is near the root, no half is asked: what is not proved to
            // follow pays nothing.
            let on = |p: Point2| {
                let there = self.parts([p, p]);
                !there.is_empty() && there.iter().all(|x| self.off(x) <= zone)
            };
            if length > LEAST * zone && [p, p + (q - p) * 0.5, q].into_iter().any(on) {
                halve(&mut next, left);
            }
        }
        Ok(())
    }

    /// The run's ends along it.
    fn along(&self) -> [f64; 2] {
        let end = |c: Option<&(&Read, Vec<Bounded>)>, f: fn(&Extent2d) -> Point2| {
            c.map_or(0.0, |(c, _)| self.turned(f(&c.cell.uv)).x)
        };
        [
            end(self.cells.first(), Extent2d::min),
            end(self.cells.last(), Extent2d::max),
        ]
    }

    /// The chord from `p` to `q`, given along and across the run, cut at the run's grid lines and
    /// at the arc's ends, each part drawn straight onto its cell and the arc's range.
    fn parts(&self, [p, q]: [Point2; 2]) -> Vec<Part> {
        let [first, last] = self.range();
        let cells = || self.cells.iter().map(|(c, _)| c.cell.uv);
        let lines = cells().map(|uv| self.turned(uv.min()).x);
        let lines = lines.chain([self.along()[1]]);
        let at = |line: f64, from: f64, to: f64| (line - from) / (to - from);
        let mut cuts: Vec<f64> = lines
            .map(|x| at(x, p.x, q.x))
            .chain([first, last].map(|y| at(y, p.y, q.y)))
            .filter(|t| *t > 0.0 && *t < 1.0)
            .chain([0.0, 1.0])
            .collect();
        cuts.sort_by(f64::total_cmp);
        let point = |t: f64| if t < 1.0 { p + (q - p) * t } else { q };
        let mut out = Vec::new();
        for w in cuts.windows(2) {
            let [s, t] = *w else { continue };
            let mid = point(0.5 * (s + t)).x;
            // The cell whose range the middle is in, or the nearest one.
            let cell = cells().position(|uv| mid <= self.turned(uv.max()).x);
            let cell = cell.unwrap_or_else(|| self.cells.len().saturating_sub(1));
            let Some((c, _)) = self.cells.get(cell) else {
                continue;
            };
            let (lo, hi) = (
                self.turned(c.cell.uv.min()).x,
                self.turned(c.cell.uv.max()).x,
            );
            let mut off = 0.0_f64;
            let ends = [s, t].map(|t| {
                let from = point(t);
                let to = Point2::new(from.x.clamp(lo, hi), from.y.clamp(first, last));
                let along = up(self.speeds[0] * (from.x - to.x).abs());
                off = off.max(up(
                    along + up((self.speeds[1] + self.pace) * (from.y - to.y).abs())
                ));
                self.turned(to)
            });
            out.push(Part { cell, ends, off });
        }
        out
    }

    /// A bound of the distance along the run from a part to the root, the way it was drawn added.
    fn off(&self, part: &Part) -> f64 {
        let Some((c, own)) = self.cells.get(part.cell) else {
            return f64::INFINITY;
        };
        let uv = c.cell.uv;
        let [p, q] = part.ends.map(|p| {
            Point2::new(
                ((p.x - uv.x_min()) / uv.x_length()).clamp(0.0, 1.0),
                ((p.y - uv.y_min()) / uv.y_length()).clamp(0.0, 1.0),
            )
        });
        let mut most = 0.0_f64;
        for (d, f) in c.spans.iter().zip(own) {
            let size = up(along_chord(f, p, q) / d.low);
            most = most.max(up(size + d.deltas));
        }
        up(part.off + up(self.speeds[0] * up(most / self.pitch)))
    }

    /// Whether the curve's line on the second patch over `lo..hi`, whose chord on the first is
    /// `parts`, is on the sheet the map takes them to: `B` is one-to-one over a box of both, and
    /// they are of one place at both ends.
    fn is_paired(&self, [own, other]: [&Curve2; 2], [lo, hi]: [f64; 2], parts: &[Part]) -> bool {
        let ([a, b], eb) = (self.asked.s, self.asked.eb);
        let piece = self.asked.piece;
        let near = |t: f64| {
            let (p, q) = (
                piece.clamp_point(own.point(t)),
                eb.clamp_point(other.point(t)),
            );
            // A curve's lines are fits, and it may run on past the piece.
            !piece.contains_point(own.point(t), 0.0)
                || (a.point(p) - b.point(q)).length() <= 3.0 * self.asked.gap
        };
        let image = || {
            let line = other.enclose_jet_over(lo, hi).point;
            let mut over =
                Extent2d::from_bounds(line.x.lo, line.y.lo, line.x.hi, line.y.hi)?.intersect(eb)?;
            for x in parts {
                let (c, _) = self.cells.get(x.cell)?;
                over = over.union(
                    c.cell
                        .image_over(Extent2d::spanning(x.ends[0], x.ends[1])?)?,
                );
            }
            over.expanded(f64::EPSILON * eb.max_dimension())?
                .intersect(eb)
        };
        near(lo) && near(hi) && image().is_some_and(|over| is_one_sheet(b, over))
    }

    /// The middle of the first stretch of the arc not in `paid` that may be longer than is let
    /// go; `None` where there is none. Where nothing is paid, the arc's own middle.
    fn unpaid(&self, mut paid: Vec<[f64; 2]>) -> Option<Point2> {
        let [p, q] = self.ends;
        let [first, last] = self.range();
        if paid.is_empty() {
            return Some(p + (q - p) * 0.5);
        }
        paid.sort_by(|x, y| x[0].total_cmp(&y[0]));
        let place = |lo: f64, hi: f64| p + (q - p) * ((0.5 * (lo + hi) - first) / (last - first));
        let mut to = first;
        for (k, [from, end]) in paid.into_iter().chain([[last, last]]).enumerate() {
            let is_end = k == 0 || from >= last;
            let most = self.asked.gap * if is_end { PART } else { 1.0 };
            if from > to && up(self.pace * up(from - to)) > most {
                return Some(place(to, from));
            }
            to = to.max(end);
        }
        None
    }
}

/// The part of the line from `p` to `q` whose `y` is in `lo..hi`.
fn clipped([p, q]: [Point2; 2], [lo, hi]: [f64; 2]) -> Option<[Point2; 2]> {
    if p.y.max(q.y) < lo || p.y.min(q.y) > hi {
        return None;
    }
    let at = |x: Point2| {
        let y = x.y.clamp(lo, hi);
        if y.to_bits() == x.y.to_bits() {
            return x;
        }
        Point2::new(p.x + (q.x - p.x) * ((y - p.y) / (q.y - p.y)), y)
    };
    Some([at(p), at(q)])
}

/// A bound of `|f|` on the line from `p` to `q`, points of the unit square: over their box `f` has
/// the coefficients `b_ij`, and on its diagonal those of a polynomial of one variable, of the
/// degrees' sum, each a mean of the `b_ij` of one `i + j`.
fn along_chord(f: &Bounded, p: Point2, q: Point2) -> f64 {
    let (m, n) = f.f.degrees();
    let (u, v) = ([p.x.min(q.x), p.x.max(q.x)], [p.y.min(q.y), p.y.max(q.y)]);
    let mut part = f.f.restrict(u[0], u[1], v[0], v[1]);
    if (q.x > p.x) != (q.y > p.y) {
        part = part.flip_v();
    }
    let mut sums = vec![0.0_f64; m + n + 1];
    for (k, &b) in part.coefficients().iter().enumerate() {
        let (i, j) = (k / (n + 1), k % (n + 1));
        if let Some(x) = sums.get_mut(i + j) {
            *x += binomial(m, i) * binomial(n, j) * b;
        }
    }
    let on = sums.iter().enumerate();
    let most = on.fold(0.0_f64, |x, (k, c)| x.max(c.abs() / binomial(m + n, k)));
    // The restriction is four rounds of means, the sums `m + n + 4` operations each.
    let rounding = gamma(12 * (m + n) + 8) * f.f.max_abs_coefficient();
    up(most + up(rounding + f.err))
}

impl Read {
    /// A box of the second patch with every point `q` that is joined to an `M(p)` of the cell by
    /// points of the patch no farther from it than the cell's bound of `|D|` (module docs); `None`
    /// where none is proved. Over a box about the image a step of `x` along `u` is at least
    /// `|x| |B_u x B_v| / |B_v|` long whatever goes with it along `v`, and the same the other way:
    /// where the box leaves more than the bound's worth of that on every side, no such way to `q`
    /// leaves the box.
    fn about(&self, asked: &Asked<'_>) -> Option<Extent2d> {
        let [_, b] = asked.s;
        let image = self.cell.image()?;
        let reach = |over: Extent2d| {
            let jet = b.jet1_over(over)?;
            let least = least_cross(jet.su, jet.sv);
            let far = |d: Vec3<Ivl>| {
                let long = norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]);
                up(up(self.gap * long) / least)
            };
            let r = Vec2::new(far(jet.sv), far(jet.su));
            (least > 0.0 && r.x.is_finite() && r.y.is_finite()).then_some(r)
        };
        let room = reach(image)? * 2.0;
        let over = image.expanded_vec(room)?.intersect(asked.eb)?;
        let r = reach(over)?;
        (r.x < room.x && r.y < room.y).then_some(over)
    }

    /// The band of the cell about `D . n = 0` that a crossing is within (module docs).
    fn band(&self, asked: &Asked<'_>, n: Vec3) -> Option<f64> {
        let [_, b] = asked.s;
        let (axis, half) = b.normal_cone_over(self.about(asked)?)?;
        let cos = axis.normalized()?.as_vec().dot(n).abs();
        let lean = up(fmath::acos(cos.min(1.0)) + half);
        if lean > LEAN {
            return None;
        }
        let mut across = 0.0_f64;
        for d in &self.spans {
            let e = &d.e;
            let part = |p: &Bounded, x: f64, q: &Bounded, y: f64| {
                let c = p.scale(x).plus_scaled(q, -y).ok()?;
                Some(up(c.f.max_abs_coefficient() + c.err))
            };
            let c = [
                part(&e.y, n.z, &e.z, n.y)?,
                part(&e.z, n.x, &e.x, n.z)?,
                part(&e.x, n.y, &e.y, n.x)?,
            ];
            across = across.max(up(norm3_upper(c) / d.low + d.deltas));
        }
        let deltas = self.spans.iter().map(|d| d.deltas).fold(0.0, f64::max);
        Some(up(up(across * fmath::tan(lean)) + deltas))
    }

    fn is_clear(&self, asked: &Asked<'_>, n: Vec3) -> Option<bool> {
        let band = self.band(asked, n)?;
        let [lo, hi] = self.rise(n, [None; 2])?;
        Some(lo > band || hi < -band)
    }

    /// The range of `D . n` over the cell, or on its side at an axis' low or high (`true`) end, or
    /// at a corner: the ends asked for of `u` and of `v`.
    fn rise(&self, n: Vec3, on: [Option<bool>; 2]) -> Option<[f64; 2]> {
        let mut out = [f64::INFINITY, f64::NEG_INFINITY];
        for d in &self.spans {
            let f = dot(&d.e, n)?;
            let (du, dv) = f.f.degrees();
            let is_on = |k: usize| {
                let at = [(k / (dv + 1), du), (k % (dv + 1), dv)];
                let mut ends = on.iter().zip(at);
                ends.all(|(on, (i, last))| on.is_none_or(|high| i == if high { last } else { 0 }))
            };
            let on = f.f.coefficients().iter().enumerate();
            let on = on.filter(|&(k, _)| is_on(k)).map(|(_, &c)| c);
            let [lo, hi] = on.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], c| {
                [lo.min(c), hi.max(c)]
            });
            let [lo, hi] = d.over_weights([lo - f.err, hi + f.err]);
            out = [out[0].min(lo), out[1].max(hi)];
        }
        Some(out)
    }

    /// The range of `D . n`'s partial along `axis`, the cell taken from 0 to 1.
    fn slope(&self, n: Vec3, axis: ParamAxis) -> Option<[f64; 2]> {
        let mut out = [f64::INFINITY, f64::NEG_INFINITY];
        for d in &self.spans {
            let [wa, wb] = &d.w;
            let (f, w) = (dot(&d.e, n)?, wa.mul(wb).ok()?);
            let (f, w) = match axis {
                ParamAxis::U => (f.deriv_u(), w.deriv_u()),
                ParamAxis::V => (f.deriv_v(), w.deriv_v()),
            };
            let off = up(self.gap * up(w.f.max_abs_coefficient() + w.err));
            let lo = f.f.min_coefficient() - up(f.err + off);
            let hi = f.f.max_coefficient() + up(f.err + off);
            let [lo, hi] = d.over_weights([lo, hi]);
            out = [out[0].min(lo), out[1].max(hi)];
        }
        Some(out)
    }
}

impl Difference {
    /// A range of `E` along a direction, as one of `D`.
    fn over_weights(&self, [lo, hi]: [f64; 2]) -> [f64; 2] {
        let [wa, wb] = &self.w;
        let most = |w: &Bounded| up(w.f.max_abs_coefficient() + w.err);
        let high = up(most(wa) * most(wb));
        [
            lo / if lo > 0.0 { high } else { self.low },
            hi / if hi < 0.0 { high } else { self.low },
        ]
    }
}

/// The ends of [`Read::rise`] asked for along an axis and across it.
const fn ends_of(axis: ParamAxis, along: Option<bool>, across: Option<bool>) -> [Option<bool>; 2] {
    turned(axis, [along, across])
}

/// `e . n`.
fn dot(e: &Poly3<Bounded>, n: Vec3) -> Option<Bounded> {
    let xy = e.x.scale(n.x).plus_scaled(&e.y, n.y).ok()?;
    xy.plus_scaled(&e.z, n.z).ok()
}

/// Whether `D . n` rises (`true`) or falls all along `axis` over the cells, steeply enough that the
/// band about its zero is a quarter of `zone` wide at most each way; `None` where neither is
/// proved.
fn steady(
    cells: &[&Read],
    axis: ParamAxis,
    a: &Surface,
    n: Vec3,
    band: f64,
    zone: f64,
) -> Option<bool> {
    let mut rising = None;
    for c in cells {
        let [lo, hi] = c.slope(n, axis)?;
        let here = lo > 0.0;
        if (!here && hi >= 0.0) || *rising.get_or_insert(here) != here {
            return None;
        }
        let least = if here { lo } else { -hi };
        let jet = a.jet1_over(c.cell.uv)?;
        let (d, size) = match axis {
            ParamAxis::U => (jet.su, c.cell.uv.x_length()),
            ParamAxis::V => (jet.sv, c.cell.uv.y_length()),
        };
        let length = up(norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]) * size);
        if up(4.0 * band * length) > least * zone {
            return None;
        }
    }
    rising
}

/// The point of the path `by` where `height`, monotone along it, changes its sign: an end of it
/// where it does not.
fn root(by: &[Point2], height: &dyn Fn(Point2) -> Option<f64>) -> Option<Point2> {
    let above = |p: Point2| Some(height(p)? > 0.0);
    let from = above(*by.first()?)?;
    for w in by.windows(2) {
        let [mut lo, mut hi] = *w else { continue };
        if above(hi)? == from {
            continue;
        }
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = lo + (hi - lo) * 0.5;
            if above(mid)? == from {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return Some(hi);
    }
    let (first, last) = (*by.first()?, *by.last()?);
    Some(if height(first)?.abs() < height(last)?.abs() {
        first
    } else {
        last
    })
}

/// The other axis.
const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// `[along, across]` an axis as `[u, v]`, and back.
const fn turned<T: Copy>(axis: ParamAxis, [x, y]: [T; 2]) -> [T; 2] {
    match axis {
        ParamAxis::U => [x, y],
        ParamAxis::V => [y, x],
    }
}
