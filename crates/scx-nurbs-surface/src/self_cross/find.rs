// Written for solidcorex. Apache-2.0.
//! Where a surface may pass through itself, by samples: the pairs of cells of a mesh of it that
//! cross (the [parent](super)'s rules).

use std::collections::BTreeMap;

use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::sheet::{Sheet, holds};
use super::{Cell, Work};
use crate::{NurbsSurface, ParamAxis, Result};

/// How many parts each span along `u` and `v` begins with where the surface is straight that way.
const PARTS: [u32; 2] = [4, 2];
/// And where it is curved that way.
const CURVED: u32 = 8;
/// How often a part is halved at most where the surface turns in it by more than [`TURN`]: a tight
/// smooth turn is a cell or two wide after as many, a loop that has all but closed too.
const HALVED: u32 = 10;
/// The cosine of the turn from one part to the next at which both are halved: 20 degrees.
const TURN: f64 = 0.94;
/// The most lines each way.
const LINES: usize = 512;
/// The lines of points worked out at once, between two looks at the stop.
const ROWS: usize = 16;
/// The part of a triangle by which a side may pass it and still be taken to meet it.
const SLACK: f64 = 1.0e-3;
/// The most pairs of blocks read, eight times the most that any of 1982 lofts took: a surface that
/// lies on itself all over ends the search there, with what it has found.
const READ: u32 = 1 << 22;
/// The most crossing pairs kept.
const FOUND: usize = 256;

/// The two cells of a pair that cross, and how squarely.
pub(super) struct Pair {
    pub(super) cells: [Cell; 2],
    /// For two that come together round a turn ([`pairs`]) a place of each about midway along what the
    /// two have in common: the ends of a surface may run into each other by far less than a cell.
    pub(super) turned: Option<[[f64; 2]; 2]>,
    /// The sine between the two, times the lesser size.
    pub(super) weight: f64,
}

/// A box round points.
#[derive(Clone, Copy)]
struct Bounds(Vec3, Vec3);

impl Bounds {
    fn of(points: [Vec3; 4]) -> Self {
        let [first, rest @ ..] = points;
        rest.into_iter()
            .fold(Self(first, first), |b, p| b.join(Self(p, p)))
    }

    fn join(self, o: Self) -> Self {
        let each = |a: Vec3, b: Vec3, f: fn(f64, f64) -> f64| {
            Vec3::new(f(a.x, b.x), f(a.y, b.y), f(a.z, b.z))
        };
        Self(each(self.0, o.0, f64::min), each(self.1, o.1, f64::max))
    }

    fn apart(self, o: Self) -> bool {
        self.0.x > o.1.x
            || o.0.x > self.1.x
            || self.0.y > o.1.y
            || o.0.y > self.1.y
            || self.0.z > o.1.z
            || o.0.z > self.1.z
    }
}

/// The mean of some ways, and the least cosine of any with it. What has no length has no way and is
/// left out.
#[derive(Clone, Copy)]
struct Cone {
    way: Vec3,
    least: f64,
}

impl Cone {
    fn of(way: Vec3) -> Self {
        Self {
            way: way.normalized().map_or(Vec3::ZERO, Vec3::from),
            least: 1.0,
        }
    }

    /// Of the ways from point to point along each of `lines`, about the way from their starts to their
    /// ends.
    fn about<L: Iterator<Item = Vec3> + Clone>(lines: impl Iterator<Item = L> + Clone) -> Self {
        let steps = |line: L| {
            line.scan(None, |last: &mut Option<Vec3>, p| {
                Some(last.replace(p).map_or(Vec3::ZERO, |q| p - q))
            })
        };
        Self::of_all(lines.flat_map(steps))
    }

    /// Of all of `ways` about their sum.
    fn of_all(ways: impl Iterator<Item = Vec3> + Clone) -> Self {
        let sum = ways.clone().fold(Vec3::ZERO, |sum, x| sum + x);
        let way = sum.normalized().map_or(Vec3::ZERO, Vec3::from);
        let least = ways
            .filter(|&x| x != Vec3::ZERO)
            .map(|x| x.dot(way) / x.length())
            .fold(1.0, f64::min);
        Self { way, least }
    }

    /// The angle of any way to the mean one is at most its half's own and that half's to it.
    fn join(self, o: Self) -> Self {
        let way = (self.way + o.way)
            .normalized()
            .map_or(Vec3::ZERO, Vec3::from);
        let least = [self, o]
            .into_iter()
            .filter(|h| h.way != Vec3::ZERO || h.least < 1.0)
            .map(|h| {
                let c = h.way.dot(way).clamp(-1.0, 1.0);
                let s = (1.0 - c * c).sqrt() * (1.0 - h.least * h.least).max(0.0).sqrt();
                if c > 0.0 && h.least > 0.0 {
                    c * h.least - s
                } else {
                    -1.0
                }
            })
            .fold(1.0, f64::min);
        Self { way, least }
    }

    /// Whether no way of the one is one of the other's or against one: more between the two means
    /// than both reach together.
    fn clear_of(self, o: Self) -> bool {
        let reach = |c: Self| (1.0 - c.least * c.least).max(0.0).sqrt();
        self.least > 0.0
            && o.least > 0.0
            && self.way != Vec3::ZERO
            && o.way != Vec3::ZERO
            && self.way.dot(o.way).abs() < self.least * o.least - reach(self) * reach(o)
    }
}

/// A block of the mesh's cells, `[from, to)` each way, and what it holds.
#[derive(Clone, Copy)]
struct Block {
    range: [[usize; 2]; 2],
    bounds: Bounds,
    /// The ways its cells face.
    faces: Cone,
    /// Its two halves in the list, where it is more than a cell.
    halves: Option<[usize; 2]>,
}

struct Mesh<'a> {
    sheet: &'a Sheet<'a>,
    lines: [Vec<f64>; 2],
    points: Vec<Vec3>,
    blocks: Vec<Block>,
}

/// The parts each span along the parameter `axis` begins with.
fn parts(straight: bool, axis: usize) -> u32 {
    match PARTS.get(axis) {
        Some(&few) if straight => few,
        _ => CURVED,
    }
}

/// Whether the first lines of a mesh of `net` are no more than [`LINES`] each way. Reads no more
/// knots than that takes.
pub(super) fn fits(net: &NurbsSurface<3>) -> bool {
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .enumerate()
        .all(|(k, axis)| {
            let spans = (LINES - 1) / parts(net.degree(axis) == 1, k) as usize;
            net.knot_vector(axis).breakpoints().nth(spans + 1).is_none()
        })
}

/// The pairs of cells of a mesh of `sheet` that cross, the most squarely first. With `round`, after
/// all of these, also those where the surface comes back on itself round a turn with all of it facing
/// one way: looked for last, they take nothing of [`READ`] or [`FOUND`] from the others, nor of what
/// the proof may spend.
pub(super) fn pairs(sheet: &Sheet<'_>, round: bool, work: &mut Work<'_>) -> Result<Vec<Pair>> {
    let Some(mut mesh) = Mesh::new(sheet, work)? else {
        return Ok(Vec::new());
    };
    let whole = [0, 1].map(|k: usize| [0, mesh.lines.get(k).map_or(0, |l| l.len() - 1)]);
    // Most surfaces are one to one by this alone, and no block of them is needed.
    if round && mesh.one_to_one(whole, work)? {
        return Ok(Vec::new());
    }
    let Some(root) = mesh.block(whole, work)? else {
        return Ok(Vec::new());
    };
    let mut read = 0_u32;
    let mut turned = Vec::new();
    let mut runs = Runs {
        mesh: &mesh,
        known: BTreeMap::new(),
    };
    let first = vec![[root, root]];
    let mut out = mesh.crossing(first, false, &mut read, work, |pair, of, work| {
        let simple = one_way(pair);
        if simple && round && !runs.one_to_one(pair, of, work)? {
            turned.push(of);
        }
        Ok(simple)
    })?;
    out.extend(
        mesh.crossing(turned, true, &mut read, work, |pair, of, work| {
            runs.one_to_one(pair, of, work)
        })?,
    );
    Ok(out)
}

/// Whether all cells of two blocks face one way, less than a right angle off it. Two such blocks
/// side by side hold no fold, so what they hold does not come back on itself but round a turn of
/// a ramp, which is not looked for: [`Runs::one_to_one`] is for that.
fn one_way([a, b]: [Block; 2]) -> bool {
    let (a, b) = (a.faces, b.faces);
    let Some(way) = (a.way + b.way).normalized().map(Vec3::from) else {
        return false;
    };
    // The angle to the common way is at most the block's own and that of its way to it.
    let within = |x: Cone| {
        let c = x.way.dot(way).clamp(-1.0, 1.0);
        let (s, t) = (
            (1.0 - c * c).sqrt(),
            (1.0 - x.least * x.least).max(0.0).sqrt(),
        );
        x.least > 0.0 && c > 0.0 && c * x.least - s * t > 0.0
    };
    within(a) && within(b)
}

/// The ways the lines of blocks run, along `u` and along `v`, each worked out when it is first asked
/// for: on most surfaces that is for the whole and no part of it.
struct Runs<'a> {
    mesh: &'a Mesh<'a>,
    known: BTreeMap<usize, [Cone; 2]>,
}

impl Runs<'_> {
    /// Whether no two places of two blocks side by side, `of` the list, are one point. From one place
    /// to another the surface goes a sum of its lines' ways along `u`, and one along `v`, each within
    /// a cone of less than a right angle about its mean and so not nothing. Where no way of the one is
    /// with or against one of the other the two do not cancel.
    fn one_to_one(
        &mut self,
        [a, b]: [Block; 2],
        of: [usize; 2],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let [[u, v], [s, t]] = [self.of(a, of[0], work)?, self.of(b, of[1], work)?];
        Ok(u.join(s).clear_of(v.join(t)))
    }

    fn of(&mut self, block: Block, at: usize, work: &mut Work<'_>) -> Result<[Cone; 2]> {
        if let Some(&known) = self.known.get(&at) {
            return Ok(known);
        }
        let runs = self.mesh.runs(block.range, work)?;
        self.known.insert(at, runs);
        Ok(runs)
    }
}

impl<'a> Mesh<'a> {
    fn new(sheet: &'a Sheet<'a>, work: &mut Work<'_>) -> Result<Option<Self>> {
        // Read once more where there are too many of them.
        for breaks in sheet.breaks.iter().filter(|b| b.len() > LINES) {
            work.step(breaks.len())?;
        }
        let begun = [0, 1].map(|k: usize| -> Vec<f64> {
            let breaks = sheet.breaks.get(k).map_or(&[][..], Vec::as_slice);
            thinned(breaks, parts(sheet.straight.get(k) == Some(&true), k))
        });
        // Coarse lines the one way, to see where the surface turns along the other.
        let coarse = [0, 1].map(|k: usize| split(begun.get(k).map_or(&[][..], Vec::as_slice), 2));
        let mut lines = [Vec::new(), Vec::new()];
        for (k, out) in lines.iter_mut().enumerate() {
            let (Some(breaks), Some(across)) = (begun.get(k), coarse.get(1 - k)) else {
                return Ok(None);
            };
            // No more than enough of the others.
            let across: Vec<f64> = across
                .iter()
                .copied()
                .step_by(across.len().div_ceil(24))
                .collect();
            let at = |t: f64| -> Vec<Vec3> {
                if k == 0 {
                    grid(sheet.net, &[t], &across)
                } else {
                    grid(sheet.net, &across, &[t])
                }
            };
            // Over all the spans at once: a turn may lie on both sides of a knot line.
            let parts = parts(sheet.straight.get(k) == Some(&true), k);
            let mut all: Vec<(f64, Vec<Vec3>)> = Vec::new();
            for t in split(breaks, parts) {
                work.step(across.len() * sheet.units)?;
                all.push((t, at(t)));
            }
            // A corner turns as much however finely it is cut.
            let corners = sheet.corners.get(k).map_or(&[][..], Vec::as_slice);
            for _ in 0..HALVED {
                // The turns are read off the points there are.
                work.step(all.len())?;
                let mut cut = vec![false; all.len()];
                for (i, w) in all.windows(3).enumerate() {
                    if let [a, b, c] = w
                        && !holds(corners, b.0, |t| *t)
                        && turns(&a.1, &b.1, &c.1)
                    {
                        for c in cut.iter_mut().skip(i).take(2) {
                            *c = true;
                        }
                    }
                }
                let more = cut.iter().filter(|&&c| c).count();
                if more == 0 || all.len() + more > LINES {
                    break;
                }
                let ends: Vec<f64> = all.iter().map(|s| s.0).collect();
                let mut finer = Vec::with_capacity(all.len() + more);
                for ((i, s), cut) in all.into_iter().enumerate().zip(cut) {
                    let t = s.0;
                    finer.push(s);
                    if let (true, Some(&next)) = (cut, ends.get(i + 1)) {
                        let mid = f64::midpoint(t, next);
                        work.step(across.len() * sheet.units)?;
                        finer.push((mid, at(mid)));
                    }
                }
                all = finer;
            }
            out.extend(all.iter().map(|s| s.0));
        }
        let [us, vs] = &lines;
        if us.len() < 2 || vs.len() < 2 {
            return Ok(None);
        }
        let mut points = Vec::with_capacity(us.len() * vs.len());
        for us in us.chunks(ROWS) {
            work.step(us.len() * vs.len() * sheet.units)?;
            points.extend(grid(sheet.net, us, vs));
        }
        Ok(Some(Self {
            sheet,
            lines,
            points,
            blocks: Vec::new(),
        }))
    }

    fn point(&self, i: usize, j: usize) -> Vec3 {
        let wide = self.lines.get(1).map_or(0, Vec::len);
        self.points.get(i * wide + j).copied().unwrap_or(Vec3::ZERO)
    }

    /// The ways the lines of the cells in `range` run, along `u` and along `v`.
    fn runs(&self, [[a, b], [c, d]]: [[usize; 2]; 2], work: &mut Work<'_>) -> Result<[Cone; 2]> {
        work.step((b - a) * (d - c))?;
        let point = |i: usize, j: usize| self.point(i, j);
        Ok([
            Cone::about((c..=d).map(|j| (a..=b).map(move |i| point(i, j)))),
            Cone::about((a..=b).map(|i| (c..=d).map(move |j| point(i, j)))),
        ])
    }

    /// Whether the cells of `range` all face one way and are one to one: what [`one_way`] and
    /// [`Runs::one_to_one`] say of a block beside itself.
    fn one_to_one(&self, range: [[usize; 2]; 2], work: &mut Work<'_>) -> Result<bool> {
        let [[a, b], [c, d]] = range;
        work.step((b - a) * (d - c))?;
        let faces = (a..b).flat_map(|i| (c..d).map(move |j| [[i, i + 1], [j, j + 1]]));
        let faces = Cone::of_all(faces.map(|cell| {
            let [p, q, r, s] = self.corners(cell);
            (r - p).cross(s - q)
        }));
        if faces.way == Vec3::ZERO || faces.least <= 0.0 {
            return Ok(false);
        }
        let [u, v] = self.runs(range, work)?;
        Ok(u.clear_of(v))
    }

    /// The four corners of a cell, round it.
    fn corners(&self, [[i, _], [j, _]]: [[usize; 2]; 2]) -> [Vec3; 4] {
        [
            self.point(i, j),
            self.point(i + 1, j),
            self.point(i + 1, j + 1),
            self.point(i, j + 1),
        ]
    }

    /// Lists the block over `range` and those it is halved into; its place in the list.
    fn block(&mut self, range: [[usize; 2]; 2], work: &mut Work<'_>) -> Result<Option<usize>> {
        work.step(1)?;
        let [[a, b], [c, d]] = range;
        let (wide, high) = (b.saturating_sub(a), d.saturating_sub(c));
        let made = if wide <= 1 && high <= 1 {
            let [p, q, r, s] = self.corners(range);
            let bounds = Bounds::of([p, q, r, s]);
            Block {
                range,
                bounds,
                faces: Cone::of((r - p).cross(s - q)),
                halves: None,
            }
        } else {
            let halves = if wide >= high {
                let m = usize::midpoint(a, b);
                [[[a, m], [c, d]], [[m, b], [c, d]]]
            } else {
                let m = usize::midpoint(c, d);
                [[[a, b], [c, m]], [[a, b], [m, d]]]
            };
            let (Some(i), Some(j)) = (self.block(halves[0], work)?, self.block(halves[1], work)?)
            else {
                return Ok(None);
            };
            let (Some(&x), Some(&y)) = (self.blocks.get(i), self.blocks.get(j)) else {
                return Ok(None);
            };
            Block {
                range,
                bounds: x.bounds.join(y.bounds),
                faces: x.faces.join(y.faces),
                halves: Some([i, j]),
            }
        };
        self.blocks.push(made);
        Ok(Some(self.blocks.len() - 1))
    }

    /// The pairs of cells that cross within the pairs of blocks `next`, the most squarely first. Two
    /// blocks side by side are passed over where `simple` says so. `turned` is for those that come
    /// together round a turn, sought from what they have in common ([`Pair::turned`]).
    fn crossing(
        &self,
        mut next: Vec<[usize; 2]>,
        turned: bool,
        read: &mut u32,
        work: &mut Work<'_>,
        mut simple: impl FnMut([Block; 2], [usize; 2], &mut Work<'_>) -> Result<bool>,
    ) -> Result<Vec<Pair>> {
        let mut out = Vec::new();
        while let Some([i, j]) = next.pop() {
            if *read >= READ {
                break;
            }
            *read += 1;
            work.step(1)?;
            let (Some(&a), Some(&b)) = (self.blocks.get(i), self.blocks.get(j)) else {
                continue;
            };
            if a.bounds.apart(b.bounds) || self.touch(a, b) && simple([a, b], [i, j], work)? {
                continue;
            }
            match (a.halves, b.halves) {
                (Some([c, d]), _) if i == j => next.extend([[c, c], [d, d], [c, d]]),
                (Some([c, d]), None) => next.extend([[c, j], [d, j]]),
                (None, Some([c, d])) => next.extend([[i, c], [i, d]]),
                (Some([c, d]), Some([e, f])) => {
                    let size = |b: Block| (b.bounds.1 - b.bounds.0).length_squared();
                    if size(a) >= size(b) {
                        next.extend([[c, j], [d, j]]);
                    } else {
                        next.extend([[i, e], [i, f]]);
                    }
                }
                (None, None) => {
                    if i != j
                        && !self.touch(a, b)
                        && let Some(pair) = self.meets(a, b, turned)
                    {
                        out.push(pair);
                        if out.len() >= FOUND {
                            break;
                        }
                    }
                }
            }
        }
        out.sort_by(|a, b| b.weight.total_cmp(&a.weight));
        Ok(out)
    }

    /// Whether two blocks share a point of the mesh, a closed side's two ends being one.
    fn touch(&self, a: Block, b: Block) -> bool {
        (0..2).all(|k| {
            let (Some(&[a0, a1]), Some(&[b0, b1])) = (a.range.get(k), b.range.get(k)) else {
                return false;
            };
            let last = self.lines.get(k).map_or(0, |l| l.len() - 1);
            let round = self.sheet.closed.get(k) == Some(&true)
                && (a0 == 0 && b1 == last || b0 == 0 && a1 == last);
            a0 <= b1 && b0 <= a1 || round
        })
    }

    fn cell(&self, range: [[usize; 2]; 2]) -> Option<Cell> {
        let one = |k: usize| -> Option<[f64; 2]> {
            let (line, &[a, b]) = (self.lines.get(k)?, range.get(k)?);
            Some([*line.get(a)?, *line.get(b)?])
        };
        Some([one(0)?, one(1)?])
    }

    /// The pair of two cells, where a triangle of the one is met by a side of the other's.
    fn meets(&self, a: Block, b: Block, turned: bool) -> Option<Pair> {
        let cells = [self.cell(a.range)?, self.cell(b.range)?];
        // The four corners of a cell, round it, each with its place on the surface and in the mesh.
        let round = |block: Block, [[u0, u1], [v0, v1]]: Cell| {
            let [a, b, c, d] = self.corners(block.range);
            let [[i, k], [j, l]] = block.range;
            [
                (a, [u0, v0], [i, j]),
                (b, [u1, v0], [k, j]),
                (c, [u1, v1], [k, l]),
                (d, [u0, v1], [i, l]),
            ]
        };
        let halves = |[a, b, c, d]: [Corner; 4]| [[a, b, c], [a, c, d]];
        let [p, q] = [halves(round(a, cells[0])), halves(round(b, cells[1]))];
        let mut cuts = p.into_iter().flat_map(|s| {
            q.into_iter().flat_map(move |t| {
                let back = self.cuts(t, s).map(|[on, within]| [within, on]);
                self.cuts(s, t).chain(back)
            })
        });
        let first = cuts.next()?;
        let turned = turned.then(|| {
            let (mut met, mut sum) = (1.0, first);
            for at in cuts {
                met += 1.0;
                for (sum, x) in sum.as_flattened_mut().iter_mut().zip(at.as_flattened()) {
                    *sum += x;
                }
            }
            sum.map(|at| at.map(|x| x / met))
        });
        let size = |b: Block| (b.bounds.1 - b.bounds.0).length();
        let sine = a.faces.way.cross(b.faces.way).length();
        Some(Pair {
            cells,
            turned,
            weight: sine * size(a).min(size(b)),
        })
    }

    /// Where the sides of the triangle `s` go through the triangle `t`: the places on `s` and on `t`.
    fn cuts(&self, [a, b, c]: [Corner; 3], t: [Corner; 3]) -> impl Iterator<Item = [[f64; 2]; 2]> {
        [(a, b), (b, c), (c, a)]
            .into_iter()
            .filter_map(move |(p, q)| self.pierces(p, q, t))
    }

    /// Where the way from `p` to `q` goes through the triangle `t`, or by as little as [`SLACK`] of
    /// it past a side: the sheets of a surface of revolution meet along the mesh's own lines, so there
    /// each side goes through a border. One that ends on the triangle's plane goes through it where the
    /// mesh comes out on the other side ([`Mesh::beyond`]). The places on the way and on the triangle.
    fn pierces(&self, p: Corner, q: Corner, [a, b, c]: [Corner; 3]) -> Option<[[f64; 2]; 2]> {
        let n = (b.0 - a.0).cross(c.0 - a.0);
        let over = |x: Vec3| n.dot(x - a.0);
        let (from, to) = (over(p.0), over(q.0));
        let comes_out = |p: Corner, q: Corner, to: f64| {
            self.beyond(p.2, q.2).is_some_and(|x| over(x) * to < 0.0)
        };
        let along = if from * to < 0.0 {
            from / (from - to)
        } else if from == 0.0 && comes_out(p, q, to) {
            0.0
        } else if to == 0.0 && comes_out(q, p, from) {
            1.0
        } else {
            return None;
        };
        let x = p.0 + (q.0 - p.0) * along;
        // The part of the triangle on the inner side of each side, which is how much of the corner
        // across from it `x` has.
        let part = |a: Vec3, b: Vec3| n.dot((b - a).cross(x - a)) / n.length_squared();
        let parts = [part(b.0, c.0), part(c.0, a.0), part(a.0, b.0)];
        if !parts.iter().all(|&part| part >= -SLACK) {
            return None;
        }
        let mix = |of: [(f64, [f64; 2]); 3]| {
            let sum =
                |k: fn([f64; 2]) -> f64| of.iter().map(|&(part, at)| part * k(at)).sum::<f64>();
            [sum(|[u, _]| u), sum(|[_, v]| v)]
        };
        let [i, j, k] = parts;
        Some([
            mix([(1.0 - along, p.1), (along, q.1), (0.0, q.1)]),
            mix([(i, a.1), (j, b.1), (k, c.1)]),
        ])
    }

    /// The point of the mesh a step past `p` as it is reached from `q`, round a closed side too. None
    /// past a border, so a side drawn to a point comes out nowhere.
    fn beyond(&self, p: [usize; 2], q: [usize; 2]) -> Option<Vec3> {
        let past = |k: usize| -> Option<usize> {
            let (&p, &q) = (p.get(k)?, q.get(k)?);
            let last = self.lines.get(k)?.len() - 1;
            let closed = self.sheet.closed.get(k) == Some(&true);
            match (2 * p).checked_sub(q) {
                Some(at) if at <= last => Some(at),
                Some(at) if closed => Some(at - last),
                None if closed => Some(last - q),
                _ => None,
            }
        };
        Some(self.point(past(0)?, past(1)?))
    }
}

/// `breaks`, or where they leave no room for `parts` lines each ([`fits`]) those of them that are
/// spread evenly, on no more than half of the lines there are: the rest are for the turns.
fn thinned(breaks: &[f64], parts: u32) -> Vec<f64> {
    let (Some(&lo), Some(&hi)) = (breaks.first(), breaks.last()) else {
        return Vec::new();
    };
    if breaks.len() - 1 <= (LINES - 1) / parts as usize {
        return breaks.to_vec();
    }
    let step = (hi - lo) / (LINES / 2 / parts as usize) as f64;
    let mut out = vec![lo];
    for &t in breaks {
        // A little less than a step: even spans, as many as a multiple of the steps, are rounded.
        if hi - t >= 0.5 * step && out.last().is_some_and(|l| t - l >= step * (1.0 - 1.0e-9)) {
            out.push(t);
        }
    }
    out.push(hi);
    out
}

/// `breaks` with each stretch in `parts`.
fn split(breaks: &[f64], parts: u32) -> Vec<f64> {
    let mut out: Vec<f64> = breaks
        .windows(2)
        .flat_map(|w| {
            let (a, b) = (
                w.first().copied().unwrap_or(0.0),
                w.last().copied().unwrap_or(0.0),
            );
            (0..parts).map(move |i| a + (b - a) * f64::from(i) / f64::from(parts))
        })
        .collect();
    out.extend(breaks.last());
    out
}

/// The points of `net` over `us` and `vs`, row by row; the origin where there is none.
fn grid(net: &NurbsSurface<3>, us: &[f64], vs: &[f64]) -> Vec<Vec3> {
    let side = [Approach::Above; 2];
    let mut out = vec![[0.0; 3]; us.len() * vs.len()];
    if net.eval_grid(us, vs, side, &mut out).is_err() {
        // It ends at the first place without a point.
        let places = us.iter().flat_map(|&u| vs.iter().map(move |&v| [u, v]));
        for (at, out) in places.zip(&mut out) {
            *out = net.point(at, side).unwrap_or([0.0; 3]);
        }
    }
    out.into_iter().map(Vec3::from).collect()
}

/// Whether one of the ways through `a`, `b` and `c`, point by point, turns by more than [`TURN`].
fn turns(a: &[Vec3], b: &[Vec3], c: &[Vec3]) -> bool {
    a.iter().zip(b).zip(c).any(|((&a, &b), &c)| {
        let (p, q) = (b - a, c - b);
        p.dot(q) < TURN * (p.length_squared() * q.length_squared()).sqrt()
    })
}

/// A point of the mesh, its place on the surface and its lines.
type Corner = (Vec3, [f64; 2], [usize; 2]);
