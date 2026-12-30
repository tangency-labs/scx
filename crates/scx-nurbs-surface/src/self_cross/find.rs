// Written for solidcorex. Apache-2.0.
//! Where a surface may pass through itself, by samples: the pairs of cells of a mesh of it that
//! cross (the [parent](super)'s rules).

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
    /// The ways its lines run, along `u` and along `v`.
    runs: [Cone; 2],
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

/// The pairs of cells of a mesh of `sheet` that cross, the most squarely first. With `round` also
/// those where the surface comes back on itself round a turn with all of it facing one way.
pub(super) fn pairs(sheet: &Sheet<'_>, round: bool, work: &mut Work<'_>) -> Result<Vec<Pair>> {
    let Some(mut mesh) = Mesh::new(sheet, work)? else {
        return Ok(Vec::new());
    };
    let whole = [0, 1].map(|k: usize| [0, mesh.lines.get(k).map_or(0, |l| l.len() - 1)]);
    let Some(root) = mesh.block(whole, work)? else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    let mut next = vec![(root, root)];
    let mut read = 0_u32;
    while let Some((i, j)) = next.pop() {
        if read >= READ {
            break;
        }
        read += 1;
        work.step(1)?;
        let (Some(&a), Some(&b)) = (mesh.blocks.get(i), mesh.blocks.get(j)) else {
            continue;
        };
        let simple = if round { one_to_one } else { one_way };
        if a.bounds.apart(b.bounds) || mesh.touch(a, b) && simple(a, b) {
            continue;
        }
        match (a.halves, b.halves) {
            (Some([c, d]), _) if i == j => next.extend([(c, c), (d, d), (c, d)]),
            (Some([c, d]), None) => next.extend([(c, j), (d, j)]),
            (None, Some([c, d])) => next.extend([(i, c), (i, d)]),
            (Some([c, d]), Some([e, f])) => {
                let size = |b: Block| (b.bounds.1 - b.bounds.0).length_squared();
                if size(a) >= size(b) {
                    next.extend([(c, j), (d, j)]);
                } else {
                    next.extend([(i, e), (i, f)]);
                }
            }
            (None, None) => {
                if i != j
                    && !mesh.touch(a, b)
                    && let Some(pair) = mesh.meets(a, b)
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

/// Whether all cells of two blocks face one way, less than a right angle off it. Two such blocks
/// side by side hold no fold, so what they hold does not come back on itself but round a turn of
/// a ramp, which is not looked for: [`one_to_one`] is for that.
fn one_way(a: Block, b: Block) -> bool {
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

/// Whether no two places of two blocks side by side are one point. From one place to another the
/// surface goes a sum of its lines' ways along `u`, and one along `v`, each within a cone of less
/// than a right angle about its mean and so not nothing. Where no way of the one is with or against
/// one of the other the two do not cancel.
fn one_to_one(a: Block, b: Block) -> bool {
    let [[u, v], [s, t]] = [a.runs, b.runs];
    u.join(s).clear_of(v.join(t))
}

impl<'a> Mesh<'a> {
    fn new(sheet: &'a Sheet<'a>, work: &mut Work<'_>) -> Result<Option<Self>> {
        let point = |u: f64, v: f64| {
            sheet
                .net
                .point([u, v], [Approach::Above; 2])
                .map_or(Vec3::ZERO, Vec3::from)
        };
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
                let one = |&s: &f64| if k == 0 { point(t, s) } else { point(s, t) };
                across.iter().map(one).collect()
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
        for &u in us {
            work.step(vs.len() * sheet.units)?;
            points.extend(vs.iter().map(|&v| point(u, v)));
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
                runs: [
                    Cone::of(q - p).join(Cone::of(r - s)),
                    Cone::of(s - p).join(Cone::of(r - q)),
                ],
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
            let ([a, b], [c, d]) = (x.runs, y.runs);
            Block {
                range,
                bounds: x.bounds.join(y.bounds),
                faces: x.faces.join(y.faces),
                runs: [a.join(c), b.join(d)],
                halves: Some([i, j]),
            }
        };
        self.blocks.push(made);
        Ok(Some(self.blocks.len() - 1))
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
    fn meets(&self, a: Block, b: Block) -> Option<Pair> {
        let (p, q) = (self.corners(a.range), self.corners(b.range));
        let halves = |[a, b, c, d]: [Vec3; 4]| [[a, b, c], [a, c, d]];
        let cuts = |s: [Vec3; 3], t: [Vec3; 3]| {
            let [a, b, c] = s;
            [(a, b), (b, c), (c, a)]
                .into_iter()
                .any(|(p, q)| pierces(p, q, t))
        };
        let met = halves(p)
            .into_iter()
            .any(|s| halves(q).into_iter().any(|t| cuts(s, t) || cuts(t, s)));
        if !met {
            return None;
        }
        let size = |b: Block| (b.bounds.1 - b.bounds.0).length();
        let sine = a.faces.way.cross(b.faces.way).length();
        Some(Pair {
            cells: [self.cell(a.range)?, self.cell(b.range)?],
            weight: sine * size(a).min(size(b)),
        })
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

/// Whether one of the ways through `a`, `b` and `c`, point by point, turns by more than [`TURN`].
fn turns(a: &[Vec3], b: &[Vec3], c: &[Vec3]) -> bool {
    a.iter().zip(b).zip(c).any(|((&a, &b), &c)| {
        let (p, q) = (b - a, c - b);
        p.dot(q) < TURN * (p.length_squared() * q.length_squared()).sqrt()
    })
}

/// Whether the way from `p` to `q` goes through the triangle `t`, or by as little as [`SLACK`] of
/// it past a side: the sheets of a surface of revolution meet along the mesh's own lines, so there
/// each side goes through a border.
fn pierces(p: Vec3, q: Vec3, [a, b, c]: [Vec3; 3]) -> bool {
    let n = (b - a).cross(c - a);
    let (from, to) = (n.dot(p - a), n.dot(q - a));
    if from * to >= 0.0 {
        return false;
    }
    let x = p + (q - p) * (from / (from - to));
    let on = |a: Vec3, b: Vec3| n.dot((b - a).cross(x - a)) >= -SLACK * n.length_squared();
    on(a, b) && on(b, c) && on(c, a)
}
