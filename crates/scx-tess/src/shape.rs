// Written for solidcorex. Apache-2.0.
//! Shaping a face to a smallest angle ([`crate::TessSpec::with_min_angle`], the pin's
//! `MeshSpec` and Ruppert shaping of its `mesh`), run by [`crate::curved::refine`] once
//! every triangle holds the face's chord bound.
//!
//! **A round.** Each triangle sharper than the angle in space, not on a pole and not
//! sharpest at a corner between two boundary segments (a corner of the boundary keeps its
//! angle), asks for a point at its circumcentre in space, carried to the scaled `uv` the face is
//! triangulated in by the triangle's own affine map. The triangles are first made Delaunay in
//! space by flips ([`flip_in_space`], the pin's `Mesh::flip`), so the circumcentre is clear of
//! the corners around it; a point nearer one of them than [`CROWDED`] of the triangle's longest
//! side in space (the pin's rule, held against the corners of the triangle it lands in and of
//! its neighbours) is not added, nor one of a round closer than half its radius, or that
//! fraction in space, to one already taken: those wait for the next round. A point inside a boundary segment's
//! diametral circle, or beyond a segment from the triangle (outside the face), is not added:
//! the segment is cut instead (Ruppert's rule). A boundary segment is an edge's, shared with
//! the face across it, so the cut is not made here: it is asked of the caller, which cuts the
//! edge at the segment's middle parameter and meshes every face again
//! ([`crate::face`]); the face's shaping goes on meanwhile, gathering every cut it asks.
//!
//! **Pole caps.** A ring side of a pole's cap ([`crate::cap`]) is no edge's: a point that
//! would fall in its lens halves it in the face where the halves of its fan's angle at the pole
//! still keep the angle, at most [`MOST_RING_SPLITS`] times (the pin's `split_ring`), else is
//! moved to the side's off-centre (the pin's `off_centre`, Üngör): the point on its bisector
//! toward the face from which it is seen at half a turn less twice the angle, so the triangle on
//! it keeps the angle at both ends.
//!
//! **Creases.** A side of a crease line laid in the face ([`crate::grid`]) is no edge's either:
//! a point that would cut one has it halved in the face, on the crease, by the same
//! [`SHORTEST`] rule as an edge's segment, never asked of the edges.
//!
//! **Ending.** At most [`ROUNDS`] rounds a face and [`crate::face::CUT_ROUNDS`] rounds of
//! cuts a body; a segment no longer than [`SHORTEST`] zones in space is not cut. What is
//! left sharper is named, never hidden ([`crate::PlanStats::unshaped`]). The chord bound is
//! checked again after every round, as every triangle was before shaping: a point on the
//! surface only makes triangles smaller, and a cut edge's halves keep their bound (each
//! curve's bound grows with the step).

use scx_num::budget::Budget;
use scx_num::fmath::{atan2, tan};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, sqrt};
use scx_surface::Surface;

use crate::cdt::CdtError;
use crate::curved::{Points, Split, corners};
use crate::stats::{ShapeLimit, note};

/// The most shaping rounds one face runs (each a triangulation) before what is left is named.
pub(crate) const ROUNDS: usize = 24;

/// The flips per triangle one pass of [`flip_in_space`] may make (the pin's
/// `FLIPS_PER_TRIANGLE`).
const FLIPS_PER_TRIANGLE: usize = 8;

/// The most times a pole cap's ring side is halved from a side of the ring as made (the pin's
/// `MAX_RING_SPLITS`).
pub(crate) const MOST_RING_SPLITS: u8 = 2;

/// How much wider than the angle an off-centre's triangle is planned (the pin's), so rounding
/// leaves it no sharper.
const OFF_CENTRE_MARGIN: f64 = 1e-3;

/// How far past half a turn the corners facing a side must see it to flip it (the pin's): sides
/// of cocircular corners stay.
const FLIP_MARGIN: f64 = 1e-12;

/// A point is not added nearer a corner around it, in space, than this fraction of the longest
/// side of the triangle it is for (the pin's `CROWDED`): the circumcentre of a triangle that is
/// Delaunay in space is at least half that side from every corner, and one nearer is not its
/// circumcentre (a flip its `uv` turn forbade), which added would make a sliver, as the next
/// point would.
pub(crate) const CROWDED: f64 = 0.25;

/// The least area of a triangle shaping refines, as the side of a square in shares of the
/// chord (the pin's `floor` in `shape`: `(1e-3 tol)^2`).
const FLOOR: f64 = 1e-3;

/// A boundary segment no longer than this many resolution zones in space is not cut: its
/// halves would be too short to tell apart.
pub(crate) const SHORTEST: f64 = 4.0;

/// How many segments or points a circumcentre is held against for one unit of budget.
///
/// One of them takes about 3 ns, and the mesher's other units about 300 ns each, so a unit for
/// every one would spend a budget in a hundredth of the time the caller meant by it. A hundred of
/// them is about a unit; this is the power of two below. Uncharged, a face whose shaping goes on
/// adding points runs for seconds within any budget.
const SCANS: u64 = 64;

/// The units for holding a circumcentre against `n` segments or points.
fn scans(n: usize) -> u64 {
    (n as u64).div_ceil(SCANS)
}

/// Adds to `added` (in `uv`) the circumcentres a round takes for the triangles `tris` of `s`
/// sharper than `min`, to `s.splits` the boundary segments it would cut, and to `halve` the pole
/// caps' ring sides and the creases' sides it halves in the face. `budget` is charged
/// for every segment and every point taken that a circumcentre is held against ([`scans`]).
///
/// A triangle of the loops' points alone, with at most one side on an edge, that is lower than
/// the `chord` over its longest side ([`narrower_than`]) lies where the face is narrower than
/// the chord: two of its curves within the chord of each other, finer than the mesh resolves
/// anything. The edge segments it encroaches on are not cut, as cutting would halve them round
/// after round toward the sliver's width without widening it; it is left as it is and the face
/// named [`ShapeLimit::Narrow`] (the pin's narrow rule in `shape`, #17669). An ear of one curve
/// (two sides on the edge, its height that curve's sag) is cut as before.
///
/// A triangle of no more area than [`FLOOR`] of the chord squared is left as it is and the
/// face named [`ShapeLimit::Floor`] (the pin's `floor` in `shape`, #15446): two of its corners
/// within the resolution of each other (vertices of a tangent cusp a few `1e-7` apart, 16654)
/// would otherwise have their segments halved toward them every cut round.
///
/// # Errors
///
/// [`CdtError::Lost`] for a triangle index out of range, [`CdtError::Exhausted`] when the budget
/// runs out.
pub(crate) fn points(
    s: &mut Points,
    tris: &[[u32; 3]],
    min: f64,
    scale: (f64, f64),
    zone: f64,
    chord: f64,
    surface: &Surface,
    added: &mut Vec<(Point2, Point3)>,
    halve: &mut Vec<[u32; 2]>,
    budget: &mut Budget,
) -> Result<(), CdtError> {
    let segs = sorted_segments(s);
    let floor = if chord.is_finite() && chord > 0.0 {
        let least = FLOOR * chord;
        least * least
    } else {
        0.0
    };
    let mut edge_sides = None;
    let mut taken: Vec<(Point2, f64)> = Vec::new();
    let mut sides = None;
    for t in tris {
        let angle = answerable(s, *t, zone, &segs).ok_or(CdtError::Lost)?;
        if angle.is_nan() || angle >= min {
            continue;
        }
        let [a, b, c] = t.map(|i| s.xy.get(i as usize).copied());
        let [pa, pb, pc] = t.map(|i| s.at.get(i as usize).copied());
        let (Some(a), Some(b), Some(c), Some(pa), Some(pb), Some(pc)) = (a, b, c, pa, pb, pc)
        else {
            return Err(CdtError::Lost);
        };
        // A triangle of no more area than the floor is left as it is (the pin's `floor` in
        // `shape`): finer than the chord resolves anything, so a point in it or a cut beside
        // it only halves toward it round after round.
        let area = 0.5 * (pb - pa).cross(pc - pa).length();
        if area.is_nan() || area <= floor {
            note(&mut s.limits, ShapeLimit::Floor);
            continue;
        }
        let Some((plain, r)) = circle(a, b, c) else {
            note(&mut s.limits, ShapeLimit::Floor);
            continue;
        };
        // The circumcentre in space, carried to `uv` by the triangle's own map (the pin's): the
        // triangles are Delaunay in space ([`flip_in_space`]), so it is the point that removes
        // the triangle. The circle's centre in `uv` only for a triangle with none in space.
        let cc = circumcentre([pa, pb, pc]).map_or(plain, |[wa, wb, wc]| {
            Point2::new(
                wa * a.x + wb * b.x + wc * c.x,
                wa * a.y + wb * b.y + wc * c.y,
            )
        });
        let g = Point2::new((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0);
        let uv = Point2::new(cc.x / scale.0, cc.y / scale.1);
        let narrow = narrower_than([pa, pb, pc], chord)
            && edge_sides
                .get_or_insert_with(|| EdgeSides::of(s))
                .sliver(*t);
        // The point in space, found when first asked (a ring side's lens, or the crowd).
        let mut at = None;
        budget.charge(scans(s.segments.len()))?;
        let mut hit = false;
        let mut ring = None;
        for &[i, j] in &s.segments {
            let (Some(p), Some(q)) = (s.xy.get(i as usize), s.xy.get(j as usize)) else {
                return Err(CdtError::Lost);
            };
            let depth = s
                .ring
                .iter()
                .find(|r| r.0 == [i, j] || r.0 == [j, i])
                .map(|r| r.1);
            let near = if let Some(depth) = depth {
                // A ring side's lens (the pin's `encroaches`): seen from the point at more than
                // half a turn less twice the angle, in space.
                let (Some(&pi), Some(&pj)) = (s.at.get(i as usize), s.at.get(j as usize)) else {
                    return Err(CdtError::Lost);
                };
                let p3 = *at.get_or_insert_with(|| surface.point(uv));
                let seen = corner_angle([p3, pi, pj], 0);
                let near = seen > core::f64::consts::PI - 2.0 * min || crosses(g, cc, *p, *q);
                if near && ring.is_none() {
                    ring = Some(([i, j], depth));
                }
                near
            } else {
                // A boundary segment's diametral ball, in space (the pin's `encroaches`): the
                // angle is read there, and the scaled `uv` is not isometric where the lattice is
                // drawn at an aspect (PF1805): a long thin triangle on a segment short in space
                // but long in `uv` has its circumcentre inside the segment's circle there, and the
                // segment was cut, every cut round, without the triangle ever shaping (PF2395).
                let (Some(&pi), Some(&pj)) = (s.at.get(i as usize), s.at.get(j as usize)) else {
                    return Err(CdtError::Lost);
                };
                let p3 = *at.get_or_insert_with(|| surface.point(uv));
                let near = (p3 - pi).dot(p3 - pj) < 0.0 || crosses(g, cc, *p, *q);
                if near && s.creases.iter().any(|c| *c == [i, j] || *c == [j, i]) {
                    // A crease's side is no edge's: halved in the face.
                    if !long_enough(s, i, j, zone)? {
                        note(&mut s.limits, ShapeLimit::Narrow);
                    } else if !halve.iter().any(|h| *h == [i, j] || *h == [j, i]) {
                        halve.push([i, j]);
                    }
                } else if near && narrow {
                    // Narrower than the chord: not cut (the pin's narrow rule).
                    note(&mut s.limits, ShapeLimit::Narrow);
                } else if near {
                    match cuttable(s, i, j, zone) {
                        Some(ends) => {
                            if !s.cut_folds {
                                // Asked past the cut rounds: the rounds do not cut it.
                                note(&mut s.limits, ShapeLimit::Rounds);
                            }
                            s.splits.push(Split { ends, at: 0.5 });
                        }
                        None if !long_enough(s, i, j, zone)? || unresolved(s, i, j) => {
                            note(&mut s.limits, ShapeLimit::Narrow);
                        }
                        None => note(&mut s.limits, ShapeLimit::SidesOnNoEdge),
                    }
                }
                near
            };
            hit |= near;
        }
        let (cc, uv) = match ring {
            None if hit => continue,
            None => (cc, uv),
            Some((side, depth)) => {
                if halves(s, side, depth, min).ok_or(CdtError::Lost)? {
                    if !halve.iter().any(|h| *h == side || *h == [side[1], side[0]]) {
                        halve.push(side);
                    }
                    continue;
                }
                let Some(q) = off_centre(s, tris, side, min) else {
                    note(&mut s.limits, ShapeLimit::SidesOnNoEdge);
                    continue;
                };
                let uv = Point2::new(q.x / scale.0, q.y / scale.1);
                at = None;
                (q, uv)
            }
        };
        let at = at.unwrap_or_else(|| surface.point(uv));
        let longest = (pb - pa)
            .length()
            .max((pc - pb).length())
            .max((pa - pc).length());
        let crowds = |p: Point3| (p - at).length() < CROWDED * longest;
        // The points of this round are on no triangle yet: held against here, in both measures.
        budget.charge(scans(taken.len()))?;
        if taken
            .iter()
            .zip(added.iter())
            .any(|(&(p, rp), &(_, q))| dist2(p, cc) < 0.25 * r.max(rp) * r.max(rp) || crowds(q))
        {
            continue;
        }
        let sides = sides.get_or_insert_with(|| Sides::of(tris));
        let landed = sides.landed(s, tris, *t, g, cc, budget)?;
        if landed
            .into_iter()
            .chain(sides.beyond(landed))
            .any(|i| s.at.get(i as usize).copied().is_some_and(crowds))
        {
            note(&mut s.limits, ShapeLimit::Crowded);
            continue;
        }
        taken.push((cc, r));
        added.push((uv, at));
    }
    Ok(())
}

/// Whether the triangle `p` is lower than `chord` over its longest side: its smallest height,
/// `|ab x ac| / longest`, is under `chord` (the pin's `narrower_than`).
pub(crate) fn narrower_than(p: [Point3; 3], chord: f64) -> bool {
    let [a, b, c] = p;
    let longest = (b - a).length().max((c - b).length()).max((a - c).length());
    (b - a).cross(c - a).length() < chord * longest
}

/// The face's edge segments (neither a crease's nor a pole cap's ring side), each its smaller
/// index first, sorted, and which points are the loops' (the edges' points as gathered).
struct EdgeSides {
    sides: Vec<(u32, u32)>,
    on_loop: Vec<bool>,
}

impl EdgeSides {
    fn of(s: &Points) -> Self {
        let key = |[i, j]: [u32; 2]| (i.min(j), i.max(j));
        let mut not_edge: Vec<(u32, u32)> = s
            .creases
            .iter()
            .copied()
            .chain(s.ring.iter().map(|r| r.0))
            .map(key)
            .collect();
        not_edge.sort_unstable();
        let mut sides: Vec<(u32, u32)> = s
            .segments
            .iter()
            .copied()
            .map(key)
            .filter(|k| not_edge.binary_search(k).is_err())
            .collect();
        sides.sort_unstable();
        let mut on_loop = vec![false; s.uv.len()];
        for &i in s.loops().flatten() {
            if let Some(k) = on_loop.get_mut(i as usize) {
                *k = true;
            }
        }
        Self { sides, on_loop }
    }

    /// Whether `t` is of the loops' points alone with at most one side on an edge: a sliver
    /// across the face where it is narrow, not an ear of one curve.
    fn sliver(&self, t: [u32; 3]) -> bool {
        let looped = t
            .iter()
            .all(|&i| self.on_loop.get(i as usize).copied().unwrap_or(false));
        let [a, b, c] = t;
        let on_edge = [(a, b), (b, c), (c, a)]
            .into_iter()
            .filter(|&(x, y)| self.sides.binary_search(&(x.min(y), x.max(y))).is_ok())
            .count();
        looped && on_edge <= 1
    }
}

/// A round's triangles by their sides: each side its smaller index first, with the corner across
/// from it, sorted. A side is on one triangle or two.
struct Sides(Vec<([u32; 2], u32)>);

impl Sides {
    fn of(tris: &[[u32; 3]]) -> Self {
        let mut sides: Vec<_> = tris
            .iter()
            .flat_map(|&[a, b, c]| [(a, b, c), (b, c, a), (c, a, b)])
            .map(|(p, q, o)| ([p.min(q), p.max(q)], o))
            .collect();
        sides.sort_unstable();
        Self(sides)
    }

    /// The corner across the side `p q` from `o`, none past the boundary.
    fn across(&self, p: u32, q: u32, o: u32) -> Option<u32> {
        let side = [p.min(q), p.max(q)];
        let from = self.0.partition_point(|s| s.0 < side);
        self.0
            .iter()
            .skip(from)
            .take_while(|s| s.0 == side)
            .map(|s| s.1)
            .find(|&x| x != o)
    }

    /// The corners across the sides of `t`.
    fn beyond(&self, [a, b, c]: [u32; 3]) -> impl Iterator<Item = u32> {
        [(a, b, c), (b, c, a), (c, a, b)]
            .into_iter()
            .filter_map(|(p, q, o)| self.across(p, q, o))
    }

    /// The triangle `to` lies in, walked to from `from` inside `t` along the line between them
    /// (the pin's `Mesh::locate`): the last one reached where the line leaves the face. A unit
    /// of `budget` for every triangle passed.
    fn landed(
        &self,
        s: &Points,
        tris: &[[u32; 3]],
        t: [u32; 3],
        from: Point2,
        to: Point2,
        budget: &mut Budget,
    ) -> Result<[u32; 3], CdtError> {
        let at = |i: u32| s.xy.get(i as usize).copied().ok_or(CdtError::Lost);
        let (mut t, mut came) = (t, None);
        for _ in 0..tris.len() {
            budget.charge(1)?;
            let [a, b, c] = t;
            let mut next = None;
            for (p, q, o) in [(a, b, c), (b, c, a), (c, a, b)] {
                if came == Some([p.min(q), p.max(q)]) {
                    continue;
                }
                let (x, y) = (at(p)?, at(q)?);
                // Past the side, and through it: the line has its ends on either hand.
                if orient(x, y, to) * orient(x, y, at(o)?) < 0.0
                    && orient(from, to, x) * orient(from, to, y) <= 0.0
                {
                    next = self
                        .across(p, q, o)
                        .map(|n| ([p, q, n], [p.min(q), p.max(q)]));
                    break;
                }
            }
            let Some((n, side)) = next else { break };
            (t, came) = (n, Some(side));
        }
        Ok(t)
    }
}

/// Whether the ring side `side`, halved `depth` times, is halved in the face: its fan's angle at
/// the pole halved still keeps `min` (the pin's `split_ring`). `None` for an index out of range.
fn halves(s: &Points, [i, j]: [u32; 2], depth: u8, min: f64) -> Option<bool> {
    if depth >= MOST_RING_SPLITS {
        return Some(false);
    }
    let Some(apex) = s
        .fans
        .iter()
        .find(|t| t.contains(&i) && t.contains(&j))
        .and_then(|t| t.iter().copied().find(|&k| k != i && k != j))
    else {
        return Some(false);
    };
    if !*s.pole.get(apex as usize)? {
        return Some(false);
    }
    let at = |k: u32| s.at.get(k as usize).copied();
    Some(0.5 * corner_angle([at(apex)?, at(i)?, at(j)?], 0) >= min)
}

/// The off-centre of the ring side `side` (Üngör, "Off-centers: a new type of Steiner points for
/// computing size-optimal quality-guaranteed Delaunay triangulations", 2004; the pin's
/// `off_centre`), in the scaled `uv`: on the side's bisector toward the face, at the height over
/// it from which it is seen at half a turn less twice `min` (a hair more, [`OFF_CENTRE_MARGIN`]),
/// carried to `uv` by the affine map of the triangle of `tris` beyond the side. `None` where there
/// is no such triangle, or the point would lie past its far corner.
fn off_centre(s: &Points, tris: &[[u32; 3]], [i, j]: [u32; 2], min: f64) -> Option<Point2> {
    let c = tris
        .iter()
        .find(|t| t.contains(&i) && t.contains(&j) && !s.fans.contains(t))
        .and_then(|t| t.iter().copied().find(|&k| k != i && k != j))?;
    let at = |k: u32| s.at.get(k as usize).copied();
    let xy = |k: u32| s.xy.get(k as usize).copied();
    let (px, py, pc) = (at(i)?, at(j)?, at(c)?);
    let length = (py - px).length();
    if length.is_nan() || length <= 0.0 {
        return None;
    }
    let along = (py - px) * (1.0 / length);
    let mid = px + (py - px) * 0.5;
    let w = pc - mid;
    let reach = (w - along * w.dot(along)).length();
    let height = 0.5 * length * tan(min * (1.0 + OFF_CENTRE_MARGIN));
    let f = height / reach;
    if f.is_nan() || f >= 1.0 {
        return None;
    }
    // `mid + f (w - (w . along) along)`, in the triangle's weights.
    let h = f * w.dot(along) / length;
    let (wx, wy, wc) = (0.5 * (1.0 - f) + h, 0.5 * (1.0 - f) - h, f);
    let (a, b, d) = (xy(i)?, xy(j)?, xy(c)?);
    Some(Point2::new(
        wx * a.x + wy * b.x + wc * d.x,
        wx * a.y + wy * b.y + wc * d.y,
    ))
}

/// Flips the sides of `tris` (in `s`'s points) to the surface's Delaunay rule (the pin's
/// `Mesh::flip`, Lawson's flips by angles in space): a side, on no segment, whose two opposite
/// corners' angles in space add up past half a turn is flipped, where both new triangles keep
/// their turn in the scaled `uv`. The triangulation in `uv` is Delaunay there, which is not the
/// surface's where its `uv` stretches (a sphere toward its poles), and shaping such a
/// triangulation by circumcentres in space only adds points. At most [`FLIPS_PER_TRIANGLE`]
/// flips a triangle.
pub(crate) fn flip_in_space(s: &Points, tris: &mut [[u32; 3]]) -> Option<()> {
    let key = |a: u32, b: u32| (a.min(b), a.max(b));
    let segs = sorted_segments(s);
    // Kept sides (the pin's `kept`): boundary segments and the pole rings.
    let kept = |e: (u32, u32)| {
        segs.binary_search(&e).is_ok() || s.ring.iter().any(|r| key(r.0[0], r.0[1]) == e)
    };
    // Each side's triangles: one, two, or (never in a triangulation) more, marked by `MANY`.
    let mut sides: SideMap =
        SideMap::with_capacity_and_hasher(tris.len() * 2, std::hash::BuildHasherDefault::default());
    for (k, &[a, b, c]) in tris.iter().enumerate() {
        let k = u32::try_from(k).ok()?;
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let e = sides.entry(key(p, q)).or_insert([NONE, NONE]);
            *e = match *e {
                [NONE, _] => [k, NONE],
                [t, NONE] if t != NONE - 1 => [t, k],
                _ => MANY,
            };
        }
    }
    // Every side between two triangles, in order, the last first (the pin's queue).
    let mut queue: Vec<(u32, u32)> = sides
        .iter()
        .filter(|(_, ts)| ts[1] != NONE && **ts != MANY)
        .map(|(e, _)| *e)
        .collect();
    queue.sort_unstable();
    let at = |k: u32| s.at.get(k as usize).copied();
    let xy = |k: u32| s.xy.get(k as usize).copied();
    let collapsed = |[a, b, c]: [u32; 3]| {
        let (Some(pa), Some(pb), Some(pc)) = (at(a), at(b), at(c)) else {
            return true;
        };
        pa == pb || pb == pc || pc == pa
    };
    let mut left = FLIPS_PER_TRIANGLE.saturating_mul(tris.len().max(1));
    while let Some(e) = queue.pop() {
        if left == 0 {
            break;
        }
        if kept(e) {
            continue;
        }
        let Some(&[t1, t2]) = sides.get(&e) else {
            continue;
        };
        if t2 == NONE || [t1, t2] == MANY {
            continue;
        }
        let (ta, tb) = (*tris.get(t1 as usize)?, *tris.get(t2 as usize)?);
        // `ta` as `a b c` with the side `a b`, and `d` the far corner of `tb`.
        let [p, q, r] = ta;
        let Some([a, b, c]) = [[p, q, r], [q, r, p], [r, p, q]]
            .into_iter()
            .find(|&[x, y, _]| key(x, y) == e)
        else {
            continue;
        };
        let Some(d) = tb.into_iter().find(|&x| x != a && x != b) else {
            continue;
        };
        if c == d || sides.contains_key(&key(c, d)) || collapsed(ta) || collapsed(tb) {
            continue;
        }
        let (pa, pb, pc, pd) = (at(a)?, at(b)?, at(c)?, at(d)?);
        // Locally Delaunay in space: the corners facing the side see it at less than half a
        // turn together (the pin's margin).
        if !past_half_turn([pc, pa, pb], [pd, pb, pa]) {
            continue;
        }
        let (qa, qb, qc, qd) = (xy(a)?, xy(b)?, xy(c)?, xy(d)?);
        if orient(qa, qd, qc) <= 0.0 || orient(qd, qb, qc) <= 0.0 || pc == pd {
            continue;
        }
        left -= 1;
        *tris.get_mut(t1 as usize)? = [a, d, c];
        *tris.get_mut(t2 as usize)? = [d, b, c];
        sides.remove(&e);
        sides.insert(key(c, d), [t1, t2]);
        // `a d` moves from `t2` to `t1`, `b c` from `t1` to `t2`.
        for (side, from, to) in [(key(a, d), t2, t1), (key(b, c), t1, t2)] {
            if let Some(ts) = sides.get_mut(&side) {
                for t in ts.iter_mut() {
                    if *t == from {
                        *t = to;
                    }
                }
            }
        }
        queue.extend([key(a, d), key(d, b), key(b, c), key(c, a)]);
    }
    Some(())
}

/// No triangle on that side of a side ([`flip_in_space`]).
const NONE: u32 = u32::MAX;

/// A side on more than two triangles, which no flip takes ([`flip_in_space`]).
const MANY: [u32; 2] = [NONE - 1, NONE - 1];

/// A triangulation's sides by their ends, hashed by [`SideHasher`].
type SideMap =
    std::collections::HashMap<(u32, u32), [u32; 2], std::hash::BuildHasherDefault<SideHasher>>;

/// Fibonacci hashing of a side's two indices (Knuth, TAOCP 6.4): each word is mixed in and
/// multiplied by 2^64 over the golden ratio. The keys are indices made here, never input, so a
/// keyed hash buys nothing; the flips look a side up several times each, and
/// [`crate::curved::refine`] a triangle's three each round.
#[derive(Default)]
pub(crate) struct SideHasher(u64);

impl std::hash::Hasher for SideHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u32(u32::from(b));
        }
    }

    fn write_u32(&mut self, i: u32) {
        self.0 = (self.0.rotate_left(32) ^ u64::from(i)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
}

/// The face's sharpest triangle as named when it is left short of `min`: the triangles
/// shaping answers for, and those sharpest at a corner of the boundary between two of its
/// segments, which shaping leaves as they are (the pin's `ShapeLimit::Corner`), with whether
/// such a corner is sharper than `min`.
pub(crate) fn sharpest_named(
    s: &Points,
    tris: &[[u32; 3]],
    min: f64,
    zone: f64,
) -> Option<(f64, bool)> {
    let segs = sorted_segments(s);
    let mut least = core::f64::consts::FRAC_PI_3;
    let mut corner = false;
    for t in tris {
        match measured(s, *t, zone, &segs)? {
            Measured::Unanswered => {}
            Measured::Angle(a) => least = least.min(a),
            Measured::Corner(a) => {
                least = least.min(a);
                corner |= a < min;
            }
        }
    }
    Some((least, corner))
}

/// A triangle's smallest angle as shaping sees it.
enum Measured {
    /// A corner on a pole, or every side within the zone (a point to the body).
    Unanswered,
    /// Its smallest angle, at a corner between two boundary segments.
    Corner(f64),
    /// Its smallest angle, elsewhere.
    Angle(f64),
}

/// `t`'s smallest angle in space, or infinity for a triangle shaping does
/// not answer for: a corner on a pole, every side within the zone (a point to the body), or
/// its sharpest corner between two boundary segments.
fn answerable(s: &Points, t: [u32; 3], zone: f64, segs: &[(u32, u32)]) -> Option<f64> {
    Some(match measured(s, t, zone, segs)? {
        Measured::Angle(a) => a,
        Measured::Unanswered | Measured::Corner(_) => f64::INFINITY,
    })
}

/// `t`'s smallest angle in space and where it is.
fn measured(s: &Points, t: [u32; 3], zone: f64, segs: &[(u32, u32)]) -> Option<Measured> {
    let c = corners(s, t)?;
    if c.pole.iter().any(|&p| p) {
        return Some(Measured::Unanswered);
    }
    let [a, b, d] = c.at;
    let longest = (b - a).length().max((d - b).length()).max((a - d).length());
    if longest <= zone {
        return Some(Measured::Unanswered);
    }
    let mut best = (f64::INFINITY, 0);
    for k in 0..3 {
        let angle = corner_angle(c.at, k);
        if angle < best.0 {
            best = (angle, k);
        }
    }
    let (angle, k) = best;
    let at = |i: usize| t.get(i % 3).copied().unwrap_or(0);
    let side = |x: u32, y: u32| segs.binary_search(&(x.min(y), x.max(y))).is_ok();
    if side(at(k), at(k + 1)) && side(at(k), at(k + 2)) {
        return Some(Measured::Corner(angle));
    }
    Some(Measured::Angle(angle))
}

/// The angle in space at corner `k` of the triangle `p`.
fn corner_angle(p: [Point3; 3], k: usize) -> f64 {
    let at = |i: usize| p.get(i % 3).copied().unwrap_or(Point3::ORIGIN);
    let (o, u, v) = (at(k), at(k + 1), at(k + 2));
    let (x, y) = (u - o, v - o);
    atan2(x.cross(y).length(), x.dot(y))
}

/// Whether the angles at the first corners of `p` and `q` add to more than half a turn by more
/// than [`FLIP_MARGIN`] of it (the pin's `angle(pc, pa, pb) + angle(pd, pb, pa)` test). For two
/// angles of `[0, PI]` the sum is past half a turn by `e` just when the sine of the sum is
/// `-sin e`, and `sin e` is `e` to far below a rounding at the margin: the sine of the sum from
/// the sides' cross and dot products, without the two arctangents.
fn past_half_turn(p: [Point3; 3], q: [Point3; 3]) -> bool {
    let sin_cos = |[o, u, v]: [Point3; 3]| {
        let (x, y) = (u - o, v - o);
        let r = x.length() * y.length();
        (x.cross(y).length() / r, x.dot(y) / r)
    };
    let ((sp, cp), (sq, cq)) = (sin_cos(p), sin_cos(q));
    // The excess `e = a + b - PI` of `[-PI, PI]` has `sin e = -sin(a + b)` and `cos e = -cos(a + b)`.
    let (sin_e, cos_e) = (-(sp * cq + cp * sq), -(cp * cq - sp * sq));
    // An excess past a quarter turn either way (`cos e < 0`) is a sum of two obtuse angles past
    // three quarters of a turn, which flips, or of two acute ones under a quarter, which does
    // not. Within a quarter turn, past the margin. NaN (a corner on one of its sides' ends) is
    // no flip.
    if cos_e < 0.0 {
        cp < 0.0 && cq < 0.0
    } else {
        sin_e > core::f64::consts::PI * FLIP_MARGIN
    }
}

/// The segments of `s` as sorted index pairs, each its smaller index first.
fn sorted_segments(s: &Points) -> Vec<(u32, u32)> {
    let mut segs: Vec<(u32, u32)> = s
        .segments
        .iter()
        .map(|&[i, j]| (i.min(j), i.max(j)))
        .collect();
    segs.sort_unstable();
    segs
}

/// Whether the side `[i, j]` of `s` is a segment of a cusp strip's part narrower than the zone
/// ([`crate::curved::is_unresolved`]): a point on it would stand nearer the strip's other edge
/// than the body tells apart. `false` for an index out of range.
fn unresolved(s: &Points, i: u32, j: u32) -> bool {
    match (s.at.get(i as usize), s.at.get(j as usize)) {
        (Some(&p), Some(&q)) => crate::curved::is_unresolved(s, p, q),
        _ => false,
    }
}

/// Whether the side `[i, j]` of `s` is longer than [`SHORTEST`] zones in space, so a point may
/// cut it.
fn long_enough(s: &Points, i: u32, j: u32, zone: f64) -> Result<bool, CdtError> {
    let at = |k: u32| s.at.get(k as usize).copied().ok_or(CdtError::Lost);
    Ok((at(j)? - at(i)?).length() > SHORTEST * zone)
}

/// The segment `[i, j]` of `s` as the mesh index pair of its edge's points, where it may be
/// cut: both ends on an edge, off a pole, longer than [`SHORTEST`] zones in space, and not in a
/// cusp strip's part narrower than the zone ([`unresolved`]).
pub(crate) fn cuttable(s: &Points, i: u32, j: u32, zone: f64) -> Option<[u32; 2]> {
    if !long_enough(s, i, j, zone).ok()? || unresolved(s, i, j) {
        return None;
    }
    let (i, j) = (i as usize, j as usize);
    if *s.pole.get(i)? || *s.pole.get(j)? {
        return None;
    }
    let (a, b) = ((*s.mesh.get(i)?)?, (*s.mesh.get(j)?)?);
    Some([a.min(b), a.max(b)])
}

/// The centre of the circle through `a b c` and its radius, `None` for a degenerate triangle.
fn circle(a: Point2, b: Point2, c: Point2) -> Option<(Point2, f64)> {
    let (bx, by) = (b.x - a.x, b.y - a.y);
    let (cx, cy) = (c.x - a.x, c.y - a.y);
    let d = 2.0 * (bx * cy - by * cx);
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let ux = (cy * b2 - by * c2) / d;
    let uy = (bx * c2 - cx * b2) / d;
    let r = sqrt(ux * ux + uy * uy);
    (ux.is_finite() && uy.is_finite() && r > 0.0).then(|| (Point2::new(a.x + ux, a.y + uy), r))
}

/// The barycentric weights of the circumcentre in space of the triangle `p`, which carry it
/// to the face's `uv` through the triangle's own affine map (the pin's point at the
/// circumcentre in space, on a surface whose `uv` is not isometric); `None` for a degenerate
/// triangle.
fn circumcentre(p: [Point3; 3]) -> Option<[f64; 3]> {
    let [a, b, c] = p;
    let (x, y, z) = (
        (c - b).length_squared(),
        (a - c).length_squared(),
        (b - a).length_squared(),
    );
    let w = [x * (y + z - x), y * (z + x - y), z * (x + y - z)];
    let sum = w[0] + w[1] + w[2];
    (sum.is_finite() && sum > 0.0).then(|| w.map(|v| v / sum))
}

fn dist2(p: Point2, q: Point2) -> f64 {
    (p.x - q.x) * (p.x - q.x) + (p.y - q.y) * (p.y - q.y)
}

/// Twice the signed area of the triangle `a b c`.
fn orient(a: Point2, b: Point2, c: Point2) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

/// Whether the segment from `g` to `h` meets the segment from `p` to `q` (touching counts).
fn crosses(g: Point2, h: Point2, p: Point2, q: Point2) -> bool {
    let (d1, d2) = (orient(p, q, g), orient(p, q, h));
    let (d3, d4) = (orient(g, h, p), orient(g, h, q));
    let opposite = |x: f64, y: f64| (x <= 0.0 && y >= 0.0) || (x >= 0.0 && y <= 0.0);
    opposite(d1, d2) && opposite(d3, d4) && !(d1 == 0.0 && d2 == 0.0)
}

#[cfg(test)]
mod tests {
    use scx_num::budget::Budget;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::{Plane, Surface};

    use scx_num::vector3d::sqrt;

    use super::{
        FLIP_MARGIN, FLOOR, SCANS, Sides, corner_angle, flip_in_space, past_half_turn, points,
        scans,
    };
    use crate::ShapeLimit;
    use crate::cdt::CdtError;
    use crate::curved::Points;

    /// The chord the rounds here are run at: below every triangle's height, so none is narrow.
    const CHORD: f64 = 1e-3;

    /// Points at `xy`, in space at `z = 0`, and the plane they are on.
    fn flat(xy: &[(f64, f64)]) -> (Points, Surface) {
        let mut s = Points::default();
        for &(x, y) in xy {
            s.push(Point2::new(x, y), Point3::new(x, y, 0.0), None, false);
            s.xy.push(Point2::new(x, y));
        }
        (s, Surface::Plane(Plane::new(Frame::WORLD)))
    }

    /// A sharp triangle `0 1 2` whose circumcentre, `(5, -4)`, lies in its neighbour `0 1 3`,
    /// with `4` across a side of that one. Its longest side is 10.
    const SHARP: [(f64, f64); 5] = [
        (0.0, 0.0),
        (10.0, 0.0),
        (9.0, 1.0),
        (5.0, -12.0),
        (-8.0, -8.0),
    ];
    const TRIS: [[u32; 3]; 3] = [[0, 1, 2], [1, 0, 3], [0, 4, 3]];

    fn added(s: &mut Points, tris: &[[u32; 3]], on: &Surface, scale: (f64, f64)) -> usize {
        let mut added = Vec::new();
        let budget = &mut Budget::unlimited();
        let done = points(
            s,
            tris,
            0.15,
            scale,
            1e-6,
            CHORD,
            on,
            &mut added,
            &mut Vec::new(),
            budget,
        );
        assert_eq!(done, Ok(()));
        added.len()
    }

    /// The sine-of-the-sum test agrees with the pin's sum of arctangents, from both angles
    /// near nothing to both near half a turn, except within a rounding of the margin.
    #[test]
    fn past_half_turn_is_the_pins_sum_of_angles() {
        let corner = |a: f64, r: f64| {
            let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
            [
                Point3::ORIGIN,
                Point3::new(r, 0.0, 0.0),
                Point3::new(c, s, 0.5 * s),
            ]
        };
        let pi = core::f64::consts::PI;
        let n = 97;
        for i in 0..=n {
            for j in 0..=n {
                let (a, b) = (
                    pi * f64::from(i) / f64::from(n),
                    pi * f64::from(j) / f64::from(n),
                );
                let (p, q) = (corner(a, 2.0), corner(b, 0.5));
                let sum = corner_angle(p, 0) + corner_angle(q, 0);
                let pin = sum > pi * (1.0 + FLIP_MARGIN);
                if (sum - pi).abs() > 1e-9 && sum.is_finite() {
                    assert_eq!(past_half_turn(p, q), pin, "{a} {b}");
                }
            }
        }
    }

    /// A square in `uv` that is a flat rhombus in space, cut along its long diagonal: the corners
    /// facing that side see it at 254 degrees together, so it is flipped to the short one (the
    /// pin's `Mesh::flip`), unless it is a boundary segment.
    #[test]
    fn a_side_not_delaunay_in_space_is_flipped_unless_kept() {
        for kept in [false, true] {
            let (mut s, _) = flat(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
            s.at = vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, -1.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
            ];
            if kept {
                s.segments.push([0, 2]);
            }
            let mut tris = [[0, 1, 2], [0, 2, 3]];
            assert_eq!(flip_in_space(&s, &mut tris), Some(()));
            let want = if kept {
                [[0, 1, 2], [0, 2, 3]]
            } else {
                [[2, 3, 1], [3, 0, 1]]
            };
            assert_eq!(tris, want, "{kept}");
        }
    }

    /// A corner of the triangle a point lands in, and one across a side of it, crowd the point
    /// from a quarter of the sharp triangle's longest side in, in space (the pin's `CROWDED`).
    #[test]
    fn a_corner_crowds_a_point_within_a_quarter_of_the_longest_side() {
        for corner in [3, 4] {
            for (away, add) in [(2.5 * (1.0 - 1e-9), 0), (2.5 * (1.0 + 1e-9), 1)] {
                let (mut s, on) = flat(&SHARP);
                if let Some(p) = s.at.get_mut(corner) {
                    *p = Point3::new(5.0 + away, -4.0, 0.0);
                }
                assert_eq!(
                    added(&mut s, &TRIS, &on, (1.0, 1.0)),
                    add,
                    "{corner} {away}"
                );
            }
        }
    }

    /// A sharp triangle of area 5 gets its point while the floor, `(1e-3 chord)^2`, is under
    /// that, and none (named Floor) from where it reaches it (the pin's `floor`, #15446).
    #[test]
    fn a_triangle_within_the_floor_gets_no_point() {
        let at = sqrt(5.0) / FLOOR;
        for (chord, add) in [(at * (1.0 - 1e-9), 1), (at * (1.0 + 1e-9), 0)] {
            let (mut s, on) = flat(&SHARP);
            let mut added = Vec::new();
            let done = points(
                &mut s,
                &TRIS,
                0.15,
                (1.0, 1.0),
                1e-6,
                chord,
                &on,
                &mut added,
                &mut Vec::new(),
                &mut Budget::unlimited(),
            );
            assert_eq!(done, Ok(()));
            assert_eq!(added.len(), add, "{chord}");
            assert!(s.splits.is_empty(), "{chord}");
            assert_eq!(s.limits.contains(&ShapeLimit::Floor), add == 0, "{chord}");
        }
    }

    /// A sharp triangle's circumcentre in the diametral circle of its side `0 1`: as a crease's
    /// side that side is halved in the face, as an edge's segment it is asked of the edges, and
    /// no point is placed either way.
    #[test]
    fn a_crease_side_a_point_would_cut_is_halved_in_the_face() {
        for crease in [true, false] {
            let (mut s, on) = flat(&SHARP);
            s.segments.push([0, 1]);
            if crease {
                s.creases.push([1, 0]);
            } else {
                s.mesh[0] = Some(7);
                s.mesh[1] = Some(3);
            }
            let (mut added, mut halve) = (Vec::new(), Vec::new());
            let budget = &mut Budget::unlimited();
            let done = points(
                &mut s,
                &TRIS,
                0.15,
                (1.0, 1.0),
                1e-6,
                CHORD,
                &on,
                &mut added,
                &mut halve,
                budget,
            );
            assert_eq!(done, Ok(()));
            assert!(added.is_empty(), "{crease}");
            let asked: Vec<_> = s.splits.iter().map(|x| x.ends).collect();
            if crease {
                assert_eq!((halve, asked), (vec![[0, 1]], vec![]));
            } else {
                assert_eq!((halve, asked), (vec![], vec![[3, 7]]));
            }
        }
    }

    /// Two points of one round far apart in the scaled `uv` and near in space: the second waits.
    #[test]
    fn a_point_crowded_by_one_of_its_round_waits() {
        let two: Vec<_> = SHARP
            .into_iter()
            .chain(SHARP.map(|(x, y)| (x, y + 100.0)))
            .collect();
        let tris: Vec<_> = TRIS
            .into_iter()
            .chain(TRIS.map(|t| t.map(|i| i + 5)))
            .collect();
        for (scale, add) in [((1.0, 1.0), 2), ((1.0, 1000.0), 1)] {
            let (mut s, on) = flat(&two);
            assert_eq!(added(&mut s, &tris, &on, scale), add, "{scale:?}");
        }
    }

    /// The walk goes through every triangle between, and stops in the last one on the way out.
    #[test]
    fn the_walk_lands_where_the_point_is() {
        let xy: Vec<_> = (0..10)
            .map(|i| (f64::from(i / 2), f64::from(i % 2)))
            .collect();
        let tris: Vec<[u32; 3]> = (0..8)
            .map(|i| {
                if i % 2 == 0 {
                    [i, i + 2, i + 1]
                } else {
                    [i, i + 1, i + 2]
                }
            })
            .collect();
        let (s, _) = flat(&xy);
        let sides = Sides::of(&tris);
        let from = Point2::new(0.3, 0.3);
        for (to, want) in [
            ((0.2, 0.4), 0),
            ((2.2, 0.5), 4),
            ((3.9, 0.6), 7),
            ((9.0, 0.6), 7),
        ] {
            let budget = &mut Budget::unlimited();
            let to = Point2::new(to.0, to.1);
            let first = tris.first().copied().unwrap_or_default();
            let t = sides.landed(&s, &tris, first, from, to, budget);
            let sorted = |mut t: [u32; 3]| {
                t.sort_unstable();
                t
            };
            let want_t = tris.get(want).copied().unwrap_or_default();
            assert_eq!(t.map(sorted), Ok(sorted(want_t)), "{to:?}");
            assert_eq!(budget.used(), want as u64 + 1);
        }
    }

    /// Two flat triangles far from each other, each with a corner sharper than 0.2 rad, and `n`
    /// boundary segments far from both.
    fn two_slivers(n: usize) -> (Points, [[u32; 3]; 2]) {
        let mut s = Points::default();
        for x in [0.0, 100.0] {
            for (dx, y) in [(0.0, 0.0), (1.0, 0.0), (0.5, 0.05)] {
                s.xy.push(Point2::new(x + dx, y));
            }
        }
        for x in [0.0, 1.0] {
            s.xy.push(Point2::new(x, 1.0e4));
        }
        s.at.extend(s.xy.iter().map(|p| Point3::new(p.x, p.y, 0.0)));
        s.uv.extend_from_slice(&s.xy);
        s.mesh.resize(s.xy.len(), None);
        s.pole.resize(s.xy.len(), false);
        s.segments.resize(n, [6, 7]);
        (s, [[0, 1, 2], [3, 4, 5]])
    }

    #[test]
    fn a_unit_is_charged_for_every_sixty_four_begun() {
        let n = SCANS as usize;
        let got = [0, 1, n, n + 1, 2 * n, 2 * n + 1].map(scans);
        assert_eq!(got, [0, 1, 1, 2, 2, 3]);
    }

    /// Each of the two circumcentres is held against all 130 segments (3 units) and walked to
    /// from its triangle (1 unit, as it lands outside the two), the second held against the
    /// first too (1 unit): 9 units are enough and 8 are not.
    #[test]
    fn a_round_charges_what_its_circumcentres_are_held_against() {
        let run = |units: u64| {
            let (mut s, tris) = two_slivers(130);
            let mut added = Vec::new();
            let done = points(
                &mut s,
                &tris,
                0.2,
                (1.0, 1.0),
                1e-6,
                CHORD,
                &Surface::Plane(Plane::new(Frame::WORLD)),
                &mut added,
                &mut Vec::new(),
                &mut Budget::new(units),
            );
            (done, added.len())
        };
        assert_eq!(run(9), (Ok(()), 2));
        assert!(matches!(run(8), (Err(CdtError::Exhausted(_)), 1)));
    }
}
