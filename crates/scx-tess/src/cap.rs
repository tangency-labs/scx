// Written for solidcorex. Apache-2.0.
//! Pole caps of a shaped face (the pin's `pole_caps`, `cap_ring` and `cap_fan`, `PT5e`).
//!
//! Where a face's boundary runs along a pole (its parameters collapse there: a sphere's or a
//! cone's apex, a horn torus's pole, a NURBS net's collapsed side), a triangulation in `uv`
//! meets the pole along a line that is one point in space, and its triangles crowd and fold
//! toward it. Under a smallest angle ([`crate::TessSpec::with_min_angle`]) each pole's cap is
//! fanned from the pole instead: a ring of points on the line in `uv` from the boundary point
//! before the pole to the one after it, spaced evenly by its turn round the pole in space so
//! every fan triangle keeps the angle at the pole, and the rest of the face is bounded by the
//! ring in place of the pole. The fans are kept as they are, never refined; shaping may halve a
//! ring side ([`crate::shape`]). A curved face held to the chord alone in such a mesh
//! ([`crate::CurvedFaces::Chord`]) is capped too, from a quarter turn a side
//! ([`crate::TessSpec::pole_angle`]).
//!
//! A ring through boundary points farther from the pole than its chords can keep the chord
//! ([`ring_reach`]) is not made: the sides into the pole are asked to be cut on their edges at
//! [`RING_ROOM`] of that reach, as shaping asks its cuts, and the face is meshed as without a
//! cap until the cut is made. So is a ring that would not lie inside the face
//! ([`ring_off_boundary`]), its sides asked to be cut at their middles. A cap whose fan cannot
//! be laid in `uv`, or any of whose triangles fails the face's own bound (which the pin does
//! not ask: scx's chord bound is proved on every triangle), is not made either, and asks the
//! same cuts as a ring off the boundary. A face with no cap made is meshed as it was before
//! this port (its pole triangles not shaped), so nothing is refused that was not.

use scx_num::fmath::{atan2, cos};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::curved::{Corners, Points, Split};

/// How much wider than the spec's angle a fan's angle at the pole is planned (the pin's
/// `RING_MARGIN`): on a curved surface the ring leans away from the pole, so its angle in
/// space is a little less ([`cap_ring`] checks it in space).
const RING_MARGIN: f64 = 0.02;

/// How near the farthest a ring may lie ([`ring_reach`]) a boundary point is asked to be put
/// (the pin's `RING_ROOM`).
const RING_ROOM: f64 = 0.9;

/// The most segments of one ring (the pin's `MAX_EDGE_NODES`).
const MOST_SEGMENTS: usize = 20_000;

/// Samples of a ring line for its turn round the pole (the pin's `ring_turn`).
const TURN_SAMPLES: usize = 64;

/// Samples of a ring line from which each ring point is placed by its share of the turn, and
/// the bisections between two of them (the pin's `cap_ring`).
const PLACE_SAMPLES: usize = 256;
const BISECTIONS: usize = 48;

/// Rounds of dividing a ring more finely where a chord still sags past the chord (the pin's
/// `MAX_FINER`).
const MAX_FINER: usize = 16;

/// A run of boundary points of one loop at a pole: the pole's copies along its line (and the
/// ends of edges meeting there), with the boundary points before and after it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Cap {
    /// The run's points, in loop order.
    pub(crate) copies: Vec<u32>,
    pub(crate) before: u32,
    pub(crate) after: u32,
}

/// The pole runs of the loops of `s`, each with the points either side (the pin's
/// `pole_caps`). A loop all at a pole, or with fewer than two points off it, has no cap: it is
/// meshed as before (the pin refuses the one and meshes the other by its boundary points).
pub(crate) fn caps_of(s: &Points) -> Vec<Cap> {
    let mut caps = Vec::new();
    for ring in s.loops() {
        let n = ring.len();
        if n == 0 {
            continue;
        }
        let at = |k: usize| ring.get(k % n).copied().unwrap_or(u32::MAX);
        let pole = |k: usize| s.pole.get(at(k) as usize).copied().unwrap_or(false);
        if (0..n).all(pole) {
            continue;
        }
        for k in 0..n {
            // A run starts at a pole point whose predecessor is not one.
            if !pole(k) || pole(k + n - 1) {
                continue;
            }
            let mut copies = vec![at(k)];
            while copies.len() < n && pole(k + copies.len()) {
                copies.push(at(k + copies.len()));
            }
            if copies.len() + 2 > n {
                continue;
            }
            caps.push(Cap {
                before: at(k + n - 1),
                after: at(k + copies.len()),
                copies,
            });
        }
    }
    caps
}

/// The angle between `a` and `b` (zero where either is zero).
fn turn(a: Vec3, b: Vec3) -> f64 {
    if a.length_squared() > 0.0 && b.length_squared() > 0.0 {
        atan2(a.cross(b).length(), a.dot(b))
    } else {
        0.0
    }
}

/// The surface's point on the line in `uv` from `a` to `b` at `t`.
fn on_line(surface: &Surface, a: Point2, b: Point2, t: f64) -> (Point2, Point3) {
    let q = Point2::new(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
    (q, surface.point(q))
}

/// How far the line in `uv` from `a` to `b` turns round `pole` in space, sampled (the pin's
/// `ring_turn`).
fn ring_turn(surface: &Surface, a: Point2, b: Point2, pole: Point3) -> f64 {
    let mut total = 0.0;
    let mut last = surface.point(a);
    for i in 1..=TURN_SAMPLES {
        let (_, p) = on_line(surface, a, b, i as f64 / TURN_SAMPLES as f64);
        total += turn(last - pole, p - pole);
        last = p;
    }
    total
}

/// The segments of a ring turning `turn` round its pole (the pin's `ring_segments`): as many as
/// keep the fan's angle at the pole at least `min` (with [`RING_MARGIN`]), and at least one a
/// quarter turn. A full turn at 25 degrees: 14.
fn ring_segments(turn: f64, min: f64) -> usize {
    let most = (turn / (min * (1.0 + RING_MARGIN))).floor();
    let least = (turn / core::f64::consts::FRAC_PI_2).ceil();
    most.max(least).clamp(1.0, MOST_SEGMENTS as f64) as usize
}

/// The farthest from its pole a ring of `n` segments turning `turn` may lie (the pin's
/// `ring_reach`): each chord turns `turn / n` and sags `r (1 - cos(turn / 2n))` from a circle
/// of radius `r`, which keeps `chord` no farther than `chord / (1 - cos(turn / 2n))`; nor
/// farther than the side asked `side`.
fn ring_reach(chord: f64, side: f64, turn: f64, n: usize) -> f64 {
    let half = 0.5 * turn / n.max(1) as f64;
    (chord / (1.0 - cos(half))).min(side)
}

/// The cuts that bring the boundary points either side of `cap`'s pole within `reach` of it (the
/// pin's `ring_too_far`): each side into or out of the run, longer than `reach`, cut at
/// [`RING_ROOM`] of it from the pole.
fn ring_too_far(s: &Points, cap: &Cap, reach: f64) -> Option<Vec<Split>> {
    let (&c0, &cm) = (cap.copies.first()?, cap.copies.last()?);
    let at = |i: u32| s.at.get(i as usize).copied();
    let mesh = |i: u32| s.mesh.get(i as usize).copied().flatten();
    let mut out = Vec::new();
    let room = RING_ROOM * reach;
    let (db, da) = (
        (at(c0)? - at(cap.before)?).length(),
        (at(cm)? - at(cap.after)?).length(),
    );
    if db > reach {
        out.push(Split {
            ends: [mesh(cap.before)?, mesh(c0)?],
            at: 1.0 - room / db,
        });
    }
    if da > reach {
        out.push(Split {
            ends: [mesh(cm)?, mesh(cap.after)?],
            at: room / da,
        });
    }
    Some(out)
}

/// The cuts at their middles of the two sides into and out of `cap`'s run, which bring its ring
/// nearer the pole.
fn halving(s: &Points, cap: &Cap) -> Option<Vec<Split>> {
    let (&c0, &cm) = (cap.copies.first()?, cap.copies.last()?);
    let mesh = |i: u32| s.mesh.get(i as usize).copied().flatten();
    Some(vec![
        Split {
            ends: [mesh(cap.before)?, mesh(c0)?],
            at: 0.5,
        },
        Split {
            ends: [mesh(cm)?, mesh(cap.after)?],
            at: 0.5,
        },
    ])
}

/// Whether the ring of `cap` (straight in `uv` from the point before the pole to the one after)
/// would not lie inside the face (the pin's `ring_off_boundary`): a point of any loop across
/// the ring's span on the ring or on the pole's side of it, a side of a loop crossing the ring
/// inside its span, or a point of the run itself on the other side. The pole's side is that of
/// the run's point farthest from the ring line. False where the ring lies inside, and where the
/// pole's side is not known (the run on the ring line, or a coordinate not finite).
fn ring_off_boundary(s: &Points, cap: &Cap) -> bool {
    let uv = |i: usize| s.uv.get(i).copied();
    let (Some(a), Some(b)) = (uv(cap.before as usize), uv(cap.after as usize)) else {
        return false;
    };
    let ab = b - a;
    let across = |q: Point2| ab.x * (q.y - a.y) - ab.y * (q.x - a.x);
    let along = |q: Point2| ab.x * (q.x - a.x) + ab.y * (q.y - a.y);
    let run: Vec<f64> = cap
        .copies
        .iter()
        .filter_map(|&k| uv(k as usize).map(across))
        .collect();
    let pole_side = run.iter().copied().fold(
        0.0,
        |best: f64, x| if x.abs() > best.abs() { x } else { best },
    );
    let span = along(b);
    if !(pole_side.is_finite() && pole_side != 0.0 && span.is_finite() && span > 0.0)
        || run.iter().any(|x| !x.is_finite())
    {
        return false;
    }
    if run.iter().any(|&x| x * pole_side < 0.0) {
        return true;
    }
    let ours = |k: usize| {
        k == cap.before as usize || k == cap.after as usize || cap.copies.contains(&(k as u32))
    };
    let inside = |t: f64| t > 0.0 && t < span;
    let near = s.loops().flatten().chain(&s.point_loops).any(|&k| {
        let k = k as usize;
        !ours(k) && uv(k).is_some_and(|q| inside(along(q)) && across(q) * pole_side >= 0.0)
    });
    if near {
        return true;
    }
    // A side of a loop that crosses the ring inside its span though both its ends lie past
    // the ring's ends or across it. Sides with an end on the cap are its own.
    s.loops().any(|ring| {
        let n = ring.len();
        (0..n).any(|k| {
            let (Some(&i), Some(&j)) = (ring.get(k), ring.get((k + 1) % n)) else {
                return false;
            };
            let (i, j) = (i as usize, j as usize);
            let (Some(p), Some(q)) = (uv(i), uv(j)) else {
                return false;
            };
            let (x, y) = (across(p), across(q));
            if ours(i) || ours(j) || x * y >= 0.0 || (x * y).is_nan() {
                return false;
            }
            let f = x / (x - y);
            inside(along(Point2::new(
                p.x + (q.x - p.x) * f,
                p.y + (q.y - p.y) * f,
            )))
        })
    })
}

/// Whether `q` lies inside the polygon `poly` in `uv` or on its boundary.
fn in_or_on(poly: &[Point2], q: Point2) -> bool {
    let mut inside = false;
    for (k, &a) in poly.iter().enumerate() {
        let Some(&b) = poly.get((k + 1) % poly.len()) else {
            return false;
        };
        let cross = (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x);
        let within = (q.x - a.x) * (q.x - b.x) <= 0.0 && (q.y - a.y) * (q.y - b.y) <= 0.0;
        if cross == 0.0 && within {
            return true;
        }
        if (a.y > q.y) != (b.y > q.y) && q.x < a.x + (q.y - a.y) * (b.x - a.x) / (b.y - a.y) {
            inside = !inside;
        }
    }
    inside
}

/// The distance from `p` to the segment from `a` to `b`.
pub(crate) fn to_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    p.distance(scx_num::line::nearest_on_segment(p, a, b).0)
}

/// The inner points of a ring, `uv` and place (the pin's `cap_ring`): the line in `uv` from
/// `a` to `b` round `pole`, divided evenly by its turn round the pole in space (`turn` in all)
/// into [`ring_segments`] for the angle `min`, then fewer while two neighbours fall short of it
/// in space (down to one a quarter turn), so the fan keeps the angle; then more finely while a
/// chord sags past `chord` (the planner could not bring the ring nearer the pole).
fn cap_ring(
    surface: &Surface,
    a: Point2,
    b: Point2,
    pole: Point3,
    turn_all: f64,
    chord: f64,
    min: f64,
) -> Vec<(Point2, Point3)> {
    // The turn from the ring's start, sampled along it.
    let mut table: Vec<(f64, Point3, f64)> = Vec::with_capacity(PLACE_SAMPLES + 1);
    let mut so_far = 0.0;
    for i in 0..=PLACE_SAMPLES {
        let t = i as f64 / PLACE_SAMPLES as f64;
        let (_, p) = on_line(surface, a, b, t);
        if let Some(&(_, last, _)) = table.last() {
            so_far += turn(last - pole, p - pole);
        }
        table.push((t, p, so_far));
    }
    let whole = so_far;
    let place = |share: f64| -> f64 {
        let goal = whole * share;
        let Some(k) = table
            .windows(2)
            .position(|w| w.get(1).is_some_and(|x| x.2 >= goal))
        else {
            return 1.0;
        };
        let (Some(&(t0, p0, c0)), Some(&(t1, _, _))) = (table.get(k), table.get(k + 1)) else {
            return 1.0;
        };
        let (mut lo, mut hi) = (t0, t1);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (lo + hi);
            if c0 + turn(p0 - pole, on_line(surface, a, b, mid).1 - pole) < goal {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let nodes = |n: usize| -> Vec<(f64, Point2, Point3)> {
        (0..=n)
            .map(|i| {
                let t = if i == 0 {
                    0.0
                } else if i == n {
                    1.0
                } else {
                    place(i as f64 / n as f64)
                };
                let (q, p) = on_line(surface, a, b, t);
                (t, q, p)
            })
            .collect()
    };
    let least = ring_segments(turn_all, core::f64::consts::FRAC_PI_2);
    let mut n = ring_segments(turn_all, min);
    let mut ring = nodes(n);
    while n > least
        && ring
            .windows(2)
            .any(|w| matches!(w, [x, y] if turn(x.2 - pole, y.2 - pole) < min))
    {
        n -= 1;
        ring = nodes(n);
    }
    for _ in 0..MAX_FINER {
        let sags = ring.windows(2).any(|w| {
            let [x, y] = w else { return false };
            [0.25, 0.5, 0.75].iter().any(|f| {
                let p = on_line(surface, a, b, x.0 + f * (y.0 - x.0)).1;
                to_segment(p, x.2, y.2) > chord
            })
        });
        if !sags || n >= MOST_SEGMENTS {
            break;
        }
        n = (n + n.div_ceil(4)).min(MOST_SEGMENTS);
        ring = nodes(n);
    }
    let inner = n.saturating_sub(1);
    ring.into_iter()
        .skip(1)
        .take(inner)
        .map(|(_, q, p)| (q, p))
        .collect()
}

/// The fan of a pole's cap (the pin's `cap_fan`): the triangles from the run `copies` to the
/// ring `ring` (from the point before the pole to the one after), each a point index whose `uv`
/// `uv(i)` gives, counter-clockwise in `uv`. Each ring segment is fanned from the run's point
/// nearest it along the ring's line in `uv` (the later of two as near), so a triangle's `uv` is
/// its own slice of the cap, which the face's bound and normals are read on; between two
/// segments fanned from different points, the run's points between are fanned to the ring point
/// the segments share (a triangle with no area in space where they are one pole). The pin fans
/// the run's points by even shares of the ring instead: it reads its fans in space alone. `None`
/// where a triangle other than a step between two copies of one point (`one` of the two) has no
/// area in `uv` or turns against the cap's polygon (the fan would overlap itself). A step between
/// two copies of one point has no area in space and is left out of the face's triangles (the
/// pin's #33995): which way it turns in `uv` is not asked, the two copies a step apart along the
/// collapsed direction and free to lie against the ring's side.
pub(crate) fn cap_fan(
    copies: &[u32],
    ring: &[u32],
    uv: impl Fn(u32) -> Option<Point2>,
    one: impl Fn(u32, u32) -> bool,
) -> Option<Vec<[u32; 3]>> {
    let (a, b) = (uv(*ring.first()?)?, uv(*ring.last()?)?);
    let d = b - a;
    let d2 = d.x * d.x + d.y * d.y;
    let along = |q: Point2| ((q.x - a.x) * d.x + (q.y - a.y) * d.y) / d2;
    let run: Vec<f64> = copies
        .iter()
        .map(|&c| uv(c).map(along))
        .collect::<Option<_>>()?;
    let mut tris: Vec<[u32; 3]> = Vec::new();
    let mut from = 0;
    for (k, w) in ring.windows(2).enumerate() {
        let [p, q] = *w else { return None };
        let mid = 0.5 * (along(uv(p)?) + along(uv(q)?));
        let mut best = from;
        for (j, &x) in run.iter().enumerate().skip(from) {
            if (x - mid).abs() <= (run.get(best)? - mid).abs() {
                best = j;
            }
        }
        // The run's points from the last segment's on, to this segment's start.
        for l in from..best {
            tris.push([*copies.get(l + 1)?, *copies.get(l)?, *ring.get(k)?]);
        }
        tris.push([*copies.get(best)?, p, q]);
        from = best;
    }
    for l in from..copies.len().saturating_sub(1) {
        tris.push([*copies.get(l + 1)?, *copies.get(l)?, *ring.last()?]);
    }
    // Every triangle runs the way the cap's polygon does (the ring, then the run back); the
    // polygon is simple, so triangles that all turn its way and share their sides as a fan
    // does cover it once.
    let polygon: Vec<u32> = ring
        .iter()
        .copied()
        .chain(copies.iter().rev().copied())
        .collect();
    let mut whole = 0.0;
    for (k, &i) in polygon.iter().enumerate() {
        let (p, q) = (uv(i)?, uv(*polygon.get((k + 1) % polygon.len())?)?);
        whole += p.x * q.y - q.x * p.y;
    }
    if whole.is_nan() || whole == 0.0 {
        return None;
    }
    tris.into_iter()
        .map(|[a, b, c]| {
            let (qa, qb, qc) = (uv(a)?, uv(b)?, uv(c)?);
            let area = (qb.x - qa.x) * (qc.y - qa.y) - (qb.y - qa.y) * (qc.x - qa.x);
            // a step between two copies of one point: no area in space, its turn not asked
            let step = one(a, b) || one(b, c) || one(c, a);
            if !step && ((area * whole).is_nan() || area * whole <= 0.0) {
                return None;
            }
            Some(if area > 0.0 { [a, b, c] } else { [a, c, b] })
        })
        .collect()
}

/// Fans the pole caps of the face gathered in `s` on `surface`, at the angle `min`
/// ([`Points::fan`]) and the face's edges' `chord`, where each cap's every triangle `holds` (the face's own
/// bound): its ring points added, its ring in place of the run in the face's segments, its
/// triangles in `s`'s fans, and the inner points it covers taken out. Where a cap cannot be
/// made yet, the cuts that would let it be are asked in `s.splits`. Whether every cap was made;
/// `None` for an index out of range.
pub(crate) fn fan_poles(
    s: &mut Points,
    surface: &Surface,
    min: f64,
    chord: f64,
    holds: &dyn Fn(&Corners) -> bool,
) -> Option<bool> {
    let caps = caps_of(s);
    // Every run's copies, and each run's pole: a rim through the pole beside a seam runs over it
    // twice, two runs at one mesh vertex (#2730).
    let mut copies: Vec<u32> = caps.iter().flat_map(|c| c.copies.iter().copied()).collect();
    copies.sort_unstable();
    let vertex = |s: &Points, c: &Cap| {
        let first = *c.copies.first()? as usize;
        s.mesh.get(first).copied().flatten()
    };
    let poles: Vec<Option<u32>> = caps.iter().map(|c| vertex(s, c)).collect();
    let mut made = true;
    for cap in caps {
        let (a, b) = (
            *s.uv.get(cap.before as usize)?,
            *s.uv.get(cap.after as usize)?,
        );
        let pole = *s.at.get(*cap.copies.first()? as usize)?;
        let turned = ring_turn(surface, a, b, pole);
        let reach = ring_reach(chord, f64::INFINITY, turned, ring_segments(turned, min));
        let far = ring_too_far(s, &cap, reach)?;
        if !far.is_empty() {
            s.splits.extend(far);
            made = false;
            continue;
        }
        if ring_off_boundary(s, &cap) {
            s.splits.extend(halving(s, &cap)?);
            made = false;
            continue;
        }
        let ringed = cap_ring(surface, a, b, pole, turned, chord, min);
        // What the cap covers: its copies, the points a crease laid on its pole's line
        // ([`crate::grid`]), and the inner points inside its polygon (the ring a straight line
        // in `uv`, so the polygon of the ring as planned). Another run's copies are that
        // run's. A crease's point is this run's where the pole has no other; where it has, the
        // one whose polygon holds it. The polygon alone doesn't tell: a point laid between two
        // copies can lie a rounding outside it.
        let polygon: Vec<Point2> = [cap.before, cap.after]
            .iter()
            .chain(cap.copies.iter().rev())
            .map(|&i| s.uv.get(i as usize).copied())
            .collect::<Option<_>>()?;
        let pole_mesh = vertex(s, &cap);
        let alone = poles.iter().filter(|&&p| p == pole_mesh).count() == 1;
        let covered: Vec<bool> = (0..s.uv.len())
            .map(|k| {
                let mesh = s.mesh.get(k).copied().flatten();
                let on_pole =
                    s.pole.get(k).copied().unwrap_or(false) && mesh.is_some() && mesh == pole_mesh;
                if copies.binary_search(&(k as u32)).is_ok() {
                    return cap.copies.contains(&(k as u32));
                }
                (on_pole && alone)
                    || ((mesh.is_none() || on_pole)
                        && s.uv.get(k).is_some_and(|&q| in_or_on(&polygon, q)))
            })
            .collect();
        let under = |i: u32| covered.get(i as usize).copied().unwrap_or(false);
        // A crease (or display guide) into the cap is cut where it crosses the ring: the ring
        // takes a point there, so the line stays the triangles' sides up to the fan (the pin
        // has no crease lines; its fan covers the cap alone). Each such side's crossing, by
        // its place along the ring.
        let ab = b - a;
        let span = ab.x * ab.x + ab.y * ab.y;
        let run = |i: u32| i == cap.before || under(i);
        let out = |i: u32| i == cap.after || under(i);
        let mut crossed: Vec<([u32; 2], f64, Point2)> = Vec::new();
        let mut placeable = true;
        for &[p, q] in &s.segments {
            if under(p) == under(q)
                || (run(p) && out(q))
                || crossed.iter().any(|c| c.0 == [p, q] || c.0 == [q, p])
            {
                continue;
            }
            let (Some(&qp), Some(&qq)) = (s.uv.get(p as usize), s.uv.get(q as usize)) else {
                return None;
            };
            let across = |r: Point2| ab.x * (r.y - a.y) - ab.y * (r.x - a.x);
            let (x, y) = (across(qp), across(qq));
            let f = if x == y {
                0.5
            } else {
                (x / (x - y)).clamp(0.0, 1.0)
            };
            let m = Point2::new(qp.x + (qq.x - qp.x) * f, qp.y + (qq.y - qp.y) * f);
            let t = (ab.x * (m.x - a.x) + ab.y * (m.y - a.y)) / span;
            placeable &= t > 0.0 && t < 1.0;
            crossed.push(([p, q], t, m));
        }
        // A side leaving the cap across the run (it would cross the ring off its span) is
        // the ring off the face: its sides are halved, as for a ring off the boundary.
        if !placeable {
            s.splits.extend(halving(s, &cap)?);
            made = false;
            continue;
        }
        // The ring's inner points by their place along it, the crossings among them.
        let along = |q: Point2| (ab.x * (q.x - a.x) + ab.y * (q.y - a.y)) / span;
        let mut placed: Vec<(f64, Point2, Point3, Option<usize>)> = ringed
            .iter()
            .map(|&(q, p)| (along(q), q, p, None))
            .chain(
                crossed
                    .iter()
                    .enumerate()
                    .map(|(k, c)| (c.1, c.2, surface.point(c.2), Some(k))),
            )
            .collect();
        placed.sort_by(|x, y| x.0.total_cmp(&y.0));
        let inner: Vec<(Point2, Point3)> = placed.iter().map(|x| (x.1, x.2)).collect();
        let first = u32::try_from(s.uv.len()).ok()?;
        // Each crossing's ring point.
        let mut cut_at = vec![0u32; crossed.len()];
        for (k, x) in placed.iter().enumerate() {
            if let Some(c) = x.3
                && let Some(slot) = cut_at.get_mut(c)
            {
                *slot = first + k as u32;
            }
        }
        let ids: Vec<u32> = core::iter::once(cap.before)
            .chain((0..inner.len()).map(|k| first + k as u32))
            .chain(core::iter::once(cap.after))
            .collect();
        let uv = |i: u32| {
            let k = i as usize;
            s.uv.get(k)
                .copied()
                .or_else(|| inner.get(k.checked_sub(first as usize)?).map(|r| r.0))
        };
        let at = |i: u32| {
            let k = i as usize;
            s.at.get(k)
                .copied()
                .or_else(|| inner.get(k.checked_sub(first as usize)?).map(|r| r.1))
        };
        let pole_at = |i: u32| s.pole.get(i as usize).copied().unwrap_or(false);
        // The fan's triangles from one pole point to another are the pole itself, none.
        let mesh = |i: u32| s.mesh.get(i as usize).copied().flatten();
        let pair =
            |i: u32, j: u32| pole_at(i) && pole_at(j) && mesh(i).is_some() && mesh(i) == mesh(j);
        let fan = cap_fan(&cap.copies, &ids, uv, pair)
            .map(|fan| {
                fan.into_iter()
                    .filter(|&[a, b, c]| !(pair(a, b) || pair(b, c) || pair(c, a)))
                    .collect::<Vec<_>>()
            })
            .filter(|fan| {
                fan.iter().all(|&[p, q, r]| {
                    let c = (|| {
                        Some(Corners {
                            uv: [uv(p)?, uv(q)?, uv(r)?],
                            at: [at(p)?, at(q)?, at(r)?],
                            pole: [pole_at(p), pole_at(q), pole_at(r)],
                            rim: [false; 3],
                            on: None,
                        })
                    })();
                    c.as_ref().is_some_and(holds)
                })
            });
        let Some(fan) = fan else {
            s.splits.extend(halving(s, &cap)?);
            made = false;
            continue;
        };
        for (q, p) in inner {
            s.push(q, p, None, false);
        }
        // The run's segments leave the loop (with the pole's line's points a crease laid),
        // and the ring's take their place; a side across the ring keeps its part outside, to
        // the ring's point, and a side inside the cap goes.
        s.segments.retain(|&[x, y]| !(run(x) && out(y)));
        let cut = |[p, q]: [u32; 2]| -> Option<[u32; 2]> {
            match (under(p), under(q)) {
                (false, false) => Some([p, q]),
                (true, true) => None,
                _ => {
                    let k = crossed
                        .iter()
                        .position(|c| c.0 == [p, q] || c.0 == [q, p])?;
                    let m = *cut_at.get(k)?;
                    Some(if under(p) { [m, q] } else { [p, m] })
                }
            }
        };
        s.segments = s.segments.iter().filter_map(|&g| cut(g)).collect();
        s.creases = s.creases.iter().filter_map(|&g| cut(g)).collect();
        if !crossed.is_empty() || s.guides.iter().flatten().any(|&i| under(i)) {
            let mut chains: Vec<Vec<u32>> = Vec::new();
            for chain in &s.guides {
                let mut part: Vec<u32> = Vec::new();
                for w in chain.windows(2) {
                    let [p, q] = *w else { continue };
                    if let Some([x, y]) = cut([p, q]) {
                        if part.last() != Some(&x) {
                            if part.len() > 1 {
                                chains.push(core::mem::take(&mut part));
                            }
                            part = vec![x];
                        }
                        part.push(y);
                    } else {
                        if part.len() > 1 {
                            chains.push(core::mem::take(&mut part));
                        }
                        part.clear();
                    }
                }
                if part.len() > 1 {
                    chains.push(part);
                }
            }
            s.guides = chains;
        }
        for w in ids.windows(2) {
            if let [p, q] = *w {
                s.segments.push([p, q]);
                s.ring.push(([p, q], 0));
            }
        }
        s.fans.extend(fan);
        // Inner points the cap covers (a lattice's, a crease's) would be the triangulation's,
        // not the fan's; nothing names them now.
        let gone: Vec<bool> = (0..s.uv.len())
            .map(|k| {
                k < first as usize
                    && s.mesh.get(k).is_some_and(Option::is_none)
                    && under(k as u32)
                    && !s.fans.iter().flatten().any(|&i| i as usize == k)
            })
            .collect();
        if gone.contains(&true) {
            s.drop(&gone)?;
        }
    }
    Some(made)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// The `uv` and places of a cap case (the pin's `cap_case`): ring points 0..=5 along
    /// `v = 0` from `(0, 0)` to `(1, 0)`, and the run's points from 10 on, at `run` (their
    /// places the same, at `z = 0`).
    fn cap_case(run: &[[f64; 2]]) -> Vec<Point2> {
        let mut uv = vec![Point2::new(f64::NAN, f64::NAN); 10 + run.len()];
        for (k, q) in uv.iter_mut().enumerate().take(6) {
            *q = Point2::new(k as f64 / 5.0, 0.0);
        }
        for (k, q) in run.iter().enumerate() {
            uv[10 + k] = Point2::new(q[0], q[1]);
        }
        uv
    }

    fn fan(copies: &[u32], ring: &[u32], uv: &[Point2]) -> Option<Vec<[u32; 3]>> {
        cap_fan(copies, ring, |i| uv.get(i as usize).copied(), |_, _| false)
    }

    /// The pin's `assert_fan_covers`: every ring segment in exactly one triangle, every
    /// triangle counter-clockwise, and the triangles cover the polygon of the ring and the run.
    fn covers(tris: &[[u32; 3]], ring: &[u32], run: &[u32], uv: &[Point2]) {
        let area = |t: [u32; 3]| {
            let [a, b, c] = t.map(|i| uv[i as usize]);
            0.5 * ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x))
        };
        for w in ring.windows(2) {
            let uses = tris
                .iter()
                .filter(|t| t.contains(&w[0]) && t.contains(&w[1]))
                .count();
            assert_eq!(uses, 1, "ring segment {w:?} in {uses} triangles: {tris:?}");
        }
        let mut sum = 0.0;
        for t in tris {
            let a = area(*t);
            assert!(a > 0.0, "{t:?} is not counter-clockwise: {a}");
            sum += a;
        }
        let poly: Vec<u32> = ring
            .iter()
            .copied()
            .chain(run.iter().rev().copied())
            .collect();
        let whole: f64 = (0..poly.len())
            .map(|k| {
                let (p, q) = (
                    uv[poly[k] as usize],
                    uv[poly[(k + 1) % poly.len()] as usize],
                );
                0.5 * (p.x * q.y - q.x * p.y)
            })
            .sum();
        assert!(
            (sum - whole).abs() <= 1e-12,
            "the fan covers {sum}, the cap {whole}"
        );
    }

    /// The pin's `a_pole_run_at_two_points_is_fanned_evenly`.
    #[test]
    fn a_pole_run_at_two_points_is_fanned_evenly() {
        let uv = cap_case(&[[0.4, 1.0], [0.6, 1.0]]);
        let ring = [0, 1, 2, 3, 4, 5];
        let tris = fan(&[10, 11], &ring, &uv).unwrap();
        covers(&tris, &ring, &[10, 11], &uv);
        let from = |c: u32, other: u32| {
            tris.iter()
                .filter(|t| t.contains(&c) && !t.contains(&other))
                .count()
        };
        assert_eq!((from(10, 11), from(11, 10)), (2, 3), "{tris:?}");
    }

    /// The pin's `a_pole_run_at_more_points_than_inner_nodes_is_fanned`.
    #[test]
    fn a_pole_run_at_more_points_than_inner_points_is_fanned() {
        let uv = cap_case(&[[0.3, 1.0], [0.5, 1.0], [0.7, 1.0]]);
        let ring = [0, 2, 4, 5];
        let tris = fan(&[10, 11, 12], &ring, &uv).unwrap();
        covers(&tris, &ring, &[10, 11, 12], &uv);
    }

    /// The pin's `a_pole_run_bending_toward_its_ring_is_not_fanned_over_itself`.
    #[test]
    fn a_pole_run_bending_toward_its_ring_is_not_fanned_over_itself() {
        let uv = cap_case(&[[0.3, 1.0], [0.5, 0.1], [0.7, 1.0]]);
        assert!(fan(&[10, 11, 12], &[0, 2, 4, 5], &uv).is_none());
    }

    /// The pin's `a_pole_run_at_two_points_needs_an_inner_ring_node`, which refuses this fan:
    /// fanned by the nearest point, a ring of one segment is fanned from the run's later point,
    /// the step from the first to it a triangle on the ring's start.
    #[test]
    fn a_pole_run_at_two_points_fans_a_ring_of_one_segment() {
        let uv = cap_case(&[[0.4, 1.0], [0.6, 1.0]]);
        let tris = fan(&[10, 11], &[0, 5], &uv).unwrap();
        covers(&tris, &[0, 5], &[10, 11], &uv);
        assert_eq!(tris, vec![[11, 10, 0], [11, 0, 5]]);
    }

    /// A run along the ring's line fans each ring segment from the run's point nearest it, so a
    /// triangle's `uv` is its own slice of the cap.
    #[test]
    fn a_pole_run_fans_each_segment_from_its_nearest_point() {
        let uv = cap_case(&[[0.1, 1.0], [0.5, 1.0], [0.9, 1.0]]);
        let ring = [0, 1, 2, 3, 4, 5];
        let tris = fan(&[10, 11, 12], &ring, &uv).unwrap();
        covers(&tris, &ring, &[10, 11, 12], &uv);
        for (k, w) in ring.windows(2).enumerate() {
            let t = tris
                .iter()
                .find(|t| t.contains(&w[0]) && t.contains(&w[1]))
                .unwrap();
            let apex = t.iter().copied().find(|i| !w.contains(i)).unwrap();
            let mid = 0.5 * (uv[w[0] as usize].x + uv[w[1] as usize].x);
            let near = [10, 11, 12]
                .into_iter()
                .map(|c: u32| (uv[c as usize].x - mid).abs())
                .fold(f64::INFINITY, f64::min);
            assert!(
                ((uv[apex as usize].x - mid).abs() - near).abs() < 1e-12,
                "segment {k} fanned from {apex}"
            );
        }
    }

    /// The pin's #33995: two copies of one point a step apart along the collapsed direction,
    /// the later above the earlier, so the step between them on the ring's start turns against
    /// the cap's polygon. Fanned when the two are one point (the step has no area in space and
    /// is left out), refused when they are two.
    #[test]
    fn a_step_between_two_copies_of_one_point_is_not_turn_checked() {
        let uv = cap_case(&[[0.5, 1.0], [0.5, 1.1]]);
        let ring = [0, 1, 2, 3, 4, 5];
        assert!(fan(&[10, 11], &ring, &uv).is_none(), "two points");
        let one = |a: u32, b: u32| a.min(b) == 10 && a.max(b) == 11;
        let tris = cap_fan(&[10, 11], &ring, |i| uv.get(i as usize).copied(), one).unwrap();
        let (steps, rest): (Vec<_>, Vec<_>) = tris
            .into_iter()
            .partition(|t| t.contains(&10) && t.contains(&11));
        assert_eq!(steps, vec![[11, 0, 10]], "the step, its turn kept");
        for w in ring.windows(2) {
            let uses = rest
                .iter()
                .filter(|t| t.contains(&w[0]) && t.contains(&w[1]))
                .count();
            assert_eq!(uses, 1, "ring segment {w:?}: {rest:?}");
        }
        for t in &rest {
            let [a, b, c] = t.map(|i| uv[i as usize]);
            assert!(
                (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x) > 0.0,
                "{t:?}"
            );
        }
    }

    /// The pin's `ring_hits`: the ring line from `(0, 0)` to `(1, 0)` with the pole above it,
    /// the loop's other points `rest` and a hole: whether the ring is off the boundary.
    fn ring_hits(rest: &[[f64; 2]], hole: &[[f64; 2]], pole: [f64; 2]) -> bool {
        let mut s = Points::default();
        let add = |s: &mut Points, q: [f64; 2]| {
            let p = Point2::new(q[0], q[1]);
            s.push(p, Point3::new(p.x, p.y, 0.0), Some(0), false);
        };
        for q in [[0.0, 0.0], pole, [1.0, 0.0]].iter().chain(rest) {
            add(&mut s, *q);
        }
        let outer = s.uv.len();
        for q in hole {
            add(&mut s, *q);
        }
        s.set_rings(&[(0, outer), (outer, s.uv.len())]);
        let cap = Cap {
            copies: vec![1],
            before: 0,
            after: 2,
        };
        ring_off_boundary(&s, &cap)
    }

    /// A loop of one point under the ring is a corner of the face: the fan would cover it.
    #[test]
    fn a_pole_ring_is_moved_off_a_contact() {
        let hit = |contact: [f64; 2]| {
            let mut s = Points::default();
            for q in [[0.0, 0.0], [0.5, 1.0], [1.0, 0.0], [0.5, -1.0], contact] {
                let at = Point3::new(q[0], q[1], 0.0);
                s.push(Point2::new(q[0], q[1]), at, Some(0), false);
            }
            s.set_rings(&[(0, 4)]);
            s.point_loops.push(4);
            let cap = Cap {
                copies: vec![1],
                before: 0,
                after: 2,
            };
            ring_off_boundary(&s, &cap)
        };
        assert!(hit([0.5, 0.5]));
        assert!(!hit([0.5, -0.5]));
    }

    /// The pin's `a_pole_ring_is_moved_only_off_a_boundary_it_meets`.
    #[test]
    fn a_pole_ring_is_moved_only_off_a_boundary_it_meets() {
        let below = [[0.5, -1.0]];
        let pole = [0.5, 1.0];
        assert!(
            !ring_hits(&below, &[], pole),
            "the loop lies across the ring"
        );
        assert!(
            !ring_hits(&[[1.5, 0.0], [0.5, -1.0], [-0.5, 0.0]], &[], pole),
            "points beyond its ends"
        );
        assert!(
            !ring_hits(&[[0.0, -1.0], [0.0, 0.0]], &[], pole),
            "a point at its start"
        );
        assert!(
            ring_hits(&[[0.5, 0.0], [0.5, -1.0]], &[], pole),
            "a point on the ring"
        );
        assert!(
            ring_hits(&below, &[[0.5, 0.3], [0.6, 0.4], [0.4, 0.4]], pole),
            "a hole on the pole's side"
        );
        assert!(
            ring_hits(&below, &[[-0.1, 0.2], [1.1, 0.2], [0.5, -0.1]], pole),
            "a hole reaching over the ring"
        );
        assert!(
            !ring_hits(&[[0.5, 0.0]], &[], [0.5, f64::NAN]),
            "no pole side"
        );
        assert!(
            !ring_hits(&[[0.5, 0.0]], &[], [0.5, 0.0]),
            "the pole on the ring line"
        );
    }

    /// The pin's `a_pole_ring_is_even_round_the_pole_in_3d`: a ring near a sphere's pole (its
    /// `uv` rational in latitude, so not even in `u` alone) turns 14 times round it at 25
    /// degrees, each pair at least that.
    #[test]
    fn a_pole_ring_is_even_round_the_pole_in_3d() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let sphere =
            scx_surface::Sphere::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let surface = Surface::Sphere(sphere);
        let v = 0.985;
        let (before, after) = (Point2::new(1.0, v), Point2::new(0.0, v));
        let pole = surface.point(Point2::new(0.0, 1.0));
        assert!((surface.point(before) - surface.point(after)).length() < 1e-9);
        let min = 25f64.to_radians();
        let turned = ring_turn(&surface, before, after, pole);
        let inner = cap_ring(&surface, before, after, pole, turned, 1.0, min);
        assert_eq!(inner.len() + 1, 14, "segments");
        let ring: Vec<Point3> = core::iter::once(surface.point(before))
            .chain(inner.iter().map(|r| r.1))
            .chain(core::iter::once(surface.point(after)))
            .collect();
        for (k, w) in ring.windows(2).enumerate() {
            let t = turn(w[0] - pole, w[1] - pole).to_degrees();
            assert!(t >= 25.0, "pair {k} turns {t} degrees at the pole");
        }
    }

    /// PF5168: a crease laid into a pole's cap (as [`crate::grid`] lays a NURBS net's crease
    /// lines, a point on the pole's line where it meets it) is cut at the ring, which takes a
    /// point there: no side is left inside the cap, so the face's triangulation does not mesh
    /// the cap the fan covers again (the corner patches' export mesh overlapped at each pole).
    #[test]
    fn a_crease_into_a_cap_is_cut_at_the_ring() {
        crease_into_a_cap(1.0);
    }

    /// The pole's middle copy a rounding inside its line: the crease's point there, on the line,
    /// lies a rounding outside the cap's polygon and is the cap's all the same.
    #[test]
    fn a_crease_at_a_pole_a_rounding_off_the_run_is_the_caps() {
        crease_into_a_cap(1.0 - 0.5 * f64::EPSILON);
    }

    fn crease_into_a_cap(middle: f64) {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let sphere =
            scx_surface::Sphere::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        let surface = Surface::Sphere(sphere);
        let mut s = Points::default();
        let add = |s: &mut Points, q: [f64; 2], mesh: Option<u32>, pole: bool| {
            let p = Point2::new(q[0], q[1]);
            s.push(p, surface.point(p), mesh, pole);
        };
        // The loop: below the cap, the point before the pole, the pole's three copies, the
        // point after it.
        add(&mut s, [0.0, 0.9], Some(0), false);
        add(&mut s, [1.0, 0.9], Some(1), false);
        add(&mut s, [1.0, 0.985], Some(2), false);
        for (u, v) in [(1.0, 1.0), (0.5, middle), (0.0, 1.0)] {
            add(&mut s, [u, v], Some(9), true);
        }
        add(&mut s, [0.0, 0.985], Some(3), false);
        let n = s.uv.len();
        s.set_rings(&[(0, n)]);
        s.segments = (0..n as u32).map(|k| [k, (k + 1) % n as u32]).collect();
        // A crease at u = 0.25: its point on the pole's line (on the run's side from 0.5 to
        // 0), one inside the cap, one outside it.
        add(&mut s, [0.25, 1.0], Some(9), true);
        add(&mut s, [0.25, 0.99], None, false);
        add(&mut s, [0.25, 0.95], None, false);
        let (on_pole, inside, outside) = (7u32, 8u32, 9u32);
        s.segments.retain(|g| *g != [4, 5]);
        s.segments.extend([[4, on_pole], [on_pole, 5]]);
        for g in [[on_pole, inside], [inside, outside]] {
            s.segments.extend([g, g]);
            s.creases.push(g);
        }
        let made = fan_poles(&mut s, &surface, 25f64.to_radians(), 1.0, &|_| true).unwrap();
        assert!(made);
        // The point inside went; the one outside is renumbered one down.
        let outside = outside - 1;
        assert_eq!(
            s.uv.len(),
            9 + 14,
            "the loop's, the crease's two, the ring's 13 and the crossing"
        );
        assert_eq!(s.creases.len(), 1, "{:?}", s.creases);
        // the crease keeps its order: its end inside the cap became the crossing
        let crease = s.creases[0];
        assert_eq!(crease[1], outside);
        let m = crease[0];
        let q = s.uv[m as usize];
        assert!(
            (q.x - 0.25).abs() < 1e-12 && (q.y - 0.985).abs() < 1e-12,
            "{q:?}"
        );
        assert_eq!(s.segments.iter().filter(|g| **g == crease).count(), 2);
        // No side reaches the pole's line: the cap is the fan's alone.
        assert!(
            s.segments.iter().flatten().all(|&i| !s.pole[i as usize]),
            "{:?}",
            s.segments
        );
        // The ring point on the crease is a corner of the fan.
        assert!(s.fans.iter().any(|t| t.contains(&m)));
    }

    /// A face with two runs at one pole (#2730), `u` from 0.55 to 1 and then from 0 to 0.45, or
    /// both to 0.5; `middle` is the second run's middle copy's `v`. A crease goes from the pole's
    /// line at `u` through one point inside the caps' reach to one outside it, at `down`.
    fn two_runs(shared: bool, middle: f64, u: f64, down: f64) -> (Points, Surface) {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let sphere =
            scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        let surface = Surface::Sphere(sphere);
        let mut s = Points::default();
        let (l, r) = if shared { (0.5, 0.5) } else { (0.45, 0.55) };
        let add = |s: &mut Points, q: [f64; 2], mesh: Option<u32>, pole: bool| {
            let p = Point2::new(q[0], q[1]);
            s.push(p, surface.point(p), mesh, pole);
        };
        let ring = [
            ([0.0, 0.9], false),
            ([1.0, 0.9], false),
            ([1.0, 0.985], false),
            ([1.0, 1.0], true),
            ([0.75, 1.0], true),
            ([r, 1.0], true),
            ([0.55, 0.985], false),
            ([0.5, 0.95], false),
            ([0.45, 0.985], false),
            ([l, 1.0], true),
            ([0.2, middle], true),
            ([0.0, 1.0], true),
            ([0.0, 0.985], false),
        ];
        for (k, (q, pole)) in (10u32..).zip(ring) {
            add(&mut s, q, Some(if pole { 9 } else { k }), pole);
        }
        let n = ring.len() as u32;
        s.set_rings(&[(0, n as usize)]);
        s.segments = (0..n).map(|k| [k, (k + 1) % n]).collect();
        add(&mut s, [u, 1.0], Some(9), true);
        add(&mut s, [down, 0.99], None, false);
        add(&mut s, [down, 0.95], None, false);
        for g in [[n, n + 1], [n + 1, n + 2]] {
            s.segments.extend([g, g]);
            s.creases.push(g);
        }
        (s, surface)
    }

    /// A crease's point on the pole's line is the run's whose polygon holds it: both caps are
    /// made and the crease ends at its ring. At a point both polygons hold, the same if the crease
    /// goes down in the first run's, whose cap is made first.
    #[test]
    fn a_crease_at_a_pole_with_two_runs_ends_at_its_runs_ring() {
        for (shared, u, down) in [(false, 0.1, 0.1), (false, 0.9, 0.9), (true, 0.5, 0.7)] {
            let (mut s, surface) = two_runs(shared, 1.0, u, down);
            let made = fan_poles(&mut s, &surface, 25f64.to_radians(), 1.0, &|_| true).unwrap();
            assert!(made && s.splits.is_empty(), "{u}: {:?}", s.splits);
            assert_eq!(s.creases.len(), 1, "{u}: {:?}", s.creases);
            let q = s.uv[s.creases[0][0] as usize];
            assert!((q.y - 0.985).abs() < 1e-12, "{u}: {q:?}");
            let mut ends = s.segments.iter().flatten();
            assert!(ends.all(|&i| !s.pole[i as usize]), "{u}: {:?}", s.segments);
        }
    }

    /// The limit of that rule: where the crease goes down in the other run's polygon than the
    /// one that took its point, or its point lies a rounding outside both, the run asks for its
    /// sides to be halved, and nothing of the crease is lost.
    #[test]
    fn a_crease_at_a_pole_in_no_run_asks_for_cuts() {
        let off = 1.0 - 0.5 * f64::EPSILON;
        for (shared, middle, u, down) in [(true, 1.0, 0.5, 0.3), (false, off, 0.1, 0.1)] {
            let (mut s, surface) = two_runs(shared, middle, u, down);
            let made = fan_poles(&mut s, &surface, 25f64.to_radians(), 1.0, &|_| true).unwrap();
            assert!(!made && !s.splits.is_empty(), "{u}");
            assert!(!s.creases.is_empty(), "{u}");
        }
    }

    /// A full turn at 25 degrees is 14 segments; a quarter turn at most a segment.
    #[test]
    fn a_ring_keeps_the_angle_and_a_quarter_turn() {
        let deg = |d: f64| d.to_radians();
        assert_eq!(ring_segments(deg(360.0), deg(25.0)), 14);
        assert_eq!(ring_segments(deg(360.0), deg(120.0)), 4);
        assert_eq!(ring_segments(deg(10.0), deg(25.0)), 1);
        // The farthest a ring of 14 segments a full turn may lie keeps the chord's sag.
        let r = ring_reach(0.01, f64::INFINITY, deg(360.0), 14);
        let half = deg(360.0) / 28.0;
        assert!((r * (1.0 - cos(half)) - 0.01).abs() < 1e-15);
        assert_eq!(ring_reach(0.01, 0.1, deg(360.0), 14), 0.1);
    }
}
