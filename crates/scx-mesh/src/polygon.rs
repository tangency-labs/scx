// Written for solidcorex. Apache-2.0.
//! A polygon of a mesh file as triangles ([`polygon_triangles`]): OBJ, PLY and VRML faces may have
//! any number of corners.
//!
//! A fan about the first corner fills a polygon that corner sees whole, as every convex one. In any
//! other, an L or a face with a notch, the fan lays triangles over the notch that fold back over the
//! face, so its shape and area come out wrong. Such a polygon is filled inside its outline by
//! constrained Delaunay triangles ([`scx_algo::cdt`]), with no corner added.
//!
//! The polygon is seen along the axis its area faces most, read from a rounded sum, or the next
//! along which it has area. The points looked at are the corners' own coordinates, so what is decided
//! in that view (the turns, the outline, the area's sign) is decided exactly. A polygon that is not
//! flat keeps its corners where they are; the triangles do not cross its outline as seen.
//!
//! The filling is checked by its boundary: each stretch between two corners is run by the triangles
//! as many times, each way, as by the outline, stretches run both ways taken out. Then the outline goes
//! once round every point of a triangle and round no other.
//!
//! After solidcore's `cad_geom::ring::outline_a_fan_leaves` (#37681), which gives the outline and leaves
//! the filling to its caller. Different here:
//! - a corner in line with its neighbours is no fan's, whose triangle there would have no area;
//! - a corner written twice, in a row or where a cut joins a hole to the outline, is one corner, and has
//!   no triangle without area;
//! - a polygon that crosses itself is refused by name; the pin's caller keeps its fan.

use core::mem::swap;
use std::collections::BTreeMap;

use scx_algo::cdt::{CdtError, triangulate};
use scx_num::budget::{Budget, Exhausted};
use scx_num::expansion::Expansion;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

/// Why a polygon has no triangles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PolygonRefusal {
    /// A corner with a coordinate that is not finite.
    NotFinite {
        /// The corner.
        corner: usize,
    },
    /// Fewer than three corners apart, or no area.
    NoArea,
    /// The outline crosses itself or goes round a part of itself twice, so nothing fills it.
    Crosses,
    /// More corners than an index holds.
    TooLarge,
    /// The budget ran out.
    Exhausted(Exhausted),
}

impl core::fmt::Display for PolygonRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NotFinite { corner } => {
                write!(f, "corner {corner}: a coordinate is not finite")
            }
            Self::NoArea => f.write_str("the polygon has no area"),
            Self::Crosses => f.write_str("the polygon crosses itself"),
            Self::TooLarge => f.write_str("the polygon has more corners than an index holds"),
            Self::Exhausted(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for PolygonRefusal {}

/// The triangles that fill the polygon through `corners`, by index into them, each turned the way the
/// polygon is and none without area (see the module). Of corners at one place the first is named.
///
/// One unit of `budget` for each of `corners`, repeated or not, for each flip of the triangulation, and
/// for each corner looked at where a side runs past others.
///
/// # Errors
/// [`PolygonRefusal`].
pub fn polygon_triangles(
    corners: &[Point3],
    budget: &mut Budget,
) -> Result<Vec<[u32; 3]>, PolygonRefusal> {
    if let Some(corner) = corners.iter().position(|p| !p.is_finite()) {
        return Err(PolygonRefusal::NotFinite { corner });
    }
    let given = corners.len() as u64;
    if budget.remaining() < given {
        budget.charge(given).map_err(PolygonRefusal::Exhausted)?;
    }
    // The places, each with its first corner, and the outline over them.
    let mut known: BTreeMap<[u64; 3], u32> = BTreeMap::new();
    let (mut places, mut first) = (Vec::new(), Vec::new());
    let mut outline: Vec<u32> = Vec::with_capacity(corners.len());
    for (i, p) in corners.iter().enumerate() {
        let i = u32::try_from(i).map_err(|_| PolygonRefusal::TooLarge)?;
        // A negative zero is zero, in the place kept too: what follows tells and orders points by
        // their numbers.
        let p = Point3::new(p.x + 0.0, p.y + 0.0, p.z + 0.0);
        let key = [p.x, p.y, p.z].map(f64::to_bits);
        let place = *known.entry(key).or_insert_with(|| {
            places.push(p);
            first.push(i);
            first.len() as u32 - 1
        });
        if outline.last() != Some(&place) {
            outline.push(place);
        }
    }
    while outline.len() > 1 && outline.first() == outline.last() {
        outline.pop();
    }
    let Some(&start) = places.first() else {
        return Err(PolygonRefusal::NoArea);
    };
    let at = |k: u32| places.get(k as usize).copied().unwrap_or(start);
    let sides = || outline.iter().zip(outline.iter().cycle().skip(1));
    let area = sides().fold(Vec3::ZERO, |sum, (&a, &b)| {
        sum + (at(a) - start).cross(at(b) - start)
    });
    // The triangulation charges for the places itself.
    let own = places.len() as u64;
    budget
        .charge(given.saturating_sub(own))
        .map_err(PolygonRefusal::Exhausted)?;
    let [x, y, z] = area.to_array().map(f64::abs);
    let mut views = [(z, 2), (y, 1), (x, 0)];
    views.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut found = None;
    for (_, axis) in views {
        let seen: Vec<Point2> = places.iter().map(|p| along(axis, *p)).collect();
        let turn = twice_area(&seen, &outline).sign();
        if turn != 0 {
            found = Some((seen, turn > 0));
            break;
        }
    }
    let Some((seen, left)) = found else {
        budget.charge(own).map_err(PolygonRefusal::Exhausted)?;
        return Err(PolygonRefusal::NoArea);
    };
    let look = |k: u32| seen.get(k as usize).copied().unwrap_or(Point2::ORIGIN);
    let named = |t: [u32; 3]| t.map(|k| first.get(k as usize).copied().unwrap_or(0));
    if let Some((&o, rest)) = outline.split_first() {
        let fan = || {
            rest.iter()
                .zip(rest.iter().skip(1))
                .map(|(&a, &b)| [o, a, b])
        };
        let turns = |t: [u32; 3]| {
            let [a, b, c] = t.map(look);
            let turn = orient2d(a, b, c);
            if left { turn.is_gt() } else { turn.is_lt() }
        };
        // Triangles that all turn one way fill the outline once only where they go round `o` less
        // than once: a star drawn in one stroke has none turned back.
        if fan().all(turns) && once_round(look(o), rest.iter().map(|&k| look(k))) {
            budget.charge(own).map_err(PolygonRefusal::Exhausted)?;
            return Ok(fan().map(named).collect());
        }
    }
    let sides: Vec<[u32; 2]> = sides().map(|(&a, &b)| [a, b]).collect();
    let mut filled = triangulate(&seen, &sides, budget).map_err(|e| match e {
        CdtError::Exhausted(e) => PolygonRefusal::Exhausted(e),
        CdtError::TooLarge { .. } => PolygonRefusal::TooLarge,
        // The points are finite and apart as seen or not; two corners one above the other as seen
        // are an outline that touches itself there.
        _ => PolygonRefusal::Crosses,
    })?;
    if !left {
        for [_, b, c] in &mut filled {
            swap(b, c);
        }
    }
    if !bounds(&filled, &sides, &seen, budget).map_err(PolygonRefusal::Exhausted)? {
        return Err(PolygonRefusal::Crosses);
    }
    Ok(filled.into_iter().map(named).collect())
}

/// `p` seen along the axis of number `axis`.
fn along(axis: usize, p: Point3) -> Point2 {
    match axis {
        0 => Point2::new(p.y, p.z),
        1 => Point2::new(p.z, p.x),
        _ => Point2::new(p.x, p.y),
    }
}

/// Twice the area on the left of `outline`, exactly.
fn twice_area(seen: &[Point2], outline: &[u32]) -> Expansion {
    let look = |k: &u32| seen.get(*k as usize).copied().unwrap_or(Point2::ORIGIN);
    let of = |x: f64, y: f64| Expansion::of(x).mul(&Expansion::of(y));
    let sides = outline.iter().zip(outline.iter().cycle().skip(1));
    sides.fold(Expansion::default(), |sum, (a, b)| {
        let (a, b) = (look(a), look(b));
        sum.add(&of(a.x, b.y)).sub(&of(a.y, b.x))
    })
}

/// How many times more a stretch is run from its lesser corner than from its greater, no zeros.
type Runs = BTreeMap<[u32; 2], i64>;

fn run(runs: &mut Runs, a: u32, b: u32, times: i64) {
    let (key, times) = if a < b {
        ([a, b], times)
    } else {
        ([b, a], -times)
    };
    let n = runs.entry(key).or_insert(0);
    *n += times;
    if *n == 0 {
        runs.remove(&key);
    }
}

/// Whether `sides` are the boundary of `triangles`, which are all the triangles between the points `seen`
/// inside it and so have no point inside a side of theirs.
fn bounds(
    triangles: &[[u32; 3]],
    sides: &[[u32; 2]],
    seen: &[Point2],
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let (mut want, mut left) = (Runs::new(), Runs::new());
    for &[a, b, c] in triangles {
        run(&mut want, a, b, 1);
        run(&mut want, b, c, 1);
        run(&mut want, c, a, 1);
    }
    for &[a, b] in sides {
        run(&mut left, a, b, 1);
    }
    // A side that is no triangle's is taken corner by corner past those on it.
    let past: Vec<_> = left
        .iter()
        .filter(|(side, _)| !want.contains_key(*side))
        .map(|(side, times)| (*side, *times))
        .collect();
    for ([a, b], times) in past {
        budget.charge(seen.len() as u64)?;
        let at = |k: u32| seen.get(k as usize).copied().unwrap_or(Point2::ORIGIN);
        let (from, to) = (at(a), at(b));
        // In order along the side, which is that of the coordinates it changes.
        let place = |p: Point2| (p.x, p.y);
        let (low, high) = if place(from) < place(to) {
            (from, to)
        } else {
            (to, from)
        };
        let mut on: Vec<(Point2, u32)> = (0u32..)
            .zip(seen)
            .filter(|(_, p)| place(low) < place(**p) && place(**p) < place(high))
            .filter(|(_, p)| orient2d(low, high, **p).is_eq())
            .map(|(k, p)| (*p, k))
            .collect();
        on.sort_by(|(p, _), (q, _)| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
        if place(from) > place(to) {
            on.reverse();
        }
        run(&mut left, a, b, -times);
        let mut last = a;
        for k in on.into_iter().map(|(_, k)| k).chain([b]) {
            run(&mut left, last, k, times);
            last = k;
        }
    }
    Ok(left == want)
}

/// Whether the points `rest`, each on the same hand of the one before seen from `o`, go less than once
/// round it: the ray from `o` through the first is passed by none of the later sides.
fn once_round(o: Point2, rest: impl Iterator<Item = Point2> + Clone) -> bool {
    let Some(first) = rest.clone().next() else {
        return false;
    };
    // The side of the first ray each later point is on, 0 on it.
    let mut hands = rest.skip(1).map(|p| orient2d(o, first, p));
    let Some(way) = hands.next() else {
        return true;
    };
    // Turning on from the first ray: a stretch on the turn's own hand, then one on the other.
    let mut past = false;
    hands.all(|h| {
        if h == way {
            !past
        } else {
            past = true;
            true
        }
    })
}
