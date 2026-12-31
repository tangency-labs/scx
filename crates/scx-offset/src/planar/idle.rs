// Written for solidcorex. Apache-2.0.
//! Which loops of the body as given change nothing on a plane that no face of the raw offset is on
//! (row `PF11837`).
//!
//! What is left of a move all one way is the raw offset with the body as given, or their common part
//! ([`Given`]). On a plane that the raw offset has no polygon on, only a loop of the body as given can
//! part what is left, and only where the raw offset leaves it to: not where the raw offset is stock on
//! both sides of it and the faces go out, nor where it is none and they go in. A post that a face
//! raised past its top has swallowed is such a one, every side of it.
//!
//! No plane is read for that. The raw offset is the same all over the hull of a loop's corners where
//! none of its polygons cuts the hull, and one winding number at one point of the hull then tells it.
//!
//! The full reading lays a loop on the plane through the first corner of the first loop there
//! ([`Soup::groups`]), and a corner may stand a 64th of a zone off its face's plane. So how far the corners
//! are off the plane they would be laid on is counted with the rounding everywhere below: where a polygon
//! leans little against the loop's plane, that alone may bring a wide strip of the loop past it (t2 1388Q).
//!
//! It reads a loop on every plane that all its corners are within the zone of, whichever plane the loop is
//! of: on two, where one runs between two others, and beside one of the raw offset too. Nothing else sets
//! what is above such a plane apart from what is below it. So a plane is left out only where each loop
//! of the body as given that lies on it so changes nothing there (t2 1390Z).
//!
//! - **Clear.** The polygon's box is apart from the loop's, or every corner of the loop is on one side of
//!   the polygon's plane, by two zones more than the polygon's own corners are off that plane and all of it
//!   may be rounded ([`off_plane`]). A corner of the loop is the point asked at, as it is stored.
//!   Loops with nothing but such polygons round them that share a corner are in one part of space, and one
//!   reading does for all of them.
//! - **Touching.** The loop is on one side but for what the polygon's corners and the rounding leave open,
//!   and the planes lean enough that what may be past it is a strip of the loop's plane less than [`ON`] of
//!   a zone wide, too thin for a face but for the limit below. The point asked at is the middle of the corners, its own
//!   rounding counted, and is well off each polygon touched. The full reading takes a corner of a polygon that
//!   is within the zone of the plane onto it, and reads the polygon as above or below from there on: where
//!   that leans little, wide of where it is. So how far such corners are off counts as well.
//! - **All else** may be a cut, as is a loop that goes past a polygon's plane by less than the zone:
//!   where that leans little against the loop's it may run well inside the loop. The loop's plane is read in full.
//!
//! The winding number is the sum of the solid angles the polygons of the loop's solid are seen under. It
//! is a whole number where those polygons close by themselves, which is asked for each solid. What
//! rounding can do to each angle is summed with it; where that leaves the number open, or the polygons do
//! not close, the plane is read in full too.
//!
//! Nothing is asked here of what does not come near the loop: the full reading tells what stands above a plane by its
//! cut with the plane alone, and a tall wall that leans a hair, far over it, changes nothing on it
//! ([`super::cells`]; t2 1392D, 1393B, 1394W).
//!
//! What is left out is what this reasoning tells, not all that the full reading may do. One limit is known: it
//! joins points up to a zone apart, and a line moved by more than 63 of 64 parts of that could widen the
//! thin strip of a touch. No example of it is known.

use scx_base::union_find;

use super::{
    APART, BTreeMap, BTreeSet, Budget, CORNERS, Given, ON, OffsetError, Pl, Poly, RegionId, Ring,
    SAME_DIR, Soup, Stop, Vec3, ZERO, canonical, get, read,
};

/// The box of some corners.
#[derive(Clone, Copy)]
struct Reach {
    lo: Vec3,
    hi: Vec3,
}

impl Reach {
    const NONE: Self = Self {
        lo: Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        hi: Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    };

    const fn with(self, p: Vec3) -> Self {
        let (lo, hi) = (self.lo, self.hi);
        Self {
            lo: Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            hi: Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        }
    }

    /// Whether some axis parts the two by more than `by`.
    fn apart(&self, o: &Self, by: f64) -> bool {
        let gap = |lo: f64, hi: f64, lo2: f64, hi2: f64| (lo2 - hi).max(lo - hi2) > by;
        gap(self.lo.x, self.hi.x, o.lo.x, o.hi.x)
            || gap(self.lo.y, self.hi.y, o.lo.y, o.hi.y)
            || gap(self.lo.z, self.hi.z, o.lo.z, o.hi.z)
    }
}

/// A polygon of the raw offset: its box, its plane, and how far its corners may be off that.
struct Sheet<'a> {
    poly: &'a Poly,
    reach: Reach,
    pl: Pl,
    off: f64,
}

/// How a loop stands to the raw offset.
#[derive(Clone, Copy)]
enum Stands {
    /// Nothing of it is near the loop.
    Clear,
    /// It touches the loop from one side, well off this point of the loop's hull.
    Touched(Vec3),
    /// It may cut the loop.
    Cut,
}

/// How far `p` is along the normal from `pl`, and a bound on the rounding of that: three products and
/// three sums, each good to half an `EPSILON` of the terms' sizes.
fn off_plane(pl: &Pl, p: Vec3) -> (f64, f64) {
    let size = (pl.n.x * p.x).abs() + (pl.n.y * p.y).abs() + (pl.n.z * p.z).abs() + pl.c.abs();
    (pl.n.dot(p) - pl.c, 4.0 * f64::EPSILON * size)
}

/// A loop, and which of some planes it is read on.
struct Laid<'a> {
    ring: &'a Ring,
    on: usize,
}

/// The planes the full reading has for `rings`, all of them alone on theirs, in its order: each through the first
/// corner of the first loop on it. A loop makes none where one is within the zone of its own: whether one
/// is hangs on all the loops before it. Each is charged the planes it is looked for among.
fn planes_of(
    rings: &[&Ring],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Pl>, OffsetError> {
    let mut planes: Vec<Pl> = Vec::new();
    for ring in rings {
        read(budget, 1, stop)?;
        let c = get(&ring.pts, 0, ZERO).dot(ring.n);
        let (n, c) = canonical(Pl { n: ring.n, c });
        let mut there = false;
        for some in planes.chunks(CORNERS) {
            read(budget, some.len(), stop)?;
            let same = |g: &Pl| (g.n - n).max_dimension() <= SAME_DIR && (g.c - c).abs() <= tol;
            there = some.iter().any(same);
            if there {
                break;
            }
        }
        if !there {
            planes.push(Pl { n, c });
        }
    }
    Ok(planes)
}

/// Each of `rings` on each of `planes` that [`Soup::faces_on`] reads it on, plane by plane: where every corner
/// is within the zone, by the same sum. Each plane is charged the loops, and the corners of
/// those whose first is on it.
fn laid<'a>(
    planes: &[Pl],
    rings: impl ExactSizeIterator<Item = &'a Ring>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Laid<'a>>, OffsetError> {
    let mut firsts: Vec<(&'a Ring, Vec3)> = Vec::new();
    walk(rings, budget, stop, |r| {
        firsts.push((r, get(&r.pts, 0, ZERO)));
    })?;
    let mut laid = Vec::new();
    for (on, pl) in planes.iter().enumerate() {
        let near = |p: Vec3| (pl.n.dot(p) - pl.c).abs() <= tol;
        let mut some: Vec<&'a Ring> = Vec::new();
        walk(firsts.iter(), budget, stop, |&(ring, p)| {
            some.extend(near(p).then_some(ring));
        })?;
        for ring in some {
            let mut all = true;
            for pts in ring.pts.chunks(CORNERS) {
                read(budget, pts.len(), stop)?;
                all = pts.iter().all(|&p| near(p));
                if !all {
                    break;
                }
            }
            if all {
                laid.push(Laid { ring, on });
            }
        }
    }
    Ok(laid)
}

/// `each` of `items`, [`CORNERS`] at most between two polls, each charged before it is read.
fn walk<T>(
    items: impl ExactSizeIterator<Item = T>,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(T),
) -> Result<(), OffsetError> {
    let mut left = items.len();
    for (i, item) in items.enumerate() {
        if i % CORNERS == 0 {
            read(budget, left.min(CORNERS), stop)?;
            left = left.saturating_sub(CORNERS);
        }
        each(item);
    }
    Ok(())
}

impl Soup {
    /// The planes the full reading has for `alone`, loops of `given` on planes that no polygon is on, but for
    /// those on which no loop of `given` may change anything: the same planes, in its order. A loop told to
    /// do nothing still sets the plane of the others there, which is not theirs to a hair (t2 1389M).
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn needed(
        &self,
        given: &Given,
        alone: &[&Ring],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Pl>, OffsetError> {
        let planes = planes_of(alone, tol, budget, stop)?;
        if planes.is_empty() {
            return Ok(planes);
        }
        let on = laid(&planes, given.rings.iter(), tol, budget, stop)?;
        let idle = self.idle(given.out, &planes, &on, tol, budget, stop)?;
        let mut needs = vec![false; planes.len()];
        walk(on.iter().zip(idle), budget, stop, |(l, still)| {
            if let Some(n) = needs.get_mut(l.on) {
                *n |= !still;
            }
        })?;
        let mut left = Vec::new();
        walk(planes.iter().zip(needs), budget, stop, |(pl, need)| {
            left.extend(need.then_some(*pl));
        })?;
        Ok(left)
    }

    /// Of `laid`, loops on `planes`, whether each changes nothing there, the faces going `out` or in
    /// ([the module](self)). Each walk over the raw offset's corners is charged, each loop a unit for each
    /// polygon and its corners for each one near it.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn idle(
        &self,
        out: bool,
        planes: &[Pl],
        laid: &[Laid<'_>],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, OffsetError> {
        if laid.is_empty() {
            return Ok(Vec::new());
        }
        let mut sheets: Vec<Sheet<'_>> = Vec::with_capacity(self.polys.len());
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            let pl = get(&self.planes, key, Pl { n: ZERO, c: 0.0 });
            let (mut reach, mut off) = (Reach::NONE, 0.0_f64);
            walk(poly.pts.iter(), budget, stop, |&p| {
                let p = self.point(p);
                let (s, by) = off_plane(&pl, p);
                reach = reach.with(p);
                off = off.max(s.abs() + by);
            })?;
            sheets.push(Sheet {
                poly,
                reach,
                pl,
                off,
            });
        }
        let open = self.open(budget, stop)?;
        let mut stands: Vec<Stands> = Vec::with_capacity(laid.len());
        for &Laid { ring, on } in laid {
            let pl = get(planes, on, Pl { n: ZERO, c: 0.0 });
            stands.push(if open.contains(&ring.of) {
                read(budget, 1, stop)?;
                Stands::Cut
            } else {
                self.stands_to(ring, pl, &sheets, tol, budget, stop)?
            });
        }
        // The loops nothing is near, those that share a corner together.
        let mut part: Vec<usize> = (0..laid.len()).collect();
        let mut at: BTreeMap<(RegionId, usize), usize> = BTreeMap::new();
        for (i, &Laid { ring, .. }) in laid.iter().enumerate() {
            read(budget, 1, stop)?;
            if matches!(stands.get(i), Some(Stands::Clear)) {
                walk(ring.ids.iter(), budget, stop, |&id| {
                    let first = *at.entry((ring.of, id)).or_insert(i);
                    union_find::join(&mut part, first, i);
                })?;
            }
        }
        // A root is the first of its part, so it is read before the others ask.
        let mut idle: Vec<bool> = Vec::with_capacity(laid.len());
        for (i, (&Laid { ring, .. }, how)) in laid.iter().zip(&stands).enumerate() {
            read(budget, 1, stop)?;
            let root = union_find::root(&mut part, i);
            let q = match how {
                Stands::Cut => None,
                Stands::Clear => ring.pts.first().copied(),
                Stands::Touched(q) => Some(*q),
            };
            idle.push(match q {
                Some(_) if root < i => get(&idle, root, false),
                Some(q) => {
                    let turns = self.turns_round(ring.of, q, tol, budget, stop)?;
                    turns.is_some_and(|n| (n >= 1.0) == out)
                }
                None => false,
            });
        }
        Ok(idle)
    }

    /// How `ring`, laid on `on`, stands to the raw offset's polygons.
    fn stands_to(
        &self,
        ring: &Ring,
        on: Pl,
        sheets: &[Sheet<'_>],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Stands, OffsetError> {
        // How far a corner goes as it is laid there, or any point of the hull.
        let (mut reach, mut goes) = (Reach::NONE, 0.0_f64);
        walk(ring.pts.iter(), budget, stop, |&p| {
            let (s, by) = off_plane(&on, p);
            reach = reach.with(p);
            goes = goes.max(s.abs() + by);
        })?;
        if goes > tol {
            return Ok(Stands::Cut);
        }
        let far = 2.0 * tol + goes;
        let mut touched: Option<(Vec3, f64)> = None;
        for some in sheets.chunks(CORNERS) {
            read(budget, some.len(), stop)?;
            for sheet in some.iter().filter(|s| !reach.apart(&s.reach, far)) {
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                walk(ring.pts.iter(), budget, stop, |&p| {
                    let (s, by) = off_plane(&sheet.pl, p);
                    (lo, hi) = (lo.min(s - by), hi.max(s + by));
                })?;
                if lo.max(-hi) > sheet.off + far {
                    continue;
                }
                // How far the loop may be past the polygon, on the side it has less of.
                let side = if hi > -lo { 1.0 } else { -1.0 };
                let past = (-lo).min(hi).max(0.0) + sheet.off + goes;
                let lean = on.n.cross(sheet.pl.n).length();
                let (q, by) = match touched {
                    Some(q) => q,
                    None => middle(ring, budget, stop)?,
                };
                let (s, round) = off_plane(&sheet.pl, q);
                let clear = side * s - round - by - sheet.off - goes > APART * tol;
                if !clear {
                    return Ok(Stands::Cut);
                }
                // The corners taken onto the plane move the line the polygon is read to cross it on.
                let mut taken = 0.0_f64;
                walk(sheet.poly.pts.iter(), budget, stop, |&p| {
                    let (s, by) = off_plane(&on, self.point(p));
                    if s.abs() <= tol {
                        taken = taken.max(s.abs() + by);
                    }
                })?;
                let past = past + taken * on.n.dot(sheet.pl.n).abs();
                // Not the other way round: what is no number is a cut.
                if past <= ON * tol * lean && by <= tol {
                    touched = Some((q, by));
                } else {
                    return Ok(Stands::Cut);
                }
            }
        }
        Ok(touched.map_or(Stands::Clear, |t| Stands::Touched(t.0)))
    }

    /// The solids whose own polygons do not close: [`Soup::closed`] asks it of all together.
    fn open(&self, budget: &mut Budget, stop: &Stop) -> Result<BTreeSet<RegionId>, OffsetError> {
        let mut count: BTreeMap<(RegionId, usize, usize), i64> = BTreeMap::new();
        for poly in &self.polys {
            let mut from = poly.pts.last().copied().unwrap_or(0);
            walk(poly.pts.iter(), budget, stop, |&to| {
                let way = if from < to { 1 } else { -1 };
                *count
                    .entry((poly.of, from.min(to), from.max(to)))
                    .or_insert(0) += way;
                from = to;
            })?;
        }
        let mut open = BTreeSet::new();
        walk(count.iter(), budget, stop, |(&(of, ..), &n)| {
            if n != 0 {
                open.insert(of);
            }
        })?;
        Ok(open)
    }

    /// How often the polygons of the solid `of` wind round `q`; `None` where the rounding leaves it open.
    fn turns_round(
        &self,
        of: RegionId,
        q: Vec3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, OffsetError> {
        let mut seen = Seen::default();
        for poly in &self.polys {
            read(budget, 1, stop)?;
            if poly.of == of {
                self.see(poly, q, &mut seen, budget, stop)?;
            }
        }
        let whole = 4.0 * std::f64::consts::PI;
        let turns = seen.sum / whole;
        let nearest = turns.round();
        // Each corner is seen from `q` to the rounding of one difference: as if it stood that much off its
        // place, alike in every polygon it is of, so what is seen is closed too. That may not bring it to `q`.
        let steady = seen.far * f64::EPSILON <= ON * tol;
        let sure = (turns - nearest).abs() + seen.open / whole < 0.25;
        Ok((steady && sure).then_some(nearest))
    }

    /// Adds `poly` as seen from `q`, by the fan from its first corner.
    fn see(
        &self,
        poly: &Poly,
        q: Vec3,
        seen: &mut Seen,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        let mut first: Option<(Vec3, f64)> = None;
        let mut last: Option<(Vec3, f64)> = None;
        walk(poly.pts.iter(), budget, stop, |&p| {
            let to = self.point(p) - q;
            let to = (to, to.length());
            seen.far = seen.far.max(to.1);
            if let (Some(a), Some(b)) = (first, last) {
                seen.add(a, b, to);
            }
            if first.is_none() {
                first = Some(to);
            } else {
                last = Some(to);
            }
        })
    }
}

/// Solid angles summed, what rounding may have done to them, and the farthest corner seen.
#[derive(Default)]
struct Seen {
    sum: f64,
    open: f64,
    far: f64,
}

impl Seen {
    /// The triangle of three corners, each with its distance (Van Oosterom and Strackee 1983, as
    /// [`super::solid_angle`]). Its two parts are sums of products no larger than the three distances
    /// together, good to 32 `EPSILON` of that. Where the numerator may be of either sign and the
    /// denominator is not surely positive, the triangle may be on either side: that leaves it open.
    fn add(&mut self, (a, la): (Vec3, f64), (b, lb): (Vec3, f64), (c, lc): (Vec3, f64)) {
        let size = la * lb * lc;
        let num = a.dot(b.cross(c));
        let den = size + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
        let by = 32.0 * f64::EPSILON * size;
        let clear = num.abs().max(den) - by;
        // The sum's own rounding, too: a turn at most each time.
        self.open += if clear > 0.0 && clear.is_finite() {
            2.0 * by / clear + 32.0 * f64::EPSILON
        } else {
            f64::INFINITY
        };
        self.sum += 2.0 * scx_num::fmath::atan2(num, den);
    }
}

/// The middle of `ring`'s corners and how far rounding may have put it from there: summed from the first
/// corner, so that how far out the loop lies counts once.
fn middle(ring: &Ring, budget: &mut Budget, stop: &Stop) -> Result<(Vec3, f64), OffsetError> {
    let o = get(&ring.pts, 0, ZERO);
    let (mut sum, mut span) = (ZERO, 0.0_f64);
    walk(ring.pts.iter(), budget, stop, |&p| {
        sum += p - o;
        span = span.max((p - o).length());
    })?;
    let k = ring.pts.len().max(1) as f64;
    let q = o + sum * (1.0 / k);
    let out = o.length() + span;
    Ok((q, 2.0 * f64::EPSILON * ((k + 4.0) * span + out)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::{FaceId, RegionId};

    use super::super::Src;
    use super::*;

    /// The block from the origin to `(10, 10, 10)` as a raw offset.
    fn cube() -> Soup {
        let points = (0..8_u32)
            .map(|i| [i & 1, i >> 1 & 1, i >> 2].map(|b| 10.0 * f64::from(b)))
            .map(|[x, y, z]| Vec3::new(x, y, z))
            .collect();
        let sides = [
            (-Vec3::Z, 0.0, [0, 2, 3, 1]),
            (Vec3::Z, 10.0, [4, 5, 7, 6]),
            (-Vec3::Y, 0.0, [0, 1, 5, 4]),
            (Vec3::Y, 10.0, [2, 6, 7, 3]),
            (-Vec3::X, 0.0, [0, 4, 6, 2]),
            (Vec3::X, 10.0, [1, 3, 7, 5]),
        ];
        Soup {
            planes: sides.iter().map(|&(n, c, _)| Pl { n, c }).collect(),
            points,
            polys: (1..)
                .zip(&sides)
                .map(|(i, s)| Poly {
                    pts: s.2.to_vec(),
                    src: Src::Face(FaceId::from_raw(i)),
                    of: RegionId::OUTSIDE,
                })
                .collect(),
            on: (0..sides.len()).collect(),
            joined: BTreeMap::new(),
            welded: None,
            fronts: BTreeSet::new(),
            unread: None,
            level: BTreeSet::new(),
            gone: BTreeSet::new(),
            offs: Vec::new(),
            stood: None,
            swept: Vec::new(),
            ways: Vec::new(),
            parts: None,
            unparted: false,
            given: None,
            past: Vec::new(),
            alone: Vec::new(),
            over: Vec::new(),
            trimmed: Vec::new(),
            looks: BTreeMap::new(),
            since: BTreeMap::new(),
            roofs: BTreeSet::new(),
        }
    }

    /// Whether each of `rings` changes nothing where it is laid, plane by plane.
    fn asked(
        soup: &Soup,
        out: bool,
        rings: &[&Ring],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, OffsetError> {
        let planes = planes_of(rings, tol, budget, stop)?;
        let on = laid(&planes, rings.iter().copied(), tol, budget, stop)?;
        soup.idle(out, &planes, &on, tol, budget, stop)
    }

    /// A level square from `(x, x)` to `(y, y)` at the height `z`, its corners numbered from `id`.
    fn level(id: usize, [x, y]: [f64; 2], z: f64) -> Ring {
        Ring {
            ids: (id..id + 4).collect(),
            pts: [(x, x), (y, x), (y, y), (x, y)]
                .map(|(x, y)| Vec3::new(x, y, z))
                .to_vec(),
            src: Src::Face(FaceId::from_raw(9)),
            of: RegionId::OUTSIDE,
            n: Vec3::Z,
        }
    }

    /// In the block, filling its section and beside it: stock all over, and none. Across a side of
    /// it, a hair over one, and around it: not told. One that shares a corner with the first goes with it and
    /// pays no reading of its own.
    #[test]
    fn a_loop_in_stock_or_clear_of_it_is_told() {
        let (cube, stop) = (cube(), Stop::new());
        let rings = [
            (level(0, [2.0, 8.0], 5.0), Some(true)),
            (level(3, [4.0, 6.0], 5.0), Some(true)),
            (level(10, [0.0, 10.0], 5.0), Some(true)),
            (level(20, [12.0, 14.0], 5.0), Some(false)),
            (level(30, [10.0, 14.0], 5.0), Some(false)),
            (level(40, [5.0, 14.0], 5.0), None),
            (level(50, [5.0, 10.0 + 1e-4], 5.0), None),
            (level(80, [5.0, 10.0 + 9e-7], 5.0), None),
            (level(60, [-1.0, 11.0], 5.0), None),
            (level(70, [2.0, 8.0], 11.0), Some(false)),
        ];
        let of: Vec<&Ring> = rings.iter().map(|r| &r.0).collect();
        for out in [true, false] {
            let told = |rings: &[&Ring], budget: &mut Budget, stop: &Stop| {
                asked(&cube, out, rings, 1e-6, budget, stop)
            };
            let mut all = Budget::unlimited();
            let want: Vec<bool> = rings.iter().map(|r| r.1 == Some(out)).collect();
            assert_eq!(told(&of, &mut all, &stop), Ok(want), "{out}");
            for limit in 0..all.used() {
                let short = told(&of, &mut Budget::new(limit), &stop);
                assert_eq!(short, Err(OffsetError::Exhausted), "{limit}");
            }
            let used = |rings: &[&Ring]| {
                let mut all = Budget::unlimited();
                told(rings, &mut all, &stop).unwrap();
                all.used()
            };
            // The block's 24 corners by box and by edge, its 12 edges; then for each
            // loop a unit, two and its corners to lay it, its box, the 6 sides, a unit and its corners and a unit;
            // and one reading of the 6 sides for the two.
            let laying = 2 + 4;
            let (block, each, reading) = (24 + 24 + 12, 1 + laying + 4 + 6 + 1 + 4 + 1, 6 + 24);
            assert_eq!(used(&of[..1]), block + each + reading);
            // The second looks for its plane among one.
            assert_eq!(used(&of[..2]), block + 2 * each + 1 + reading);
            let set = Stop::new();
            set.set();
            let late = told(&of, &mut Budget::unlimited(), &set);
            assert_eq!(late, Err(OffsetError::Stopped));
        }
    }

    /// The block from `lo` to `hi`, as a raw offset.
    fn brick(lo: Vec3, hi: Vec3) -> Soup {
        let mut s = cube();
        let at = |t: f64, lo: f64, hi: f64| if t > 5.0 { hi } else { lo };
        for p in &mut s.points {
            *p = Vec3::new(
                at(p.x, lo.x, hi.x),
                at(p.y, lo.y, hi.y),
                at(p.z, lo.z, hi.z),
            );
        }
        let c = [-lo.z, hi.z, -lo.y, hi.y, -lo.x, hi.x];
        for (pl, c) in s.planes.iter_mut().zip(c) {
            pl.c = c;
        }
        s
    }

    fn ring(pts: Vec<Vec3>, n: Vec3) -> Ring {
        Ring {
            ids: (0..pts.len()).collect(),
            pts,
            src: Src::Face(FaceId::from_raw(9)),
            of: RegionId::OUTSIDE,
            n,
        }
    }

    fn told(soup: &Soup, out: bool, rings: &[&Ring], tol: f64) -> Vec<bool> {
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        asked(soup, out, rings, tol, &mut all, &stop).unwrap()
    }

    /// 2^30 out a loop of 1,600 corners stands 2.4e-5 over a block's top, and the sum of its corners' places
    /// is rounded by more. It is out of the block, whichever loop on its plane is asked first; and one as
    /// much under the top is in it.
    #[test]
    fn a_loop_far_out_is_not_moved_by_the_sum_of_its_corners() {
        let z = 1_073_741_825.0 + 511.0 / 4_194_304.0;
        let round = |z: f64| {
            let at = |k: u32| {
                let t = std::f64::consts::TAU * f64::from(k) / 1600.0;
                let (s, c) = scx_num::fmath::sin_cos(t);
                Vec3::new(5.0 + 2.0 * c, 5.0 + 2.0 * s, z)
            };
            ring((0..1600).map(at).collect(), Vec3::Z)
        };
        let top = |h: f64| brick(Vec3::new(0.0, 0.0, h - 10.0), Vec3::new(10.0, 10.0, h));
        let (far, mut other) = (round(z), level(5000, [6.5, 7.5], z));
        let (above, below) = (top(z - 0.000_024), top(z + 0.000_024));
        for rings in [[&far, &other], [&other, &far]] {
            assert_eq!(told(&above, true, &rings, 1e-5), [false; 2]);
            assert_eq!(told(&above, false, &rings, 1e-5), [true; 2]);
            assert_eq!(told(&below, true, &rings, 1e-5), [true; 2]);
            assert_eq!(told(&below, false, &rings, 1e-5), [false; 2]);
        }
        // Sharing a corner's number, the two are read once.
        other.ids = vec![0, 5001, 5002, 5003];
        assert_eq!(told(&above, true, &[&other, &far], 1e-5), [false; 2]);
        assert_eq!(told(&below, true, &[&other, &far], 1e-5), [true; 2]);
    }

    /// A rectangle that leans by 2e-4 over 6 comes up to the block's top at its high side. Touching it, it
    /// is in the block. Past it by less than the zone it is not told, as the top runs well inside
    /// it; nor under it by less than that beside a corner of the top that stands off its plane.
    #[test]
    fn a_shallow_crossing_is_a_cut() {
        let mut cube = cube();
        let lean = |d: f64| {
            let (low, high) = (10.0 - 2e-4, 10.0 + d);
            let pts = vec![
                Vec3::new(2.0, 2.0, low),
                Vec3::new(8.0, 2.0, high),
                Vec3::new(8.0, 8.0, high),
                Vec3::new(2.0, 8.0, low),
            ];
            let n = Vec3::new(low - high, 0.0, 6.0);
            ring(pts, n / n.length())
        };
        for (d, want) in [
            (0.0, true),
            (1e-9, false),
            (1e-6, false),
            (9e-6, false),
            (1e-5, false),
            (1.1e-5, false),
            (3e-5, false),
            (1e-3, false),
        ] {
            assert_eq!(told(&cube, true, &[&lean(d)], 1e-5), [want], "{d}");
            assert_eq!(told(&cube, false, &[&lean(d)], 1e-5), [false], "{d}");
        }
        cube.points[7].z -= 5e-6;
        assert_eq!(told(&cube, true, &[&lean(0.0)], 1e-5), [false]);
    }

    /// The same rectangle as the top of a box, its high corners touching the block's top and a hair off the
    /// plane of its own face. Laid on the plane through its first corner it crosses the block's top elsewhere
    /// than its corners say: with that plane 1e-7 over them the full reading finds a strip 0.003 wide.
    /// Whichever corner is first, and to either side, a loop is told to do nothing only where that
    /// reading finds nothing.
    #[test]
    fn a_loop_is_told_as_the_full_reading_lays_it() {
        let read_full = |d: f64, first: usize| {
            let (low, high) = (10.0 - 2e-4, 10.0);
            let feet = [(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0)];
            let tops = [low, high, high, low];
            let at = |i: usize| {
                let (x, y) = feet[i % 4];
                Vec3::new(x, y, if i < 4 { 0.0 } else { tops[i - 4] })
            };
            let side = |ids: Vec<usize>, n: Vec3| Ring {
                pts: ids.iter().map(|&i| at(i)).collect(),
                ids,
                ..ring(Vec::new(), n)
            };
            // The face's plane rises to `10 + d` where the corners are at 10.
            let n = Vec3::new(low - (10.0 + d), 0.0, 6.0);
            let top = side(
                (0..4).map(|i| 4 + (i + first) % 4).collect(),
                n / n.length(),
            );
            let mut rings = vec![side(vec![3, 2, 1, 0], -Vec3::Z)];
            for (i, n) in [-Vec3::Y, Vec3::X, Vec3::Y, -Vec3::X]
                .into_iter()
                .enumerate()
            {
                let next = (i + 1) % 4;
                rings.push(side(vec![i, next, 4 + next, 4 + i], n));
            }
            let mut soup = cube();
            let idle = told(&soup, true, &[&top], 1e-5)[0];
            let c = top.pts[0].dot(top.n);
            let (m, c) = canonical(Pl { n: top.n, c });
            rings.push(top);
            soup.given = Some(Given { out: true, rings });
            let group = super::super::Group {
                m,
                c,
                polys: Vec::new(),
                gap: 0.0,
            };
            let mut all = Budget::unlimited();
            let made = soup.faces_on(&group, 1e-5, &[], &mut all, &Stop::new());
            (idle, made.unwrap().faces.len())
        };
        for first in 0..4 {
            assert_eq!(read_full(0.0, first), (true, 0), "{first}");
            for d in [1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1.5e-7, 1e-6, 5e-6] {
                for d in [d, -d] {
                    let (idle, faces) = read_full(d, first);
                    assert!(!idle || faces == 0, "{d} {first}: {faces}");
                }
            }
            for d in [1e-7, -1e-7] {
                assert!(!read_full(d, first).0, "{d} {first}");
            }
        }
        assert_eq!(read_full(1e-7, 0), (false, 1));
    }

    /// The normal of planes that rise by one in 30,000.
    fn lean() -> Vec3 {
        let n = Vec3::new(-1.0, 0.0, 30_000.0);
        n / n.length()
    }

    /// The height at `x` of the plane that leans so, `d` over the block's top at x = 8.
    fn high(x: f64, d: f64) -> f64 {
        10.0 + (x - 8.0) / 30_000.0 + d
    }

    /// The loops of a profile in x and z drawn from `y` to `y2`: the sides `order` names by their first corners,
    /// then the two ends. A side has the normal `normals` gives it, or its own.
    fn drawn(
        profile: &[(f64, f64)],
        [y, y2]: [f64; 2],
        order: &[usize],
        normals: &BTreeMap<usize, Vec3>,
    ) -> Vec<Ring> {
        let m = profile.len();
        let side = |ids: Vec<usize>, n: Vec3| Ring {
            pts: ids
                .iter()
                .map(|&i| {
                    let (x, z) = profile[i % m];
                    Vec3::new(x, if i < m { y } else { y2 }, z)
                })
                .collect(),
            ids,
            ..ring(Vec::new(), n)
        };
        let mut rings: Vec<Ring> = order
            .iter()
            .map(|&i| {
                let k = (i + 1) % m;
                let ((x, z), (x2, z2)) = (profile[i], profile[k]);
                let own = Vec3::new(z2 - z, 0.0, x - x2);
                let n = normals.get(&i).copied();
                side(
                    vec![i, i + m, k + m, k],
                    n.unwrap_or_else(|| own / own.length()),
                )
            })
            .collect();
        rings.push(side((0..m).collect(), -Vec3::Y));
        rings.push(side((m..2 * m).rev().collect(), Vec3::Y));
        rings
    }

    /// A profile drawn from y = 0 to 10 as a raw offset.
    fn stock(profile: &[(f64, f64)]) -> Soup {
        let order: Vec<usize> = (0..profile.len()).collect();
        let rings = drawn(profile, [0.0, 10.0], &order, &BTreeMap::new());
        let mut soup = cube();
        soup.points = vec![ZERO; 2 * profile.len()];
        for (&id, &p) in rings.iter().flat_map(|r| r.ids.iter().zip(&r.pts)) {
            soup.points[id] = p;
        }
        let plane = |r: &Ring| Pl {
            n: r.n,
            c: r.pts[0].dot(r.n),
        };
        soup.planes = rings.iter().map(plane).collect();
        soup.on = (0..rings.len()).collect();
        let polys = (1..).zip(rings).map(|(i, r)| Poly {
            pts: r.ids,
            src: Src::Face(FaceId::from_raw(i)),
            of: RegionId::OUTSIDE,
        });
        soup.polys = polys.collect();
        soup
    }

    /// How many faces the full reading finds on `pl`, a plane without polygons; `None` where it refuses.
    fn faces_there(soup: &Soup, pl: Pl) -> Option<usize> {
        let group = super::super::Group {
            m: pl.n,
            c: pl.c,
            polys: Vec::new(),
            gap: 0.0,
        };
        let mut all = Budget::unlimited();
        let made = soup.faces_on(&group, 1e-5, &[], &mut all, &Stop::new());
        made.ok().map(|l| l.faces.len())
    }

    /// The planes without polygons that [`Soup::groups`] has, set against a plain pass over all the loops: they
    /// are planes of that, to the bit and in its order, and each it has besides is read and holds no face. With them,
    /// how many were left out.
    fn against_full(soup: &Soup, what: &str) -> (Vec<Pl>, usize) {
        let made = soup.groups(1e-5, &mut Budget::unlimited(), &Stop::new());
        let (mut raw, mut kept) = (Vec::new(), Vec::new());
        for g in made.unwrap() {
            let to = if g.polys.is_empty() {
                &mut kept
            } else {
                &mut raw
            };
            to.push(Pl { n: g.m, c: g.c });
        }
        let mut full: Vec<Pl> = Vec::new();
        for r in soup.given.iter().flat_map(|g| &g.rings) {
            let (n, c) = canonical(Pl {
                n: r.n,
                c: r.pts[0].dot(r.n),
            });
            let same = |a: &Pl| (a.n - n).max_dimension() <= SAME_DIR && (a.c - c).abs() <= 1e-5;
            if !raw.iter().chain(&full).any(same) {
                full.push(Pl { n, c });
            }
        }
        let (mut next, mut left) = (kept.iter().peekable(), 0);
        for pl in full {
            let it = |k: &&Pl| k.n == pl.n && k.c.to_bits() == pl.c.to_bits();
            if next.next_if(it).is_none() {
                left += 1;
                assert_eq!(faces_there(soup, pl), Some(0), "{what}: {pl:?}");
            }
        }
        assert!(next.next().is_none(), "{what}");
        (kept, left)
    }

    /// The constants of those of `planes` that are neither level nor upright.
    fn sloping(planes: &[Pl]) -> Vec<f64> {
        let on = planes
            .iter()
            .filter(|p| p.n.x.abs() > 1e-9 && p.n.z.abs() > 0.5);
        on.map(|p| p.c).collect()
    }

    /// Two treads of one solid that lean by one in 30,000 and lie on one plane but for a hair, `h` and `j`
    /// over the block's top at x = 8. The first is in the block and told to do nothing; where the second is not,
    /// it is read on the plane of the first, as the full reading has it, and not on its own: that finds a
    /// strip 0.003 wide where it should not, or misses it.
    #[test]
    fn a_loop_that_does_nothing_still_sets_the_plane() {
        for (h, j, needed, faces) in [
            (0.0, 0.0, false, 0),
            (1e-7, 0.0, true, 1),
            (0.0, 1e-7, true, 0),
            (-1e-7, 0.0, true, 0),
            (1e-7, 1e-7, true, 1),
            (1e-6, 0.0, true, 1),
            (0.0, 1e-6, true, 0),
        ] {
            let profile = [
                (2.0, 0.0),
                (8.0, 0.0),
                (8.0, high(8.0, j)),
                (5.0, high(5.0, j)),
                (5.0, 2.0),
                (4.0, 2.0),
                (4.0, high(4.0, h)),
                (2.0, high(2.0, h)),
            ];
            let normals = [(6, lean()), (2, lean())].into();
            let rings = drawn(&profile, [2.0, 8.0], &[6, 2, 0, 1, 3, 4, 5, 7], &normals);
            let own = rings[0].pts[0].dot(lean());
            let mut soup = cube();
            soup.given = Some(Given { out: true, rings });
            assert_eq!(
                faces_there(&soup, Pl { n: lean(), c: own }),
                Some(faces),
                "{h} {j}"
            );
            let (kept, _) = against_full(&soup, &format!("{h} {j}"));
            let want = if needed { vec![own] } else { vec![] };
            assert_eq!(sloping(&kept), want, "{h} {j}");
        }
    }

    /// Three such treads, `0`, `k` and `j` over: the last may be within the zone of the planes of both others, and
    /// is read on both. On that of the second, which by itself does nothing there, it has a strip 0.45 wide
    /// past the block's top (t2 1390Z).
    #[test]
    fn a_loop_is_read_on_every_plane_it_lies_on() {
        for (k, j, faces, needed) in [
            (1.5e-5, 7.5e-6, [0, 1], [true, true]),
            (1.5e-5, 3e-6, [0, 0], [true, false]),
            (1.5e-5, 12e-6, [0, 1], [false, true]),
            (1.49e-5, 7.5e-6, [0, 1], [true, true]),
        ] {
            let profile = [
                (2.0, 0.0),
                (8.0, 0.0),
                (8.0, high(8.0, j)),
                (6.0, high(6.0, j)),
                (6.0, 2.0),
                (5.0, 2.0),
                (5.0, high(5.0, k)),
                (4.0, high(4.0, k)),
                (4.0, 2.0),
                (3.0, 2.0),
                (3.0, high(3.0, 0.0)),
                (2.0, high(2.0, 0.0)),
            ];
            let normals = [10, 6, 2].map(|i| (i, lean())).into();
            let rings = drawn(
                &profile,
                [2.0, 8.0],
                &[10, 6, 2, 0, 1, 3, 4, 5, 7, 8, 9, 11],
                &normals,
            );
            let own = [0, 1].map(|i: usize| rings[i].pts[0].dot(lean()));
            let mut soup = cube();
            soup.given = Some(Given { out: true, rings });
            let there = own.map(|c| faces_there(&soup, Pl { n: lean(), c }));
            assert_eq!(there, faces.map(Some), "{k} {j}");
            let (kept, _) = against_full(&soup, &format!("{k} {j}"));
            let want = own.into_iter().zip(needed);
            let want: Vec<f64> = want.filter_map(|(c, n)| n.then_some(c)).collect();
            assert_eq!(sloping(&kept), want, "{k} {j}");
        }
    }

    /// A block's top falls by 1.6 zones to the mm from over the low side of a box's top, which it touches there,
    /// and from half a mm on by 1.45. It is under the box's top by less than the zone at that bend, and the
    /// full reading takes the bend onto the plane of that top: it has the block up to there, and a strip half a
    /// mm wide is left going in. With the bend on the plane, or 1.2 zones under it, there is none.
    #[test]
    fn a_bend_under_a_loop_is_taken_onto_its_plane() {
        for (bend, idle, faces) in [(0.5, false, 1), (0.0, true, 0), (0.75, true, 0)] {
            let z = |x: f64| 10.0 - 1.6e-5 * (x - 2.0);
            let at = 2.0 + bend;
            let raw = [
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, z(at) - 1.45e-5 * (10.0 - at)),
                (at, z(at)),
                (0.0, z(0.0)),
            ];
            let mut soup = stock(&raw);
            assert!(soup.closed());
            let boxed = [(2.0, -1.0), (8.0, -1.0), (8.0, 10.0), (2.0, 10.0)];
            let rings = drawn(&boxed, [2.0, 8.0], &[2, 0, 1, 3], &BTreeMap::new());
            let top = canonical(Pl {
                n: rings[0].n,
                c: 10.0,
            });
            let top = Pl { n: top.0, c: top.1 };
            assert_eq!(told(&soup, false, &[&rings[0]], 1e-5), [idle], "{bend}");
            soup.given = Some(Given { out: false, rings });
            assert_eq!(faces_there(&soup, top), Some(faces), "{bend}");
            against_full(&soup, &format!("{bend}"));
        }
    }

    /// Whether [`Soup::groups`] has the level plane at 0, and how many faces the full reading finds there.
    fn at_the_level(soup: &Soup, what: &str) -> (bool, Option<usize>) {
        let level = Pl { n: Vec3::Z, c: 0.0 };
        let (kept, _) = against_full(soup, what);
        let there = kept.iter().any(|p| p.n == level.n && p.c.abs() < 1e-9);
        (there, faces_there(soup, level))
    }

    /// A wall as tall as `h` that leans by `k` over a small box well inside the block (t2 1392D). Leaning less than
    /// 1e-9 it covers a strip that is wide of the box's side: read without it that was no stock, a face or a
    /// refusal. The block's cut with the plane tells that it stands there, whatever the wall does, and the plane is left out but where the box is two zones from the wall.
    #[test]
    fn a_tall_wall_that_leans_a_hair_covers_what_is_under_it() {
        for h in [1e5, 2e5, 1e6, 1e7] {
            for k in [0.0, 8e-10, 9.99e-10, 1.001e-9, 1.2e-9] {
                let raw = [(-10.0 * k, -10.0), (10.0, -10.0), (10.0, h), (k * h, h)];
                let (x, x2) = (2e-10 * h, 6e-10 * h);
                let small = [(x, -2.0), (x2, -2.0), (x2, 0.0), (x, 0.0)];
                let mut soup = stock(&raw);
                let rings = drawn(&small, [2.0, 8.0], &[0, 1, 2, 3], &BTreeMap::new());
                soup.given = Some(Given { out: true, rings });
                let what = format!("{h} {k}");
                assert_eq!(at_the_level(&soup, &what), (h < 2e5, Some(0)), "{what}");
                // The faces going in, the box is all that is left, and its top is a face, 4 zones wide or more.
                soup.given.as_mut().unwrap().out = false;
                assert_eq!(at_the_level(&soup, &what), (true, Some(1)), "{what}");
            }
        }
    }

    /// The square brick about Z from `z` to `z2`, `half` as wide at its foot, its sides leaning out by `k`.
    fn flared(half: f64, [z, z2]: [f64; 2], k: f64) -> Soup {
        let mut s = brick(Vec3::new(-half, -half, z), Vec3::new(half, half, z2));
        let top = half + (z2 - z) * k;
        for p in s.points.iter_mut().filter(|p| p.z == z2) {
            *p = Vec3::new(top.copysign(p.x), top.copysign(p.y), z2);
        }
        for pl in s.planes.iter_mut().skip(2) {
            pl.n.z = -k;
            pl.c -= k * z;
        }
        s
    }

    /// `s` with the polygons of `more` beside its own.
    fn beside(mut s: Soup, more: Soup) -> Soup {
        let (points, planes) = (s.points.len(), s.planes.len());
        s.points.extend(more.points);
        s.planes.extend(more.planes);
        s.on.extend(more.on.iter().map(|k| k + planes));
        for mut p in more.polys {
            for id in &mut p.pts {
                *id += points;
            }
            s.polys.push(p);
        }
        s
    }

    /// Half as wide as the bricks over the box in [`over_a_box`]: a side of each is over one of the places the box's
    /// top is read at, but for the first.
    const OVER: [f64; 5] = [0.4375, 0.425, 0.4625, 0.45, 0.475];

    /// A box under a brick of `half` that leans by `k`, and upright ones over it, `halves` wide (t2 1393B).
    fn over_a_box(half: f64, k: f64, halves: &[f64], out: bool) -> Soup {
        let mut soup = flared(half, [1.0, 31.0], k);
        for (z, &half) in (0_u32..).map(|i| f64::from(33 + 2 * i)).zip(halves) {
            soup = beside(soup, flared(half, [z, z + 1.0], 0.0));
        }
        let low = brick(Vec3::new(-0.5, -0.5, -2.0), Vec3::new(0.5, 0.5, 0.0));
        let rings = low.polys.iter().zip(&low.planes).map(|(p, pl)| Ring {
            ids: p.pts.clone(),
            ..ring(p.pts.iter().map(|&i| low.points[i]).collect(), pl.n)
        });
        let rings = rings.collect();
        soup.given = Some(Given { out, rings });
        soup
    }

    /// Seen from above the only place clear of all the sides is in the strip of the leaning ones, 1e-8 from their
    /// edges: read without them that was stock, and a face of a body where the box and the bricks have
    /// nothing in common (t2 1393B). Upright, leaning enough to be read or without the bricks above, never.
    /// The faces going out, the box's top is a face, all of them.
    #[test]
    fn a_place_in_the_strip_of_a_leaning_wall_is_read_with_it() {
        for k in [0.0, 4e-10, 8e-10, 9.99e-10, 1.001e-9, 1.2e-9] {
            for halves in [&OVER[..], &[]] {
                let what = format!("{k} {}", halves.len());
                let made = |out: bool| over_a_box(0.375 - 1e-8, k, halves, out);
                assert_eq!(
                    at_the_level(&made(false), &what),
                    (false, Some(0)),
                    "{what}"
                );
                assert_eq!(at_the_level(&made(true), &what), (true, Some(1)), "{what}");
            }
        }
    }

    /// One leaning side of one block over a quarter of the box's top: a piece of its outline was read as stock on
    /// one side alone, and the reading refused (t2 1393B). With the block's other side a hair on it did not.
    #[test]
    fn a_strip_over_one_side_of_a_box_is_no_refusal() {
        let x = -0.25 + 4e-8;
        for k in [0.0, 8e-10, 9.99e-10, 1.001e-9, 1.2e-9] {
            for by in [0.125, 0.10] {
                let l = x + by;
                let mut soup = stock(&[(l, 1.0), (0.0, 1.0), (100.0 * k, 101.0), (l, 101.0)]);
                let low = [(x, -2.0), (x + 1.0, -2.0), (x + 1.0, 0.0), (x, 0.0)];
                let rings = drawn(&low, [2.0, 8.0], &[0, 1, 2, 3], &BTreeMap::new());
                soup.given = Some(Given { out: false, rings });
                let what = format!("{k} {by}");
                assert_eq!(at_the_level(&soup, &what), (false, Some(0)), "{what}");
                soup.given.as_mut().unwrap().out = true;
                assert_eq!(at_the_level(&soup, &what), (true, Some(1)), "{what}");
            }
        }
    }

    /// The faces the full reading finds on the level plane at 0, each by how many loops it has.
    fn loops_there(soup: &Soup, what: &str) -> Vec<usize> {
        let group = super::super::Group {
            m: Vec3::Z,
            c: 0.0,
            polys: Vec::new(),
            gap: 0.0,
        };
        let mut all = Budget::unlimited();
        let made = soup.faces_on(&group, 1e-5, &[], &mut all, &Stop::new());
        let Ok(made) = made else {
            panic!("{what}: refused")
        };
        made.faces.iter().map(|f| f.loops.len()).collect()
    }

    /// A pyramid of `n` sides about the upright line through `(x, y)`, as far under the level as over it, where it is
    /// `r` wide from that line to a corner.
    fn pyramid([x, y]: [f64; 2], r: f64, h: f64, n: usize) -> Soup {
        let k = r / h;
        let at = |i: f64| scx_num::fmath::sin_cos(std::f64::consts::TAU * i / n as f64);
        let mut s = cube();
        s.points = (0..n)
            .map(|i| at(i as f64))
            .map(|(s, c)| Vec3::new(x + 2.0 * r * c, y + 2.0 * r * s, -h))
            .collect();
        let apex = Vec3::new(x, y, h);
        s.points.push(apex);
        let flat = scx_num::fmath::cos(std::f64::consts::PI / n as f64);
        s.planes = vec![Pl { n: -Vec3::Z, c: h }];
        s.planes.extend((0..n).map(|i| {
            let (s, c) = at(i as f64 + 0.5);
            let n = Vec3::new(c, s, k * flat);
            Pl { n, c: n.dot(apex) }
        }));
        let sides = (0..n).map(|i| vec![i, (i + 1) % n, n]);
        let polys = [(0..n).rev().collect()].into_iter().chain(sides);
        s.polys = (1..)
            .zip(polys)
            .map(|(i, pts)| Poly {
                pts,
                src: Src::Face(FaceId::from_raw(i)),
                of: RegionId::OUTSIDE,
            })
            .collect();
        s.on = (0..=n).collect();
        s
    }

    /// A box `half` wide about Z under the level, and `raw` with it, the faces going in, then out.
    fn in_and_out(raw: &mut Soup, half: f64, what: &str) -> [Vec<usize>; 2] {
        raw.given = over_a_box(half, 0.0, &[], true).given;
        for r in &mut raw.given.as_mut().unwrap().rings {
            for p in &mut r.pts {
                (p.x, p.y) = (p.x * 2.0 * half, p.y * 2.0 * half);
            }
        }
        let out = loops_there(raw, what);
        raw.given.as_mut().unwrap().out = false;
        [loops_there(raw, what), out]
    }

    /// Pyramids whose cut with the box's top is a ring of sides under the zone, 18 and 4 zones across (t2 1394W). Going
    /// in, each leaves its own patch of the top, and going out a hole in it. The ring was dropped side by side, and
    /// the box's top was read from a place in it or beside it, as a brick far above that adds nothing had
    /// it: no patch and no hole, a refusal, or the whole top given to the patches.
    #[test]
    fn a_ring_of_sides_under_the_zone_is_there_with_a_brick_far_above_or_none() {
        let quarter = |[x, y]: [f64; 2]| [[x, y], [-y, x], [-x, -y], [y, -x]];
        // The box, how far out the pyramids stand, their size, their sides, those of a control, and the brick.
        for (half, by, r, n, fewer, brick) in [
            (0.5, 0.375, 9e-5, 64, 32, [2e5, 3.02e7]),
            (0.02, 0.015, 2e-5, 16, 8, [3e4, 1.23e6]),
        ] {
            for (n, k, aside) in [
                (n, 8e-10, 0.0),
                (fewer, 8e-10, 0.0),
                (n, 1.1e-9, 0.0),
                (n, 8e-10, 4e-4),
            ] {
                for count in [1, 4] {
                    let places = quarter([by, aside]).into_iter().take(count);
                    let each = places.map(|at| pyramid(at, r, r / k, n));
                    let mut soup = each.reduce(beside).unwrap();
                    for far in [false, true] {
                        if far {
                            soup = beside(soup, flared(1.5, brick, 8e-10));
                        }
                        let what = format!("{n} {k} {aside} {count} {far}");
                        let made = in_and_out(&mut soup, half, &what);
                        assert_eq!(made, [vec![1; count], vec![1 + count]], "{what}");
                    }
                }
            }
        }
    }

    /// How many rings are drawn.
    const RINGS: u32 = 1_000;

    /// Rings of 3 to 200 sides drawn at random, 6 to 200 zones across, turned, in the box's top or over its side:
    /// read alike with a brick far above that covers nothing, leaning or not. One in the top is a patch, and
    /// a hole of the same.
    #[test]
    fn a_ring_drawn_at_random_is_there_whatever_is_above() {
        let mut draw = scx_base::hash::Rng::new(1394);
        let mut some = move || draw.next_f64();
        for i in 0..RINGS {
            let r = 3e-5 * scx_num::fmath::powf(30.0, some());
            let n = 3 + (some() * some() * 197.0) as usize;
            let inside = some() < 0.7;
            let x = if inside {
                (some() - 0.5) * 0.9
            } else {
                0.5 + (some() - 0.5) * 2.0 * r
            };
            let at = [x, (some() - 0.5) * 0.9];
            let mut soup = pyramid(at, r, r / (some() * 1.1e-9), n);
            let turn = some();
            let (s, c) = scx_num::fmath::sin_cos(turn);
            let round = |v: Vec3| {
                let (x, y) = (v.x - at[0], v.y - at[1]);
                Vec3::new(at[0] + c * x - s * y, at[1] + s * x + c * y, v.z)
            };
            soup.points.iter_mut().for_each(|p| *p = round(*p));
            for (pl, poly) in soup.planes.iter_mut().zip(&soup.polys) {
                pl.n = round(pl.n + Vec3::new(at[0], at[1], 0.0)) - Vec3::new(at[0], at[1], 0.0);
                pl.c = pl.n.dot(soup.points[poly.pts[0]]);
            }
            let what = format!("{i} {r:e} {n} {at:?} {turn}");
            let alone = in_and_out(&mut soup, 0.5, &what);
            if inside {
                assert_eq!(alone, [vec![1], vec![2]], "{what}");
            }
            let mut soup = beside(soup, flared(1.5, [1e12, 1e12 + 3e7], some() * 1e-9));
            assert_eq!(in_and_out(&mut soup, 0.5, &what), alone, "{what}");
        }
    }

    /// A polygon joined to a plane it is a hair over the zone off, by rounding: its corners are on the plane for the
    /// walls beside it as well, and the cut closes.
    #[test]
    fn the_corners_of_a_joined_polygon_are_on_the_plane_for_its_neighbours() {
        for off in [0.0, 1e-5, 1.1e-5] {
            for off in [off, -off] {
                let top = super::super::Group {
                    m: Vec3::Z,
                    c: 10.0 + off,
                    polys: vec![1],
                    gap: 0.0,
                };
                let mut all = Budget::unlimited();
                let made = cube().faces_on(&top, 1e-5, &[], &mut all, &Stop::new());
                assert_eq!(made.ok().map(|l| l.faces.len()), Some(1), "{off}");
            }
        }
    }

    /// How many boxes under leaning bricks are drawn.
    const LEANING: u32 = 1_000;

    /// Such boxes and bricks drawn at random and turned: the leaning one's foot a hair to either side of a place the
    /// top is read at, the others' sides over the other places to a hair or not at all. By what the bodies are the
    /// box's top is one face where the faces go out, and none where they go in.
    #[test]
    fn a_box_under_leaning_bricks_has_the_top_it_has() {
        let mut draw = scx_base::hash::Rng::new(1393);
        let mut some = move || draw.next_f64();
        let places = [0.375, 0.4375, 0.425, 0.4625, 0.45, 0.475];
        for i in 0..LEANING {
            let k = some() * 1.1e-9;
            let mut hair = || {
                let size = scx_num::fmath::powf(10.0, -17.0 + 9.5 * some());
                if some() < 0.5 { size } else { -size }
            };
            let first = places[i as usize % 6];
            let half = first - 15.0 * k + hair();
            let halves: Vec<f64> = places
                .iter()
                .filter(|&&p| p != first)
                .map(|p| if i % 3 == 0 { *p } else { p + hair() })
                .collect();
            let mut soup = over_a_box(half, k, &halves, i % 2 == 0);
            let turn = if i % 4 < 2 { 0.0 } else { some() * 6.0 };
            let (s, c) = scx_num::fmath::sin_cos(turn);
            let round = |v: Vec3| Vec3::new(c * v.x - s * v.y, s * v.x + c * v.y, v.z);
            soup.points.iter_mut().for_each(|p| *p = round(*p));
            soup.planes.iter_mut().for_each(|p| p.n = round(p.n));
            for r in &mut soup.given.as_mut().unwrap().rings {
                r.n = round(r.n);
                r.pts.iter_mut().for_each(|p| *p = round(*p));
            }
            let what = format!("{i} {k:e} {half} {turn}");
            let want = i % 2 == 0;
            let made = at_the_level(&soup, &what);
            assert_eq!(made, (want, Some(usize::from(want))), "{what}");
        }
    }

    /// Two boxes on one level under or over a ridge of the block that both touch, their ends and the ridge
    /// apart by about 63 of 64 parts of a zone, where the full reading joins them: to either side of that
    /// limit, and of the whole zone. No plane left out holds a face, in as many as are drawn here.
    #[test]
    fn ends_joined_over_a_touch_are_read_alike() {
        let mut draw = scx_base::hash::Rng::new(1392);
        let mut some = move || draw.next_f64();
        let mut told_there = 0;
        for i in 0..RIDGES {
            let (over, out) = (some() < 0.5, some() < 0.5);
            let away = if over { 1.0 } else { -1.0 };
            let near = [
                0.0, 0.5, 0.96, 0.98, 0.984, 0.985, 0.99, 0.995, 0.999, 1.0, 1.001, 1.02,
            ];
            let mut gap = || near[(some() * 12.0) as usize] * 1e-5;
            let (d, y, y2) = (gap(), gap(), gap());
            let falls = [some(), some()].map(|r| scx_num::fmath::powf(10.0, -4.8 + 4.8 * r));
            let ridge = 2.0 + (some() - 0.7) * 2e-7;
            let top = 10.0;
            let ends = [
                (0.0, top + away * falls[0] * ridge),
                (ridge, top),
                (10.0, top + away * falls[1] * (10.0 - ridge)),
            ];
            let mut raw = ends.to_vec();
            if over {
                raw.extend([(10.0, 40.0), (0.0, 40.0)]);
            } else {
                raw.reverse();
                raw.extend([(0.0, -20.0), (10.0, -20.0)]);
            }
            let boxed = |x: f64, x2: f64| [(x, 9.0), (x2, 9.0), (x2, top), (x, top)];
            let own = BTreeMap::new();
            let mut rings = drawn(&boxed(2.0, 8.0), [2.0, 8.0], &[2, 0, 1, 3], &own);
            let other = [2.0 + y, 8.0 - y2];
            for mut r in drawn(&boxed(0.5, 2.0 - d), other, &[2, 0, 1, 3], &own) {
                for id in &mut r.ids {
                    *id += 100;
                }
                rings.push(r);
            }
            if some() < 0.5 {
                rings.rotate_left(6);
            }
            let mut soup = stock(&raw);
            let tops = [&rings[0], &rings[6]];
            told_there += usize::from(told(&soup, out, &tops, 1e-5) == [true; 2]);
            soup.given = Some(Given { out, rings });
            against_full(&soup, &format!("{i} {over} {out} {d:e} {y:e} {y2:e}"));
        }
        assert!(told_there > 100, "{told_there}");
    }

    /// How many ridges are drawn.
    const RIDGES: u32 = 2_000;

    /// Such blocks drawn at random: under the box's top or over it, falling away from the line they touch it on
    /// by a few zones to the mm, with one to three bends, the faces going out or in. No plane left out holds a
    /// face, and many are left out whose block touches the box's top.
    #[test]
    fn no_plane_over_bends_is_left_out_with_a_face_on_it() {
        let mut draw = scx_base::hash::Rng::new(11_837);
        let mut some = move || draw.next_f64();
        let mut told_there = 0;
        for i in 0..BENDS {
            let (over, out) = (some() < 0.5, some() < 0.5);
            let away = if over { 1.0 } else { -1.0 };
            let slope = (1.3 + some()) * 1e-5;
            let (mut x, mut z) = (2.0 + some() * 0.8, 0.0);
            z += slope * (x - 2.0);
            let mut line = vec![(0.0, -2.0 * slope), (x, z)];
            for _ in 0..(some() * 3.0) as usize {
                let to = x + 0.1 + some();
                z += (1.2 + 0.6 * some()) * 1e-5 * (to - x);
                x = to;
                line.push((x, z));
            }
            line.push((10.0, z + (1.2 + some()) * 1e-5 * (10.0 - x)));
            let mut raw: Vec<(f64, f64)> =
                line.iter().map(|&(x, z)| (x, 10.0 + away * z)).collect();
            if over {
                raw.extend([(10.0, 20.0), (0.0, 20.0)]);
            } else {
                raw.reverse();
                raw.extend([(0.0, 0.0), (10.0, 0.0)]);
            }
            let mut soup = stock(&raw);
            let boxed = [(2.0, 5.0), (8.0, 5.0), (8.0, 10.0), (2.0, 10.0)];
            let rings = drawn(&boxed, [2.0, 8.0], &[2, 0, 1, 3], &BTreeMap::new());
            told_there += usize::from(told(&soup, out, &[&rings[0]], 1e-5)[0]);
            soup.given = Some(Given { out, rings });
            against_full(&soup, &format!("{i} {over} {out}"));
        }
        assert!(told_there > 50, "{told_there}");
    }

    /// How many blocks with bends are drawn.
    const BENDS: u32 = 2_000;

    /// Two to five nearly level treads of one solid, each a step of 0.1 to 3 zones from the one before, near a
    /// block's top or well under it, the sides in any order and each from any corner, the faces going out or in.
    /// The block's top may be bent.
    /// Some treads lean a hair more than the others, so that they lie within the zone of a plane that is not
    /// theirs by its normal, and some have a corner off their plane. No plane left out holds a face.
    #[test]
    fn no_plane_of_near_treads_is_left_out_with_a_face_on_it() {
        let mut draw = scx_base::hash::Rng::new(1390);
        let mut some = move || draw.next_f64();
        let (mut kept, mut left, mut held, mut refused) = (0, 0, 0, 0);
        for i in 0..NEAR_TREADS {
            let treads = 2 + (some() * 4.0) as usize;
            let slope = [0.0, 1.0 / 30_000.0, 1e-3, -1.0 / 30_000.0][(some() * 4.0) as usize];
            let mut d = [0.0, -1e-5, 1e-5, -1e-3][(some() * 4.0) as usize] * some();
            let wide = 6.0 / (2 * treads - 1) as f64;
            // From the right: each tread's two corners, then the slot after it.
            let mut profile = vec![(2.0, 0.0), (8.0, 0.0)];
            let mut normals: BTreeMap<usize, Vec3> = BTreeMap::new();
            for t in 0..treads {
                let x = 8.0 - 2.0 * wide * t as f64;
                let x2 = if t + 1 == treads { 2.0 } else { x - wide };
                let more = if some() < 0.3 {
                    (some() - 0.5) * 1e-5
                } else {
                    0.0
                };
                let at = |x: f64| 10.0 + (x - 8.0) * slope + (x - x2) * more + d;
                let n = Vec3::new(-slope - more, 0.0, 1.0);
                normals.insert(profile.len(), n / n.length());
                let off = if some() < 0.2 {
                    (some() - 0.5) * 3e-7
                } else {
                    0.0
                };
                profile.extend([(x, at(x)), (x2, at(x2) + off)]);
                if t + 1 < treads {
                    profile.extend([(x2, 2.0), (x2 - wide, 2.0)]);
                }
                let step = (0.1 + 2.9 * some()) * 1e-5;
                d += if some() < 0.5 { step } else { -step };
            }
            let mut order: Vec<usize> = (0..profile.len()).collect();
            for k in (1..order.len()).rev() {
                order.swap(k, (some() * (k + 1) as f64) as usize);
            }
            let mut rings = drawn(&profile, [2.0, 8.0], &order, &normals);
            for r in &mut rings {
                let by = (some() * r.pts.len() as f64) as usize;
                r.pts.rotate_left(by);
                r.ids.rotate_left(by);
            }
            for k in (1..rings.len()).rev() {
                rings.swap(k, (some() * (k + 1) as f64) as usize);
            }
            // The block's top is level, or falls and rises by a few zones, often from a corner of a tread.
            let mut soup = if some() < 0.4 {
                cube()
            } else {
                let mut top = vec![
                    (0.0, 0.0),
                    (10.0, 0.0),
                    (10.0, 10.0 + (some() - 0.5) * 1e-4),
                ];
                let (x, z) = profile[2 + (some() * (profile.len() - 2) as f64) as usize];
                let z = if z > 5.0 { z } else { 10.0 };
                let falls = [some(), some()].map(|r| (r - 0.5) * 6e-5);
                let to = [x - 0.2 - some(), x + 0.2 + some()].map(|x| x.clamp(0.5, 9.5));
                top.push((to[1], z + falls[0] * (to[1] - x)));
                if some() < 0.5 {
                    top.push((x, z));
                    top.push((to[0], z + falls[1] * (to[0] - x)));
                } else {
                    top.push((to[0], z + falls[0] * (to[0] - x)));
                }
                top.push((0.0, 10.0 + (some() - 0.5) * 1e-4));
                stock(&top)
            };
            let out = some() < 0.6;
            soup.given = Some(Given { out, rings });
            let (on, none) = against_full(&soup, &format!("{i} {out}"));
            for &pl in &on {
                match faces_there(&soup, pl) {
                    Some(n) => held += usize::from(n > 0),
                    None => refused += 1,
                }
            }
            kept += on.len();
            left += none;
        }
        assert!(held > 1000 && left > 1000, "{kept} {held} {refused} {left}");
    }

    /// How many bodies of near treads are drawn.
    const NEAR_TREADS: u32 = 1_000;

    /// Two solids that close only together: neither's winding number is whole, and nothing is told of
    /// either. A third that closes by itself is told.
    #[test]
    fn a_solid_that_does_not_close_by_itself_is_not_told() {
        let mut soup = cube();
        let [left, whole] = [1, 2].map(RegionId::from_raw);
        soup.polys[0].of = left;
        let second = cube().polys.into_iter().map(|p| Poly { of: whole, ..p });
        soup.polys.extend(second);
        soup.on.extend(0..6);
        assert!(soup.closed());
        for (of, want) in [(RegionId::OUTSIDE, false), (left, false), (whole, true)] {
            let mut inner = level(0, [2.0, 8.0], 5.0);
            inner.of = of;
            assert_eq!(told(&soup, true, &[&inner], 1e-6), [want]);
        }
    }

    /// Loops drawn at random, level and leaning, near the sides of a block that is turned and set far out,
    /// their corners a few zones to either side of the planes. One told to do nothing going out has every
    /// corner in the block but for a 64th of a zone, and going in has no point of its hull in it.
    #[test]
    fn no_loop_near_a_side_is_told_wrongly() {
        let mut draw = scx_base::hash::Rng::new(11_837);
        let mut some = move || draw.next_f64();
        let (tol, mut told_in, mut told_out) = (1e-5, 0, 0);
        for i in 0..40_000_u32 {
            let far = [0.0, 1e3, 1e5, 1e7][(i % 4) as usize];
            let o = Vec3::new(some() - 0.5, some() - 0.5, some() - 0.5) * (2.0 * far);
            let t = if i % 8 < 4 { 0.0 } else { some() };
            let (s, c) = scx_num::fmath::sin_cos(t);
            // Turned about z, then about x.
            let turn = |p: Vec3| {
                let p = Vec3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z);
                Vec3::new(p.x, c * p.y - s * p.z, s * p.y + c * p.z)
            };
            let mut soup = cube();
            for p in &mut soup.points {
                *p = o + turn(*p);
            }
            for (pl, poly) in soup.planes.iter_mut().zip(&soup.polys) {
                pl.n = turn(pl.n);
                pl.c = pl.n.dot(get(&soup.points, poly.pts[0], ZERO));
            }
            // A corner on the bottom or the top of the box the loop is drawn in, or a hair to a side of it.
            let hair = |r: f64| (r - 0.5) * [0.0, 1e-8, 4e-6, 4e-5, 1.0][(i / 8 % 5) as usize];
            let end = |r: f64| if r < 0.5 { 0.0 } else { 10.0 };
            let (a, b) = (some() * 4.0, 6.0 + some() * 4.0);
            let base = end(some());
            let heights = [
                base + hair(some()),
                base + hair(some()),
                if some() < 0.5 { base } else { 5.0 } + hair(some()),
            ];
            let b = if some() < 0.3 { 10.0 + hair(some()) } else { b };
            // Three corners set the plane, and the fourth is on it.
            let [p, q, r] = [
                Vec3::new(a, a, heights[0]),
                Vec3::new(b, a, heights[1]),
                Vec3::new(b, b, heights[2]),
            ];
            let own = [p, q, r, p + (r - q)];
            let n = (q - p).cross(r - q);
            let loop_ = ring(own.map(|p| o + turn(p)).to_vec(), turn(n / n.length()));
            // How far in the block a place is, by its planes: less than none outside.
            let deep = |p: Vec3| {
                let to = soup.planes.iter().map(|pl| pl.c - pl.n.dot(p));
                to.fold(f64::INFINITY, f64::min)
            };
            let slack = tol / 64.0 + 1e-15 * far * 8.0;
            if told(&soup, true, &[&loop_], tol)[0] {
                told_in += 1;
                let least = loop_.pts.iter().map(|&p| deep(p)).fold(1.0, f64::min);
                assert!(least >= -slack, "{i}: {least:e}");
            }
            if told(&soup, false, &[&loop_], tol)[0] {
                told_out += 1;
                let [p, q, _, r] = loop_.pts[..] else {
                    unreachable!()
                };
                for k in 0..=20 {
                    for l in 0..=20 {
                        let to = [k, l].map(|k| f64::from(k) / 20.0);
                        let at = p + (q - p) * to[0] + (r - p) * to[1];
                        assert!(deep(at) <= slack, "{i}: {:e}", deep(at));
                    }
                }
            }
        }
        assert!(told_in > 1000 && told_out > 300, "{told_in} {told_out}");
    }

    /// With one plane to ask about, the loops on planes of the raw offset are gathered as they are paid for.
    #[test]
    fn many_loops_beside_one_plane_are_paid_as_they_are_gathered() {
        let one = level(0, [2.0, 8.0], 5.0);
        let many: Vec<Ring> = (0..5 * CORNERS)
            .map(|_| level(4, [0.0, 10.0], 10.0))
            .collect();
        let (plane, mut seen) = ([canonical_of(&one)], 0);
        let mut short = Budget::new(1500);
        let rings = many.iter().inspect(|_| seen += 1);
        let made = laid(&plane, rings, 1e-6, &mut short, &Stop::new());
        assert_eq!(
            (made.err(), seen),
            (Some(OffsetError::Exhausted), CORNERS + 1)
        );
    }

    fn canonical_of(ring: &Ring) -> Pl {
        let (n, c) = canonical(Pl {
            n: ring.n,
            c: ring.pts[0].dot(ring.n),
        });
        Pl { n, c }
    }

    /// A stop that comes while one long loop is walked is heard within [`CORNERS`] of its corners, and the
    /// walk is paid as it goes.
    #[test]
    fn a_long_loop_is_paid_and_heard_on_the_way() {
        let n = 5 * CORNERS;
        let (stop, mut read) = (Stop::new(), 0);
        let made = walk(0..n, &mut Budget::unlimited(), &stop, |i| {
            read += 1;
            if i == 1500 {
                stop.set();
            }
        });
        assert_eq!((made, read), (Err(OffsetError::Stopped), 2 * CORNERS));
        let (mut short, mut read) = (Budget::new(1500), 0);
        let made = walk(0..n, &mut short, &Stop::new(), |_| read += 1);
        assert_eq!((made, read), (Err(OffsetError::Exhausted), CORNERS));
        // Every walk over a loop goes by it: no more of a long one is paid at once.
        let round = |k: usize| {
            let (s, c) = scx_num::fmath::sin_cos(std::f64::consts::TAU * k as f64 / n as f64);
            Vec3::new(5.0 + 5.0 * c, 5.0 + 5.0 * s, 5.0)
        };
        let long = ring((0..n).map(round).collect(), Vec3::Z);
        let cube = cube();
        let ask = |budget: &mut Budget| asked(&cube, true, &[&long], 1e-6, budget, &Stop::new());
        let mut all = Budget::unlimited();
        assert_eq!(ask(&mut all), Ok(vec![true]));
        for part in 1..60 {
            let limit = all.used() * part / 60;
            let mut short = Budget::new(limit);
            assert_eq!(ask(&mut short), Err(OffsetError::Exhausted));
            assert!(short.used() <= limit + 1);
        }
    }
}
