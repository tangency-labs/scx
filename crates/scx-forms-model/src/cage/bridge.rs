// Written for solidcorex. Apache-2.0.
//! Bridge: the rings of points between two openings of a cage, for a bridge of several rows
//! of faces.
//!
//! The caller says which point of the first opening goes with which point of the second. Each
//! such pair is a strand, and a twist is a shifted pairing. A strand is the cubic with given
//! ends and end tangents. With `c` the chord from the first point to the second, `m0` and `m1`
//! the tangents at the two ends and `t` from 0 to 1:
//!
//! `p(t) = p0 + c t²(3 − 2t) + m0 t(1 − t)² − m1 t²(1 − t)`
//!
//! The rings lie at equal steps of `t`. Where both tangents are the chord, the three terms add
//! up to `c t`: the straight strand, evenly divided.
//!
//! So that the cage runs on across the rim, a tangent follows the faces there. Let `d0` be the
//! unit direction in which the faces run out over the rim at the first point, `d1` the same at
//! the second, and `L` the chord's length. A strand that follows the faces fully leaves along
//! `d0` and arrives against `d1`, at the chord's length. `blend` mixes that with the chord:
//!
//! `m0 = (1 − blend) c + blend L d0`, `m1 = (1 − blend) c − blend L d1`
//!
//! A full tangent square to the chord carries the strand sideways: by `t(1 − t)² L` from one
//! end, at most `4/27 L`, a third of the way along; and by `t(1 − t) L` where both ends do the
//! same, at most `L/4`, halfway. So a bridge between flat walls is narrower than its openings,
//! and a long one would turn inside out. For openings 2 x 2 wide, whose corners lie `√2` from the
//! axis, that is from `L = 4√2 = 5.66` on between two walls, and from `27/4 √2 = 9.55` on between
//! a wall and a tube. A smaller `blend` carries the strands less far aside.
//!
//! **Rings that turn over are refused.** Two strands are beside each other where their points on
//! either opening share a rim edge. On every ring the way from one to the other must not point
//! against the way between the two straight strands there. At a `blend` of 0 the two ways are the
//! same, so a smaller `blend` always helps.
//!
//! **Strands that a twist leads across each other are refused too**, also where they meet between
//! two rings. The faces of a row run straight from ring to ring, and so do the strands on them. So
//! the way from a strand to the one beside it is followed along each row, from the first opening
//! over the rings to the second, and measured against the width without a twist: the distance of
//! the two strands on the one opening going over evenly into that on the other. Where it is a tenth
//! of that or less, the two are taken as meeting. The number of rows doesn't matter for this.
//!
//! A pairing shifted by half a turn leads every strand to the other side of the axis, and all of
//! them meet in one point: halfway between equal openings, nearer the smaller one between unequal
//! ones. A pairing turned by the angle `a` brings straight strands to `cos(a/2)` of the width: 0.71
//! for a square shifted by one corner, 0.5 for a triangle. So a tenth is a turn of about 168
//! degrees, and no pairing but one close to half a turn is lost.
//!
//! In a handle, which leaves a wall and comes back to it, the straight strands cross as well, but
//! the outer ones rise higher than the inner ones. So a bridge is only refused as crossing where
//! both the straight strands and the strands themselves meet. A single row has no ring that could
//! rise: a handle needs two rows or more.
//!
//! **A bridge that turns inside out is refused**: on a ring, where the way to the strand beside
//! points against that of the straight strands. A twisted bridge that narrows too far can also turn
//! between two rings, by leading its strands past each other. So the two are compared within each
//! row as well, where the strands are drawn together to a tenth. Farther apart they don't meet,
//! even if they point against each other for a while: in a handle that leans, one strand passes
//! well over the other.
//!
//! On a ring where the straight strands are that close, the way they point says nothing, and only
//! the distance counts. That is right for handles between openings of the same width that look the
//! same way to within about 11 degrees, and a little less for unequal ones. Where they lean further
//! toward each other or apart, the straight strands say little about which strand belongs outside,
//! and a good handle can still be refused as turned inside out. A smaller `blend` may help there.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, MAX_FACES, MAX_POINTS, bad, unit};
use crate::error::Result;

/// The most rows of faces a bridge has.
pub const MAX_ROWS: usize = 64;
/// The most strands a bridge has.
pub const MAX_STRANDS: usize = 1024;

/// A sum of unit directions at most this long has cancelled: far from the origin the rounding of
/// the coordinates alone leaves more than nothing.
const CANCELLED: f64 = 1e-6;

/// Two strands meet where they are at most this part of their distance without a twist apart: for
/// straight ones a turn of more than 168 degrees (see the module text).
const DRAWN_TOGETHER: f64 = 0.1;

/// Two strands start or end in one point where they are at most this part of the longer one's
/// chord apart.
const MEETING: f64 = 1e-9;

/// What the rounding of coordinates can leave between two points that are the same, as a part of
/// their distance from the origin.
const ROUNDING: f64 = 1e-14;

/// The rings of a bridge of `rows` rows of faces, from the first opening to the second: `rows - 1`
/// rings, each with one point per strand in the order of `strands`. One row has no ring.
///
/// A strand is a point of the first opening and one of the second, as indices into `points`.
/// `faces` are the cage's faces before the bridge; they give each strand its end directions (see
/// the module text). The openings must be open in them: a face that closes one gives its rim edges
/// a second face, and the directions come out wrong.
///
/// `blend` is from 0, straight strands, to 1, strands that follow the faces.
///
/// # Errors
/// `rows` outside 1..=[`MAX_ROWS`], `blend` outside 0..=1, no strand or more than
/// [`MAX_STRANDS`], a cage over its budget, an index with no point, a point not finite or
/// outside the coordinate budget, a ring that would leave that budget or turn
/// over, and two strands beside each other that a twist leads together, on a ring or between two.
pub fn bridge_rings(
    points: &[Point3],
    faces: &[Vec<usize>],
    strands: &[[usize; 2]],
    rows: usize,
    blend: f64,
) -> Result<Vec<Vec<Point3>>> {
    if !(1..=MAX_ROWS).contains(&rows) || !(1..=MAX_STRANDS).contains(&strands.len()) {
        return Err(bad("a bridge has 1..64 rows of faces and 1..1024 strands"));
    }
    if !(0.0..=1.0).contains(&blend) {
        return Err(bad("a bridge's blend is from 0 to 1"));
    }
    if points.len() > MAX_POINTS || faces.len() > MAX_FACES {
        return Err(bad("bridge cage budget exceeded"));
    }
    let ends = ends(points, faces, strands)?;
    let outward = outward(points, &ends)?;
    let curves = strands
        .iter()
        .map(|&[from, to]| {
            let (start, end) = (place(points, from)?, place(points, to)?);
            let chord = end - start;
            let tangent = |out: Option<&Vec3>, sign: f64| {
                out.map_or(chord, |&d| {
                    chord * (1.0 - blend) + d * (sign * blend * chord.length())
                })
            };
            Ok(Strand {
                start,
                chord,
                leaves: tangent(outward.get(&from), 1.0),
                arrives: tangent(outward.get(&to), -1.0),
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let rings = (1..rows)
        .map(|row| {
            let t = row as f64 / rows as f64;
            curves.iter().map(|c| bounded(c.at(t))).collect()
        })
        .collect::<Result<Vec<Vec<_>>>>()?;
    for [a, b] in beside(&ends, strands) {
        let (Some(one), Some(other)) = (curves.get(a), curves.get(b)) else {
            continue;
        };
        let ways = rings
            .iter()
            .map(|ring| Ok(place(ring, b)? - place(ring, a)?));
        one.beside(other, &ways.collect::<Result<Vec<_>>>()?)?;
    }
    Ok(rings)
}

/// One strand's cubic: where it starts, its chord and its two end tangents.
struct Strand {
    start: Point3,
    chord: Vec3,
    leaves: Vec3,
    arrives: Vec3,
}

impl Strand {
    fn at(&self, t: f64) -> Point3 {
        let rest = 1.0 - t;
        self.start
            + self.chord * (t * t * (3.0 - 2.0 * t))
            + self.leaves * (t * rest * rest)
            + self.arrives * (-t * t * rest)
    }

    fn straight(&self, t: f64) -> Point3 {
        self.start + self.chord * t
    }

    /// Whether the strand `other` may be beside this one, where `ways` lead from here to it on
    /// the rings, which divide both evenly.
    fn beside(&self, other: &Self, ways: &[Vec3]) -> Result<()> {
        let from_origin = |s: &Self| s.start.to_vec().length() + s.chord.length();
        let nothing = MEETING * self.chord.length().max(other.chord.length())
            + ROUNDING * from_origin(self).max(from_origin(other));
        let straight = |t: f64| other.straight(t) - self.straight(t);
        let untwisted = |t: f64| (1.0 - t) * straight(0.0).length() + t * straight(1.0).length();
        // The way and the straight strands' way at each end of a row, as parts of the width without
        // a twist. Strands may share a point of an opening: there are no such parts there.
        let rows = (ways.len() + 1) as f64;
        let on_rings = ways
            .iter()
            .zip(1..)
            .map(|(&way, row)| (way, f64::from(row) / rows));
        let along: Vec<Beside> = std::iter::once((straight(0.0), 0.0))
            .chain(on_rings)
            .chain([(straight(1.0), 1.0)])
            .filter_map(|(way, t)| {
                let width = untwisted(t);
                (width > nothing).then(|| Beside {
                    way: way / width,
                    straight: straight(t) / width,
                })
            })
            .collect();
        if nearest(along.iter().map(|b| b.straight)) <= DRAWN_TOGETHER
            && nearest(along.iter().map(|b| b.way)) <= DRAWN_TOGETHER
        {
            return Err(bad(
                "two strands of the bridge meet, pair the points with less twist, \
                 or for a handle take a larger blend",
            ));
        }
        let turned =
            |b: &Beside| b.straight.length() > DRAWN_TOGETHER && b.way.dot(b.straight) <= 0.0;
        let rows = along.iter().zip(along.iter().skip(1));
        if along.iter().any(turned) || rows.into_iter().any(|(a, b)| a.turns_before(b)) {
            return Err(bad("the bridge turns inside out, take a smaller blend"));
        }
        Ok(())
    }
}

/// The way from a strand to the one beside it at one place, and that of the straight strands, both
/// as parts of the width without a twist. Along a row all three change evenly, so both parts run
/// on straight lines there, and evenly with each other.
struct Beside {
    way: Vec3,
    straight: Vec3,
}

impl Beside {
    /// Whether the way, from here to the other end `to` of a row, points against the straight
    /// strands' somewhere where it is drawn together. Farther apart than that it may: in a handle
    /// that leans, one strand passes well over the other.
    fn turns_before(&self, to: &Self) -> bool {
        let (way, straight) = (to.way - self.way, to.straight - self.straight);
        // Where |self.way + s way| = DRAWN_TOGETHER.
        let (square, half) = (way.dot(way), self.way.dot(way));
        let over = self.way.dot(self.way) - DRAWN_TOGETHER * DRAWN_TOGETHER;
        let root = half * half - square * over;
        if square <= 0.0 || root < 0.0 {
            // As near at every place as at the two ends, or nowhere drawn together.
            return false;
        }
        let [from, until] = [-root.sqrt(), root.sqrt()].map(|r| (r - half) / square);
        if until < 0.0 || from > 1.0 {
            return false;
        }
        let (from, until) = (from.max(0.0), until.min(1.0));
        let along = |s: f64| (self.way + way * s).dot(self.straight + straight * s);
        // The product is least at an end of that part, or where its slope is 0.
        let bend = 2.0 * way.dot(straight);
        let slope = self.way.dot(straight) + self.straight.dot(way);
        let lowest = if bend > 0.0 {
            (-slope / bend).clamp(from, until)
        } else {
            from
        };
        [from, lowest, until].into_iter().any(|s| along(s) <= 0.0)
    }
}

/// How near the line through `points`, straight from each to the next, comes to the origin.
fn nearest(points: impl Iterator<Item = Vec3>) -> f64 {
    let mut least = f64::INFINITY;
    let mut before: Option<Vec3> = None;
    for point in points {
        let from = before.unwrap_or(point);
        let step = point - from;
        let square = step.dot(step);
        let along = if square > 0.0 {
            (-from.dot(step) / square).clamp(0.0, 1.0)
        } else {
            0.0
        };
        least = least.min((from + step * along).length());
        before = Some(point);
    }
    least
}

/// `point`, if a cage may have it.
fn bounded(point: Point3) -> Result<Point3> {
    if point.is_finite() && point.to_vec().length() <= COORDINATE_LIMIT {
        Ok(point)
    } else {
        Err(bad("a bridge leaves the Form coordinate budget"))
    }
}

fn place(points: &[Point3], index: usize) -> Result<Point3> {
    let point = points.get(index).copied();
    bounded(point.ok_or_else(|| bad("a bridge names a point the cage does not have"))?)
}

/// What the faces at one end of a strand say about the way out over the rim.
#[derive(Default)]
struct Around {
    /// The other ends of the edges here, each with how many faces have the edge.
    edges: BTreeMap<usize, usize>,
    /// The sum of the unit directions to here from the middles of the faces.
    from_middles: Vec3,
}

/// What the faces say at each end of `strands`.
fn ends(
    points: &[Point3],
    faces: &[Vec<usize>],
    strands: &[[usize; 2]],
) -> Result<BTreeMap<usize, Around>> {
    let mut ends: BTreeMap<usize, Around> = strands
        .iter()
        .flatten()
        .map(|&end| (end, Around::default()))
        .collect();
    for face in faces {
        if face.iter().any(|&corner| corner >= points.len()) {
            return Err(bad("a cage face names a point the cage does not have"));
        }
        if !face.iter().any(|corner| ends.contains_key(corner)) {
            continue;
        }
        let mut middle = Vec3::ZERO;
        for &corner in face {
            middle += place(points, corner)?.to_vec() / face.len() as f64;
        }
        let next = face.iter().cycle().skip(1);
        for (&a, &b) in face.iter().zip(next) {
            for (here, other) in [(a, b), (b, a)] {
                if let Some(around) = ends.get_mut(&here) {
                    *around.edges.entry(other).or_default() += 1;
                }
            }
            if let Some(around) = ends.get_mut(&a) {
                let way = unit(place(points, a)?.to_vec() - middle);
                around.from_middles += way.unwrap_or(Vec3::ZERO);
            }
        }
    }
    Ok(ends)
}

/// The unit direction in which the faces run out over the rim at each of `ends`.
///
/// An edge that two faces share comes from inside the cage, and the strand carries it on: the
/// direction is the sum of the unit directions in which such edges arrive. On a regular rim
/// there is one, on the corner of a hole in a grid there are two. A point with none, as the
/// corner of a sheet, takes the directions from the middles of its faces instead, and so does
/// one whose edges cancel. Where those cancel too, or there is no face, the point is left out:
/// its strand takes the chord there.
fn outward(points: &[Point3], ends: &BTreeMap<usize, Around>) -> Result<BTreeMap<usize, Vec3>> {
    let direction = |sum: Vec3| (sum.length() > CANCELLED).then(|| unit(sum)).flatten();
    let mut outward = BTreeMap::new();
    for (&end, around) in ends {
        let here = place(points, end)?;
        let mut arriving = Vec3::ZERO;
        for (&other, _) in around.edges.iter().filter(|&(_, &faces)| faces == 2) {
            arriving += unit(here - place(points, other)?).unwrap_or(Vec3::ZERO);
        }
        if let Some(way) = direction(arriving).or_else(|| direction(around.from_middles)) {
            outward.insert(end, way);
        }
    }
    Ok(outward)
}

/// The pairs of strands whose points on one of the openings share a rim edge.
fn beside(ends: &BTreeMap<usize, Around>, strands: &[[usize; 2]]) -> BTreeSet<[usize; 2]> {
    let mut beside = BTreeSet::new();
    let mut at: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (strand, &[from, to]) in strands.iter().enumerate() {
        at.entry(from).or_default().push(strand);
        at.entry(to).or_default().push(strand);
    }
    for (end, around) in ends {
        for (other, _) in around.edges.iter().filter(|&(_, &faces)| faces == 1) {
            for &a in at.get(end).into_iter().flatten() {
                for &b in at.get(other).into_iter().flatten().filter(|&&b| a < b) {
                    beside.insert([a, b]);
                }
            }
        }
    }
    beside
}

#[cfg(test)]
mod tests;
