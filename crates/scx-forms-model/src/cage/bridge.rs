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
//! the way from each strand to each other one is followed along each row, from the first opening
//! over the rings to the second, and measured against the width without a twist: the distance of
//! the two strands on the one opening going over evenly into that on the other. The number of rows
//! doesn't decide.
//!
//! A pairing shifted by half a turn leads every strand to the other side of the axis, and all of
//! them meet in one point: halfway between equal openings, nearer the smaller one between unequal
//! ones. With a little less than half a turn they pass the axis on one side, with a little more on
//! the other, and nothing crosses: the bridge has a narrow waist and is built. A turn by the angle
//! `a` brings straight strands to `cos(a/2)` of the width: 0.71 for a square shifted by one corner,
//! 0.5 for a triangle, 0.017 for 178 degrees.
//!
//! Between uneven openings the strands of half a turn miss each other by a little, and still the
//! bridge runs through itself: some two pass each other on the one side and some on the other. So
//! wherever two strands come as near as a tenth of the width, the side on which they pass counts,
//! and it has to be the same for all of them. That is a quick test of the strands. Now and then it
//! refuses a bridge of nearly half a turn between uneven openings that would just miss itself.
//!
//! Between tilted openings two strands can also meet at different parts of their ways, and in
//! different rows. So the straight pieces of every two strands are held against each other in
//! space as well. They may have an end on an opening in common, and nothing else.
//!
//! **A bridge whose faces run through each other is refused**, whatever its strands do. When the
//! rings stand, all faces between strands beside each other are held against each other, in
//! triangles and with exact signs. Faces that touch away from
//! a common corner or edge count as well. Without `faces` it isn't known which strands are beside
//! each other, and only the strands are compared.
//!
//! In a handle, which leaves a wall and comes back to it, the straight strands cross as well, but
//! the outer ones rise higher than the inner ones. So a bridge is only refused as crossing where
//! both the straight strands and the strands themselves come that near. A single row has no ring
//! that could rise: a handle needs two rows or more.
//!
//! All this holds for every two strands, beside each other or not. A pairing that runs round the
//! second opening the wrong way leads only some of them across each other: in a square, two corners
//! that lie opposite.
//!
//! **A bridge that turns inside out is refused**: on a ring, where the way to the strand beside
//! points against that of the straight strands. A twisted bridge that narrows too far can also turn
//! between two rings, by leading its strands past each other. So the two are compared within each
//! row as well, where the strands are drawn together to a tenth. Farther apart they don't meet,
//! even if they point against each other for a while: in a handle that leans, one strand passes
//! well over the other. Nor is this asked where the straight strands come that near
//! themselves: they turn round there, and which way they point says nothing.
//!
//! On a ring where the straight strands are that close, the way they point says nothing, and only
//! the distance counts. That is right for handles between openings of the same width that look the
//! same way to within about 11 degrees, and a little less for unequal ones. Where they lean further
//! toward each other or apart, the straight strands say little about which strand belongs outside,
//! and a good handle can still be refused as turned inside out. A smaller `blend` may help there.
//! Two strands that turn the same way round as the straight ones do, all along, are not inside out,
//! even where the one turn is ahead of the other. Strands that are not beside each other are not
//! compared this way.
//!
//! Nothing checks whether the bridge runs through the rest of the cage, as it does at a large
//! `blend` between openings that face away from each other.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, MAX_FACES, MAX_POINTS, bad, unit};
use crate::error::{CageError, Result};
use crate::model::key;

mod strands;
mod through;

/// The most rows of faces a bridge has.
pub const MAX_ROWS: usize = 64;
/// The most strands a bridge has.
pub const MAX_STRANDS: usize = 1024;

/// A sum of unit directions at most this long has cancelled: far from the origin the rounding of
/// the coordinates alone leaves more than nothing.
const CANCELLED: f64 = 1e-6;

/// Two strands are drawn together where they are at most this part of their distance without a
/// twist apart: for straight ones a turn of more than 168 degrees. Which side they pass each other
/// on counts from there (see the module text).
const DRAWN_TOGETHER: f64 = 0.1;

/// Two strands meet where they are at most this part of their distance without a twist apart: more
/// than rounding leaves of nothing.
const CROSSED: f64 = 1e-6;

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
/// over, two strands that a twist leads together, on a ring or between two, and a bridge that runs
/// through itself.
pub fn bridge_rings(
    points: &[Point3],
    faces: &[Vec<usize>],
    strands: &[[usize; 2]],
    rows: usize,
    blend: f64,
) -> Result<Vec<Vec<Point3>>> {
    bridge_rings_watched(points, faces, strands, rows, blend, |_| Ok(()))
}

/// [`bridge_rings`], calling `ask` with the size of the work before it is done, and ending with
/// its error: for the cage, with its points and face corners, for each ring, with its strands, for
/// each strand, with the strands after it, for each two strands that are followed along the
/// bridge, with its rows, for the pieces of the strands and each step of the
/// search for two that meet, and for the faces, with their number, then for each time they are cut
/// and each step of the search for those that meet.
///
/// # Errors
/// Those of [`bridge_rings`], and `ask`'s.
pub fn bridge_rings_watched<E: From<CageError>>(
    points: &[Point3],
    faces: &[Vec<usize>],
    strands: &[[usize; 2]],
    rows: usize,
    blend: f64,
    mut ask: impl FnMut(usize) -> core::result::Result<(), E>,
) -> core::result::Result<Vec<Vec<Point3>>, E> {
    if !(1..=MAX_ROWS).contains(&rows) || !(1..=MAX_STRANDS).contains(&strands.len()) {
        return Err(bad("a bridge has 1..64 rows of faces and 1..1024 strands").into());
    }
    if !(0.0..=1.0).contains(&blend) {
        return Err(bad("a bridge's blend is from 0 to 1").into());
    }
    if points.len() > MAX_POINTS || faces.len() > MAX_FACES {
        return Err(bad("bridge cage budget exceeded").into());
    }
    ask(points.len() + faces.iter().map(Vec::len).sum::<usize>())?;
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
    let mut rings: Vec<Vec<Point3>> = Vec::new();
    for row in 1..rows {
        ask(strands.len())?;
        let t = row as f64 / rows as f64;
        let ring = curves.iter().map(|c| bounded(c.at(t)));
        rings.push(ring.collect::<Result<_>>()?);
    }
    let rim = rim(&ends);
    let beside = |[a, b]: [usize; 2], [c, d]: [usize; 2]| {
        rim.contains(&key(a, c)) || rim.contains(&key(b, d))
    };
    // How the strands drawn together turn past each other.
    let mut turns = Vec::new();
    // Two strands have a face between them where their points on each opening are the same or
    // share a rim edge (or no face tells), and no strand runs across from the one to the other.
    let given: BTreeSet<[usize; 2]> = strands.iter().copied().collect();
    let on_rim: BTreeSet<usize> = rim.iter().flatten().copied().collect();
    let next = |a: usize, b: usize| {
        a == b || rim.contains(&key(a, b)) || !on_rim.contains(&a) || !on_rim.contains(&b)
    };
    let face_between = |one: [usize; 2], other: [usize; 2]| {
        let across = [[one[0], other[1]], [other[0], one[1]]];
        let crossed = across
            .iter()
            .any(|s| *s != one && *s != other && given.contains(s));
        one != other && next(one[0], other[0]) && next(one[1], other[1]) && !crossed
    };
    let mut sides = Vec::new();
    // First the strands beside each other, for which more is asked, then all others.
    for neighbours in [true, false] {
        for (a, (one, &ends)) in curves.iter().zip(strands).enumerate() {
            ask(strands.len() - a)?;
            for (b, (other, &others)) in curves.iter().zip(strands).enumerate().skip(a + 1) {
                if beside(ends, others) != neighbours || !(neighbours || one.crosses(other)) {
                    continue;
                }
                ask(rows)?;
                if neighbours && face_between(ends, others) {
                    sides.push([a, b]);
                }
                let ways = rings
                    .iter()
                    .map(|ring| Ok(place(ring, b)? - place(ring, a)?));
                turns.extend(one.apart(other, &ways.collect::<Result<Vec<_>>>()?, neighbours)?);
            }
        }
    }
    ask(turns.len())?;
    let all = turns.iter().fold(Vec3::ZERO, |sum, &turn| sum + turn);
    if turns.iter().any(|turn| turn.dot(all) <= 0.0) {
        return Err(crossed().into());
    }
    let corner = |row: usize, strand: usize| -> Result<through::Corner> {
        let [from, to] = strands.get(strand).copied().unwrap_or_default();
        match row.checked_sub(1).and_then(|before| rings.get(before)) {
            _ if row == 0 => Ok((from, place(points, from)?)),
            Some(ring) => Ok((
                points.len() + row * strands.len() + strand,
                place(ring, strand)?,
            )),
            None => Ok((to, place(points, to)?)),
        }
    };
    ask(strands.len() * (rows + 1))?;
    let ways = (0..strands.len())
        .map(|strand| (0..=rows).map(|row| corner(row, strand)).collect())
        .collect::<Result<Vec<Vec<_>>>>()?;
    if strands::meet_anywhere(&ways, points.len(), &mut ask)? {
        return Err(crossed().into());
    }
    if sides.len() * rows > MAX_STRANDS * MAX_ROWS {
        return Err(bad("a bridge has too many faces").into());
    }
    ask(sides.len() * rows)?;
    let levels = (0..=rows)
        .map(|row| {
            let across = |&[a, b]: &[usize; 2]| Ok([corner(row, a)?, corner(row, b)?]);
            sides.iter().map(across).collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let names = points.len() + (rows + 1) * strands.len();
    if through::runs_through_itself(&levels, names, ask)? {
        return Err(bad(
            "the bridge runs through itself, pair the points with less twist, \
             or take another blend",
        )
        .into());
    }
    Ok(rings)
}

const fn crossed() -> CageError {
    bad(
        "two strands of the bridge meet, pair the points with less twist, \
         or for a handle take a larger blend",
    )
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

    /// Whether the two strands would be drawn together if both were straight.
    fn crosses(&self, other: &Self) -> bool {
        nearest(self.along(other, &[]).iter().map(|b| b.straight)).0 <= DRAWN_TOGETHER
    }

    /// The ways from here to the strand `other` along the bridge, where `ways` are those on the
    /// rings, which divide both evenly.
    fn along(&self, other: &Self, ways: &[Vec3]) -> Vec<Beside> {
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
        std::iter::once((straight(0.0), 0.0))
            .chain(on_rings)
            .chain([(straight(1.0), 1.0)])
            .filter_map(|(way, t)| {
                let width = untwisted(t);
                (width > nothing).then(|| Beside {
                    way: way / width,
                    straight: straight(t) / width,
                })
            })
            .collect()
    }

    /// How this strand and `other`, drawn together by a twist, turn past each other: the axis of
    /// the turn, one long. `ways` lead from here to the other on the rings.
    ///
    /// # Errors
    /// Strands that meet, and for one `beside` this one also one that turns over to the other side.
    fn apart(&self, other: &Self, ways: &[Vec3], beside: bool) -> Result<Option<Vec3>> {
        let along = self.along(other, ways);
        let rows = || along.iter().zip(along.iter().skip(1));
        let (straight, straight_turn) = nearest(along.iter().map(|b| b.straight));
        let (way, turn) = nearest(along.iter().map(|b| b.way));
        let twisted = straight <= DRAWN_TOGETHER;
        let together = twisted && way <= DRAWN_TOGETHER;
        if together && way <= CROSSED {
            return Err(crossed());
        }
        let turned =
            |b: &Beside| b.straight.length() > DRAWN_TOGETHER && b.way.dot(b.straight) <= 0.0;
        let with_the_straight =
            || twisted && rows().all(|(a, b)| a.way.cross(b.way).dot(straight_turn) > 0.0);
        if beside
            && (along.iter().any(turned) || !twisted && rows().any(|(a, b)| a.turns_before(b)))
            && !with_the_straight()
        {
            return Err(bad("the bridge turns inside out, take a smaller blend"));
        }
        let length = turn.length();
        Ok((together && length > 0.0).then(|| turn / length))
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

/// How near the line through `points`, straight from each to the next, comes to the origin, and
/// the axis about which it passes it there, of any length.
fn nearest(points: impl Iterator<Item = Vec3>) -> (f64, Vec3) {
    let mut least = (f64::INFINITY, Vec3::ZERO);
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
        let distance = (from + step * along).length();
        if distance < least.0 {
            least = (distance, from.cross(step));
        }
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

/// The rim edges at `ends`: those one face has.
fn rim(ends: &BTreeMap<usize, Around>) -> BTreeSet<[usize; 2]> {
    let mut rim = BTreeSet::new();
    for (&end, around) in ends {
        let open = around.edges.iter().filter(|&(_, &faces)| faces == 1);
        rim.extend(open.map(|(&other, _)| key(end, other)));
    }
    rim
}

#[cfg(test)]
mod tests;
