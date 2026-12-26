// Written for solidcorex. Apache-2.0.
//! A drawing as a display takes it: its strokes as points joined by straight lines, and its
//! filled areas as triangles, both within a distance the caller chooses.

use core::fmt;
use std::collections::BTreeMap;

use scx_algo::cdt::{CdtError, triangulate};
use scx_num::budget::Budget;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, asin, sqrt};

use super::{Drawing, MAX_POINTS, Stroke, Triangles};

/// Two points of a boundary nearer than this, mm, are one: the ends of two strokes that meet.
const SAME: f64 = 1e-7;
/// The turn of one line of an arc is at most this, radians, however coarse it may be: a whole
/// circle has eight lines or more.
const MAX_TURN: f64 = core::f64::consts::FRAC_PI_4;

/// Why a drawing is not given as lines or triangles.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NotFlat {
    /// The distance asked for is not a positive number.
    Within,
    /// It would take more than [`MAX_POINTS`] points, or more work than that many are worth.
    TooMuch,
    /// The boundaries of a filled area are not in one plane, within the distance asked for.
    Warped,
    /// Two boundaries of a filled area cross, or one crosses itself, so that what is inside is
    /// bounded by points the file does not have.
    Crossing,
}

impl fmt::Display for NotFlat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Within => "the distance is not a positive number",
            Self::TooMuch => "it takes too many points",
            Self::Warped => "the boundaries of the area are not in one plane",
            Self::Crossing => "the boundaries of the area cross",
        })
    }
}

impl core::error::Error for NotFlat {}

impl Drawing {
    /// Its paths as polylines, one for each path, no arc further than `within` mm from its lines.
    /// Every point is on the drawing; the ends of a stroke are its own, and where two strokes
    /// meet there is one point.
    ///
    /// # Errors
    ///
    /// [`NotFlat::Within`] and [`NotFlat::TooMuch`].
    pub fn polylines(&self, within: f64) -> Result<Vec<Vec<Point3>>, NotFlat> {
        if !(within.is_finite() && within > 0.0) {
            return Err(NotFlat::Within);
        }
        let mut left = MAX_POINTS;
        let strokes = |p: &Vec<Stroke>| polyline(p, within, &mut left);
        self.paths.iter().map(strokes).collect()
    }

    /// Its filled areas as triangles: those the file gives, of a tessellated drawing, else those
    /// between its boundaries, a point filled where an odd number of them go round it. The
    /// boundaries are [`Drawing::polylines`], each closed with a straight line where it is open,
    /// and no point is added to them. The triangles turn one way. A drawing of lines has none.
    ///
    /// # Errors
    ///
    /// As [`Drawing::polylines`], and [`NotFlat::Warped`] and [`NotFlat::Crossing`].
    pub fn areas(&self, within: f64) -> Result<Triangles, NotFlat> {
        let lines = self.polylines(within)?;
        if !self.filled || !self.triangles.triangles.is_empty() {
            return Ok(self.triangles.clone());
        }
        between(&lines, within)
    }
}

/// How many lines an arc of `radius` takes for its `sweep`: a line over the angle `a` is
/// `2 r sin²(a / 4)` from the arc.
fn lines_of(radius: f64, sweep: f64, within: f64) -> Option<usize> {
    let turn = 4.0 * asin(sqrt((within / (2.0 * radius)).min(1.0)));
    let n = (sweep / turn.min(MAX_TURN)).ceil().max(1.0);
    // Counted against the budget next, so a rounded count is enough.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    (n <= MAX_POINTS as f64).then_some(n as usize)
}

fn polyline(path: &[Stroke], within: f64, left: &mut usize) -> Result<Vec<Point3>, NotFlat> {
    let mut out: Vec<Point3> = Vec::new();
    for s in path {
        let n = match s {
            Stroke::Line(l) => l.len(),
            Stroke::Arc(a) => lines_of(a.radius, a.sweep, within).ok_or(NotFlat::TooMuch)? + 1,
        };
        *left = left.checked_sub(n).ok_or(NotFlat::TooMuch)?;
        // The first point of a stroke is the last of the one before it.
        let met = |out: &[Point3], p: Point3| out.last().is_some_and(|l| l.distance(p) <= SAME);
        match s {
            Stroke::Line(l) => {
                let skip = usize::from(l.first().is_some_and(|p| met(&out, *p)));
                out.extend(l.iter().skip(skip));
            }
            Stroke::Arc(a) => {
                let from = usize::from(met(&out, a.point(0.0)));
                out.extend((from..n).map(|k| a.point(k as f64 / (n - 1) as f64)));
            }
        }
    }
    Ok(out)
}

/// Twice the area `ring` goes round, along the normal of its plane (Newell).
fn normal(ring: &[Point3]) -> Vec3 {
    let Some(first) = ring.first() else {
        return Vec3::ZERO;
    };
    ring.iter()
        .zip(ring.iter().skip(1))
        .fold(Vec3::ZERO, |sum, (a, b)| {
            sum + (*a - *first).cross(*b - *first)
        })
}

/// The largest of the triangles `ring`'s first point has with its sides, as [`normal`]; `None`
/// where the ring is on one line, within [`SAME`].
fn corner(ring: &[Point3]) -> Option<Vec3> {
    let first = *ring.first()?;
    let sides = || ring.iter().zip(ring.iter().skip(1));
    let long = ring.iter().map(|p| p.distance(first)).fold(0.0, f64::max);
    sides()
        .map(|(a, b)| (*a - first).cross(*b - first))
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .filter(|c| c.length() > SAME * long)
}

/// The triangles between `lines`, each closed.
fn between(lines: &[Vec<Point3>], within: f64) -> Result<Triangles, NotFlat> {
    let mut rings: Vec<Vec<Point3>> = Vec::new();
    for l in lines {
        let mut ring: Vec<Point3> = Vec::with_capacity(l.len());
        for p in l {
            if ring.last().is_none_or(|q| q.distance(*p) > SAME) {
                ring.push(*p);
            }
        }
        while ring.len() > 1
            && ring
                .first()
                .zip(ring.last())
                .is_some_and(|(a, b)| a.distance(*b) <= SAME)
        {
            ring.pop();
        }
        if ring.len() > 2 {
            rings.push(ring);
        }
    }
    let by_length = |a: &Vec3, b: &Vec3| a.length().total_cmp(&b.length());
    let widest = rings.iter().map(|r| normal(r)).max_by(by_length);
    // The two halves of a bow tie turn opposite ways and may leave nothing of the sum: then its
    // widest corner says the plane, and the crossing is found below.
    let corner = rings.iter().filter_map(|r| corner(r)).max_by(by_length);
    let widest = match (widest, corner) {
        (Some(all), Some(one)) if all.length() <= 1e-9 * one.length() => Some(one),
        (all, _) => all,
    };
    let (Some(z), Some(origin)) = (
        widest.and_then(Vec3::normalized),
        rings.first().and_then(|r| r.first()).copied(),
    ) else {
        // Nothing goes round anything.
        return Ok(Triangles::default());
    };
    let x = z.any_perp();
    let y = z.cross(*x);
    let mut out = Triangles::default();
    let mut flat: Vec<Point2> = Vec::new();
    let mut known: BTreeMap<[u64; 2], u32> = BTreeMap::new();
    let mut segments: Vec<[u32; 2]> = Vec::new();
    for ring in &rings {
        let mut ids: Vec<u32> = Vec::with_capacity(ring.len());
        for p in ring {
            let d = *p - origin;
            if d.dot(*z).abs() > within {
                return Err(NotFlat::Warped);
            }
            // A zero has one sign, so that a place has one key.
            let at = [d.dot(*x) + 0.0, d.dot(y) + 0.0];
            let key = at.map(f64::to_bits);
            // Within `u32`: at most `MAX_POINTS`.
            let next = flat.len() as u32;
            ids.push(*known.entry(key).or_insert_with(|| {
                flat.push(Point2::new(at[0], at[1]));
                out.points.push(*p);
                next
            }));
        }
        let ends = ids.iter().zip(ids.iter().cycle().skip(1));
        segments.extend(ends.filter(|(a, b)| a != b).map(|(a, b)| [*a, *b]));
    }
    let mut budget = Budget::new((flat.len() as u64).saturating_mul(256).saturating_add(4096));
    out.triangles = triangulate(&flat, &segments, &mut budget).map_err(|e| match e {
        CdtError::Exhausted(_) | CdtError::TooLarge { .. } => NotFlat::TooMuch,
        _ => NotFlat::Crossing,
    })?;
    Ok(out)
}
