// Written for solidcorex. Apache-2.0.
//! [`match_side`]: which side of a face's parameter rectangle a surface match moves to meet a
//! picked chain (the pin's `SurfaceEval::match_side`, solidcore #35139).
//!
//! Each side is paired with the chain by the share of its length, either way round (and, for a
//! closed chain, from sixteen starts), and scored by how far the pairs lie apart over how well
//! the two run alike. A side runs along the chain when the paired tangents, the two chords, or
//! the side's tangents and the chain's nearest pieces are on average within 60 degrees: a side
//! across the chain is never the one meant, and one that runs along part of a longer chain is.
//! Of sides whose scores are within 1% the one nearer the chain is taken, and where those
//! distances are within 1% too the picks name no side ([`MatchSideError::Ambiguous`]).
//!
//! This reads what a user meant by a pick; nothing about the shape rests on it. The side is read
//! at 17 even parameters, as the pin reads it, and no proof is owed for the choice. Each reading
//! is weighted by sampled chord length, half the chord to each neighbour: the pin counts them
//! alike, and then a side whose parameter runs unevenly is weighed towards one of its ends (a
//! diagonal over the middle of a square plate named a side of the same plate written with uneven
//! poles). A bend within one narrow knot span can still fall between the stations.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::Boundary;

use crate::Surface;

/// The stations read along a side (the pin's `SAMPLES`).
const SAMPLES: u32 = 17;
/// The starts tried round a closed chain (the pin's `CLOSED_SHIFTS`).
const CLOSED_SHIFTS: u32 = 16;
/// The least mean cosine between a side and the chain it runs along (the pin's
/// `MIN_ALIGNMENT`).
const MIN_ALIGNMENT: f64 = 0.5;
/// Scores and distances this share of the larger apart are one (the pin's `AMBIGUITY_REL`).
const ALIKE: f64 = 1e-2;
/// A length at most this, mm, is none (the pin's `DEGENERATE_LEN`).
const NO_LENGTH: f64 = 1e-9;
/// A chain whose ends are this share of its length apart is closed, as the pin reads it.
const CLOSED: f64 = 1e-6;

/// Why no side was chosen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MatchSideError {
    /// The chain has no length, or a point that is not finite.
    NoLength,
    /// No side runs along the chain.
    NoneAlong,
    /// Two sides run along the chain as near it.
    Ambiguous,
    /// The surface has no finite point somewhere along one of its sides.
    NoPoint,
}

impl MatchSideError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        ErrorKind::Refused
    }
}

impl fmt::Display for MatchSideError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoLength => "the picked chain has no length",
            Self::NoneAlong => "no side of the face runs along the picked chain",
            Self::Ambiguous => "the picked chain is as near one side of the face as another",
            Self::NoPoint => "a side of the face has no point there",
        })
    }
}

impl std::error::Error for MatchSideError {}

impl Surface {
    /// Whether the point at `uv` is the foot of `p`: `p` stands off the surface along its normal
    /// there, sideways no more than `reach`, mm (the pin's `SurfaceEval::is_foot`, solidcore
    /// #34649). The nearest point of a bounded piece to a point past its end is on that end, with
    /// the point off to the side: no foot. A surface match keeps a notch in a side it rebuilds
    /// only where the notch's ends have their feet on that side.
    ///
    /// `None` where the surface has no point or no normal there.
    #[must_use]
    pub fn is_foot(&self, uv: Point2, p: Point3, reach: f64) -> Option<bool> {
        let off = p - self.point(uv);
        let n = self.normal(uv, [Approach::Above; 2])?.as_vec();
        let sideways = (off - n * off.dot(n)).length();
        sideways.is_finite().then_some(sideways <= reach)
    }
}

/// A straight piece of the chain: from `start`, `length` along `along`, `before` of the chain's
/// length before it.
struct Piece {
    start: Point3,
    along: Vec3,
    length: f64,
    before: f64,
}

impl Piece {
    /// The point `s` along the piece, kept on it.
    fn at(&self, s: f64) -> Point3 {
        self.start + self.along * s.clamp(0.0, self.length)
    }
}

/// The chain by its length.
struct Chain {
    pieces: Vec<Piece>,
    length: f64,
    ends: [Point3; 2],
    /// From the first point to the last, `None` for a closed chain.
    chord: Option<Vec3>,
}

impl Chain {
    fn new(points: &[Point3]) -> Option<Self> {
        let mut pieces: Vec<Piece> = Vec::new();
        let mut length = 0.0;
        for (&a, &b) in points.iter().zip(points.iter().skip(1)) {
            let d = b - a;
            let own = d.length();
            if !own.is_finite() {
                return None;
            }
            if own > NO_LENGTH {
                pieces.push(Piece {
                    start: a,
                    along: d * (1.0 / own),
                    length: own,
                    before: length,
                });
                length += own;
            }
        }
        let (first, last) = (pieces.first()?, pieces.last()?);
        let ends = [first.start, last.at(last.length)];
        let across = ends[1] - ends[0];
        let chord = (across.length() > CLOSED * length)
            .then(|| unit(across))
            .flatten();
        length.is_finite().then_some(Self {
            pieces,
            length,
            ends,
            chord,
        })
    }

    /// The point at the share `f` of the chain's length and the way the chain runs there.
    fn at(&self, f: f64) -> Option<(Point3, Vec3)> {
        let s = f.clamp(0.0, 1.0) * self.length;
        let k = self.pieces.partition_point(|p| p.before + p.length < s);
        let p = self.pieces.get(k).or_else(|| self.pieces.last())?;
        Some((p.at(s - p.before), p.along))
    }

    /// The distance from `q` to the chain and the way the chain runs at the nearest point.
    fn nearest(&self, q: Point3) -> (f64, Vec3) {
        self.pieces
            .iter()
            .map(|p| ((q - p.at((q - p.start).dot(p.along))).length(), p.along))
            .fold((f64::INFINITY, Vec3::new(0.0, 0.0, 0.0)), |best, next| {
                if next.0 < best.0 { next } else { best }
            })
    }
}

/// A place read on a side.
struct Station {
    at: Point3,
    /// The way the side runs, `None` where it stands still.
    way: Option<Vec3>,
    /// The share of the side's length before it.
    before: f64,
    /// The share of the side's length it counts for: half the way to each neighbour.
    weight: f64,
}

/// A side of the rectangle read at its stations.
struct Side {
    stations: Vec<Station>,
    chord: Option<Vec3>,
    /// The share of the side's length whose stations have a direction.
    directed: f64,
}

/// `v` over its length, scaled first so that a tiny vector keeps its direction.
fn unit(v: Vec3) -> Option<Vec3> {
    let largest = v.x.abs().max(v.y.abs()).max(v.z.abs());
    if !(largest.is_finite() && largest > 0.0) {
        return None;
    }
    let scaled = v * (1.0 / largest);
    let u = scaled * (1.0 / scaled.length());
    (u.x.is_finite() && u.y.is_finite() && u.z.is_finite()).then_some(u)
}

impl Side {
    /// `side` of `over`, `None` for one with no length (a pole).
    fn read(
        surface: &Surface,
        over: Extent2d,
        side: Boundary,
    ) -> Result<Option<Self>, MatchSideError> {
        let (low, high) = (over.min(), over.max());
        let runs_v = matches!(side, Boundary::UMin | Boundary::UMax);
        let mut read: Vec<(Point3, Option<Vec3>, f64)> = Vec::new();
        let (mut length, mut before) = (0.0, None);
        for k in 0..SAMPLES {
            let f = f64::from(k) / f64::from(SAMPLES - 1);
            let uv = match side {
                Boundary::UMin => Point2::new(low.x, low.y + (high.y - low.y) * f),
                Boundary::UMax => Point2::new(high.x, low.y + (high.y - low.y) * f),
                Boundary::VMin => Point2::new(low.x + (high.x - low.x) * f, low.y),
                Boundary::VMax => Point2::new(low.x + (high.x - low.x) * f, high.y),
            };
            // Each partial is the rectangle's own side of a break.
            let within = |x: f64, end: f64| {
                if x < end {
                    Approach::Above
                } else {
                    Approach::Below
                }
            };
            let jet = surface.jet::<1>(uv, [within(uv.x, high.x), within(uv.y, high.y)]);
            let along = if runs_v { jet.get(0, 1) } else { jet.get(1, 0) };
            let p = surface.point(uv);
            if !p.is_finite() {
                return Err(MatchSideError::NoPoint);
            }
            if let Some(q) = before.replace(p) {
                length += (p - q).length();
            }
            read.push((p, along.and_then(unit), length));
        }
        let (Some(first), Some(last)) = (read.first(), read.last()) else {
            return Ok(None);
        };
        if length <= NO_LENGTH {
            return Ok(None);
        }
        let chord = last.0 - first.0;
        let chord = (chord.length() > CLOSED * length)
            .then(|| unit(chord))
            .flatten();
        let before = |k: usize| read.get(k).map(|r| r.2);
        let stations: Vec<Station> = read
            .iter()
            .enumerate()
            .map(|(k, &(at, way, own))| {
                let from = k.checked_sub(1).and_then(before).unwrap_or(own);
                let to = before(k + 1).unwrap_or(own);
                Station {
                    at,
                    way,
                    before: own / length,
                    weight: 0.5 * (to - from) / length,
                }
            })
            .collect();
        let directed: f64 = stations
            .iter()
            .filter(|s| s.way.is_some())
            .map(|s| s.weight)
            .sum();
        Ok((directed > 0.0).then_some(Self {
            stations,
            chord,
            directed,
        }))
    }

    /// The mean distance from the side's stations to the chain, and the mean cosine between the
    /// side and the chain's nearest piece, either way.
    fn beside(&self, chain: &Chain) -> (f64, f64) {
        let (mut off, mut alike) = (0.0, 0.0);
        for s in &self.stations {
            let (d, along) = chain.nearest(s.at);
            off += s.weight * d;
            alike += s.weight * s.way.map_or(0.0, |w| w.dot(along).abs());
        }
        (off, alike / self.directed)
    }

    /// The side's score against the chain run `reversed` or not from `shift` of its length on: the
    /// mean distance of the pairs over how well they run alike; `None` where they do not.
    /// `beside` is the cosine of [`Side::beside`].
    fn score(&self, chain: &Chain, reversed: bool, shift: f64, beside: f64) -> Option<f64> {
        let way = if reversed { -1.0 } else { 1.0 };
        let (mut off, mut alike) = (0.0, 0.0);
        for s in &self.stations {
            let f = if reversed { 1.0 - s.before } else { s.before };
            let f = if chain.chord.is_none() {
                (f + shift).rem_euclid(1.0)
            } else {
                f
            };
            let (q, runs) = chain.at(f)?;
            off += s.weight * (s.at - q).length();
            alike += s.weight * s.way.map_or(0.0, |a| a.dot(runs) * way);
        }
        alike /= self.directed;
        if let Some(chord) = chain.chord {
            // An open chain's ends are paired with the side's too, half the distance.
            let [a, b] = if reversed {
                [chain.ends[1], chain.ends[0]]
            } else {
                chain.ends
            };
            let (first, last) = (self.stations.first()?, self.stations.last()?);
            let ends = f64::midpoint((first.at - a).length(), (last.at - b).length());
            off = f64::midpoint(off, ends);
            alike = alike.max(self.chord.map_or(0.0, |c| c.dot(chord) * way));
        }
        let alike = alike.max(beside);
        (alike >= MIN_ALIGNMENT)
            .then_some(off / alike)
            .filter(|s| s.is_finite())
    }
}

/// The side of `surface` over the rectangle `over` that a surface match moves to meet the chain
/// `target` (its points in order, the first again at the end of a closed one).
///
/// # Errors
///
/// [`MatchSideError`]: a chain with no length, no side along it, two sides as near it, a side with
/// no finite point.
pub fn match_side(
    surface: &Surface,
    over: Extent2d,
    target: &[Point3],
) -> Result<Boundary, MatchSideError> {
    let chain = Chain::new(target).ok_or(MatchSideError::NoLength)?;
    let shifts = if chain.chord.is_none() {
        CLOSED_SHIFTS
    } else {
        1
    };
    // Each side that runs along the chain: its score, its distance.
    let mut along: Vec<(f64, f64, Boundary)> = Vec::new();
    for boundary in Boundary::ALL {
        let Some(side) = Side::read(surface, over, boundary)? else {
            continue;
        };
        let (off, alike) = side.beside(&chain);
        let best = [false, true]
            .into_iter()
            .flat_map(|reversed| (0..shifts).map(move |k| (reversed, k)))
            .filter_map(|(reversed, k)| {
                side.score(&chain, reversed, f64::from(k) / f64::from(shifts), alike)
            })
            .min_by(f64::total_cmp);
        along.extend(best.map(|score| (score, off, boundary)));
    }
    let alike = |a: f64, b: f64| b - a <= ALIKE * b.max(NO_LENGTH);
    let best = along
        .iter()
        .map(|a| a.0)
        .min_by(f64::total_cmp)
        .ok_or(MatchSideError::NoneAlong)?;
    along.retain(|a| alike(best, a.0));
    along.sort_by(|a, b| a.1.total_cmp(&b.1));
    match along.as_slice() {
        [near, next, ..] if alike(near.1, next.1) => Err(MatchSideError::Ambiguous),
        [near, ..] => Ok(near.2),
        [] => Err(MatchSideError::NoneAlong),
    }
}
