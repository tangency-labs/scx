// Written for solidcorex. Apache-2.0.
//! [`straight_wall`]: the wall of a rib or web grown from a straight line along any direction,
//! with its ends named (row PF11633).
//!
//! The wall stands on the plane of its line and its way: `u` along the line, `v` square to it on
//! the side it grows to, `n = u x v` across it. It is the parallelogram the line sweeps, taken
//! as thick as its two long sides stand apart. So its start and its far cap lie along the line
//! and lean with the way run wherever that is not square to the line, and no angle tells them
//! from its sides: they are named as they are made ([`WallFaces`], [`PrismEnds`]).
//!
//! A draft of angle `a` turns each long side about its line on the plane through the middle of
//! the drawn line square to the pull. Let the unit pull be `f q + c n`, `q` its unit direction
//! in the wall's plane. A side with outward sense `s` (1 or -1) starts out leaning `asin(s c)`
//! and leans `a` more, which makes its height off the wall's plane, at a point `x` of it,
//! `t/2 (1 - s tan(a) c / f) - tan(a) q.(x - middle)`. So the thickness is
//! `t - 2 tan(a) q.(x - middle)`: the wall is the part of the parallelogram where that is above
//! nothing, its corners are found by cutting the outline there, and the edge the sides meet in
//! is the wall's tip.

use scx_brep::op::Cx;
use scx_brep::{EdgeId, FaceId};
use scx_make::{Made, MakeError, polyhedron};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::extrude_to_next::{CAP_ANGLE, PrismEnds};
use crate::params::Feature;

/// The largest draft angle, and the farthest a drafted side may lean from its pull (radians, not
/// included): a milliradian short of square, where a side's line on the neutral plane runs off
/// to infinity.
const MAX_LEAN: f64 = core::f64::consts::FRAC_PI_2 - 1e-3;

/// A straight wall: the line it is drawn on, the way it grows, how far and how thick.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StraightWall {
    /// The ends of the line it starts from, in the middle of its thickness.
    pub line: [Point3; 2],
    /// The way it grows; its length does not matter. Any way but along the line.
    pub along: Vec3,
    /// How far it grows, in mm along `along`.
    pub travel: f64,
    /// How thick it is, in mm, square to the plane of `line` and `along`; with a draft, on the
    /// neutral plane.
    pub thickness: f64,
    /// The draft of its two long sides, if any.
    pub draft: Option<WallDraft>,
}

/// The draft of a [`StraightWall`]'s long sides, about the plane through the middle of its line
/// square to the pull.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallDraft {
    /// The angle, in radians: above nothing the wall gets thinner going along the pull.
    pub angle: f64,
    /// The pull; `None` is against the way the wall grows, so that a positive angle makes it
    /// thicker as it grows.
    pub pull: Option<Vec3>,
}

/// What a plane of a [`StraightWall`] bounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum WallPart {
    /// Through the drawn line, where the wall starts.
    Start,
    /// Where its travel ends.
    Far,
    /// The long side behind the plane of the wall (against `line x along`).
    Below,
    /// The long side in front of it.
    Above,
    /// Along the way run, through the line's first or second end.
    End(usize),
}

/// One of the six planes a [`StraightWall`] lies between.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallPlane {
    /// What it bounds.
    pub part: WallPart,
    /// A point of it.
    pub at: Point3,
    /// Its unit normal, out of the wall.
    pub out: UnitVec3,
}

/// The faces of a [`straight_wall`], by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WallFaces {
    /// The face through the drawn line.
    pub start: FaceId,
    /// The face where the travel ends; `None` where the drafted sides meet all along before it.
    pub far: Option<FaceId>,
    /// The long side against `line x along`.
    pub below: FaceId,
    /// The long side along `line x along`.
    pub above: FaceId,
    /// The faces along the way run, at the line's first and second end.
    pub ends: [FaceId; 2],
    /// The edge the drafted sides meet in, where they do before the travel ends.
    pub tip: Option<EdgeId>,
}

impl WallFaces {
    /// Where the wall starts and ends, for [`prism_to_next`](crate::prism_to_next).
    #[must_use]
    pub fn prism_ends(&self) -> PrismEnds {
        PrismEnds {
            start: vec![self.start],
            far: self.far.into_iter().collect(),
            tip: self.tip.into_iter().collect(),
        }
    }
}

/// Why [`straight_wall`] made no wall.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum WallCause {
    /// The line has no length above the resolution, or is not finite. [`ErrorKind::Refused`].
    Line,
    /// `along` is of no length, not finite, or within [`CAP_ANGLE`] of the line.
    /// [`ErrorKind::Refused`].
    Direction,
    /// The travel is not finite, or takes the far cap no farther than the resolution from the
    /// line. [`ErrorKind::Refused`].
    Travel(f64),
    /// The thickness is not finite or under the resolution. [`ErrorKind::Refused`].
    Thickness(f64),
    /// The draft's angle or pull is not one a side can take: not finite, square to the pull or
    /// beyond, or the pull square to the long sides. [`ErrorKind::Refused`].
    Draft(WallDraft),
    /// The draft leaves the wall no thickness somewhere on the line it starts from: `thickness`
    /// (mm) at the line's end `end`. [`ErrorKind::Refused`].
    ClosesAtStart {
        /// The line's end, 0 or 1.
        end: usize,
        /// What the draft leaves there; below nothing where the sides have passed each other.
        thickness: f64,
    },
    /// The wall was not made. The constructor's own cause.
    Make(MakeError),
    /// The made wall lacks a face it was made from. [`ErrorKind::Defect`].
    Build,
}

impl Caused for WallCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Build => ErrorKind::Defect,
            _ => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Line => "line",
            Self::Direction => "direction",
            Self::Travel(_) => "travel",
            Self::Thickness(_) => "thickness",
            Self::Draft(_) => "draft",
            Self::ClosesAtStart { .. } => "closes_at_start",
            Self::Make(e) => e.name(),
            Self::Build => "build",
        }
    }
}

/// What [`straight_wall`] fails with.
pub type WallError = FeatureError<WallCause>;

fn refuse(cause: WallCause) -> WallError {
    FeatureError::Op {
        step: StepName::new(Feature::ToNext, Stage::Params),
        cause,
    }
}

/// A place on the wall's plane: its coordinates along `u` and `v` from the line's first end, and
/// the point itself.
#[derive(Debug, Clone, Copy)]
struct Spot {
    x: f64,
    y: f64,
    at: Point3,
}

/// A long side: its height off the wall's plane at the middle of the line, and its unit normal
/// out of the wall.
struct Side {
    half: f64,
    out: UnitVec3,
}

/// A [`StraightWall`] read: its axes, its two long sides and how their heights run.
struct Read {
    u: Vec3,
    v: Vec3,
    n: Vec3,
    way: Vec3,
    length: f64,
    /// `along`'s parts along `u` and `v`.
    step: [f64; 2],
    /// Below, then above.
    sides: [Side; 2],
    /// How each side's height off the wall's plane changes along `u` and `v`.
    slope: [f64; 2],
}

impl StraightWall {
    /// The wall read, its sizes finite and above nothing and none of them under `floor` (mm).
    fn read(&self, floor: f64) -> Result<Read, WallError> {
        let [a, b] = self.line;
        let line = b - a;
        let (Some((length, u)), true) = (line.length_and_unit(), a.is_finite() && b.is_finite())
        else {
            return Err(refuse(WallCause::Line));
        };
        let u = u.as_vec();
        let Some(way) = Some(self.along)
            .filter(|w| w.is_finite())
            .and_then(Vec3::normalized)
        else {
            return Err(refuse(WallCause::Direction));
        };
        let way = way.as_vec();
        // The sine of the angle between the line and the way run.
        let rise = u.cross(way).length();
        let across = u.cross(way).normalized().filter(|_| rise > CAP_ANGLE);
        let Some(n) = across else {
            return Err(refuse(WallCause::Direction));
        };
        let n = n.as_vec();
        let v = n.cross(u);
        if length <= floor {
            return Err(refuse(WallCause::Line));
        }
        let thick = self.thickness;
        if !(thick.is_finite() && thick > 0.0 && thick >= floor) {
            return Err(refuse(WallCause::Thickness(thick)));
        }
        if !(self.travel.is_finite() && self.travel * rise > floor) {
            return Err(refuse(WallCause::Travel(self.travel)));
        }
        let half = 0.5 * thick;
        let flat = |out: Vec3| {
            out.normalized()
                .ok_or_else(|| refuse(WallCause::Thickness(self.thickness)))
        };
        let mut read = Read {
            u,
            v,
            n,
            way,
            length,
            step: [u.dot(way), rise],
            sides: [
                Side {
                    half,
                    out: flat(-n)?,
                },
                Side {
                    half,
                    out: flat(n)?,
                },
            ],
            slope: [0.0; 2],
        };
        if let Some(draft) = self.draft.filter(|d| d.angle != 0.0) {
            read.lean(&draft, half)
                .ok_or_else(|| refuse(WallCause::Draft(draft)))?;
        }
        for (end, s) in read.starts(self.line).iter().enumerate() {
            let thickness = read.thickness(s);
            if thickness.is_nan() || thickness <= 0.0 || thickness < floor {
                return Err(refuse(WallCause::ClosesAtStart { end, thickness }));
            }
        }
        // The far end, and the points the long sides are given by, still numbers.
        if !self
            .line
            .iter()
            .all(|&p| (p + read.way * self.travel).is_finite())
        {
            return Err(refuse(WallCause::Travel(self.travel)));
        }
        let middle = a.midpoint(b);
        if !read.sides.iter().all(|s| {
            (middle + read.n * s.half).is_finite() && (middle - read.n * s.half).is_finite()
        }) {
            return Err(refuse(WallCause::Thickness(thick)));
        }
        Ok(read)
    }

    /// The planes the wall lies between: start, far, below, above and the two ends. The long
    /// sides are the drafted ones.
    ///
    /// # Errors
    ///
    /// Those of [`straight_wall`] at [`Stage::Params`], but a size need only be above nothing,
    /// for no resolution is known here.
    pub fn planes(&self) -> Result<[WallPlane; 6], WallError> {
        let w = self.read(0.0)?;
        let [a, b] = self.line;
        // Square to the way run in the wall's plane, out at the line's second end.
        let square = w.u * w.step[1] - w.v * w.step[0];
        let out = |d: Vec3| d.normalized().ok_or_else(|| refuse(WallCause::Direction));
        let middle = a.midpoint(b);
        let [below, above] = &w.sides;
        let plane = |part, at, out| WallPlane { part, at, out };
        Ok([
            plane(WallPart::Start, a, out(-w.v)?),
            plane(WallPart::Far, a + w.way * self.travel, out(w.v)?),
            plane(WallPart::Below, middle - w.n * below.half, below.out),
            plane(WallPart::Above, middle + w.n * above.half, above.out),
            plane(WallPart::End(0), a, out(-square)?),
            plane(WallPart::End(1), b, out(square)?),
        ])
    }
}

impl Read {
    /// Leans both sides by `draft`; `None` where a side cannot take it.
    fn lean(&mut self, draft: &WallDraft, half: f64) -> Option<()> {
        let angle = draft.angle;
        if angle.is_nan() || angle.abs() >= MAX_LEAN {
            return None;
        }
        let pull = match draft.pull {
            None => -self.way,
            Some(p) if p.is_finite() => p.normalized()?.as_vec(),
            Some(_) => return None,
        };
        // The pull's part across the wall and its part in the wall's plane.
        let across = pull.dot(self.n);
        let within = [pull.dot(self.u), pull.dot(self.v)];
        let flat = (within[0] * within[0] + within[1] * within[1]).sqrt();
        if flat <= CAP_ANGLE {
            return None;
        }
        let toward = [within[0] / flat, within[1] / flat];
        let tan = fmath::tan(angle);
        self.slope = [-tan * toward[0], -tan * toward[1]];
        for (side, sense) in self.sides.iter_mut().zip([-1.0, 1.0]) {
            // The side's own lean against the pull and the draft's on top of it.
            let lean = fmath::atan2(sense * across, flat) + angle;
            if lean.abs() >= MAX_LEAN {
                return None;
            }
            // The side's line on the neutral plane stands off the middle by this much.
            side.half = half * (1.0 - tan * sense * across / flat);
            let out = self.n * sense - self.u * self.slope[0] - self.v * self.slope[1];
            side.out = out.normalized()?;
        }
        Some(())
    }

    /// The ends of the line on the wall's plane.
    fn starts(&self, [a, b]: [Point3; 2]) -> [Spot; 2] {
        [(0.0, a), (self.length, b)].map(|(x, at)| Spot { x, y: 0.0, at })
    }

    /// The heights of the long sides off the wall's plane at `s`: below, above.
    fn heights(&self, s: &Spot) -> [f64; 2] {
        let d = self.slope[0] * (s.x - 0.5 * self.length) + self.slope[1] * s.y;
        [self.sides[0].half + d, self.sides[1].half + d]
    }

    fn thickness(&self, s: &Spot) -> f64 {
        let [below, above] = self.heights(s);
        below + above
    }
}

/// A corner of the wall's outline: whether its sides stand apart there.
#[derive(Clone, Copy)]
struct Corner {
    spot: Spot,
    open: bool,
}

/// The solid wall `wall`, its faces and its tip named as it is made. Where a draft makes the long
/// sides meet before the travel ends, the wall ends in the edge they meet in, whole or for the
/// part of its length where they do, and that edge stands where they meet, however little past it
/// the travel would run. A corner of the far cap that is apart by less than the resolution is one
/// point, midway, so the sides stand off their planes by up to half the resolution there. Where
/// what is left of a far cap beside the edge is narrower than the resolution, the edge's end
/// stands midway across it, off the cap and the wall's end by up to half the resolution.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`WallCause`]: the parameters at [`Stage::Params`], the draft that
/// closes the wall on its own line among them; the constructor's refusal at [`Stage::Make`].
pub fn straight_wall(wall: &StraightWall, cx: &mut Cx<'_>) -> Result<Made<WallFaces>, WallError> {
    let zone = cx.doc.resolution().zone().mm();
    let w = wall.read(zone)?;
    let travel = wall.travel;
    let starts = w.starts(wall.line);
    let run = |s: &Spot, by: f64| Spot {
        x: s.x + w.step[0] * by,
        y: s.y + w.step[1] * by,
        at: s.at + w.way * by,
    };
    let corners = outline(&w, starts, starts.map(|s| run(&s, travel)), zone);
    build(&w, &corners, cx)
}

/// How the sides stand at a far corner of the parallelogram.
#[derive(Clone, Copy)]
enum Far {
    /// Apart, by the resolution or more.
    Open,
    /// Apart by less than that, or just meeting: one point, midway.
    Thin,
    /// They met before it: here, on the wall's end.
    Past(Spot),
}

/// The outline of the wall over its plane, from the line's first end round by its second: the
/// parallelogram `starts`, `fars` where the sides stand apart, and which edge of it each of its
/// edges is a piece of (0 the start, 1 the second end, 2 the far cap, 3 the first end).
fn outline(w: &Read, starts: [Spot; 2], fars: [Spot; 2], zone: f64) -> Vec<(Corner, usize)> {
    // Where the sides meet between `p`, where they stand apart, and `q`, where they have met.
    let between = |p: &Spot, q: &Spot| {
        let (i, o) = (w.thickness(p), w.thickness(q));
        mid(p, q, i / (i - o))
    };
    let far = |s: &Spot, f: &Spot| {
        let t = w.thickness(f);
        if t >= zone {
            Far::Open
        } else if t >= 0.0 {
            Far::Thin
        } else {
            Far::Past(between(s, f))
        }
    };
    let [s0, s1] = starts;
    let [f0, f1] = fars;
    let (at0, at1) = (far(&s0, &f0), far(&s1, &f1));
    // The corners at the far corner `f` that is `at`, from the far cap to the wall's end; the
    // other far corner `o` is `other`.
    let corners = |f: Spot, at: Far, o: Spot, other: Far| match (at, other) {
        (Far::Open, _) => (
            Corner {
                spot: f,
                open: true,
            },
            None,
        ),
        (Far::Thin, _) => (
            Corner {
                spot: f,
                open: false,
            },
            None,
        ),
        (Far::Past(end), Far::Open) => {
            // The far cap runs from `o` to where the sides meet on it, a point of their edge.
            let cap = between(&o, &f);
            let closed = |spot| Corner { spot, open: false };
            if cap.at.distance(end.at) <= zone {
                (closed(mid(&cap, &end, 0.5)), None)
            } else {
                (closed(cap), Some(closed(end)))
            }
        }
        (Far::Past(end), _) => (
            Corner {
                spot: end,
                open: false,
            },
            None,
        ),
    };
    let start = |spot| Corner { spot, open: true };
    let mut out = vec![(start(s0), 0), (start(s1), 1)];
    let (cap, end) = corners(f1, at1, f0, at0);
    out.extend(end.map(|c| (c, 2)));
    out.push((cap, 2));
    let (cap, end) = corners(f0, at0, f1, at1);
    match end {
        // Between the two only the sides' edge runs: no face stands on it.
        Some(end) => out.extend([(cap, 3), (end, 3)]),
        None => out.push((cap, 3)),
    }
    out
}

/// The place `t` of the way from `p` to `q`.
fn mid(p: &Spot, q: &Spot, t: f64) -> Spot {
    Spot {
        x: p.x + (q.x - p.x) * t,
        y: p.y + (q.y - p.y) * t,
        at: p.at.lerp(q.at, t),
    }
}

/// The solid over `corners`: a point where the sides meet, two where they stand apart.
fn build(
    w: &Read,
    corners: &[(Corner, usize)],
    cx: &mut Cx<'_>,
) -> Result<Made<WallFaces>, WallError> {
    let fail = |cause| FeatureError::Op {
        step: StepName::new(Feature::ToNext, Stage::Make),
        cause,
    };
    let mut points = Vec::with_capacity(2 * corners.len());
    // Each corner's points: below, above (the same one where the sides meet).
    let mut at = Vec::with_capacity(corners.len());
    for (c, _) in corners {
        let [below, above] = w.heights(&c.spot);
        let first = points.len();
        if c.open {
            points.push(c.spot.at - w.n * below);
            points.push(c.spot.at + w.n * above);
            at.push([first, first + 1]);
        } else {
            points.push(c.spot.at + w.n * (0.5 * (above - below)));
            at.push([first, first]);
        }
    }
    let mut rings: Vec<Vec<usize>> = vec![
        at.iter().rev().map(|p| p[0]).collect(),
        at.iter().map(|p| p[1]).collect(),
    ];
    // The parallelogram's edge each further ring stands on.
    let mut parts = Vec::new();
    let nexts = at.iter().cycle().skip(1);
    for ((_, part), (&[pb, pa], &[qb, qa])) in corners.iter().zip(at.iter().zip(nexts)) {
        if pb == pa && qb == qa {
            continue;
        }
        let mut ring = vec![pb, qb, qa, pa];
        ring.dedup();
        if ring.first() == ring.last() {
            ring.pop();
        }
        rings.push(ring);
        parts.push(*part);
    }
    let made = polyhedron(&points, &rings, cx).map_err(|e| fail(WallCause::Make(e)))?;
    let face = |k: usize| made.faces.faces.get(k).copied();
    let part = |p: usize| parts.iter().position(|&q| q == p).and_then(|i| face(i + 2));
    let lost = || fail(WallCause::Build);
    let (below, above) = (face(0).ok_or_else(lost)?, face(1).ok_or_else(lost)?);
    let edges_of = |f: FaceId| {
        made.body
            .face(f)
            .into_iter()
            .flat_map(scx_brep::Face::loops)
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.edge().id())
            .collect::<Vec<_>>()
    };
    let under = edges_of(below);
    let faces = WallFaces {
        start: part(0).ok_or_else(lost)?,
        far: part(2),
        below,
        above,
        ends: [part(3).ok_or_else(lost)?, part(1).ok_or_else(lost)?],
        tip: edges_of(above).into_iter().find(|e| under.contains(e)),
    };
    Ok(Made {
        body: made.body,
        faces,
    })
}
