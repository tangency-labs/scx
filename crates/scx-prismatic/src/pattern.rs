// Written for solidcorex. Apache-2.0.
//! [`pattern`]: copies of one cut or boss laid out in a row, a grid, round an axis or along a
//! path, made as one n-ary Boolean (research 86 §3.5, task `FE6b`; the pin has no pattern
//! feature).
//!
//! Every instance's tool is made where its instance lies, and the tools go into one
//! [`scx_boolean::boolean_all`]: a cut is the body less all the tools (the tools united as a
//! balanced tree, then one subtraction); a boss is the tools united by `boolean_all` and the
//! union joined to the body in one more step, so the changes are against the body given.
//! N sequential Booleans would each meet the body with every earlier instance already in it.
//!
//! **Instances are a set** (the ruling of `FE6b`): the result is the body less (or with) the
//! union of the instances. So
//! - instances that overlap or touch one another are united first, as the set says, and are
//!   no error;
//! - an instance that misses the body changes nothing and is no error. A cut instance whose
//!   tool's box is clear of the body's box is proved to miss: it is left out of the Boolean
//!   and named in the report as [`Skip::Clear`]. A boss instance is never left out (a boss
//!   clear of the body is a solid of its own in the result, which is the set's answer);
//! - a pattern that changes nothing at all is [`PatternCause::Misses`], as a single cut is;
//! - two instances placed the same (their maps agree within the resolution on the seed's
//!   anchor and on two points the job's size away) are [`PatternCause::Coincident`]: a layout
//!   that repeats itself is a mistake, and two identical tools are the Boolean's costliest
//!   case.
//!
//! Instance 0 is the seed where it is given; the layout's maps place the others. A seed of the
//! body's own faces ([`Seed::Faces`]) lies there already, so only the others are made.

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean, boolean_all};
use scx_brep::op::{Cx, Done, Report, Skipped, Warning, WarningKind};
use scx_brep::{Brep, Entity, FaceId, TransformError};
use scx_local::{ClosingError, closing_faces};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::cut::CutCause;
use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_since};
use crate::extrude_cut::ExtrudeCut;
use crate::hole::Hole;
use crate::params::Feature;
use crate::pocket::Pocket;

/// What is patterned: a cutting feature, or a tool body the caller made.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub enum Seed<'a> {
    /// A hole; each instance's tool is sized against the body where it lies.
    Hole(Hole),
    /// A pocket.
    Pocket(Pocket<'a>),
    /// An extruded cut; each instance's through ends reach out of the body where it lies.
    ExtrudeCut(ExtrudeCut<'a>),
    /// A tool body, copied by each instance's map, and what it does.
    Tool {
        /// The tool, a solid of the document.
        body: &'a Brep,
        /// Subtracted or joined.
        op: Op,
    },
    /// The pocket, hole or boss these faces of the body belong to ([`faces_tool`]): its space cut
    /// again, or its material joined again, at every instance but the first, where it is. A face
    /// that was not picked and goes along is said, one
    /// [`WarningKind::TakenToClose`](scx_brep::op::WarningKind::TakenToClose) each.
    Faces(&'a [FaceId]),
}

/// What a tool body does to the body.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Op {
    /// Subtracted (a cut).
    Cut,
    /// United (a boss).
    Join,
}

/// How instances are spread over a turn or a path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Spacing {
    /// Evenly over the whole: a full turn (`2 pi / count` apart); a closed path (`length /
    /// count`); an open path from its start to its end (`length / (count - 1)`).
    Fill,
    /// This far apart: an angle in radians round an axis, a length in mm along a path.
    Step(f64),
}

/// How instances along a path are turned.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Orient {
    /// Moved only: every instance keeps the seed's directions.
    Fixed,
    /// Turned with the path: the seed's directions carried by the path's rotation-minimising
    /// frame (about an arc's axis along an arc, none along a line, the least turn at a corner).
    Follow,
}

/// One leg of a path, from where the last leg ended (or the path's start).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Leg {
    /// A straight line to `to`.
    Line {
        /// Where the leg ends.
        to: Point3,
    },
    /// A circular arc about the line through `centre` along `axis`, turning by `angle`
    /// radians (right-handed about `axis`, either sign, at most a full turn). The leg's start
    /// must lie in the arc's plane through `centre`.
    Arc {
        /// A point on the arc's axis, in the plane of the arc.
        centre: Point3,
        /// The arc's axis (any length).
        axis: Vec3,
        /// The turn, in `[-2 pi, 2 pi]`, not zero.
        angle: f64,
    },
}

/// The most instances a layout has, its seed included, in all of its directions together: more are
/// refused ([`PatternCause::TooMany`]) before any is laid out, since a map takes memory for each and
/// a count is only a number.
pub const MOST_INSTANCES: u32 = 1 << 20;

/// Where the instances lie. Counts include the seed, and are at most [`MOST_INSTANCES`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Layout<'a> {
    /// `count` instances, each `step` on from the last.
    Linear {
        /// The offset between neighbours, in mm.
        step: Vec3,
        /// How many.
        count: u32,
    },
    /// `counts[0]` by `counts[1]` instances, instance `i + counts[0] j` at `i steps[0] + j
    /// steps[1]`.
    Grid {
        /// The two offsets.
        steps: [Vec3; 2],
        /// How many along each.
        counts: [u32; 2],
    },
    /// `count` instances turned about the line through `origin` along `axis`.
    Circular {
        /// A point on the axis.
        origin: Point3,
        /// The axis (any length; the turn is right-handed about it).
        axis: Vec3,
        /// How many.
        count: u32,
        /// How far apart.
        spacing: Spacing,
    },
    /// The seed and its image in the plane through `origin` square to `normal`. Only for a seed
    /// that is a solid or faces, or a hole; a pocket's or a cut's sketch would have to be turned
    /// over, which is [`PatternCause::MirroredSketch`].
    Mirror {
        /// A point of the plane.
        origin: Point3,
        /// The plane's normal (any length).
        normal: Vec3,
    },
    /// `count` instances along a path of lines and arcs from `start`, the seed at `start`.
    Path {
        /// Where the path starts (the seed's place).
        start: Point3,
        /// The legs, in order.
        legs: &'a [Leg],
        /// How many.
        count: u32,
        /// How far apart, along the path.
        spacing: Spacing,
        /// Whether the instances turn with the path.
        orient: Orient,
    },
}

/// A pattern: what, and where.
#[derive(Debug, Clone, Copy)]
pub struct Pattern<'a> {
    /// The instance, as it lies at instance 0.
    pub seed: Seed<'a>,
    /// Where the instances lie.
    pub layout: Layout<'a>,
}

/// What is wrong with one leg of a path.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum LegFault {
    /// A line or arc no longer than the resolution, or a point not finite.
    Short,
    /// An arc's axis of no length or not finite.
    Axis,
    /// An arc's angle not finite, zero or past a full turn.
    Angle,
    /// The leg's start is not in the arc's plane through its centre.
    OffPlane,
    /// With [`Orient::Follow`], the path turns back on itself at the leg's start (no least
    /// turn is defined).
    Reverses,
}

impl LegFault {
    const fn name(self) -> &'static str {
        match self {
            Self::Short => "leg_short",
            Self::Axis => "leg_axis",
            Self::Angle => "leg_angle",
            Self::OffPlane => "leg_off_plane",
            Self::Reverses => "leg_reverses",
        }
    }
}

/// Why [`pattern`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PatternCause {
    /// A count of zero. [`ErrorKind::Refused`].
    Count,
    /// More than [`MOST_INSTANCES`] in all. [`ErrorKind::Exhausted`], as every fixed limit on
    /// the size of an input is.
    TooMany {
        /// How many the layout asks for, its seed included.
        count: u64,
    },
    /// A linear or grid step not finite or no longer than the resolution.
    /// [`ErrorKind::Refused`].
    Step,
    /// A circular axis or a mirror's normal of no length, or an origin, axis or normal not
    /// finite. [`ErrorKind::Refused`].
    Axis,
    /// A circular angle step not finite or zero, or a path step not finite or no longer than
    /// the resolution. [`ErrorKind::Refused`].
    Spacing,
    /// A path leg, by its index. [`ErrorKind::Refused`].
    Leg {
        /// Which leg.
        leg: usize,
        /// What is wrong.
        fault: LegFault,
    },
    /// A path with no legs, or a [`Spacing::Step`] that runs past the path's end.
    /// [`ErrorKind::Refused`].
    PastEnd,
    /// An instance's map is not finite. [`ErrorKind::Refused`].
    Map {
        /// Which instance.
        instance: usize,
    },
    /// Two instances lie the same (module docs). [`ErrorKind::Refused`].
    Coincident {
        /// The lower index.
        first: usize,
        /// The higher.
        second: usize,
    },
    /// An instance's tool was refused, with the cutting feature's own cause.
    Instance {
        /// Which instance.
        instance: usize,
        /// The cause.
        cause: Box<CutCause>,
    },
    /// A tool body's copy was refused by the map.
    Transform {
        /// Which instance.
        instance: usize,
        /// The cause.
        cause: TransformError,
    },
    /// The tool body is empty or has no finite box. [`ErrorKind::Refused`].
    Unbounded,
    /// The Boolean failed, with its own cause.
    Boolean(BooleanError),
    /// The pattern changes nothing: every instance misses. [`ErrorKind::Refused`].
    Misses,
    /// The picked faces do not close into a pocket, a hole or a boss, or which faces they need is
    /// not clear.
    Faces(ClosingError),
    /// The picked faces hold no volume: with them gone the body is the same.
    /// [`ErrorKind::Refused`].
    NoVolume,
    /// The picked faces are partly a recess and partly a raised shape, so a copy would be neither
    /// cut nor joined. [`ErrorKind::Refused`].
    Mixed,
    /// A closed cavity of the result is bounded wholly by copies, as where a hole in a pocket's floor
    /// is copied past the pocket. It is not a promise that every copy built reaches the outside: one
    /// that opens into a closed cavity of the body makes that cavity larger, and is built.
    /// [`ErrorKind::Refused`].
    Buried,
    /// A copy of a boss does not stand on the body and would be a piece of its own.
    /// [`ErrorKind::Refused`].
    Apart,
    /// A pocket or cut made from a sketch cannot be mirrored ([`Layout::Mirror`]).
    /// [`ErrorKind::Refused`].
    MirroredSketch,
}

impl Caused for PatternCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Instance { cause, .. } => cause.kind(),
            Self::Transform { cause, .. } => cause.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Faces(e) => e.kind(),
            Self::TooMany { .. } => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Count => "count",
            Self::TooMany { .. } => "too_many",
            Self::Step => "step",
            Self::Axis => "axis",
            Self::Spacing => "spacing",
            Self::Leg { fault, .. } => fault.name(),
            Self::PastEnd => "past_end",
            Self::Map { .. } => "map",
            Self::Coincident { .. } => "coincident",
            Self::Instance { cause, .. } => cause.name(),
            Self::Transform { cause, .. } => cause.name(),
            Self::Unbounded => "unbounded",
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
            Self::Faces(ClosingError::Open { why, .. }) => why.name(),
            Self::Faces(_) => "faces",
            Self::NoVolume => "no_volume",
            Self::Mixed => "mixed",
            Self::Buried => "buried",
            Self::Apart => "apart",
            Self::MirroredSketch => "mirrored_sketch",
        }
    }
}

/// Why an instance was left out of a pattern's Boolean, in the report's `skipped`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Skip {
    /// A cut instance whose tool's box is clear of the body's box: it cannot remove anything.
    Clear,
}

type PatternError = FeatureError<PatternCause>;

fn fail(stage: Stage, cause: PatternCause) -> PatternError {
    FeatureError::Op {
        step: StepName::new(Feature::Pattern, stage),
        cause,
    }
}

fn params(cause: PatternCause) -> PatternError {
    fail(Stage::Params, cause)
}

impl Layout<'_> {
    /// The maps that place each instance from the seed, instance 0 the identity, in instance
    /// order. `zone` is the length below which a step or leg is no length (the document's
    /// resolution zone, in mm). Computes positions only: lines, turns and arc lengths in
    /// closed form.
    ///
    /// # Errors
    ///
    /// The layout's own [`PatternCause`]s: `Count`, `TooMany`, `Step`, `Axis`, `Spacing`,
    /// `Leg`, `PastEnd`, `Map`.
    pub fn maps(&self, zone: f64) -> Result<Vec<Affine>, PatternCause> {
        let maps = match *self {
            Self::Linear { step, count } => {
                check_step(step, zone)?;
                (0..counted(count)?)
                    .map(|i| Affine::translation(step * f64::from(i)))
                    .collect()
            }
            Self::Grid { steps, counts } => {
                for s in steps {
                    check_step(s, zone)?;
                }
                let [n, m] = counts;
                counted(u64::from(n) * u64::from(m))?;
                (0..m)
                    .flat_map(|j| {
                        (0..n).map(move |i| {
                            Affine::translation(steps[0] * f64::from(i) + steps[1] * f64::from(j))
                        })
                    })
                    .collect()
            }
            Self::Circular {
                origin,
                axis,
                count,
                spacing,
            } => {
                let n = counted(count)?;
                if !(origin.is_finite() && axis.is_finite()) || axis.normalized().is_none() {
                    return Err(PatternCause::Axis);
                }
                let step = match spacing {
                    Spacing::Fill => core::f64::consts::TAU / f64::from(n),
                    Spacing::Step(a) if a.is_finite() && a != 0.0 => a,
                    Spacing::Step(_) => return Err(PatternCause::Spacing),
                };
                (0..n)
                    .map(|i| {
                        if i == 0 {
                            return Ok(Affine::IDENTITY);
                        }
                        Affine::rotation(origin, axis, step * f64::from(i)).map_err(|_| {
                            PatternCause::Map {
                                instance: i as usize,
                            }
                        })
                    })
                    .collect::<Result<_, _>>()?
            }
            Self::Mirror { origin, normal } => vec![
                Affine::IDENTITY,
                Affine::reflection(origin, normal).map_err(|_| PatternCause::Axis)?,
            ],
            Self::Path {
                start,
                legs,
                count,
                spacing,
                orient,
            } => path_maps(start, legs, counted(count)?, spacing, orient, zone)?,
        };
        for (i, m) in maps.iter().enumerate() {
            if !m.is_finite() {
                return Err(PatternCause::Map { instance: i });
            }
        }
        Ok(maps)
    }
}

/// `count`, from one to [`MOST_INSTANCES`].
fn counted(count: impl Into<u64>) -> Result<u32, PatternCause> {
    let count = count.into();
    match u32::try_from(count) {
        Ok(0) => Err(PatternCause::Count),
        Ok(n) if n <= MOST_INSTANCES => Ok(n),
        _ => Err(PatternCause::TooMany { count }),
    }
}

fn check_step(step: Vec3, zone: f64) -> Result<(), PatternCause> {
    if step.is_finite() && step.length() > zone {
        Ok(())
    } else {
        Err(PatternCause::Step)
    }
}

/// One leg resolved: where it starts, its length, and how to reach a distance along it.
#[derive(Debug, Clone, Copy)]
enum Resolved {
    Line {
        from: Point3,
        dir: Vec3,
    },
    Arc {
        from: Point3,
        centre: Point3,
        axis: Vec3,
        radius: f64,
        sense: f64,
    },
}

impl Resolved {
    /// The point `u` along the leg, and the turn (about the origin) the frame has made
    /// since the leg's start.
    fn at(self, u: f64) -> Result<(Point3, Affine), PatternCause> {
        let bad = |_| PatternCause::Map { instance: 0 };
        match self {
            Self::Line { from, dir } => Ok((from + dir * u, Affine::IDENTITY)),
            Self::Arc {
                from,
                centre,
                axis,
                radius,
                sense,
            } => {
                let phi = sense * u / radius;
                let p = Affine::rotation(centre, axis, phi)
                    .map_err(bad)?
                    .apply(from);
                let turn = Affine::rotation(Point3::ORIGIN, axis, phi).map_err(bad)?;
                Ok((p, turn))
            }
        }
    }

    fn tangent_at(self, u: f64) -> Result<Vec3, PatternCause> {
        match self {
            Self::Line { dir, .. } => Ok(dir),
            Self::Arc {
                centre,
                axis,
                radius,
                sense,
                ..
            } => {
                let (p, _) = self.at(u)?;
                Ok(axis.cross(p - centre) * (sense / radius))
            }
        }
    }
}

/// The legs resolved with their lengths, checked.
fn resolve(
    start: Point3,
    legs: &[Leg],
    zone: f64,
) -> Result<(Vec<(Resolved, f64)>, Point3), PatternCause> {
    if !start.is_finite() {
        return Err(PatternCause::Leg {
            leg: 0,
            fault: LegFault::Short,
        });
    }
    let mut at = start;
    let mut out = Vec::with_capacity(legs.len());
    for (i, leg) in legs.iter().enumerate() {
        let fault = |fault| PatternCause::Leg { leg: i, fault };
        match *leg {
            Leg::Line { to } => {
                let d = to - at;
                let len = d.length();
                if !(to.is_finite() && len > zone) {
                    return Err(fault(LegFault::Short));
                }
                out.push((
                    Resolved::Line {
                        from: at,
                        dir: d * (1.0 / len),
                    },
                    len,
                ));
                at = to;
            }
            Leg::Arc {
                centre,
                axis,
                angle,
            } => {
                if !centre.is_finite() {
                    return Err(fault(LegFault::Short));
                }
                let k = match (axis.is_finite(), axis.normalized()) {
                    (true, Some(k)) => Vec3::from(k),
                    _ => return Err(fault(LegFault::Axis)),
                };
                if !(angle.is_finite() && angle != 0.0 && angle.abs() <= core::f64::consts::TAU) {
                    return Err(fault(LegFault::Angle));
                }
                let v = at - centre;
                if v.dot(k).abs() > zone {
                    return Err(fault(LegFault::OffPlane));
                }
                let radius = v.length();
                let len = radius * angle.abs();
                if !(radius > zone && len > zone) {
                    return Err(fault(LegFault::Short));
                }
                let arc = Resolved::Arc {
                    from: at,
                    centre,
                    axis: k,
                    radius,
                    sense: angle.signum(),
                };
                at = arc.at(len).map_err(|_| fault(LegFault::Short))?.0;
                out.push((arc, len));
            }
        }
    }
    Ok((out, at))
}

/// The least turn (about the origin) taking unit direction `a` to unit direction `b`;
/// `None` when they are opposite.
fn least_turn(a: Vec3, b: Vec3) -> Option<Affine> {
    let c = a.cross(b);
    let s = c.length();
    let d = a.dot(b);
    if s <= 1e-12 {
        return (d > 0.0).then_some(Affine::IDENTITY);
    }
    Affine::rotation(Point3::ORIGIN, c, scx_num::fmath::atan2(s, d)).ok()
}

fn path_maps(
    start: Point3,
    legs: &[Leg],
    n: u32,
    spacing: Spacing,
    orient: Orient,
    zone: f64,
) -> Result<Vec<Affine>, PatternCause> {
    let (legs, end) = resolve(start, legs, zone)?;
    if legs.is_empty() {
        return Err(PatternCause::PastEnd);
    }
    let total: f64 = legs.iter().map(|(_, l)| l).sum();
    let closed = end.distance(start) <= zone;
    let step = match spacing {
        Spacing::Fill if closed => total / f64::from(n),
        Spacing::Fill if n > 1 => total / f64::from(n - 1),
        Spacing::Fill => 0.0,
        Spacing::Step(d) if d.is_finite() && d > zone => d,
        Spacing::Step(_) => return Err(PatternCause::Spacing),
    };
    if step * f64::from(n - 1) > total + zone {
        return Err(PatternCause::PastEnd);
    }
    // The turn the frame has made by the start of each leg (the corner before it included).
    let mut turns = Vec::with_capacity(legs.len());
    let mut acc = Affine::IDENTITY;
    let mut prev: Option<Vec3> = None;
    for (i, (leg, len)) in legs.iter().enumerate() {
        let t0 = leg.tangent_at(0.0)?;
        if let (Some(p), Orient::Follow) = (prev, orient) {
            let corner = least_turn(p, t0).ok_or(PatternCause::Leg {
                leg: i,
                fault: LegFault::Reverses,
            })?;
            acc = corner * acc;
        }
        turns.push(acc);
        let (_, turn) = leg.at(*len)?;
        acc = turn * acc;
        prev = Some(leg.tangent_at(*len)?);
    }
    let back = Affine::translation(Point3::ORIGIN - start);
    (0..n)
        .map(|i| {
            let mut s = step * f64::from(i);
            let mut k = 0;
            // The leg holding `s`: a corner belongs to the leg after it; the end to the last.
            while k + 1 < legs.len() && s >= legs.get(k).map_or(0.0, |l| l.1) {
                s -= legs.get(k).map_or(0.0, |l| l.1);
                k += 1;
            }
            let (leg, len) = legs.get(k).copied().ok_or(PatternCause::PastEnd)?;
            let (p, turn) = leg.at(s.min(len)).map_err(|_| PatternCause::Map {
                instance: i as usize,
            })?;
            let to = Affine::translation(p - Point3::ORIGIN);
            Ok(match orient {
                Orient::Fixed => to * back,
                Orient::Follow => {
                    let r = turn * turns.get(k).copied().unwrap_or(Affine::IDENTITY);
                    to * r * back
                }
            })
        })
        .collect()
}

/// The seed's anchor: the point whose images say where each instance lies.
fn anchor(seed: &Seed<'_>) -> Result<Point3, PatternError> {
    Ok(match seed {
        Seed::Hole(h) => h.at.origin(),
        Seed::Pocket(p) => p.plane.origin(),
        Seed::ExtrudeCut(c) => c.plane.origin(),
        Seed::Tool { body, .. } => body
            .bounding_box()
            .ok_or_else(|| params(PatternCause::Unbounded))?
            .mid(),
        // resolved to its solid before
        Seed::Faces(_) => return Err(params(PatternCause::Unbounded)),
    })
}

/// The first two instances that lie the same: their maps agree within `zone` on `q`,
/// `q + reach x` and `q + reach y`. Sorted by the anchor's image and swept, so the work is
/// `n log n` plus the pairs within `zone` along x.
fn coincident(maps: &[Affine], q: Point3, reach: f64, zone: f64) -> Option<(usize, usize)> {
    let probes = [
        q,
        q + Vec3::new(reach, 0.0, 0.0),
        q + Vec3::new(0.0, reach, 0.0),
    ];
    let mut images: Vec<(usize, [Point3; 3])> = maps
        .iter()
        .enumerate()
        .map(|(i, m)| (i, probes.map(|p| m.apply(p))))
        .collect();
    images.sort_by(|(a, pa), (b, pb)| pa[0].x.total_cmp(&pb[0].x).then(a.cmp(b)));
    let mut found: Option<(usize, usize)> = None;
    for (at, (i, pi)) in images.iter().enumerate() {
        for (j, pj) in images.iter().skip(at + 1) {
            if pj[0].x - pi[0].x > zone {
                break;
            }
            if pi.iter().zip(pj).all(|(a, b)| a.distance(*b) <= zone) {
                let pair = (*i.min(j), *i.max(j));
                if found.is_none_or(|f| pair < f) {
                    found = Some(pair);
                }
            }
        }
    }
    found
}

/// The instance's tool, made where map `m` puts it.
fn instance_tool(
    body: &Brep,
    seed: &Seed<'_>,
    m: &Affine,
    i: usize,
    cx: &mut Cx<'_>,
) -> Result<Brep, PatternError> {
    let moved = |f: &Frame| {
        f.transformed(m)
            .map(|(f, _)| f)
            .ok_or_else(|| params(PatternCause::Map { instance: i }))
    };
    let tool_err = |e: FeatureError<CutCause>| match e {
        FeatureError::Op { step, cause } => fail(
            step.stage,
            PatternCause::Instance {
                instance: i,
                cause: Box::new(cause),
            },
        ),
        FeatureError::Contract { cause, .. } => FeatureError::Contract {
            step: StepName::new(Feature::Pattern, Stage::Contract),
            cause,
        },
        FeatureError::Params { cause, .. } => FeatureError::Params {
            step: StepName::new(Feature::Pattern, Stage::Params),
            cause,
        },
    };
    match seed {
        Seed::Hole(h) => {
            // by its axis: a mirrored frame's z is turned over to keep it right-handed, and a hole
            // is the same all round, so its x may lie either way
            let map = || params(PatternCause::Map { instance: i });
            let h = Hole {
                at: match h.at.transformed(m) {
                    Some((f, Sense::Forward)) => f,
                    Some((f, Sense::Reversed)) => {
                        Frame::new(f.origin(), m.apply_vec(h.at.z().as_vec()), f.x().as_vec())
                            .ok_or_else(map)?
                    }
                    None => return Err(map()),
                },
                ..*h
            };
            crate::hole::tool(body, &h, cx).map_err(tool_err)
        }
        Seed::Pocket(p) => {
            let p = Pocket {
                plane: moved(&p.plane)?,
                ..*p
            };
            crate::pocket::tool(&p, cx).map_err(tool_err)
        }
        Seed::ExtrudeCut(c) => {
            let c = ExtrudeCut {
                plane: moved(&c.plane)?,
                ..*c
            };
            crate::extrude_cut::tool(body, &c, cx).map_err(tool_err)
        }
        // resolved to its solid before
        Seed::Faces(_) => Err(fail(Stage::Make, PatternCause::Unbounded)),
        Seed::Tool { body: t, .. } => {
            if *m == Affine::IDENTITY {
                return Ok((*t).clone());
            }
            let mut draft = t.edit();
            draft.transform(m, cx.doc).map_err(|cause| {
                fail(Stage::Make, PatternCause::Transform { instance: i, cause })
            })?;
            draft
                .finish(cx.doc)
                .map(|(b, _)| b)
                .map_err(|_| fail(Stage::Make, PatternCause::Map { instance: i }))
        }
    }
}

/// The solid a set of faces stands for ([`faces_tool`]).
#[derive(Debug, Clone)]
pub struct FacesTool {
    /// The space of a pocket or hole, or the material of a boss.
    pub tool: Brep,
    /// What a copy of it does: a recess is cut, a boss joined.
    pub op: Op,
    /// The faces it has beyond the picked ones, in id order.
    pub added: Vec<FaceId>,
    /// The work of finding it: [`closing_faces`]' and the two Booleans'.
    pub work: u64,
}

/// The solid the picked `faces` of `body` stand for: what differs between the body and the body
/// with them, and the faces they need to close ([`closing_faces`]), taken off. A caller with a
/// layout of its own copies this solid itself.
///
/// # Errors
///
/// [`PatternCause::Faces`] where they do not close or the faces they need are not clear,
/// [`PatternCause::NoVolume`], [`PatternCause::Mixed`], and a Boolean's failure, at
/// [`Stage::Make`].
pub fn faces_tool(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<FacesTool, PatternError> {
    let make = |cause| fail(Stage::Make, cause);
    let closing = closing_faces(body, faces, cx).map_err(|e| make(PatternCause::Faces(e)))?;
    let healed = &closing.healed.body;
    let mut work = closing.healed.report.work;
    let mut less = |a: &Brep, b: &Brep| {
        let d = boolean(a, b, BooleanOp::Subtract, cx).map_err(|e| {
            cx.scratch.note_unreported(work);
            make(PatternCause::Boolean(e))
        })?;
        work = work.saturating_add(d.report.work);
        Ok(Some(d.body).filter(|b| b.faces().len() > 0))
    };
    let found = match (less(healed, body)?, less(body, healed)?) {
        (Some(space), None) => Ok((space, Op::Cut)),
        (None, Some(material)) => Ok((material, Op::Join)),
        (None, None) => Err(PatternCause::NoVolume),
        (Some(_), Some(_)) => Err(PatternCause::Mixed),
    };
    let (tool, op) = found.map_err(|cause| {
        cx.scratch.note_unreported(work);
        make(cause)
    })?;
    Ok(FacesTool {
        tool,
        op,
        added: closing.added,
        work,
    })
}

/// Whether copies alone bound a closed cavity of the result `made` (`solid` false) or a piece of it
/// (`solid` true): one with no face of the body the copies were cut from or joined to. Each is asked
/// by where its faces come from, not by how many there are: a copy may open one that was there
/// before, or hold it strictly inside, no old boundary left. A copy that opens into a cavity the body
/// had, some of whose boundary stays, makes that one larger and is none of its own.
fn copies_alone(
    made: &Done<NoItems>,
    solid: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let from_body = |f: FaceId| {
        made.changes
            .faces
            .origins(f)
            .is_none_or(|from| from.iter().any(|o| o.part_of().is_some()))
    };
    for r in made.body.regions() {
        if r.is_solid() != solid || r.is_outside() {
            continue;
        }
        let mut alone = true;
        for (f, _) in r.shells().flat_map(scx_brep::Shell::faces) {
            stop.check().map_err(|_| BooleanError::Cancelled)?;
            (budget.charge(1)).map_err(|e| BooleanError::Exhausted { limit: e.limit })?;
            if from_body(f.id()) {
                alone = false;
                break;
            }
        }
        if alone {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `body` with every instance of the pattern cut or joined in one n-ary Boolean, then the
/// contract (module docs for the set rules). The input is unchanged.
///
/// The report's `skipped` names each cut instance proved clear of the body
/// ([`Skip::Clear`]); its work is the Boolean's, and for [`Seed::Faces`] that of finding what the
/// faces stand for too.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`PatternCause`]: the layout's refusals and
/// [`PatternCause::Coincident`] at [`Stage::Params`]; an instance's tool refused (with the
/// cutting feature's cause and stage) or a tool copy refused at [`Stage::Make`]; the
/// Boolean's failure, and [`PatternCause::Misses`] when nothing changes, at
/// [`Stage::Boolean`]. [`FeatureError::Contract`] when the result fails the contract.
pub fn pattern(
    body: &Brep,
    pattern: &Pattern<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<Skip>, PatternError> {
    let mark = cx.scratch.owed_mark();
    let picked = match pattern.seed {
        Seed::Faces(faces) => Some((faces, faces_tool(body, faces, cx)?)),
        _ => None,
    };
    let pattern = &Pattern {
        seed: match &picked {
            Some((_, t)) => Seed::Tool {
                body: &t.tool,
                op: t.op,
            },
            None => pattern.seed,
        },
        layout: pattern.layout,
    };
    if matches!(pattern.layout, Layout::Mirror { .. })
        && matches!(pattern.seed, Seed::Pocket(_) | Seed::ExtrudeCut(_))
    {
        return Err(params(PatternCause::MirroredSketch));
    }
    let zone = cx.doc.resolution().zone().mm();
    let maps = pattern.layout.maps(zone).map_err(params)?;
    let region = body
        .bounding_box()
        .ok_or_else(|| params(PatternCause::Unbounded))?;
    let q = anchor(&pattern.seed)?;
    let reach = region.max_dimension().max(1.0);
    if let Some((first, second)) = coincident(&maps, q, reach, zone) {
        return Err(params(PatternCause::Coincident { first, second }));
    }
    let op = match pattern.seed {
        Seed::Tool { op, .. } => op,
        _ => Op::Cut,
    };
    let mut tools = Vec::with_capacity(maps.len());
    let mut skipped = Vec::new();
    // picked faces are at instance 0 already
    for (i, m) in maps.iter().enumerate().skip(usize::from(picked.is_some())) {
        let tool = instance_tool(body, &pattern.seed, m, i, cx)?;
        let clear = op == Op::Cut && is_clear(&tool, region, zone);
        if clear {
            skipped.push(Skipped {
                item: i,
                round: 0,
                cause: Skip::Clear,
            });
        } else {
            tools.push(tool);
        }
    }
    let refs: Vec<&Brep> = tools.iter().collect();
    let boolean_fail = |e| fail(Stage::Boolean, PatternCause::Boolean(e));
    let done = match (op, refs.split_first()) {
        (_, None) => return Err(fail(Stage::Boolean, PatternCause::Misses)),
        (Op::Cut, Some(_)) => {
            boolean_all(body, &refs, BooleanOp::Subtract, cx).map_err(boolean_fail)?
        }
        (Op::Join, Some((first, rest))) => {
            let united = boolean_all(first, rest, BooleanOp::Union, cx).map_err(boolean_fail)?;
            let mut joined =
                boolean(body, &united.body, BooleanOp::Union, cx).map_err(boolean_fail)?;
            // The tools' union is a step: its warnings are kept, not only its work (PF3563).
            joined.report = united.report.then(joined.report);
            joined
        }
    };
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, PatternCause::Misses));
    }
    let mut looked = 0;
    if let Some((_, t)) = &picked {
        let (solid, cause) = match op {
            Op::Cut => (false, PatternCause::Buried),
            Op::Join => (true, PatternCause::Apart),
        };
        let mut budget = cx.budget();
        let alone = copies_alone(&done, solid, &mut budget, cx.stop);
        looked = t.work.saturating_add(budget.used());
        let refused = match alone {
            Ok(false) => None,
            Ok(true) => Some(cause),
            Err(e) => Some(PatternCause::Boolean(e)),
        };
        if let Some(cause) = refused {
            let spent = looked.saturating_add(done.report.work);
            cx.scratch.note_unreported(spent);
            return Err(fail(Stage::Boolean, cause));
        }
    }
    // the notes made building and reading the instances' tools are the result's (PF3476)
    let mut done = done;
    done.settle(cx.scratch, mark);
    let Done {
        body: result,
        changes,
        report,
    } = done;
    let mut warnings = report.warnings;
    if let Some((faces, t)) = &picked
        && let Some(&by) = faces.iter().min()
    {
        warnings.extend(t.added.iter().map(|&f| Warning {
            entity: Entity::Face(f),
            kind: WarningKind::TakenToClose { by },
        }));
    }
    let work = report.work.saturating_add(looked);
    let report = Report::new(warnings, skipped, report.raised, work);
    let contacts = crate::exit::contacts_of(&result);
    exit_since(
        Feature::Pattern,
        body,
        Done::new(result, changes, report),
        cx,
        contacts,
    )
}

/// Whether `tool`'s box is clear of `region` by more than `zone`, or the tool has no box.
fn is_clear(tool: &Brep, region: Extent3d, zone: f64) -> bool {
    tool.bounding_box()
        .is_none_or(|b| b.are_disjoint(&region, zone) || region.are_disjoint(&b, zone))
}
