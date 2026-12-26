// Written for solidcorex. Apache-2.0.
//! The curves an annotation is drawn with (RP 4.1 §8.1): polylines, circles, trimmed circles and
//! lines, and composite curves of them.

use core::f64::consts::TAU;

use scx_num::fmath::{atan2, sin_cos};
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_p21::part42::geom::{Curve, Trim, TrimPreference};
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Instance, Param};

use super::{MAX_DEPTH, Skip, point, word};

/// A stroke of the pen.
#[derive(Clone, Debug, PartialEq)]
pub enum Stroke {
    /// Straight from point to point; two points or more.
    Line(Vec<Point3>),
    /// An arc of a circle.
    Arc(Arc),
}

/// An arc of a circle, or a whole one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arc {
    /// The circle's centre and plane.
    pub at: Frame,
    /// Its radius, mm.
    pub radius: f64,
    /// Where the arc starts: the angle from the frame's x axis, radians, in `[0, 2π)`.
    pub start: f64,
    /// How far it goes, counter-clockwise about the frame's z axis: radians in `(0, 2π]`.
    pub sweep: f64,
}

impl Arc {
    /// The point `t` of the way along, from its start at 0 to its end at 1.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        let (sin, cos) = sin_cos(self.start + t * self.sweep);
        self.at
            .to_world(Point3::new(self.radius * cos, self.radius * sin, 0.0))
    }

    /// The arc run the other way: the same points, about the opposite axis.
    fn reversed(&self) -> Option<Self> {
        let at = Frame::new(
            self.at.origin(),
            -self.at.z().as_vec(),
            self.at.x().as_vec(),
        )?;
        Some(Self {
            at,
            radius: self.radius,
            start: turn(-(self.start + self.sweep)),
            sweep: self.sweep,
        })
    }
}

impl Stroke {
    /// Its length, mm.
    #[must_use]
    pub fn length(&self) -> f64 {
        match self {
            Self::Line(points) => points
                .iter()
                .zip(points.iter().skip(1))
                .map(|(a, b)| a.distance(*b))
                .sum(),
            Self::Arc(a) => a.radius * a.sweep,
        }
    }

    fn reversed(self) -> Option<Self> {
        Some(match self {
            Self::Line(mut points) => {
                points.reverse();
                Self::Line(points)
            }
            Self::Arc(a) => Self::Arc(a.reversed()?),
        })
    }
}

/// The length of a path of strokes, mm.
#[must_use]
pub fn length(path: &[Stroke]) -> f64 {
    path.iter().map(Stroke::length).sum()
}

/// `angle` in `[0, 2π)`.
pub(crate) fn turn(angle: f64) -> f64 {
    let a = angle % TAU;
    let a = if a < 0.0 { a + TAU } else { a };
    // A tiny negative angle rounds up to a whole turn.
    if a >= TAU { 0.0 } else { a }
}

/// Takes `n` from `left`; refused, with nothing taken, where it has fewer.
pub(super) fn take(left: &mut usize, n: usize) -> Result<(), Skip> {
    *left = left.checked_sub(n).ok_or(Skip::TooMuch)?;
    Ok(())
}

/// The curve `id` as strokes, in its own direction, each point and segment taken from `left`.
pub(super) fn path(
    ex: &Exchange,
    p42: &mut Reader<'_>,
    id: u64,
    left: &mut usize,
) -> Result<Vec<Stroke>, Skip> {
    let mut out = Vec::new();
    follow(ex, p42, id, true, 0, left, &mut out)?;
    Ok(out)
}

fn follow(
    ex: &Exchange,
    p42: &mut Reader<'_>,
    id: u64,
    forward: bool,
    depth: usize,
    left: &mut usize,
    out: &mut Vec<Stroke>,
) -> Result<(), Skip> {
    let e = ex.get(id).ok_or(Skip::Broken)?;
    let kind = || Skip::Curve(word(e.name()));
    if e.name() != "COMPOSITE_CURVE" {
        // A polyline's points are counted in the file before they are read.
        let n = match (e.name(), e.params().get(1)) {
            ("POLYLINE", Some(Param::List(points))) => points.len(),
            // A part of a line is read as its two ends.
            ("TRIMMED_CURVE", Some(Param::Ref(basis)))
                if ex.get(*basis).is_some_and(|b| b.name() == "LINE") =>
            {
                2
            }
            _ => 1,
        };
        take(left, n)?;
        // Nothing else is read: its lists are not counted.
        if !drawn(ex, e) {
            return Err(kind());
        }
        let c = p42.curve(id).map_err(|_| kind())?;
        let s = stroke(&c).ok_or_else(kind)?;
        out.push(if forward {
            s
        } else {
            s.reversed().ok_or_else(kind)?
        });
        return Ok(());
    }
    if depth >= MAX_DEPTH {
        return Err(kind());
    }
    let segments = e
        .params()
        .get(1)
        .and_then(Param::as_list)
        .ok_or(Skip::Broken)?;
    let mut each = |s: &Param| {
        take(left, 1)?;
        let segment = s
            .as_ref_id()
            .and_then(|s| ex.get(s))
            .filter(|s| s.name() == "COMPOSITE_CURVE_SEGMENT")
            .ok_or(Skip::Broken)?
            .params();
        let same = segment
            .get(1)
            .and_then(Param::as_bool)
            .ok_or(Skip::Broken)?;
        let parent = segment
            .get(2)
            .and_then(Param::as_ref_id)
            .ok_or(Skip::Broken)?;
        follow(ex, p42, parent, same == forward, depth + 1, left, out)
    };
    if forward {
        segments.iter().try_for_each(&mut each)
    } else {
        segments.iter().rev().try_for_each(&mut each)
    }
}

/// Whether `e` is of a kind an annotation is drawn with, and no list of it is long but the points
/// of a polyline.
fn drawn(ex: &Exchange, e: &Instance) -> bool {
    match e.name() {
        "POLYLINE" | "CIRCLE" => true,
        "TRIMMED_CURVE" => {
            let p = e.params();
            let basis = p.get(1).and_then(Param::as_ref_id);
            basis
                .and_then(|b| ex.get(b))
                .is_some_and(|b| matches!(b.name(), "CIRCLE" | "LINE"))
                && [2, 3].iter().all(|k| {
                    let trims = p.get(*k).and_then(Param::as_list);
                    trims.is_none_or(|t| t.len() <= 2)
                })
        }
        _ => false,
    }
}

/// One curve as a stroke, if it is one an annotation is drawn with.
fn stroke(c: &Curve) -> Option<Stroke> {
    match c {
        Curve::Polyline(points) => Some(Stroke::Line(points.iter().map(|p| point(*p)).collect())),
        Curve::Circle { position, radius } => Some(Stroke::Arc(Arc {
            at: crate::geom::frame(position)?,
            radius: *radius,
            start: 0.0,
            sweep: TAU,
        })),
        Curve::Trimmed {
            basis,
            trim_1,
            trim_2,
            sense,
            preference,
        } => match &**basis {
            Curve::Circle { position, radius } => {
                let at = crate::geom::frame(position)?;
                let angle = |trims: &[Trim]| {
                    Some(match chosen(trims, *preference)? {
                        Trim::Parameter(t) => t,
                        Trim::Point(p) => {
                            let p = at.to_local(point(p));
                            if p.x == 0.0 && p.y == 0.0 {
                                return None;
                            }
                            atan2(p.y, p.x)
                        }
                    })
                };
                let (a, b) = (angle(trim_1)?, angle(trim_2)?);
                // Against the circle's sense the arc runs from `a` down to `b`: from `b` up to
                // `a`, the other way.
                let (from, to) = if *sense { (a, b) } else { (b, a) };
                let sweep = turn(to - from);
                // Two numbers of degrees a whole turn apart are not quite that in radians.
                let rounded = 4.0 * f64::EPSILON * (from.abs() + to.abs() + TAU);
                if !sweep.is_finite() {
                    return None;
                }
                let arc = Arc {
                    at,
                    radius: *radius,
                    start: turn(from),
                    // Two ends that are one are the whole circle.
                    sweep: if sweep <= rounded || TAU - sweep <= rounded {
                        TAU
                    } else {
                        sweep
                    },
                };
                Some(Stroke::Arc(if *sense { arc } else { arc.reversed()? }))
            }
            Curve::Line { origin, vector } => {
                let end = |trims: &[Trim]| {
                    Some(match chosen(trims, *preference)? {
                        Trim::Point(p) => point(p),
                        Trim::Parameter(t) => {
                            let long = point(vector.orientation).to_vec().normalized()?;
                            let [sx, sy, sz] = vector.scale;
                            let by = t * vector.magnitude;
                            Point3::new(
                                origin[0] + by * sx * long.x,
                                origin[1] + by * sy * long.y,
                                origin[2] + by * sz * long.z,
                            )
                        }
                    })
                };
                let ends = [end(trim_1)?, end(trim_2)?];
                ends.iter()
                    .all(|p| p.is_finite())
                    .then(|| Stroke::Line(ends.to_vec()))
            }
            _ => None,
        },
        _ => None,
    }
}

/// The trim to use of the one or two an end has: the master representation's, else a point,
/// which needs no parameter.
fn chosen(trims: &[Trim], preference: TrimPreference) -> Option<Trim> {
    let parameter = |t: &&Trim| matches!(t, Trim::Parameter(_));
    let first = if preference == TrimPreference::Parameter {
        trims.iter().find(parameter)
    } else {
        trims.iter().find(|t| !parameter(t))
    };
    first.or_else(|| trims.first()).copied()
}
