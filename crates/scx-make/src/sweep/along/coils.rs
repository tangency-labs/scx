// Written for solidcorex. Apache-2.0.
//! Whether the coils of a profile swept along a helix run into each other (issue 2253).
//!
//! **One place, two sections.** A profile carried square to a helix (radius `a`, rise `b` a
//! radian, `c = sqrt(a^2 + b^2)`) lies at the turn `phi` in the plane through the path's point
//! spanned by the outward radius `N` and `B = T x N`, `T` the tangent. A point `(u, v)` of it
//! stands at the radius `rho = hypot(a + u, b v / c)`, turned `theta = atan2(b v / c, a + u)`
//! about the axis from the path's point and `-a v / c` along the axis from it. The section
//! planes that hold such a point are those at `phi + theta + s` with `a rho sin s + b^2 s` the
//! same number. Its slope `a rho cos s + b^2` is above nothing where the point stands on the near
//! side of the centre of curvature, which every point of the profile does
//! ([`Refusal::TightArc`] otherwise). There the left side only grows, so each turn has at most one
//! such plane, and a point with `a rho <= b^2`, near the axis, has only its own.
//!
//! **The rule.** The outer walls of two coils cross where a point of the outer outline at `phi`
//! lies inside the outer outline of the next turn's section by more than [`DEEP`] zones, while the
//! same outline also comes outside it: on the way from the one place to the other it passes the
//! next coil's outer wall. Each is read in closed form (the plane by Newton's method); that the
//! way between them does not run out past an end of the helix is read at the outline's sampled
//! points only. Holes play no part: the point inside may lie in a hole of the next section, so it
//! is no point of the material of both, but the outer walls cross all the same. A connected
//! profile that reaches the turn after next also meets the next one, so only the next is read. A
//! helix that rises no more than the resolution in a turn lays each coil on the one before, and is
//! refused without a search ([`Coils::same_place`]).
//!
//! **The search** for the deepest point is sampled: the outline in steps, sections every
//! [`STEP`] of the profile's turn about the path, and every rise between them that could reach
//! the limit is refined. What it misses builds, as before. A profile that changes size, or twists
//! while it is kept upright, is read over the whole helix in at most [`MOST_SECTIONS`] sections, so
//! past 20 of its turns they stand farther apart than [`STEP`], and a turn may be missed. Coils
//! that a bound on the profile's height keeps apart are not searched at all, nor is the outline
//! read for them. The setup, the search and the one for the pitch it names are paid from the
//! call's budget and end at its stop ([`Spend`]).
//!
//! **Not read:** an open chain's sheet, rails, a profile kept parallel (its sections lie in
//! parallel planes and never meet), other pieces of the path, and a helix of one turn or less.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Segment, loop_winding_paid};

use super::Carriage;
use crate::error::{MakeError, Refusal, Unsupported};
use crate::frames::{Path, Piece};
use crate::sweep::Orientation;

/// How many zones a point lies inside the next coil's section where the coils are read as
/// meeting: the skin between its stations may stand a zone off the sweep
/// ([`crate::helix_step`]), on either coil.
const DEEP: f64 = 3.0;

/// How many zones the coils stay apart at the pitch a refusal names, so that it builds.
const CLEAR: f64 = 2.0;

/// The most the profile turns about the path between two sections read (radians).
const STEP: f64 = PI / 18.0;

/// The most sections read along a helix, however far a profile that changes size turns.
const MOST_SECTIONS: usize = 720;

/// The fewest points read round the outline, and the fewest on a segment.
const POINTS: (usize, usize) = (64, 4);

/// Steps of a golden section search: a bracket narrows to `1e-6` of itself.
const GOLDEN: usize = 29;

/// The most units spent on narrowing the pitch a refusal names.
const PITCH_WORK: u64 = 1 << 16;

/// Small steps that make one unit: a line's turn about a place, a piece of the path, a segment
/// of the outline taken in.
const STEPS_A_UNIT: u64 = 8;

/// Segment boxes compared with a place for one small step, and between two polls of the stop.
const BOXES: (usize, usize) = (8, 64);

/// What the search may spend, and the caller's stop.
pub(super) struct Spend<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Small steps taken and not yet charged, fewer than [`STEPS_A_UNIT`].
    steps: u64,
}

impl<'a> Spend<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            steps: 0,
        }
    }

    /// Charges `work` units and polls the stop.
    fn charge(&mut self, work: u64) -> Result<(), MakeError> {
        self.stop.check()?;
        self.budget
            .charge(work)
            .map_err(|e| MakeError::Unsupported(Unsupported::CrossingWork(e)))
    }

    /// Takes `n` small steps, charging each [`STEPS_A_UNIT`] of them, and polls the stop.
    fn steps(&mut self, n: u64) -> Result<(), MakeError> {
        self.steps += n;
        let units = self.steps / STEPS_A_UNIT;
        self.steps %= STEPS_A_UNIT;
        self.charge(units)
    }
}

/// The helix pieces of a path that run on as one helix.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Run {
    /// The first piece.
    piece: usize,
    /// The fractions of the path at its ends.
    at: [f64; 2],
    /// Where it starts from its foot on the axis.
    radial: Vec3,
    foot: Point3,
    axis: UnitVec3,
    angle: f64,
    rise: f64,
}

/// `path`'s helices, pieces about one axis with one radius and rise joined (to `gap` mm over a
/// piece).
fn runs(path: &Path, gap: f64, spend: &mut Spend<'_>) -> Result<Vec<Run>, MakeError> {
    let mut out: Vec<Run> = Vec::new();
    let mut joined = false;
    let mut joints = path.joints().enumerate().peekable();
    while let Some((piece, (p, f0, _))) = joints.next() {
        spend.steps(1)?;
        let Piece::Helix {
            centre,
            axis,
            start,
            angle,
            rise,
        } = *p
        else {
            joined = false;
            continue;
        };
        let k = axis.as_vec();
        let d = start - centre;
        let radial = d - k * k.dot(d);
        let foot = start - radial;
        let f1 = joints.peek().map_or(1.0, |(_, j)| j.1);
        if joined
            && let Some(last) = out.last_mut()
            && {
                let far = radial.length() + (rise * angle).abs();
                let off = foot - last.foot;
                k.dot(last.axis.as_vec()) > 0.0
                    && k.cross(last.axis.as_vec()).length() * far <= gap
                    && (off - k * k.dot(off)).length() <= gap
                    && (radial.length() - last.radial.length()).abs() <= gap
                    && (rise - last.rise).abs() * angle <= gap
            }
        {
            last.at[1] = f1;
            last.angle += angle;
            continue;
        }
        joined = true;
        out.push(Run {
            piece,
            at: [f0, f1],
            radial,
            foot,
            axis,
            angle,
            rise,
        });
    }
    Ok(out)
}

/// Every helix of `path` of more than one turn carries the profile `carried` clear of its next
/// turn, as far as the rule reads (module docs).
///
/// # Errors
///
/// [`Refusal::CoilsMeet`] at the first helix whose coils meet; [`Unsupported::CrossingWork`] where
/// `spend` runs out before the search ends; [`MakeError::Stopped`].
pub(super) fn clear(
    path: &Path,
    carried: &Carriage<'_>,
    spend: &mut Spend<'_>,
) -> Result<(), MakeError> {
    spend.steps(0)?;
    if !Outline::closed(carried)
        || matches!(carried.shape.orientation, Orientation::Parallel { .. })
    {
        return Ok(());
    }
    let mut outline = None;
    for run in runs(path, carried.zone * 1e-3, spend)? {
        spend.steps(1)?;
        // the profile's height keeps the coils apart: nothing of the outline is read
        let far = carried.every;
        let near = least((run.radial.length(), far), run.rise).is_some_and(|l| run.angle > l);
        if run.angle <= TAU || !near {
            continue;
        }
        if outline.is_none() {
            outline = Outline::new(carried.outer, spend)?;
        }
        let Some(outline) = &outline else {
            return Ok(());
        };
        let Some(coils) = Coils::new(&run, carried, outline) else {
            continue;
        };
        if coils.same_place() || coils.meet(run.rise, DEEP * coils.zone, spend)?.is_some() {
            return Err(MakeError::Refused(Refusal::CoilsMeet {
                piece: run.piece,
                pitch: TAU * run.rise.abs(),
                clear_at: coils.clear_pitch(spend)?,
            }));
        }
    }
    Ok(())
}

/// Where the outer walls of two coils were found to cross: a place on the outer outline of one
/// section that lies inside the outer outline of a later one, which the first also leaves. It may
/// lie in a hole of the later section.
#[cfg_attr(not(test), allow(dead_code))]
#[derive(Debug, Clone, Copy, PartialEq)]
struct Crossing {
    /// The two sections' turns from the helix's start.
    phi: [f64; 2],
    /// The place in each section: on the outline of the first, inside the outer outline of the second, as drawn.
    drawn: [Point2; 2],
}

/// A point of the outline read against the next coil.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Read {
    /// How far inside the next section it lies (mm; negative outside, at most its true value).
    depth: f64,
    crossing: Crossing,
}

/// What the search finds in one section.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Section {
    /// The deepest place found in the next coil (mm).
    Clear(f64),
    /// The outer walls of the two coils cross.
    Crosses(Crossing),
}

/// A closed outline with what is read of it for every helix of a path.
struct Outline<'a> {
    segments: &'a [Segment],
    /// Each segment's box.
    boxes: Vec<Extent2d>,
    /// Points round the outline, by segment and parameter: `i + s`.
    params: Vec<f64>,
    /// The outline's box, as drawn.
    lo: Point2,
    hi: Point2,
}

impl<'a> Outline<'a> {
    /// Whether the outline closes: an open chain sweeps a sheet, which the rule does not read.
    fn closed(carried: &Carriage<'_>) -> bool {
        let s = carried.outer;
        matches!(s, [Segment::Circle { .. }])
            || s.first()
                .zip(s.last())
                .is_some_and(|(a, b)| b.end().distance(a.start()) <= carried.zone)
    }

    /// `None` for a segment without a finite box.
    fn new(segments: &'a [Segment], spend: &mut Spend<'_>) -> Result<Option<Self>, MakeError> {
        let each = POINTS.1.max(POINTS.0.div_ceil(segments.len()));
        let mut boxes = Vec::with_capacity(segments.len());
        let mut params = Vec::with_capacity(segments.len() * each);
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for (i, s) in segments.iter().enumerate() {
            spend.steps(1)?;
            let Some(e) = s.bounds() else {
                return Ok(None);
            };
            (lo.x, lo.y) = (lo.x.min(e.min().x), lo.y.min(e.min().y));
            (hi.x, hi.y) = (hi.x.max(e.max().x), hi.y.max(e.max().y));
            boxes.push(e);
            params.extend((0..each).map(|j| i as f64 + j as f64 / each as f64));
        }
        Ok(Some(Self {
            segments,
            boxes,
            params,
            lo,
            hi,
        }))
    }
}

/// A profile carried square to a helix by shape laws.
struct Coils<'a> {
    outline: &'a Outline<'a>,
    /// The section at the helix's start: the drawn origin and axes in `(N, B)`.
    origin: Vec2,
    x: Vec2,
    y: Vec2,
    /// The outline's farthest point from the path at its largest (mm).
    far: f64,
    radius: f64,
    rise: f64,
    angle: f64,
    /// The twist over the helix and its scale at the end over the scale at the start.
    twist: f64,
    end_scale: f64,
    /// The direction the profile is kept upright to: its parts along the start's radius, on
    /// round, and along the axis.
    up: Option<Vec3>,
    /// Every section of one size stands the same to the axis: a whole circle about the path, or
    /// a profile kept upright to the axis with no twist.
    alike: bool,
    zone: f64,
}

impl<'a> Coils<'a> {
    /// `None` for a profile the rule does not read, and where the helix starts at no station.
    fn new(run: &Run, carried: &Carriage<'_>, outline: &'a Outline<'a>) -> Option<Self> {
        let zone = carried.zone;
        let up = match carried.shape.orientation {
            Orientation::Perpendicular => None,
            Orientation::Direction { along, .. } => Some(along.as_vec()),
            Orientation::Parallel { .. } => return None,
        };
        let (at, placed) = carried.stations;
        // the stations rise along the path
        let station = at.partition_point(|&f| f < run.at[0]);
        let placed = placed
            .get(station)
            .filter(|_| at.get(station) == Some(&run.at[0]))?;
        let k = run.axis.as_vec();
        let n = run.radial.normalized()?.as_vec();
        let around = k.cross(n);
        let radius = run.radial.length();
        let c = fmath::hypot(radius, run.rise);
        let b = (around * run.rise - k * radius) * (1.0 / c);
        let in_plane = |v: Vec3| Vec2::new(v.dot(n), v.dot(b));
        let o = (carried.lift)(Point2::new(0.0, 0.0));
        let axis = |q: Point2| in_plane(placed.apply((carried.lift)(q) - o));
        let origin = in_plane(placed.apply(o - placed.from));
        let round = match outline.segments {
            [Segment::Circle { centre, .. }] => {
                let to = origin
                    + axis(Point2::new(1.0, 0.0)) * centre.x
                    + axis(Point2::new(0.0, 1.0)) * centre.y;
                to.length() <= zone * 1e-3
            }
            _ => false,
        };
        let shape = &carried.shape;
        let up = up.map(|d| Vec3::new(d.dot(n), d.dot(around), d.dot(k)));
        let still = shape.twist == 0.0
            && up.is_some_and(|d| fmath::hypot(d.x, d.y) * carried.every <= zone * 1e-3);
        let scale = |u: f64| 1.0 + (shape.end_scale - 1.0) * u;
        Some(Self {
            outline,
            origin,
            x: axis(Point2::new(1.0, 0.0)),
            y: axis(Point2::new(0.0, 1.0)),
            far: carried.every,
            radius,
            rise: run.rise,
            angle: run.angle,
            twist: shape.twist * (run.at[1] - run.at[0]),
            end_scale: scale(run.at[1]) / scale(run.at[0]),
            up,
            alike: round || still,
            zone,
        })
    }

    /// Whether the helix rises no more than the resolution in a turn and carries the profile as
    /// drawn, so each coil lies on the one before it.
    fn same_place(&self) -> bool {
        self.even() && self.twist == 0.0 && TAU * self.rise.abs() <= self.zone
    }

    /// Whether every section has one size.
    fn even(&self) -> bool {
        self.end_scale == 1.0
    }

    /// The section's turn about the path at `phi` since the helix's start, as its cosine and sine,
    /// and its size over the start's, along the helix of rise `b`.
    fn law(&self, b: f64, phi: f64) -> (Vec2, f64) {
        let c = fmath::hypot(self.radius, b);
        let carried = match self.up {
            // the rotation-minimising frame turns back against the screw
            None => -b * phi / c,
            Some(d) => {
                let across = |phi: f64| {
                    let (s, co) = fmath::sin_cos(phi);
                    let (out, on) = (d.x * co + d.y * s, d.y * co - d.x * s);
                    fmath::atan2((b * on - self.radius * d.z) / c, out)
                };
                across(phi) - across(0.0)
            }
        };
        let u = phi / self.angle;
        let (s, co) = fmath::sin_cos(carried + self.twist * u);
        (Vec2::new(co, s), 1.0 + (self.end_scale - 1.0) * u)
    }

    /// The drawn point `q` in the section `law`'s `(N, B)`.
    fn placed(&self, (turn, size): (Vec2, f64), q: Point2) -> Vec2 {
        let w = (self.origin + self.x * q.x + self.y * q.y) * size;
        Vec2::new(turn.x * w.x - turn.y * w.y, turn.y * w.x + turn.x * w.y)
    }

    /// The point drawn at `w` of the section `law` ([`Self::placed`] back).
    fn drawn(&self, (turn, size): (Vec2, f64), w: Vec2) -> Option<Point2> {
        let back = Vec2::new(turn.x * w.x + turn.y * w.y, turn.x * w.y - turn.y * w.x);
        let d = back * (1.0 / size) - self.origin;
        let det = self.x.x * self.y.y - self.x.y * self.y.x;
        let q = Point2::new(
            (d.x * self.y.y - d.y * self.y.x) / det,
            (self.x.x * d.y - self.x.y * d.x) / det,
        );
        (q.x.is_finite() && q.y.is_finite()).then_some(q)
    }

    /// The section of the next turn that holds the place `w` of the section at `phi`, and that
    /// place in it (module docs); `None` where there is none.
    fn next(&self, b: f64, phi: f64, w: Vec2) -> Option<(f64, Vec2)> {
        let a = self.radius;
        let c = fmath::hypot(a, b);
        let (out, on, up) = (a + w.x, b * w.y / c, -a * w.y / c);
        let rho = fmath::hypot(out, on);
        let (ar, bb) = (a * rho, b * b);
        if ar <= bb {
            return None;
        }
        let s1 = -fmath::atan2(on, out);
        // the slope is above nothing between `-most` and `most`
        let most = fmath::acos(-bb / ar);
        if s1.abs() >= most {
            return None;
        }
        let want = ar * fmath::sin(s1) + bb * (s1 - TAU);
        let (mut lo, mut hi) = (-most, most);
        if want <= ar * fmath::sin(lo) + bb * lo {
            return None;
        }
        let mut s = (want / (ar + bb)).clamp(lo, hi);
        for _ in 0..60 {
            let (sin, cos) = fmath::sin_cos(s);
            let f = ar * sin + bb * s - want;
            if f > 0.0 {
                hi = s;
            } else {
                lo = s;
            }
            let step = s - f / (ar * cos + bb);
            let to = if step > lo && step < hi {
                step
            } else {
                0.5 * (lo + hi)
            };
            let moved = (to - s).abs();
            s = to;
            if moved <= 4.0 * f64::EPSILON {
                break;
            }
        }
        let on_by = TAU + s - s1;
        let (sin, cos) = fmath::sin_cos(s);
        let v = (-b * rho * sin - a * (up - b * on_by)) / c;
        Some((phi + on_by, Vec2::new(rho * cos - a, v)))
    }

    /// The outline's point at `t` in the section at `phi`, read against the next coil; `None`
    /// where no section of the next turn holds it.
    fn read(
        &self,
        b: f64,
        phi: f64,
        t: f64,
        spend: &mut Spend<'_>,
    ) -> Result<Option<Read>, MakeError> {
        spend.charge(1)?;
        let Some((q, on, p, law)) = self.meets_plane(b, phi, t) else {
            return Ok(None);
        };
        let size = self.x.length() * law.1;
        // no point off the outline's box is nearer to the outline than to the box
        let off = away((self.outline.lo, self.outline.hi), p);
        let depth = if off > 10.0 * self.zone {
            Some(-off)
        } else {
            self.inside(p, spend)?
        };
        Ok(depth.map(|depth| Read {
            depth: depth * size,
            crossing: Crossing {
                phi: [phi, on],
                drawn: [q, p],
            },
        }))
    }

    /// The outline's point at `t`, drawn; the next turn's section that holds its place in the
    /// section at `phi`; that place drawn in it; and that section's law.
    fn meets_plane(&self, b: f64, phi: f64, t: f64) -> Option<(Point2, f64, Point2, (Vec2, f64))> {
        let n = self.outline.segments.len();
        let i = (t.floor() as usize).min(n - 1);
        let q = self.outline.segments.get(i)?.point_at(t - i as f64);
        let (on, w) = self.next(b, phi, self.placed(self.law(b, phi), q))?;
        if on > self.angle {
            return None;
        }
        let law = self.law(b, on);
        Some((q, on, self.drawn(law, w)?, law))
    }

    /// How far inside the outline the drawn point `p` lies (below nothing outside); `None` where
    /// that is not decided.
    fn inside(&self, p: Point2, spend: &mut Spend<'_>) -> Result<Option<f64>, MakeError> {
        let outline = self.outline;
        let gap = |e: &Extent2d| away((e.min(), e.max()), p);
        let price = |boxes: &[Extent2d]| boxes.len().div_ceil(BOXES.0) as u64;
        let mut first = (0, f64::INFINITY);
        for (i, boxes) in outline.boxes.chunks(BOXES.1).enumerate() {
            spend.steps(price(boxes))?;
            for (j, e) in boxes.iter().enumerate() {
                let g = gap(e);
                if g < first.1 {
                    first = (i * BOXES.1 + j, g);
                }
            }
        }
        let distance = |i: usize| outline.segments.get(i).and_then(|s| s.distance_to(p));
        // the segment of the nearest box, then those whose box is nearer than what was found
        spend.charge(1)?;
        let Some(mut near) = distance(first.0) else {
            return Ok(None);
        };
        for (i, boxes) in outline.boxes.chunks(BOXES.1).enumerate() {
            spend.steps(price(boxes))?;
            for (j, e) in boxes.iter().enumerate() {
                let i = i * BOXES.1 + j;
                if i == first.0 || gap(e) >= near {
                    continue;
                }
                spend.charge(1)?;
                let Some(d) = distance(i) else {
                    return Ok(None);
                };
                near = near.min(d);
            }
        }
        let turns = loop_winding_paid(outline.segments, p, |n| spend.steps(n))?;
        Ok(turns.map(|w| if w == 0 { -near } else { near }))
    }

    /// The deepest place the outline of the section at `phi` has in the next coil, as far as it
    /// matters: a point deeper than `deep` ends the search.
    fn section(
        &self,
        b: f64,
        phi: f64,
        deep: f64,
        spend: &mut Spend<'_>,
    ) -> Result<Section, MakeError> {
        let at: Vec<Option<Read>> = self
            .outline
            .params
            .iter()
            .map(|&t| self.read(b, phi, t, spend))
            .collect::<Result<_, _>>()?;
        let n = at.len();
        let depth = |j: usize| {
            at.get(j % n)
                .copied()
                .flatten()
                .map_or(f64::NEG_INFINITY, |r| r.depth)
        };
        let param = |j: usize| {
            let t = self.outline.params.get(j % n).copied().unwrap_or(0.0);
            t + (j / n * self.outline.segments.len()) as f64
        };
        let around = |t: f64| t.rem_euclid(self.outline.segments.len() as f64);
        // the outline comes out of the next coil on one side of `j`, with no point read past a cap
        // before it does
        let leaves = exits(at.iter().map(|r| match r {
            None => Some(false),
            Some(r) if r.depth < -self.zone => Some(true),
            Some(_) => None,
        }));
        let leaves = |j: usize| leaves.get(j).copied().unwrap_or(false);
        let slope = self.stretch(b);
        let mut most = f64::NEG_INFINITY;
        for j in 0..n {
            let here = depth(j);
            if here < depth(j + n - 1) || here < depth(j + 1) || here == f64::NEG_INFINITY {
                continue;
            }
            most = most.max(here);
            if here > deep {
                if let (true, Some(Some(r))) = (leaves(j), at.get(j)) {
                    return Ok(Section::Crosses(r.crossing));
                }
                continue;
            }
            let (from, to) = (param(j + n - 1), param(j + n + 1));
            let point = |j: usize| {
                at.get(j % n)
                    .copied()
                    .flatten()
                    .map(|r| r.crossing.drawn[0])
            };
            let step = [point(j + n - 1), point(j + 1)]
                .into_iter()
                .flatten()
                .zip([point(j); 2].into_iter().flatten())
                .map(|(p, q)| p.distance(q))
                .fold(0.0_f64, f64::max);
            if here + slope * step * self.x.length() * self.end_scale.max(1.0) <= deep {
                continue;
            }
            let mut found = None;
            let top = golden((from, to), deep, |t| {
                let r = self.read(b, phi, around(t), spend)?;
                if let Some(r) = r.filter(|r| r.depth > deep) {
                    found = Some(r.crossing);
                }
                Ok(r.map_or(f64::NEG_INFINITY, |r| r.depth))
            })?;
            most = most.max(top);
            if let (Some(crossing), true) = (found, leaves(j)) {
                return Ok(Section::Crosses(crossing));
            }
        }
        Ok(Section::Clear(most))
    }

    /// A bound for the search (not a proof) on how much faster than along the profile a place
    /// moves in the next section.
    fn stretch(&self, b: f64) -> f64 {
        1.5 * (1.0 + (b / self.radius) * (b / self.radius))
    }

    /// [`least`] along the helix of rise `b`.
    fn least(&self, b: f64) -> Option<f64> {
        least((self.radius, self.far), b)
    }

    /// A place of one coil deeper than `deep` (mm) in the next along the helix of rise `b`, where
    /// the search finds one; below nothing, `deep` is how far apart the two are to stay.
    fn meet(
        &self,
        b: f64,
        deep: f64,
        spend: &mut Spend<'_>,
    ) -> Result<Option<Crossing>, MakeError> {
        let Some(end) = self.least(b).map(|least| self.angle - least) else {
            return Ok(None);
        };
        if end <= 0.0 {
            return Ok(None);
        }
        let rate = self.twist / self.angle - b / fmath::hypot(self.radius, b);
        // sections of one size come round again with the profile's turn about the path
        let (last, rate) = match self.up {
            _ if self.even() && (self.alike || (self.up.is_none() && rate == 0.0)) => (0.0, 0.0),
            None if self.even() => (end.min(TAU / rate.abs()), rate.abs()),
            None => (end, rate.abs()),
            Some(_) if self.even() && self.twist == 0.0 => (end.min(TAU), 1.0),
            Some(_) => (end, 1.0 + self.twist.abs() / self.angle),
        };
        let n = if last == 0.0 {
            0
        } else {
            ((last * rate / STEP).ceil() as usize).clamp(8, MOST_SECTIONS)
        };
        let phi = |i: usize| last * i as f64 / n.max(1) as f64;
        let mut most = Vec::with_capacity(n + 1);
        for i in 0..=n {
            match self.section(b, phi(i), deep, spend)? {
                Section::Clear(d) => most.push(d),
                Section::Crosses(s) => return Ok(Some(s)),
            }
        }
        let depth = |i: usize| most.get(i).copied().unwrap_or(f64::NEG_INFINITY);
        let step = last * rate / n.max(1) as f64;
        for i in 0..=n {
            let here = depth(i);
            if here == f64::NEG_INFINITY
                || n == 0
                || (i > 0 && here < depth(i - 1))
                || here < depth(i + 1)
                || here + self.stretch(b) * 2.0 * self.far * step <= deep
            {
                continue;
            }
            let mut found = None;
            golden((phi(i.saturating_sub(1)), phi((i + 1).min(n))), deep, |f| {
                Ok(match self.section(b, f, deep, spend)? {
                    Section::Clear(d) => d,
                    Section::Crosses(s) => {
                        found = Some(s);
                        f64::INFINITY
                    }
                })
            })?;
            if found.is_some() {
                return Ok(found);
            }
        }
        Ok(None)
    }

    /// A pitch to try: one above the helix's own (mm) at which the search finds the coils
    /// [`CLEAR`] zones apart, the radius, the turns and the laws kept: from the pitch at which the profile's
    /// height keeps them apart ([`Self::least`]), halved towards the helix's own to the zone or
    /// until [`PITCH_WORK`] or the budget is spent. Every halving keeps a pitch found clear, so
    /// one that stops early names a larger pitch found clear. It is rounded up until the height
    /// still keeps apart what it kept apart when the rise is worked out from it again. Under a
    /// profile that turns there may be lower ones, and higher ones at which the coils meet; the
    /// sweep's other rules, as those on its end faces, are not asked.
    fn clear_pitch(&self, spend: &mut Spend<'_>) -> Result<f64, MakeError> {
        let own = self.rise.abs();
        // `pi b^2 >= 2 a far` keeps any profile's coils apart
        let high = (self.radius * self.far).sqrt().max(own);
        let mut hi = halved((own, high), 0.0, |b| Ok(self.least(b).is_none()))?;
        let limit = PITCH_WORK.min(spend.budget.remaining());
        let mut work = Budget::new(limit);
        let mut ask = Spend::new(&mut work, spend.stop);
        let found = halved((own, hi), self.zone / TAU, |b| {
            let clear = self
                .meet(b * self.rise.signum(), -CLEAR * self.zone, &mut ask)?
                .is_none();
            if clear {
                hi = b;
            }
            Ok(clear)
        });
        // booked whichever way it ended, a stop among them; never past what was left
        spend.budget.record(work.used().min(limit));
        match found {
            Ok(_) | Err(MakeError::Unsupported(Unsupported::CrossingWork(_))) => {}
            Err(e) => return Err(e),
        }
        spend.steps(0)?;
        let apart = self.least(hi).is_none();
        let mut pitch = TAU * hi;
        while apart && self.least(pitch / TAU).is_some() {
            pitch = pitch.next_up();
        }
        Ok(pitch)
    }
}

/// The least turn between two sections of neighbouring coils that share a place, along the helix
/// of radius `a` and rise `b`, by how far round the axis a profile that reaches `far` from the
/// path stands; `None` where its height keeps the coils apart.
fn least((a, far): (f64, f64), b: f64) -> Option<f64> {
    let c = fmath::hypot(a, b);
    let round = if a > far {
        fmath::atan2(far * b.abs() / c, a - far)
    } else {
        FRAC_PI_2
    };
    let least = TAU - 2.0 * round;
    // a place of both stands `c |b| least / a` or more lower in the later one
    (2.0 * far * a >= c * b.abs() * least).then_some(least)
}

/// For each place of a closed row, whether the nearest mark on either side of it, its own first,
/// is an exit (`Some(true)`) and not a break (`Some(false)`). Two walks each way round.
fn exits(marks: impl ExactSizeIterator<Item = Option<bool>>) -> Vec<bool> {
    let marks: Vec<Option<bool>> = marks.collect();
    let mut out = vec![false; marks.len()];
    let mut last = None;
    for _ in 0..2 {
        for (o, m) in out.iter_mut().zip(&marks) {
            last = m.or(last);
            *o |= last == Some(true);
        }
    }
    last = None;
    for _ in 0..2 {
        for (o, m) in out.iter_mut().zip(&marks).rev() {
            last = m.or(last);
            *o |= last == Some(true);
        }
    }
    out
}

/// The upper end of `lo..hi` halved to `width` (or to neighbouring numbers) towards the place
/// where `clear` stops holding; it is taken to hold at `hi`.
fn halved(
    (mut lo, mut hi): (f64, f64),
    width: f64,
    mut clear: impl FnMut(f64) -> Result<bool, MakeError>,
) -> Result<f64, MakeError> {
    while hi - lo > width {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if clear(mid)? {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Ok(hi)
}

/// How far the point `p` lies off the box from `lo` to `hi`.
fn away((lo, hi): (Point2, Point2), p: Point2) -> f64 {
    Vec2::new(
        (lo.x - p.x).max(p.x - hi.x).max(0.0),
        (lo.y - p.y).max(p.y - hi.y).max(0.0),
    )
    .length()
}

/// The most of `f` found by golden section over `lo..hi`, ended by a value past `enough`.
fn golden(
    (mut lo, mut hi): (f64, f64),
    enough: f64,
    mut f: impl FnMut(f64) -> Result<f64, MakeError>,
) -> Result<f64, MakeError> {
    const IN: f64 = 0.618_033_988_749_894_9;
    let (mut p, mut q) = (hi - IN * (hi - lo), lo + IN * (hi - lo));
    let (mut fp, mut fq) = (f(p)?, f(q)?);
    let mut most = fp.max(fq);
    for _ in 0..GOLDEN {
        if most > enough {
            break;
        }
        if fp > fq {
            (hi, q, fq) = (q, p, fp);
            p = hi - IN * (hi - lo);
            fp = f(p)?;
            most = most.max(fp);
        } else {
            (lo, p, fp) = (p, q, fq);
            q = lo + IN * (hi - lo);
            fq = f(q)?;
            most = most.max(fq);
        }
    }
    Ok(most)
}

#[cfg(test)]
mod tests;
