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
//! **The rule.** Two coils meet where a point of the outline at `phi` lies inside the section
//! of the next turn by more than [`DEEP`] zones, while the same outline also comes outside that
//! section: the walls then cross. Each is read in closed form (the plane by Newton's method), so a
//! refusal always has its two places. A connected profile that reaches the turn after next also
//! meets the next one, so only the next is read.
//!
//! **The search** for the deepest point is sampled: the outline in steps, sections every
//! [`STEP`] of the profile's turn about the path, and every rise between them that could reach
//! the limit is refined. What it misses builds, as before. Coils that a bound on the profile's
//! height keeps apart are not searched at all.
//!
//! **Not read:** an open chain's sheet, rails, a profile kept parallel (its sections lie in
//! parallel planes and never meet), other pieces of the path, and a helix of one turn or less.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Segment, loop_winding};

use super::Carriage;
use crate::error::{MakeError, Refusal};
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

/// The most sections read along a helix.
const MOST_SECTIONS: usize = 720;

/// The fewest points read round the outline, and the fewest on a segment.
const POINTS: (usize, usize) = (64, 4);

/// Steps of a golden section search: a bracket narrows to `1e-6` of itself.
const GOLDEN: usize = 29;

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
fn runs(path: &Path, gap: f64) -> Vec<Run> {
    let ends: Vec<f64> = path.joints().map(|(_, f, _)| f).chain([1.0]).collect();
    let mut out: Vec<Run> = Vec::new();
    let mut joined = false;
    for (piece, (p, f0, _)) in path.joints().enumerate() {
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
        let f1 = ends.get(piece + 1).copied().unwrap_or(1.0);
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
    out
}

/// Every helix of `path` of more than one turn carries the profile `carried` clear of its next
/// turn, as far as the rule reads (module docs).
///
/// # Errors
///
/// [`Refusal::CoilsMeet`] at the first helix whose coils meet.
pub(super) fn clear(path: &Path, carried: &Carriage<'_>) -> Result<(), MakeError> {
    for run in runs(path, carried.zone * 1e-3) {
        if run.angle <= TAU {
            continue;
        }
        let Some(coils) = Coils::new(&run, carried) else {
            continue;
        };
        if coils.same_place() || coils.meet(run.rise, DEEP * coils.zone, &mut 0).is_some() {
            return Err(MakeError::Refused(Refusal::CoilsMeet {
                piece: run.piece,
                pitch: TAU * run.rise.abs(),
                needs: coils.needs(),
            }));
        }
    }
    Ok(())
}

/// A place two coils share.
#[cfg_attr(not(test), allow(dead_code))]
#[derive(Debug, Clone, Copy, PartialEq)]
struct Shared {
    /// The two sections' turns from the helix's start.
    phi: [f64; 2],
    /// The place in each section: on the outline of the first, inside the second, as drawn.
    drawn: [Point2; 2],
}

/// A point of the outline read against the next coil.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Read {
    /// How far inside the next section it lies (mm; negative outside, at most its true value).
    depth: f64,
    shared: Shared,
}

/// A profile carried square to a helix by shape laws.
struct Coils<'a> {
    outline: &'a [Segment],
    /// Points round the outline, by segment and parameter: `i + s`.
    params: Vec<f64>,
    /// The outline's box, as drawn.
    lo: Point2,
    hi: Point2,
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
    /// `None` for an outline that does not close, or a profile the rule does not read.
    fn new(run: &Run, carried: &Carriage<'a>) -> Option<Self> {
        let outline = carried.outer;
        let zone = carried.zone;
        let whole = matches!(outline, [Segment::Circle { .. }]);
        let gap = outline.last()?.end().distance(outline.first()?.start());
        if !(whole || gap <= zone) {
            return None;
        }
        let up = match carried.shape.orientation {
            Orientation::Perpendicular => None,
            Orientation::Direction { along, .. } => Some(along.as_vec()),
            Orientation::Parallel { .. } => return None,
        };
        let (at, placed) = carried.stations;
        let placed = at
            .iter()
            .zip(placed)
            .find(|&(&f, _)| f == run.at[0])
            .map(|(_, p)| p)?;
        let k = run.axis.as_vec();
        let n = run.radial.normalized()?.as_vec();
        let around = k.cross(n);
        let radius = run.radial.length();
        let c = fmath::hypot(radius, run.rise);
        let b = (around * run.rise - k * radius) * (1.0 / c);
        let in_plane = |v: Vec3| Vec2::new(v.dot(n), v.dot(b));
        let o = (carried.lift)(Point2::new(0.0, 0.0));
        let axis = |q: Point2| in_plane(placed.apply((carried.lift)(q) - o));
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for s in outline {
            let e = s.bounds()?;
            (lo.x, lo.y) = (lo.x.min(e.min().x), lo.y.min(e.min().y));
            (hi.x, hi.y) = (hi.x.max(e.max().x), hi.y.max(e.max().y));
        }
        let origin = in_plane(placed.apply(o - placed.from));
        let round = match outline {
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
        let each = POINTS.1.max(POINTS.0.div_ceil(outline.len()));
        let params = (0..outline.len() * each)
            .map(|j| j as f64 / each as f64)
            .collect();
        Some(Self {
            outline,
            params,
            lo,
            hi,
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
    fn read(&self, b: f64, phi: f64, t: f64, reads: &mut usize) -> Option<Read> {
        *reads += 1;
        let n = self.outline.len();
        let i = (t.floor() as usize).min(n - 1);
        let q = self.outline.get(i)?.point_at(t - i as f64);
        let (on, w) = self.next(b, phi, self.placed(self.law(b, phi), q))?;
        if on > self.angle {
            return None;
        }
        let law = self.law(b, on);
        let p = self.drawn(law, w)?;
        let size = self.x.length() * law.1;
        // no point off the outline's box is nearer to the outline than to the box
        let off = Vec2::new(
            (self.lo.x - p.x).max(p.x - self.hi.x).max(0.0),
            (self.lo.y - p.y).max(p.y - self.hi.y).max(0.0),
        )
        .length();
        let depth = if off > 10.0 * self.zone {
            -off
        } else {
            let mut near = f64::INFINITY;
            for s in self.outline {
                near = near.min(s.distance_to(p)?);
            }
            if loop_winding(self.outline, p)? == 0 {
                -near
            } else {
                near
            }
        };
        Some(Read {
            depth: depth * size,
            shared: Shared {
                phi: [phi, on],
                drawn: [q, p],
            },
        })
    }

    /// The deepest place the outline of the section at `phi` has in the next coil, as far as it
    /// matters: a point deeper than `deep` ends the search. `Err` where the walls cross there.
    fn section(&self, b: f64, phi: f64, deep: f64, reads: &mut usize) -> Result<f64, Shared> {
        let at: Vec<Option<Read>> = self
            .params
            .iter()
            .map(|&t| self.read(b, phi, t, reads))
            .collect();
        let n = at.len();
        let depth = |j: usize| {
            at.get(j % n)
                .copied()
                .flatten()
                .map_or(f64::NEG_INFINITY, |r| r.depth)
        };
        let param = |j: usize| {
            let t = self.params.get(j % n).copied().unwrap_or(0.0);
            t + (j / n * self.outline.len()) as f64
        };
        let around = |t: f64| t.rem_euclid(self.outline.len() as f64);
        // the outline comes out of the next coil on one side of `j`, never past a cap
        let leaves = |j: usize| {
            let out = |k: usize| match at.get(k % n).copied().flatten() {
                None => Some(false),
                Some(r) if r.depth < -self.zone => Some(true),
                Some(_) => None,
            };
            (0..n).find_map(|i| out(j + i)) == Some(true)
                || (0..n).find_map(|i| out(j + n - i)) == Some(true)
        };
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
                    return Err(r.shared);
                }
                continue;
            }
            let (from, to) = (param(j + n - 1), param(j + n + 1));
            let point = |j: usize| at.get(j % n).copied().flatten().map(|r| r.shared.drawn[0]);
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
                let r = self.read(b, phi, around(t), reads);
                if let Some(r) = r.filter(|r| r.depth > deep) {
                    found = Some(r.shared);
                }
                r.map_or(f64::NEG_INFINITY, |r| r.depth)
            });
            most = most.max(top);
            if let (Some(shared), true) = (found, leaves(j)) {
                return Err(shared);
            }
        }
        Ok(most)
    }

    /// A bound for the search (not a proof) on how much faster than along the profile a place
    /// moves in the next section.
    fn stretch(&self, b: f64) -> f64 {
        1.5 * (1.0 + (b / self.radius) * (b / self.radius))
    }

    /// The least turn between two sections of the next coil that share a place, by how far round
    /// the axis the profile reaches; `None` where the profile's height keeps the coils apart.
    fn least(&self, b: f64) -> Option<f64> {
        let (a, c) = (self.radius, fmath::hypot(self.radius, b));
        let round = if a > self.far {
            fmath::atan2(self.far * b.abs() / c, a - self.far)
        } else {
            FRAC_PI_2
        };
        let least = TAU - 2.0 * round;
        // a place of both stands `c |b| least / a` or more lower in the later one
        (2.0 * self.far * a >= c * b.abs() * least).then_some(least)
    }

    /// A place of one coil deeper than `deep` (mm) in the next along the helix of rise `b`, where
    /// the search finds one; below nothing, `deep` is how far apart the two are to stay.
    fn meet(&self, b: f64, deep: f64, reads: &mut usize) -> Option<Shared> {
        let end = self.angle - self.least(b)?;
        if end <= 0.0 {
            return None;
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
            match self.section(b, phi(i), deep, reads) {
                Ok(d) => most.push(d),
                Err(s) => return Some(s),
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
            golden(
                (phi(i.saturating_sub(1)), phi((i + 1).min(n))),
                deep,
                |f| match self.section(b, f, deep, reads) {
                    Ok(d) => d,
                    Err(s) => {
                        found = Some(s);
                        f64::INFINITY
                    }
                },
            );
            if found.is_some() {
                return found;
            }
        }
        None
    }

    /// The least pitch from the helix's own up (mm), to the zone, at which the search finds the
    /// coils [`CLEAR`] zones apart, the radius, the turns and the laws kept.
    fn needs(&self) -> f64 {
        let near = |b: f64| {
            let deep = -CLEAR * self.zone;
            self.meet(b * self.rise.signum(), deep, &mut 0).is_some()
        };
        let mut lo = self.rise.abs();
        let mut hi = lo.max(10.0 * self.zone);
        while near(hi) {
            lo = hi;
            hi *= 2.0;
        }
        while TAU * (hi - lo) > self.zone {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if near(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        TAU * hi
    }
}

/// The most of `f` found by golden section over `lo..hi`, ended by a value past `enough`.
fn golden((mut lo, mut hi): (f64, f64), enough: f64, mut f: impl FnMut(f64) -> f64) -> f64 {
    const IN: f64 = 0.618_033_988_749_894_9;
    let (mut p, mut q) = (hi - IN * (hi - lo), lo + IN * (hi - lo));
    let (mut fp, mut fq) = (f(p), f(q));
    let mut most = fp.max(fq);
    for _ in 0..GOLDEN {
        if most > enough {
            break;
        }
        if fp > fq {
            (hi, q, fq) = (q, p, fp);
            p = hi - IN * (hi - lo);
            fp = f(p);
            most = most.max(fp);
        } else {
            (lo, p, fp) = (p, q, fq);
            q = lo + IN * (hi - lo);
            fq = f(q);
            most = most.max(fq);
        }
    }
    most
}

#[cfg(test)]
mod tests;
