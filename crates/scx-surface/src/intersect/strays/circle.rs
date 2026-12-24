// Written for solidcorex. Apache-2.0.
//! Circles whose distance from a cone or torus turns only at known places: one square to the
//! axis, and one in a plane through it.
//!
//! These run at the tolerance by construction (a rod set `tol` past a rim, a ball `tol` past a
//! wall), where no bound of a cell can tell a tie. Between the places where the distance turns
//! ([`Extreme`]) it is monotone and no larger than at the two ends, so nothing between needs a bound;
//! and at such a place it is told by the circle's centre.

use core::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::eft::{two_prod, two_sum};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::super::{Event, Kind, Shape, Target, cone_foot};
use crate::error::SurfaceError;

/// How far a sum of a few products of stored directions may be off, over their size.
const TILT: f64 = 8.0 * f64::EPSILON;

/// A place where a circle's distance from the surface turns.
struct Extreme {
    t: f64,
    /// Out from the axis on the place's side, where the circle has places on two.
    side: Option<Vec3>,
    /// Whether it is within the tolerance; `None` where the numbers do not tell.
    near: Option<bool>,
}

/// Between which places a circle's distance is monotone.
enum How {
    /// All of it at one distance, exactly.
    About,
    /// Square to the axis: the distance is a function of the distance `rho` from the axis.
    Square {
        /// How deep inside a torus's tube it runs at the tube's middle; nothing on a cone.
        depth: f64,
    },
    /// So near to being about the axis that it is not told where it is farthest from it: whether
    /// all it can reach is within the tolerance.
    Band(bool),
    /// In a plane through the axis: its centre `s` out and `z` up, the unit way out, and the
    /// circle's own directions in that plane.
    Meridian {
        s: f64,
        z: f64,
        x: [f64; 2],
        y: [f64; 2],
        /// No less than how far a place of the circle stands from the one in that plane it is
        /// read as.
        off: f64,
        /// Where it is all but about a torus's tube's middle, and turns nowhere that can be told:
        /// the side of the axis, and how far from the surface it is there at most.
        about: Option<(f64, f64)>,
    },
}

/// A circle by where its distance turns.
pub(super) struct Turns {
    extremes: Vec<Extreme>,
    how: How,
    radius: f64,
}

impl Turns {
    /// `None` for any other curve, and on any other surface but where the circle is about its axis.
    pub(super) fn of(c: &Curve, target: &Target, tol: f64) -> Option<Self> {
        let Curve::Circle(k) = c else {
            return None;
        };
        let radius = k.radius().mm();
        let ([nx, ny, nz], [ex, ey, _]) = target.axes.along(*k.frame().z());
        let ([x, y, z], [cx, cy, cz]) = target.axes.local_within(k.frame().origin());
        let axis = target.axes.z;
        let normal = k.frame().z().as_vec();
        // Square to the axis exactly: the same stored direction, or no part of it beside.
        let square = normal == axis || normal == -axis || [nx, ny, ex, ey] == [0.0; 4];
        // (An oblique cylinder is not turned about its axis.)
        let turned = !matches!(target.shape, Shape::Oblique { .. });
        if turned && square && [x, y, cx, cy] == [0.0; 4] {
            return Some(Self {
                extremes: Vec::new(),
                how: How::About,
                radius,
            });
        }
        if !matches!(target.shape, Shape::Cone { .. } | Shape::Torus { .. }) {
            return None;
        }
        let ([ax, ay, az], ea) = target.axes.along(*k.frame().x());
        let ([bx, by, bz], eb) = target.axes.along(*k.frame().y());
        let sign = k.sense().sign();
        let m = fmath::hypot(x, y);
        // Where the circle stands out from its centre along `d`.
        let at = |[dx, dy, dz]: [f64; 3]| {
            fmath::atan2(
                sign * (dx * bx + dy * by + dz * bz),
                dx * ax + dy * ay + dz * az,
            )
        };
        if square {
            let mut out = Vec::with_capacity(2);
            let place = Square {
                m,
                off: pad(cx + cy),
                z,
                high: cz,
                radius,
            };
            if m <= pad(cx + cy) {
                let near = place.all_near(target, tol)?;
                return Some(Self {
                    extremes: out,
                    how: How::Band(near),
                    radius,
                });
            }
            for (way, farthest) in [(1.0, true), (-1.0, false)] {
                out.push(Extreme {
                    t: at([way * x, way * y, 0.0]),
                    side: None,
                    near: place.near(farthest, target, tol)?,
                });
            }
            let depth = match target.shape {
                Shape::Torus { small, .. } => pad(small - z.abs() + cz),
                _ => 0.0,
            };
            return Some(Self {
                extremes: out,
                how: How::Square { depth },
                radius,
            });
        }
        let skew = (nx * x + ny * y).abs();
        if nz.abs() > TILT || skew > cx + cy + TILT * (x.abs() + y.abs() + radius) {
            return None;
        }
        let level = fmath::hypot(nx, ny);
        let (ux, uy) = (-ny / level, nx / level);
        let s = m.copysign(x * ux + y * uy);
        // What the circle's plane leans, and the roundings of each direction: none where the
        // circle's own two are the surface's, to the bit, and the plane is the axis's exactly.
        let exact = |v: [f64; 3], e: [f64; 3]| {
            e == [0.0; 3]
                && v.iter().filter(|x| **x == 0.0).count() == 2
                && v.iter().any(|x| x.abs() == 1.0)
        };
        let lean = if nz == 0.0 && exact([ax, ay, az], ea) && exact([bx, by, bz], eb) {
            0.0
        } else {
            (nz.abs() + TILT) * radius
        };
        let off = [pad(cx + cy + skew + lean), pad(cz + lean)];
        let depart = pad(off[0] + off[1]);
        let mut about = None;
        let mut out = Vec::with_capacity(4);
        for way in [1.0, -1.0] {
            let side = target.axes.x * (way * ux) + target.axes.y * (way * uy);
            let places = match parting([way * s, z], off, radius, target, tol) {
                Ok(places) => places,
                Err(most) => {
                    about = Some((way, pad(most + depart)));
                    continue;
                }
            };
            for ([ds, dz], near) in places {
                let (ps, pz) = (way * s + radius * ds, z + radius * dz);
                let on_wall = match target.shape {
                    Shape::Cone { r, k, .. } => r + k * cone_foot(ps, pz, r, k) > 0.0,
                    _ => true,
                };
                if ps > 0.0 && on_wall {
                    out.push(Extreme {
                        t: at([way * ds * ux, way * ds * uy, dz]),
                        side: Some(side),
                        near,
                    });
                }
            }
        }
        Some(Self {
            extremes: out,
            how: How::Meridian {
                s,
                z,
                x: [ax * ux + ay * uy, az],
                y: [sign * (bx * ux + by * uy), sign * bz],
                off: depart,
                about,
            },
            radius,
        })
    }

    /// Whether it is about the axis, exactly: at one distance all round.
    pub(super) fn about_axis(&self) -> bool {
        matches!(self.how, How::About)
    }

    /// Puts an event at every place the distance turns. The equation `F` is the distance times a
    /// factor that changes along the circle, so in a plane through the axis its turn stands a
    /// little beside: on a ball's seam `1e-6 tol` past the tolerance off a wall, `2e-6` of a turn
    /// away and `1e-8 tol` under it. That turn is moved. An event at the very place (its parameter
    /// but for rounding) is read as the place is; no other event is.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] where the numbers do not tell whether such a place is within
    /// the tolerance.
    pub(super) fn place(
        &self,
        c: &Curve,
        target: &Target,
        events: &mut Vec<Event>,
        period: Option<f64>,
        tol: f64,
    ) -> Result<(), SurfaceError> {
        let Some(first) = events.first().map(|e| e.t) else {
            return Ok(());
        };
        let last = period.map_or_else(|| events.last().map_or(first, |e| e.t), |p| first + p);
        for x in &self.extremes {
            let t = first + (x.t - first).rem_euclid(TAU);
            let here =
                |e: &Event| apart(e.t, t) <= 8.0 * f64::EPSILON * t.abs().max(first.abs()).max(1.0);
            let at_event = events.iter().any(here);
            if t > last && !at_event {
                continue;
            }
            let near = x.near.ok_or(SurfaceError::Undecided { t })?;
            for e in events.iter_mut().filter(|e| here(e)) {
                e.near = near;
            }
            if t > last {
                continue;
            }
            // The turn of `F` that stands for this place: on its side, nearer it than the others,
            // no root between.
            let own = |e: &Event| {
                let d = apart(e.t, t);
                e.kind == Kind::Turn
                    && x.side
                        .is_none_or(|s| s.dot(c.point(e.t) - target.axes.o) > 0.0)
                    && self.extremes.iter().all(|o| d <= apart(e.t, o.t))
                    && !events
                        .iter()
                        .any(|r| r.kind == Kind::Root && apart(r.t, t) < d && apart(r.t, e.t) < d)
            };
            let turn = (0..events.len())
                .filter(|&k| events.get(k).is_some_and(own))
                .min_by(|&a, &b| {
                    let d = |k: usize| events.get(k).map_or(f64::INFINITY, |e| apart(e.t, t));
                    d(a).total_cmp(&d(b))
                });
            let mut e = Event::new(c, target, t, Kind::Turn, tol);
            e.near = near;
            if let Some(turn) = turn.and_then(|k| events.get_mut(k)) {
                *turn = e;
            } else if !at_event {
                e.kind = Kind::Probe;
                events.push(e);
            }
        }
        events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
        Ok(())
    }

    /// Whether the circle is no farther from the surface between `ends`, two neighbouring events
    /// after [`Turns::place`], than at the farther of the two; or is within `tol` all round.
    ///
    /// Square to the axis: `rho` is monotone between its turns, and at one height the distance
    /// falls to the surface and rises from it as `rho` grows, but inside a torus's tube, where it
    /// is largest over the middle. In a plane through the axis: on one side of it, and with its
    /// feet on a cone's nappe, the distance from the wall's line, or from the tube's middle, of
    /// the circle in that plane is monotone between its turns. The circle asked stands within
    /// `off` of that one, and so does its distance: at each end, and between them.
    /// (`rounding`: no less than that of an event's distance.)
    pub(super) fn falls(
        &self,
        c: &Curve,
        target: &Target,
        [a, b]: [&Event; 2],
        to: f64,
        tol: f64,
        rounding: f64,
    ) -> bool {
        let r = self.radius;
        let far = a.distance.max(b.distance);
        let (a, b) = (a.t, to);
        match self.how {
            How::About => true,
            How::Band(near) => near,
            How::Square { depth } => {
                let Shape::Torus { big, .. } = target.shape else {
                    return true;
                };
                let past = |t: f64| {
                    let (x, y, _) = target.axes.local(c.point(t));
                    fmath::hypot(x, y) - big
                };
                let (pa, pb) = (past(a), past(b));
                let slack = 32.0 * f64::EPSILON * (big + r);
                depth <= tol || (pa > slack && pb > slack) || (pa < -slack && pb < -slack)
            }
            How::Meridian {
                s,
                z,
                x,
                y,
                off,
                about,
            } => {
                let [xs, xz] = x;
                let [ys, yz] = y;
                let way = (s + r * (xs * fmath::cos(a) + ys * fmath::sin(a))).signum();
                let size = s.abs() + z.abs() + r;
                let out = least(way * s, [way * r * xs, way * r * ys], [a, b]);
                let slack = off + 32.0 * f64::EPSILON * size;
                if out.is_nan() || out <= slack {
                    return false;
                }
                if let Some((side, most)) = about
                    && side == way
                {
                    return most <= tol;
                }
                // Twice from the one circle to the other and back, and once for a turn placed a
                // rounding beside: `off / g` round where the tube's middle is `g` from the centre,
                // which moves the distance by less than `off`.
                // Where it is that circle, its ends' own reading.
                if off > 0.0 && pad(far + 3.0 * off + rounding) > tol {
                    return false;
                }
                let Shape::Cone { r: r0, k, .. } = target.shape else {
                    return true;
                };
                // `W` at the foot, times `1 + k^2`: `r + k (k s + z)`.
                let foot = |s: f64, z: f64| k * (k * way * s + z);
                let wall = least(
                    r0 + foot(s, z),
                    [foot(r * xs, r * xz), foot(r * ys, r * yz)],
                    [a, b],
                );
                wall > slack * (1.0 + k * k) + 32.0 * f64::EPSILON * r0.abs()
            }
        }
    }
}

/// How far apart two places of a circle are, the short way round.
fn apart(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// The least of `mid + p cos t + q sin t` for `t` from `a` to `b`.
fn least(mid: f64, [p, q]: [f64; 2], [a, b]: [f64; 2]) -> f64 {
    /// Within this of an end, the least is taken as reached.
    const BESIDE: f64 = 1e-6;
    let low = fmath::atan2(q, p) + PI;
    let next = low + ((a - BESIDE - low) / TAU).ceil() * TAU;
    if next <= b + BESIDE {
        return mid - fmath::hypot(p, q);
    }
    let at = |t: f64| mid + p * fmath::cos(t) + q * fmath::sin(t);
    at(a).min(at(b))
}

/// `x`, a sum of a few error bounds, rounded up; none at all stays none, as it tells a number that is
/// stored exactly.
fn pad(x: f64) -> f64 {
    x * (1.0 + 16.0 * f64::EPSILON)
}

/// `x` give or take `err`.
fn around(x: f64, err: f64) -> Ivl {
    if err == 0.0 {
        Ivl::from(x)
    } else {
        Ivl::from(x) + Ivl::new(-err, err)
    }
}

fn size(x: Ivl) -> Ivl {
    Ivl::new(x.mig(), x.mag())
}

/// Whether `d <= by`; `None` where the two are not told apart.
fn within(d: Ivl, by: Ivl) -> Option<bool> {
    if d.hi <= by.lo {
        Some(true)
    } else if d.lo > by.hi {
        Some(false)
    } else {
        None
    }
}

/// A circle square to the axis, its centre `m` from it and `z` up, give or take `off` and `high`.
struct Square {
    m: f64,
    off: f64,
    z: f64,
    high: f64,
    radius: f64,
}

impl Square {
    /// Whether the place farthest from the axis, or the nearest, is within `tol` of the surface;
    /// the outer `None` where the circle is past a cone's apex.
    ///
    /// Contact at a tie is defined where the numbers are the stored ones (the centre known
    /// exactly in the axes, the circle at a cone's height or in a torus's equator plane): one
    /// comparison of the centre's distance with a bound rounded once ([`rounded`]), a tie being
    /// contact. A rod set `tol` past a rim is at the tolerance only at its farthest place, and
    /// its stored centre is as a rule a rounding off (2.33 + 1e-5, with a radius of 0.07 in a
    /// rim of 1.8 + 0.6, stands 1.2e-16 past). Anywhere else the two are enclosed, and what
    /// is not told apart is left so.
    #[expect(clippy::option_option, reason = "no such place, or not told")]
    fn near(&self, out: bool, target: &Target, tol: f64) -> Option<Option<bool>> {
        let stored = self.off == 0.0 && self.high == 0.0;
        match target.shape {
            Shape::Cone { r, k, .. } => {
                let wall = Ivl::from(r) + Ivl::from(k) * around(self.z, self.high);
                if wall.lo.is_nan() || wall.lo <= 0.0 {
                    return None;
                }
                if stored {
                    let (kz, low) = two_prod(k, self.z);
                    let by = tol * (1.0 + k * k).sqrt();
                    return Some(Some(self.tie(out, [r, kz, low], by)));
                }
                let lean = (Ivl::from(1.0) + Ivl::from(k).square()).sqrt();
                let d = size(self.rho(out) - wall);
                Some(within(d, Ivl::from(tol) * lean))
            }
            Shape::Torus { big, small } if stored && self.z == 0.0 => Some(Some(
                self.tie(out, [big, small, 0.0], tol) || self.tie(out, [big, -small, 0.0], tol),
            )),
            _ => Some(within(self.torus(self.rho(out), target)?, Ivl::from(tol))),
        }
    }

    /// Whether every place of a circle all but about the axis is proved within `tol`; `None` past
    /// a cone's apex.
    fn all_near(&self, target: &Target, tol: f64) -> Option<bool> {
        let rho = around(self.radius, pad(self.m + self.off));
        if rho.lo.is_nan() || rho.lo <= 0.0 {
            return None;
        }
        let (d, by) = match target.shape {
            Shape::Cone { r, k, .. } => {
                let wall = Ivl::from(r) + Ivl::from(k) * around(self.z, self.high);
                if wall.lo.is_nan() || wall.lo <= 0.0 {
                    return None;
                }
                let lean = (Ivl::from(1.0) + Ivl::from(k).square()).sqrt();
                (size(rho - wall), Ivl::from(tol) * lean)
            }
            _ => (self.torus(rho, target)?, Ivl::from(tol)),
        };
        Some(within(d, by) == Some(true))
    }

    /// The distance from the axis of the place farthest from it, or of the nearest.
    fn rho(&self, out: bool) -> Ivl {
        let m = Ivl::from(self.m) * Ivl::new(1.0 - f64::EPSILON, 1.0 + f64::EPSILON)
            + around(0.0, self.off);
        if out {
            m + Ivl::from(self.radius)
        } else {
            size(m - Ivl::from(self.radius))
        }
    }

    fn torus(&self, rho: Ivl, target: &Target) -> Option<Ivl> {
        let Shape::Torus { big, small } = target.shape else {
            return None;
        };
        let z = around(self.z, self.high);
        let across = ((rho - Ivl::from(big)).square() + z.square()).sqrt();
        Some(size(across - Ivl::from(small)))
    }

    /// Whether `rho` there is within `by` of the sum of `wall`, by `m` against a bound.
    fn tie(&self, out: bool, [a, b, c]: [f64; 3], by: f64) -> bool {
        let r = if out { -self.radius } else { self.radius };
        let (least, most) = if out || self.m >= self.radius {
            // `rho = m +- radius`.
            (rounded([a, b, c, r, -by]), rounded([a, b, c, r, by]))
        } else {
            // `rho = radius - m`.
            (rounded([-a, -b, -c, r, -by]), rounded([-a, -b, -c, r, by]))
        };
        self.m >= least && self.m <= most
    }
}

/// A direction in a plane through the axis in which a circle turns against the surface, and whether
/// its place there is within the tolerance.
type Parting = ([f64; 2], Option<bool>);

/// In a plane through the axis, a circle about `(s, z)` (give or take `off`): the directions in
/// which it turns against a cone's wall line or a torus's tube circle, each with whether its place
/// there is within `tol`.
///
/// # Errors
///
/// Where it may be about the tube's own middle, where it turns is not told: how far from the surface
/// it is at most.
fn parting(
    [s, z]: [f64; 2],
    [es, ez]: [f64; 2],
    radius: f64,
    target: &Target,
    tol: f64,
) -> Result<Vec<Parting>, f64> {
    let of = Ivl::from;
    let (si, zi) = (
        of(s) * Ivl::new(1.0 - f64::EPSILON, 1.0 + f64::EPSILON) + around(0.0, es),
        around(z, ez),
    );
    match target.shape {
        Shape::Cone { r, k, .. } => {
            let lean = (of(1.0) + of(k).square()).sqrt();
            let (reach, by) = (of(radius) * lean, of(tol) * lean);
            // How far out from the wall's line, in `rho`.
            let off = si - (of(r) + of(k) * zi);
            let l = lean.mid();
            let d = [1.0 / l, -k / l];
            Ok(vec![
                (d, within(size(off + reach), by)),
                (d.map(|d| -d), within(size(off - reach), by)),
            ])
        }
        Shape::Torus { big, small } => {
            let off = ((si - of(big)).square() + zi.square()).sqrt();
            if off.lo.is_nan() || off.lo <= 0.0 {
                let reach = around(radius, off.hi);
                return Err(size(reach - of(small)).hi);
            }
            let o = off.mid();
            let d = [(s - big) / o, z / o];
            let gap = |q: Ivl| within(size(q - of(small)), of(tol));
            Ok(vec![
                (d, gap(off + of(radius))),
                (d.map(|d| -d), gap(size(off - of(radius)))),
            ])
        }
        _ => Err(f64::INFINITY),
    }
}

/// The sum of five numbers, rounded once: the running sum with what each step left out.
pub(super) fn rounded([a, b, c, d, e]: [f64; 5]) -> f64 {
    let mut left = 0.0;
    let mut sum = a;
    for x in [b, c, d, e] {
        let (s, low) = two_sum(sum, x);
        sum = s;
        left += low;
    }
    sum + left
}
