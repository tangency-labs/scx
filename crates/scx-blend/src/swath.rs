// Written for solidcorex. Apache-2.0.
//! The part of a flat face a turned round passes over, and where a rim of the face meets it
//! (row PF6346).
//!
//! A concave round about an axis square to one of its faces passes, on that face, over a part
//! of a ring: the points between the rounded edge's circle and the rail's, over the edge's
//! sweep. The face ends the round only where one of its own rims enters that part ([`Swath`]):
//! the surface past a rim, continued, may cross it where the rim itself is nowhere near.
//!
//! The rim is read as the line or circle its neighbour's surface cuts the face's plane in, from
//! one end of the edge to the other ([`Trace`]). Its meetings with the part's two circles and
//! two end rays are closed forms, so the part of the trace inside is a few intervals, compared
//! with the edge's own ([`Swath::met`]).

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;

/// The part of a ring in a face's plane a turned round passes over, grown by the resolution
/// every way: a rim outside it is clear of the round, and one the rail only touches is met.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Swath {
    centre: Point3,
    ex: Vec3,
    ey: Vec3,
    /// The least and largest distance from the centre.
    near: f64,
    far: f64,
    /// The angles it runs between, from `ex` towards `ey`; `None` for the whole ring.
    span: Option<(f64, f64)>,
    tol: f64,
}

/// The line or circle a rim lies on, in a swath's plane, run from the edge's start.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Trace {
    /// From `at` along the unit `(dx, dy)`, by length.
    Line {
        at: Point2,
        dx: f64,
        dy: f64,
        len: f64,
    },
    /// About `centre` from the angle `from`, by angle, `turn` its sense (1 or -1).
    Circle {
        centre: Point2,
        radius: f64,
        from: f64,
        turn: f64,
        len: f64,
    },
}

/// Where a rim enters a swath: `past` gives, for each end of the edge (its start, its end), how
/// far its line or circle runs on inside the swath past that end, `None` where it does not.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Met {
    pub(crate) past: [Option<Point3>; 2],
}

/// A rim read against a swath.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Rim {
    /// It stays outside: the round does not reach it.
    Clear,
    /// It enters, and the rest of its line or circle inside the swath runs on from its ends.
    Met(Met),
    /// It enters, and its line or circle is inside the swath somewhere apart from it too: the
    /// rim does not say what ends the round there.
    Apart,
}

/// Whether a place told over lengths of `size` is rounded by an eighth of the resolution `tol` or more.
pub(crate) fn is_rough(size: f64, tol: f64) -> bool {
    32.0 * f64::EPSILON * size >= 0.125 * tol
}

impl Swath {
    /// The part between the circles about `axis` through `edge` and through `rail`, both in one
    /// plane square to it, turned right-handed from `edge`'s direction through `sweep` (`None`:
    /// all the way round). `None` where either is on the axis.
    pub(crate) fn new(
        centre: Point3,
        axis: Vec3,
        (edge, rail): (Point3, Point3),
        sweep: Option<f64>,
        tol: f64,
    ) -> Option<Self> {
        let w = edge - centre;
        let (a, b) = (w.length(), (rail - centre).length());
        let near = a.min(b) - tol;
        if near.is_nan() || near <= 0.0 {
            return None;
        }
        let ex = w * (1.0 / a);
        let open = tol / near;
        Some(Self {
            centre,
            ex,
            ey: axis.cross(ex),
            near,
            far: a.max(b) + tol,
            span: sweep
                .map(|s| (-open, s + open))
                .filter(|(from, to)| to - from < TAU),
            tol,
        })
    }

    /// The swath run on past its end ray `k` (0 the start's, 1 the end's) as far as the line
    /// `trace`, which leaves that end of the edge from its own start, runs in the ring: a round
    /// cut there by the plane through that line passes over the face up to it, past the ray
    /// where the line leans out. Along a line the angle only grows, so the farthest is where it
    /// first leaves the ring: the ring holds the edge with `tol` to spare, so that is `tol` on at
    /// the least, and just that for a line at the axis, whose next crossing of the ring is half a
    /// turn round. `None` for a circle: not read.
    pub(crate) fn run_out(mut self, k: usize, trace: &Trace) -> Option<Self> {
        let Trace::Line { at, .. } = trace else {
            return None;
        };
        let Some((from, to)) = self.span else {
            return Some(self);
        };
        let out = self
            .rings(trace)
            .into_iter()
            .filter(|&s| s > 0.0)
            .fold(f64::INFINITY, f64::min);
        if out.is_finite() {
            let q = trace.at(out);
            let turn = fmath::atan2(at.x * q.y - at.y * q.x, at.x * q.x + at.y * q.y);
            self.span = Some(if k == 0 {
                (from + turn.min(0.0), to)
            } else {
                (from, to + turn.max(0.0))
            })
            .filter(|(from, to)| to - from < TAU);
        }
        Some(self)
    }

    /// Row `PF11330`: whether the round, from the circle of radius `edge` to its rail at radius `rail`
    /// about the swath's centre, runs past no place of the rim `trace` over the swath's sweep by `by`
    /// or more; exactly `by` is past (D190). The two radii are the round's own, not the swath's, which
    /// are grown.
    ///
    /// Read from the least and the greatest distance from the centre of each part of the rim, its own
    /// ends and turning points, over the sweep: however short the part past the rail is, on a rim of
    /// any size and cut anywhere, it counts. What is not told, by the rounding of the copies
    /// ([`rounding_of_copies`]) or a number that is none, is past.
    pub(crate) fn clears(&self, trace: &Trace, [edge, rail]: [f64; 2], by: f64) -> bool {
        let (len, own, middle) = match *trace {
            Trace::Line { at, dx, dy, len } => {
                let foot = -(at.x * dx + at.y * dy);
                (len, fmath::hypot(at.x, at.y) + len, vec![foot])
            }
            Trace::Circle {
                centre: q,
                radius,
                len,
                ..
            } => {
                let far = fmath::hypot(q.x, q.y);
                let turns = [far, -far].map(|c| trace.angles(q.x, q.y, c));
                (len, far + radius, turns.into_iter().flatten().collect())
            }
        };
        let size = [self.centre.x, self.centre.y, self.centre.z]
            .into_iter()
            .fold(0.0_f64, |m, c| m.max(c.abs()))
            + own.max(self.far);
        let hidden = rounding_of_copies(size).mm();
        let mut cuts = self.rays(trace);
        cuts.extend(middle);
        cuts.retain(|s| *s > 0.0 && *s < len);
        cuts.extend([0.0, len]);
        cuts.sort_unstable_by(f64::total_cmp);
        let from_centre = |s: f64| {
            let p = trace.at(s);
            fmath::hypot(p.x, p.y)
        };
        cuts.iter().zip(cuts.iter().skip(1)).all(|(&a, &b)| {
            if !self.over(trace.at(0.5 * (a + b))) {
                return true;
            }
            // between two cuts the distance only grows or only falls
            let (p, q) = (from_centre(a), from_centre(b));
            let (least, most) = (p.min(q), p.max(q));
            if rail >= edge {
                least > rail - by + hidden || most < edge
            } else {
                most < rail + by - hidden || least > edge
            }
        })
    }

    /// The whole ring the swath is part of.
    pub(crate) fn ring(self) -> Self {
        Self { span: None, ..self }
    }

    /// The axis' point it is read from.
    pub(crate) const fn centre(&self) -> Point3 {
        self.centre
    }

    /// How far it is grown every way.
    pub(crate) const fn tol(&self) -> f64 {
        self.tol
    }

    /// Whether all that lies between `points` stays outside its whole ring, seen along the axis: by the
    /// least rectangle that holds them.
    pub(crate) fn misses(&self, points: &[Point3]) -> bool {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in points {
            let at = self.flat(*p);
            lo = [lo[0].min(at.x), lo[1].min(at.y)];
            hi = [hi[0].max(at.x), hi[1].max(at.y)];
        }
        let least = [(lo[0], hi[0]), (lo[1], hi[1])].map(|(lo, hi)| lo.max(-hi).max(0.0));
        let most = [(lo[0], hi[0]), (lo[1], hi[1])].map(|(lo, hi)| hi.max(-lo));
        // what a side of the rectangle is rounded by, a corner far off on it too
        let off = 16.0 * f64::EPSILON * most[0].max(most[1]);
        fmath::hypot(least[0], least[1]) - off > self.far
            || fmath::hypot(most[0], most[1]) + off < self.near
    }

    fn flat(&self, p: Point3) -> Point2 {
        let w = p - self.centre;
        Point2::new(w.dot(self.ex), w.dot(self.ey))
    }

    fn lifted(&self, p: Point2) -> Point3 {
        self.centre + self.ex * p.x + self.ey * p.y
    }

    fn holds(&self, p: Point2) -> bool {
        let r = fmath::hypot(p.x, p.y);
        r >= self.near && r <= self.far && self.over(p)
    }

    /// Whether `p` is in the swath's sweep, at any distance.
    fn over(&self, p: Point2) -> bool {
        self.span.is_none_or(|(from, to)| {
            let mid = 0.5 * (from + to);
            let off = wrap_angle(fmath::atan2(p.y, p.x) - mid);
            off.abs() <= 0.5 * (to - from)
        })
    }

    /// The straight rim from `a` to `b`; `None` where they are one place.
    pub(crate) fn line(&self, a: Point3, b: Point3) -> Option<Trace> {
        let (at, to) = (self.flat(a), self.flat(b));
        let w = to - at;
        let len = fmath::hypot(w.x, w.y);
        (len > self.tol).then(|| Trace::Line {
            at,
            dx: w.x / len,
            dy: w.y / len,
            len,
        })
    }

    /// The straight rim on the line that passes the centre `h` along the unit `out`, over `[from, to]` along the
    /// unit `way` square to it, both told from the centre: as much of it as is near the ring, so that every
    /// place on it is as good as the ring's own, however far it runs. `None` where none of it is.
    pub(crate) fn run(
        &self,
        (out, h): (Vec3, f64),
        way: Vec3,
        [from, to]: [f64; 2],
    ) -> Option<Trace> {
        let wide = 2.0 * self.far;
        let (from, to) = (from.max(-wide), to.min(wide));
        let at = out * h + way * from;
        (from < to).then(|| Trace::Line {
            at: Point2::new(at.dot(self.ex), at.dot(self.ey)),
            dx: way.dot(self.ex),
            dy: way.dot(self.ey),
            len: to - from,
        })
    }

    /// Whether it, or a circle of `radius`, is so wide that a place on it is not settled ([`is_rough`]).
    pub(crate) fn is_rough(&self, radius: f64) -> bool {
        is_rough(self.far.max(radius), self.tol)
    }

    /// The rim round the circle of `radius` about `centre`, from `a` through `mid` to `b`; the
    /// whole circle where `closed`.
    pub(crate) fn circle(
        &self,
        (centre, radius): (Point3, f64),
        [a, mid, b]: [Point3; 3],
        closed: bool,
    ) -> Trace {
        let centre = self.flat(centre);
        let angle = |p: Point3| {
            let w = self.flat(p) - centre;
            fmath::atan2(w.y, w.x)
        };
        let from = angle(a);
        let on = |p: Point3| (angle(p) - from).rem_euclid(TAU);
        let (m, e) = (on(mid), on(b));
        let (turn, len) = if closed {
            (1.0, TAU)
        } else if m < e {
            (1.0, e)
        } else {
            (-1.0, TAU - e)
        };
        Trace::Circle {
            centre,
            radius,
            from,
            turn,
            len,
        }
    }

    /// The parameters where `trace` meets the swath's two circles.
    fn rings(&self, trace: &Trace) -> Vec<f64> {
        let mut out = Vec::with_capacity(4);
        for rho in [self.near, self.far] {
            match *trace {
                Trace::Line { at, dx, dy, .. } => {
                    let along = at.x * dx + at.y * dy;
                    let off = at.x * dy - at.y * dx;
                    let h = rho * rho - off * off;
                    if h > 0.0 {
                        let h = h.sqrt();
                        out.extend([-along - h, -along + h]);
                    }
                }
                Trace::Circle {
                    centre: q,
                    radius: r,
                    from,
                    turn,
                    ..
                } => {
                    // the half angle between the two about the way to the swath's centre, by its sine: the
                    // squares of a wide circle's radius and centre would leave nothing of `rho`
                    let m = fmath::hypot(q.x, q.y);
                    let past = m - r;
                    let sine = (rho - past) * (rho + past) / (4.0 * m * r);
                    if (0.0..=1.0).contains(&sine) {
                        let mid = fmath::atan2(-q.y, -q.x);
                        let half = 2.0 * fmath::asin(sine.sqrt());
                        out.extend(
                            [mid - half, mid + half].map(|t| ((t - from) * turn).rem_euclid(TAU)),
                        );
                    }
                }
            }
        }
        out
    }

    /// The parameters where `trace` meets the lines of the swath's end rays.
    fn rays(&self, trace: &Trace) -> Vec<f64> {
        let mut out = Vec::with_capacity(4);
        for a in self.span.iter().flat_map(|&(a, b)| [a, b]) {
            let (c, s) = (fmath::cos(a), fmath::sin(a));
            match *trace {
                Trace::Line { at, dx, dy, .. } => {
                    let across = dx * s - dy * c;
                    if across != 0.0 {
                        out.push((at.y * c - at.x * s) / across);
                    }
                }
                Trace::Circle {
                    centre: q,
                    radius: r,
                    ..
                } => out.extend(trace.angles(-s * r, c * r, s * q.x - c * q.y)),
            }
        }
        out
    }

    /// Whether the rim runs on inside the swath over more than `least`, its pieces there taken together
    /// where no more than the resolution between them lies outside, round the start of a whole circle too.
    pub(crate) fn enters(&self, trace: &Trace, least: f64) -> bool {
        let (len, scale, closed) = match *trace {
            Trace::Line { len, .. } => (len, 1.0, false),
            Trace::Circle { radius, len, .. } => (len, radius, len >= TAU),
        };
        let mut cuts = self.rings(trace);
        cuts.extend(self.rays(trace));
        cuts.retain(|t| *t > 0.0 && *t < len);
        cuts.extend([0.0, len]);
        cuts.sort_unstable_by(f64::total_cmp);
        let turns = if closed { 2 } else { 1 };
        let (mut run, mut out) = (0.0, 0.0);
        for (a, b) in (0..turns).flat_map(|_| cuts.iter().zip(cuts.iter().skip(1))) {
            let long = (b - a) * scale;
            if self.holds(trace.at(0.5 * (a + b))) {
                run += out + long;
                out = 0.0;
                if run > least {
                    return true;
                }
            } else if run > 0.0 {
                out += long;
                if out > self.tol {
                    (run, out) = (0.0, 0.0);
                }
            }
        }
        false
    }

    /// Where the rim enters the swath, and how far its line or circle runs on inside past the
    /// edge's ends. A piece no longer than the resolution is not read: the swath is grown by it.
    pub(crate) fn met(&self, trace: &Trace) -> Rim {
        let (len, least, whole) = match *trace {
            Trace::Line { len, .. } => (len, self.tol, None),
            Trace::Circle { radius, len, .. } => (len, self.tol / radius, Some(TAU)),
        };
        let mut cuts = self.rings(trace);
        cuts.extend(self.rays(trace));
        cuts.extend([0.0, len]);
        cuts.extend(whole);
        cuts.sort_unstable_by(f64::total_cmp);
        // the pieces between the cuts, each wholly inside or outside
        let pieces: Vec<(f64, f64, bool)> = cuts
            .iter()
            .zip(cuts.iter().skip(1))
            .filter(|(a, b)| **b - **a > least)
            .map(|(&a, &b)| (a, b, self.holds(trace.at(0.5 * (a + b)))))
            .collect();
        let on_edge = |&(a, b, _): &(f64, f64, bool)| a >= 0.0 && b <= len;
        if !pieces.iter().any(|p| p.2 && on_edge(p)) {
            return Rim::Clear;
        }
        // the pieces past the end, in order from it, and before the start, in order from it: on a
        // circle both are the rest of the turn
        let after: Vec<_> = pieces.iter().filter(|p| p.0 >= len).copied().collect();
        let before: Vec<_> = match whole {
            None => pieces
                .iter()
                .rev()
                .filter(|p| p.1 <= 0.0)
                .copied()
                .collect(),
            Some(_) => after.iter().rev().copied().collect(),
        };
        let run = |ps: &[(f64, f64, bool)]| ps.iter().take_while(|p| p.2).count();
        let (na, nb) = (run(&after), run(&before));
        let inside = |ps: &[(f64, f64, bool)]| ps.iter().filter(|p| p.2).count();
        let read = match whole {
            None => inside(&after) == na && inside(&before) == nb,
            Some(_) => inside(&after) <= na + nb,
        };
        if !read {
            return Rim::Apart;
        }
        let end = |s: Option<f64>| s.map(|s| self.lifted(trace.at(s)));
        Rim::Met(Met {
            past: [
                end(before.get(..nb).and_then(<[_]>::last).map(|p| p.0)),
                end(after.get(..na).and_then(<[_]>::last).map(|p| p.1)),
            ],
        })
    }

    /// The direction in which `trace` leaves the edge's end `k` (0 its start, 1 its end), a unit
    /// vector.
    pub(crate) fn leaving(&self, trace: &Trace, k: usize) -> Vec3 {
        let (x, y) = match *trace {
            Trace::Line { dx, dy, .. } => (dx, dy),
            Trace::Circle {
                from, turn, len, ..
            } => {
                let a = from + turn * if k == 0 { 0.0 } else { len };
                (-fmath::sin(a) * turn, fmath::cos(a) * turn)
            }
        };
        let d = self.ex * x + self.ey * y;
        if k == 0 { -d } else { d }
    }
}

impl Trace {
    /// Where `a cos t + b sin t = c` over a turn of a circle, as parameters from its start;
    /// none on a line.
    fn angles(&self, a: f64, b: f64, c: f64) -> impl Iterator<Item = f64> + use<> {
        let m = fmath::hypot(a, b);
        let found = match *self {
            Self::Circle { from, turn, .. } if m > 0.0 && c.abs() <= m => {
                let (mid, half) = (fmath::atan2(b, a), fmath::acos(c / m));
                Some([mid - half, mid + half].map(|t| ((t - from) * turn).rem_euclid(TAU)))
            }
            _ => None,
        };
        found.into_iter().flatten()
    }

    /// The least, along the rim, of its points' distance from the swath's centre measured along
    /// the outward normal there of the cylinder whose circle it is, `inside` where the material
    /// lies inside it: the circle's `rho + u . q` about `q`, `u` the direction from `q`. `None` on a
    /// line.
    pub(crate) fn outward(&self, inside: bool) -> Option<f64> {
        let Self::Circle {
            centre: q,
            radius,
            from,
            turn,
            len,
        } = *self
        else {
            return None;
        };
        let sign = if inside { 1.0 } else { -1.0 };
        let far = fmath::hypot(q.x, q.y);
        let on = |s: f64| {
            let a = from + turn * s;
            sign * (radius + q.x * fmath::cos(a) + q.y * fmath::sin(a))
        };
        // the circle's own least, where the rim holds it
        let turned = self
            .angles(q.x, q.y, -sign * far)
            .any(|s| s <= len)
            .then_some(sign * (radius - sign * far));
        Some(on(0.0).min(on(len)).min(turned.unwrap_or(f64::INFINITY)))
    }

    fn at(&self, s: f64) -> Point2 {
        match *self {
            Self::Line { at, dx, dy, .. } => Point2::new(at.x + dx * s, at.y + dy * s),
            Self::Circle {
                centre,
                radius,
                from,
                turn,
                ..
            } => {
                let a = from + turn * s;
                Point2::new(
                    centre.x + radius * fmath::cos(a),
                    centre.y + radius * fmath::sin(a),
                )
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, PI};

    use super::{Rim, Swath, Trace};
    use scx_num::fmath;
    use scx_num::vector3d::{Point3, Vec3};

    const TOL: f64 = 1e-5;

    fn at(y: f64, z: f64) -> Point3 {
        Point3::new(0.0, y, z)
    }

    /// The side x = a of a box of half-depth `b` on the sphere of radius 10, its foot rounded
    /// `r`: the foot's circle about x from y = b to y = -b, and the rail's.
    fn side(a: f64, b: f64, r: f64) -> Swath {
        let rho = (100.0 - a * a).sqrt();
        let up = (rho * rho - b * b).sqrt();
        let rail = ((10.0 + r) * (10.0 + r) - (a + r) * (a + r)).sqrt() / rho;
        Swath::new(
            at(0.0, 0.0),
            Vec3::X,
            (at(b, up), at(b * rail, up * rail)),
            Some(2.0 * fmath::asin(b / rho)),
            TOL,
        )
        .unwrap()
    }

    /// Where a circle comes into the ring is as good on a wide one: by the ring's edge, just inside and just
    /// outside it, from either end and from either side.
    #[test]
    fn a_wide_circle_comes_into_the_ring_where_a_narrow_one_does() {
        let place = |x: f64| at(x, 0.0);
        let ring = Swath::new(place(0.0), Vec3::X, (place(5.0), place(20.0)), None, 5e-6).unwrap();
        for radius in [1e2, 1e4, 1e6, 1e7, 8e7_f64] {
            for side in [1.0, -1.0] {
                // through 12 off the centre, its own centre beyond the ring's
                let on = |z: f64| {
                    let sag = z * z / (radius + (radius * radius - z * z).sqrt());
                    at(side * (12.0 - sag), z)
                };
                let centre = at(side * (12.0 - radius), 0.0);
                // how far along it leaves the circle of 20: once more from the sag it has there
                let mut leaves = 16.0_f64;
                for _ in 0..60 {
                    let y = on(leaves).y;
                    leaves = (400.0 - y * y).sqrt();
                }
                for up in [1.0, -1.0] {
                    for (by, enters) in [(-1.5e-5, true), (2.5e-5, false)] {
                        let ends = [leaves + by, 25.0, 30.0].map(|z| on(up * z));
                        for ends in [ends, [ends[2], ends[1], ends[0]]] {
                            let trace = ring.circle((centre, radius), ends, false);
                            assert_eq!(
                                ring.enters(&trace, 5e-6),
                                enters,
                                "{radius} {side} {up} {by}"
                            );
                        }
                    }
                }
            }
        }
    }

    fn straight(s: &Swath, a: Point3, b: Point3) -> Rim {
        s.met(&s.line(a, b).unwrap())
    }

    /// Asserts `rim` is met, its line running on inside past its start and end as `want` says.
    fn met(rim: Rim, want: [Option<Point3>; 2]) {
        let Rim::Met(m) = rim else { panic!("{rim:?}") };
        for (got, want) in m.past.into_iter().zip(want) {
            match (got, want) {
                (None, None) => {}
                (Some(p), Some(q)) => assert!((p - q).length() <= 1e-4, "{p:?} {q:?}"),
                _ => panic!("{got:?} {want:?}"),
            }
        }
    }

    /// The roof strip from (3, 11.2) to (4, 11.4) is over the rail (radius sqrt(117)): clear,
    /// though its line crosses the middle of the swath at z = 10.6. The line drawn on to
    /// there is met.
    #[test]
    fn a_rim_is_read_where_it_is_not_where_its_line_goes() {
        let s = side(1.0, 4.0, 1.0);
        assert!(matches!(
            straight(&s, at(3.0, 11.2), at(4.0, 11.4)),
            Rim::Clear
        ));
        assert!(matches!(
            straight(&s, at(-4.0, 9.8), at(4.0, 11.4)),
            Rim::Met(_)
        ));
    }

    /// A rim the rail crosses twice, longer than the crossing, covers it; one that stops inside
    /// runs on to where its line leaves the swath, under the rail at |y| = sqrt(117 - 10.5^2).
    #[test]
    fn a_rim_ending_under_the_rail_runs_on_to_it() {
        let s = side(1.0, 4.0, 1.0);
        let far = at(6.75_f64.sqrt(), 10.5);
        met(straight(&s, at(-4.0, 10.5), at(4.0, 10.5)), [None, None]);
        met(
            straight(&s, at(-4.0, 10.5), at(1.0, 10.5)),
            [None, Some(far)],
        );
        met(
            straight(&s, at(1.0, 10.5), at(-4.0, 10.5)),
            [Some(far), None],
        );
    }

    /// The 2 x 2 box rounded 1.5: the whole rail (radius sqrt(126)) is over the rim at 10.5,
    /// which no rail crosses. The rim is met, and runs on past the box's uprights to the
    /// swath's end rays.
    #[test]
    fn a_rim_wholly_under_the_rail_is_met() {
        let s = side(1.0, 1.0, 1.5);
        let ray = 10.5 / 98.0_f64.sqrt();
        met(
            straight(&s, at(-1.0, 10.5), at(1.0, 10.5)),
            [Some(at(-ray, 10.5)), Some(at(ray, 10.5))],
        );
    }

    /// A rail the rim only touches (10.8 and sqrt(117) are 0.017 apart; here the rim is on the
    /// rail's top) is met, and one a resolution and more over it is clear.
    #[test]
    fn a_touched_rim_is_met() {
        let s = side(1.0, 4.0, 1.0);
        let top = 117.0_f64.sqrt();
        met(straight(&s, at(-4.0, top), at(4.0, top)), [None, None]);
        let over = top + 2.0 * TOL;
        assert!(matches!(
            straight(&s, at(-4.0, over), at(4.0, over)),
            Rim::Clear
        ));
    }

    /// The arc from (10, 0) turned to +y, its rail at 11, its end rim leaning out along
    /// y = 10 - x: the round cut there passes over the face past the start ray, so the rim
    /// y = -0.4 from (10.4, -0.4) on, wholly outside the sweep, is met. Its mirror past the end
    /// ray likewise. A rim leaning in runs nothing out.
    #[test]
    fn a_rim_past_the_end_ray_is_met_where_the_end_leans_out() {
        let quarter = FRAC_PI_2;
        let s = Swath::new(
            at(0.0, 0.0),
            Vec3::X,
            (at(10.0, 0.0), at(11.0, 0.0)),
            Some(quarter),
            TOL,
        )
        .unwrap();
        let end = s.line(at(10.0, 0.0), at(10.4, -0.4)).unwrap();
        let (a, b) = (at(10.4, -0.4), at(15.0, -0.4));
        assert!(matches!(straight(&s, a, b), Rim::Clear));
        assert!(matches!(
            straight(&s.run_out(0, &end).unwrap(), a, b),
            Rim::Met(_)
        ));
        let end = s.line(at(0.0, 10.0), at(-0.4, 10.4)).unwrap();
        let (a, b) = (at(-0.4, 10.4), at(-0.4, 15.0));
        assert!(matches!(straight(&s, a, b), Rim::Clear));
        assert!(matches!(
            straight(&s.run_out(1, &end).unwrap(), a, b),
            Rim::Met(_)
        ));
        let inward = s.line(at(10.0, 0.0), at(10.4, 0.4)).unwrap();
        assert!(matches!(
            straight(&s.run_out(0, &inward).unwrap(), a, b),
            Rim::Clear
        ));
    }

    /// A boss's whole ring (radius 9.5 to 10.5) beside a disc's rim of radius 10 whose axis is
    /// 0.3 off: the whole rim covers itself; its half that the ring reaches leaves the rest of
    /// the turn inside, past both ends.
    #[test]
    fn a_circular_rim_is_read_round_its_own_circle() {
        let s = Swath::new(
            at(0.0, 0.0),
            Vec3::X,
            (at(9.5, 0.0), at(10.5, 0.0)),
            None,
            TOL,
        )
        .unwrap();
        let rim = |a: f64| at(0.3 + 10.0 * fmath::cos(a), 10.0 * fmath::sin(a));
        let c = (at(0.3, 0.0), 10.0);
        let whole = s.circle(c, [rim(0.0), rim(3.0), rim(0.0)], true);
        met(s.met(&whole), [None, None]);
        let half = s.circle(c, [rim(-1.0), rim(0.0), rim(1.0)], false);
        let Trace::Circle { turn, len, .. } = half else {
            panic!("{half:?}")
        };
        assert!(turn == 1.0 && (len - 2.0).abs() <= 1e-9);
        assert!(matches!(s.met(&half), Rim::Met(m) if m.past.iter().all(Option::is_some)));
        // a rim wholly outside the ring
        let away = s.circle(
            (at(0.0, 0.0), 12.0),
            [at(12.0, 0.0), at(-12.0, 0.0), at(12.0, 0.0)],
            true,
        );
        assert!(matches!(s.met(&away), Rim::Clear));
    }

    /// How far a rail passes a rim that it touches at zero, and whether that is past the rim.
    const PAST: [(f64, bool); 7] = [
        (-1e-5, false),
        (0.0, false),
        (8e-6, false),
        (9.9999e-6, false),
        (1e-5, true),
        (1.0001e-5, true),
        (2e-5, true),
    ];

    /// Row `PF11330`: a rail that touches a rim, or is past it by less than the resolution, is not past
    /// it; by exactly the resolution it is. A straight side, a side with a vertex at the nearest place,
    /// and a hole of radius 0.1, whole with its seam at the far side or cut at its nearest place, where
    /// what is past the limit is 1.4e-6 long. The swath grown by the resolution or by half of it, over
    /// an arc or all round, and moved away, where the sizes are read a rounding off.
    #[test]
    fn past_by_the_resolution_is_past_and_by_less_is_a_touch() {
        for off in [0.0, 37.3, 1000.7] {
            for ((past, met), grown) in PAST.into_iter().zip([TOL, 0.5 * TOL].into_iter().cycle()) {
                for sweep in [None, Some(2.0)] {
                    let c = at(off, off);
                    // an arc starts one radian before the nearest place, straight down
                    let start = if sweep.is_some() { 1.0 } else { 0.0 };
                    let ray = |r: f64| at(off + r * fmath::sin(start), off - r * fmath::cos(start));
                    let radii = [10.0, 12.0 + past];
                    let ends = (ray(radii[0]), ray(radii[1]));
                    let s = Swath::new(c, -Vec3::X, ends, sweep, grown).unwrap();
                    let low = |y: f64| at(off + y, off - 12.0);
                    let hole = at(off, off - 12.1);
                    let round = |[a, m, b]: [f64; 3], closed| {
                        let on = |t: f64| {
                            hole + (at(0.1 * fmath::cos(t), 0.1 * fmath::sin(t)) - at(0.0, 0.0))
                        };
                        s.circle((hole, 0.1), [on(a), on(m), on(b)], closed)
                    };
                    let rims = [
                        ("side", vec![s.line(low(-30.0), low(30.0)).unwrap()]),
                        (
                            "cut side",
                            vec![
                                s.line(low(-30.0), low(0.0)).unwrap(),
                                s.line(low(0.0), low(30.0)).unwrap(),
                            ],
                        ),
                        ("hole", vec![round([-FRAC_PI_2, FRAC_PI_2, 1.5 * PI], true)]),
                        (
                            "cut hole",
                            vec![
                                round([-FRAC_PI_2, 0.0, FRAC_PI_2], false),
                                round([FRAC_PI_2, PI, 1.5 * PI], false),
                            ],
                        ),
                    ];
                    for (what, rim) in rims {
                        let clear = rim.iter().all(|t| s.clears(t, radii, TOL));
                        assert_eq!(!clear, met, "{what}: {past:e} at {off}, {sweep:?}, {grown}");
                    }
                }
            }
        }
    }

    /// The same for a rail inside the edge's circle, beside a post; and a rim the round never gets to,
    /// on the edge's other side or out of the sweep, is clear of it.
    #[test]
    fn a_rail_inside_its_edge_is_past_a_post_by_the_resolution() {
        for (past, met) in PAST {
            let radii = [12.0, 10.0 - past];
            let ends = radii.map(|r| at(0.0, -r));
            let on = [at(0.0, -9.8), at(0.0, -10.0), at(0.0, -9.8)];
            let post = |s: &Swath| s.circle((at(0.0, -9.9), 0.1), on, true);
            let s = Swath::new(at(0.0, 0.0), Vec3::X, (ends[0], ends[1]), None, TOL).unwrap();
            assert_eq!(!s.clears(&post(&s), radii, TOL), met, "{past:e}");
            let beyond = s.line(at(-30.0, -12.5), at(30.0, -12.5)).unwrap();
            assert!(s.clears(&beyond, radii, TOL));
            // turned from straight down towards +y a tenth of a radian: the line crosses the ring behind
            let arc =
                Swath::new(at(0.0, 0.0), Vec3::X, (ends[0], ends[1]), Some(0.1), TOL).unwrap();
            let behind = arc.line(at(-30.0, 11.0), at(30.0, 11.0)).unwrap();
            assert!(arc.clears(&behind, radii, TOL));
            assert!(!s.clears(&behind, radii, TOL));
        }
    }

    /// Row `PF8781`: an end whose side runs from the arc straight at the axis leaves the ring
    /// at once, `tol` on. The ring's far side, half a turn round, is none of that end's: the
    /// swath stays as it is at either end, at every radius.
    #[test]
    fn an_end_straight_at_the_axis_does_not_run_on_round_it() {
        for i in 1..=400 {
            let r = 0.013 * f64::from(i);
            let s = Swath::new(
                at(0.0, 0.0),
                Vec3::X,
                (at(r, 0.0), at(1.5 * r, 0.0)),
                Some(FRAC_PI_2),
                TOL,
            )
            .unwrap();
            let want = s.span.unwrap();
            for (k, from) in [at(r, 0.0), at(0.0, r)].into_iter().enumerate() {
                let end = s.line(from, at(0.0, 0.0)).unwrap();
                let got = s.run_out(k, &end).unwrap().span.unwrap();
                assert!(
                    (got.0 - want.0).abs() <= 1e-9 && (got.1 - want.1).abs() <= 1e-9,
                    "{r} {k}: {got:?} {want:?}"
                );
            }
        }
    }
}
