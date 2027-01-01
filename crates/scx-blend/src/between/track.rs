// Written for solidcorex. Apache-2.0.
//! The path of a ball that rolls between two walls about parallel axes, or one of them a plane,
//! where at least one wall is a cone, the plane leans to the axis or the radius varies with height.
//!
//! Everything is in the seat's coordinates: the origin on side A's axis, `x` towards side B's,
//! `z` along both. A wall's radius at the height `h` is `R - t h`, with `t` the wall's fall. A
//! ball of radius `r` with its centre at the height `h` touches the wall where the centre stands
//! `R - t h + r / cos a` from its axis (`tan a = t`), so its centre lies on two circles about the
//! two axes and is in closed form.
//!
//! **A flat wall** is square to the plane `y = 0`, which holds its normal and the other wall's axis.
//! It stands `R - t h` in front of the place its axis would have, and the ball's centre as much
//! more as before, `r / cos a`: on a straight line at each height, in place of a circle. The rest
//! holds as it stands.
//!
//! Where the walls draw apart upwards (`t1 + t2 > 0`) the two circles just touch at one height,
//! the *saddle*: there the centre crosses the plane through both axes, from the round in front
//! over to the one behind. [`Run::Half`] follows one of the two by the height. [`Run::Over`]
//! follows both as one, by the signed root of the depth below the saddle, in which the path is
//! smooth all the way across.

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Law;

/// How often a bracket is narrowed: past an `f64`'s 53 bits a halving changes nothing.
const HALVINGS: usize = 64;

/// One wall: its radius at the seat's origin and how much the radius falls per height. Of a flat
/// wall, how far it stands towards the other one, and how much it draws back per height.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Flank {
    pub(super) radius: f64,
    pub(super) fall: f64,
    pub(super) flat: bool,
}

impl Flank {
    /// The radius at the height `h`.
    pub(super) fn at(&self, h: f64) -> f64 {
        self.radius - self.fall * h
    }

    /// The sine of the wall's lean to its axis.
    pub(super) fn sine(&self) -> f64 {
        self.lean()[1]
    }

    /// The cosine and the sine of the wall's lean to its axis.
    fn lean(&self) -> [f64; 2] {
        let cos = 1.0 / (1.0 + self.fall * self.fall).sqrt();
        [cos, self.fall * cos]
    }
}

/// How the ball's path is followed (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Run {
    /// One of the two rounds, by the centre's height: in front (`y > 0`) or behind.
    Half {
        /// Whether it is the one behind.
        behind: bool,
    },
    /// Both as one across the saddle, by `p` with the centre `p^2` below the saddle, in front
    /// where `p > 0`.
    Over,
}

/// The path of the ball of radius `size` between two walls `apart` from axis to axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Track<'a> {
    /// On two cylinders the size may vary. Then `size` bounds it on the overlap.
    pub(super) law: Option<&'a Law>,
    pub(super) flanks: [Flank; 2],
    pub(super) apart: f64,
    pub(super) size: f64,
}

/// The ball at one place of its path: its centre, the path's direction there, its two contacts,
/// and the arc between them on the side of the gap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Station {
    pub(super) centre: Vec3,
    /// The derivative of the centre by the run's parameter.
    pub(super) along: Vec3,
    /// The contacts with side A and side B.
    pub(super) feet: [Vec3; 2],
    /// The circle through the contacts, displaced from the ball centre for a varying ball.
    circle: Vec3,
    size: f64,
    /// The unit direction from the centre to the arc's middle, and the one square to it in the
    /// arc's plane, towards the contact with A.
    mid: Vec3,
    side: Vec3,
    /// Half the arc's angle.
    pub(super) half: f64,
    /// How far `mid` and `side` lean back to the plane through both axes, for each mm the centre
    /// stands off it.
    back: [f64; 2],
}

impl Station {
    /// The point of the arc at `s`: `1` is the contact with A, `-1` the one with B.
    pub(super) fn on_arc(&self, s: f64) -> Vec3 {
        let turn = self.half * s;
        self.circle
            + self.mid * (self.size * fmath::cos(turn))
            + self.side * (self.size * fmath::sin(turn))
    }

    /// The unit direction of the arc at `s`, towards the contact with A.
    pub(super) fn arc_dir(&self, s: f64) -> Vec3 {
        let turn = self.half * s;
        self.side * fmath::cos(turn) - self.mid * fmath::sin(turn)
    }

    /// Where on the arc the direction `d` from the centre lies, `None` off the arc.
    fn along_arc(&self, d: Vec3) -> Option<f64> {
        let s = fmath::atan2(d.dot(self.side), d.dot(self.mid)) / self.half;
        (s.abs() <= 1.0).then_some(s)
    }

    /// Where the arc, run on as a circle, meets the plane through both axes: towards the contact
    /// with A and with B. `None` where the ball stands clear of that plane in the arc's plane.
    ///
    /// The centre's distance from the plane is divided out, so on the saddle, where the whole arc
    /// lies in the plane, this is what the places on the arcs beside it run into.
    fn at_plane(&self) -> Option<[f64; 2]> {
        let [mid, side] = self.back.map(|b| b * self.size);
        let reach = (mid * mid + side * side).sqrt();
        (reach >= 1.0).then(|| {
            let (middle, turn) = (fmath::atan2(side, mid), fmath::acos(1.0 / reach));
            [middle + turn, middle - turn].map(|t| t / self.half)
        })
    }

    /// Which side of the plane through both axes the arc's point at `s` is on, for each mm the
    /// centre stands off it: above zero on the centre's own side.
    fn before_plane(&self, s: f64) -> f64 {
        let turn = self.half * s;
        let [mid, side] = self.back.map(|b| b * self.size);
        1.0 - mid * fmath::cos(turn) - side * fmath::sin(turn)
    }

    /// The lowest direction square to the path, `None` where the path stands upright.
    fn lowest(&self) -> Option<Vec3> {
        let t = self.along * (1.0 / self.along.length());
        let down = t * t.z - Vec3::new(0.0, 0.0, 1.0);
        let len = down.length();
        (len > 0.0).then(|| down * (1.0 / len))
    }
}

/// The place of a ball's centre at one height ([`Track::across`]).
struct Across {
    /// Its `x`, and what that grows by per height.
    x: f64,
    by: f64,
    /// The factor of `y^2` that the ball's reach from wall to wall leaves, and what that grows by
    /// per height.
    room: f64,
    room_by: f64,
}

/// Where the two halves of a run cross over the plane through both axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Crossing {
    /// The place along the axes' distance and the height of the lowest point of the crossing.
    pub(super) x: f64,
    pub(super) z: f64,
}

impl Track<'_> {
    /// The distances of the centre from the two axes at the height `h`.
    fn reaches(&self, h: f64) -> [f64; 2] {
        self.flanks.map(|f| f.at(h) + self.size / f.lean()[0])
    }

    /// The side whose wall is flat, where one is.
    pub(super) fn flat(&self) -> Option<usize> {
        self.flanks.iter().position(|f| f.flat)
    }

    /// The centre of the ball from its distances `reaches` from the two axes, or from the flat
    /// wall's place.
    fn across(&self, [a, b]: [f64; 2]) -> Across {
        let apart = self.apart;
        let [fa, fb] = self.flanks.map(|f| f.fall);
        let (sum, dif) = (a + b, a - b);
        // beside a flat wall x is a line and y^2 = (sum - D) (D + dif), or D - dif on side A
        match self.flat() {
            Some(0) => Across {
                x: a,
                by: -fa,
                room: apart - dif,
                room_by: fa - fb,
            },
            Some(_) => Across {
                x: apart - b,
                by: fb,
                room: apart + dif,
                room_by: fb - fa,
            },
            // x = (D^2 + sum dif) / (2 D), y^2 = (sum^2 - D^2) (D^2 - dif^2) / (4 D^2)
            None => Across {
                x: 0.5 * apart + sum * dif / (2.0 * apart),
                by: (-(fa + fb) * dif - (fa - fb) * sum) / (2.0 * apart),
                room: (apart - dif) * (apart + dif) / (4.0 * apart * apart),
                room_by: dif * (fa - fb) / (2.0 * apart * apart),
            },
        }
    }

    /// The sum of the two walls' falls.
    fn closing(&self) -> f64 {
        let [a, b] = self.flanks;
        a.fall + b.fall
    }

    /// The height of the centre where it crosses the plane through both axes, for walls that
    /// draw apart upwards; infinite for walls that keep their distance.
    pub(super) fn saddle(&self) -> f64 {
        let [a, b] = self.reaches(0.0);
        let over = a + b - self.apart;
        let closing = self.closing();
        if closing > 0.0 {
            over / closing
        } else {
            f64::INFINITY
        }
    }

    /// The height of the lowest point of the arc over the saddle: the ball stands on the plane
    /// through both axes there, its path level.
    pub(super) fn saddle_floor(&self) -> f64 {
        self.saddle() - self.size
    }

    /// The height of the contact with side `i` for the centre at the height `h`.
    pub(super) fn foot_height(&self, i: usize, h: f64) -> f64 {
        h - self.size * self.sine(i)
    }

    /// The sine of the lean of side `i`'s wall.
    fn sine(&self, i: usize) -> f64 {
        self.flanks.get(i).map_or(f64::NAN, Flank::sine)
    }

    /// The radius the path turns with at the saddle, in the plane its centre moves in there.
    pub(super) fn saddle_turn(&self) -> f64 {
        let h = self.saddle();
        let [a, b] = self.reaches(h);
        let d = a - b;
        let apart = self.apart;
        let across = self.across([a, b]);
        // y^2 = 2 p (saddle - h) next to it, and x leaves as the slope x'(h) along
        let p = if self.flat().is_some() {
            0.5 * self.closing() * across.room
        } else {
            self.closing() * (apart * apart - d * d) / (4.0 * apart)
        };
        p / (1.0 + across.by * across.by).sqrt()
    }

    /// The ball at `p` of `run`, `None` where no ball touches both walls.
    pub(super) fn station(&self, run: Run, p: f64) -> Option<Station> {
        if let Some(law) = self.law {
            let Run::Half { behind } = run else {
                return None;
            };
            let size = positive(law.at(p))?;
            let fixed = Track {
                size,
                law: None,
                ..*self
            };
            let mut station = fixed.fixed_station(Run::Half { behind }, p)?;
            let [a, b] = self.flanks;
            let rate = law.rate(p);
            let dx = (a.radius - b.radius) * rate / self.apart;
            let c = station.centre;
            let dy = ((a.radius + size) * rate - c.x * dx) / c.y;
            let d = Vec3::new(dx, dy, 1.0);
            // (P - C) dot C' = -r r'. Both feet already lie in this plane. The arc
            // between them is about the projection of C onto it, not about C.
            let q = c - d * (size * rate / d.dot(d));
            let [a, b] = station.feet.map(|f| f - q);
            let (mid, side) = (a + b, a - b);
            station.along = d;
            station.circle = q;
            station.size = a.length();
            station.mid = mid * (1.0 / positive(mid.length())?);
            station.side = side * (1.0 / positive(side.length())?);
            station.half = fmath::atan2(side.length(), mid.length());
            return Some(station);
        }
        self.fixed_station(run, p)
    }

    /// The two offset circles for one fixed ball radius.
    fn fixed_station(&self, run: Run, p: f64) -> Option<Station> {
        let h = match run {
            Run::Half { .. } => p,
            Run::Over => self.saddle() - p * p,
        };
        let apart = self.apart;
        let [a, b] = self.reaches(h);
        let sum = a + b;
        let flat = self.flat().is_some();
        let closing = self.closing();
        // y^2 = up room, with up the part that has the root at the saddle
        let Across {
            x,
            by: dx,
            room,
            room_by,
        } = self.across([a, b]);
        let (y, along) = match run {
            Run::Half { behind } => {
                let (up, up_by) = if flat {
                    (sum - apart, -closing)
                } else {
                    ((sum - apart) * (sum + apart), -2.0 * sum * closing)
                };
                let y = positive(up * room)?.sqrt();
                let slope = (up_by * room + up * room_by) / (2.0 * y);
                let sign = if behind { -1.0 } else { 1.0 };
                (sign * y, Vec3::new(dx, sign * slope, 1.0))
            }
            Run::Over => {
                // y = p sqrt(g), with g = (y^2) / p^2 free of the root at the saddle
                let (up, up_by) = if flat {
                    (closing, 0.0)
                } else {
                    (closing * (sum + apart), -closing * closing)
                };
                let g = positive(up * room)?;
                let g_by_h = up_by * room + up * room_by;
                let root = g.sqrt();
                let dh = -2.0 * p;
                let dy = root + p * g_by_h * dh / (2.0 * root);
                (p * root, Vec3::new(dx * dh, dy, dh))
            }
        };
        let centre = Vec3::new(x, y, h);
        let [fa, fb] = self.flanks;
        // towards each wall, and how much of that leads back to y = 0 for each mm off it
        let to = |f: Flank, axis: f64, reach: f64, way: f64| {
            let [cos, sin] = f.lean();
            if f.flat {
                return (Vec3::new(-cos * way, 0.0, -sin), 0.0);
            }
            let to = Vec3::new(-cos * (x - axis) / reach, -cos * y / reach, -sin);
            (to, cos / reach)
        };
        let ((to_a, by_a), (to_b, by_b)) = (to(fa, 0.0, a, 1.0), to(fb, self.apart, b, -1.0));
        let (sum, dif) = (to_a + to_b, to_a - to_b);
        let (l, m) = (sum.length(), dif.length());
        positive(l)?;
        positive(m)?;
        Some(Station {
            centre,
            circle: centre,
            along,
            feet: [centre + to_a * self.size, centre + to_b * self.size],
            size: self.size,
            mid: sum * (1.0 / l),
            side: dif * (1.0 / m),
            half: fmath::atan2(m, l),
            back: [(by_a + by_b) / l, (by_a - by_b) / m],
        })
    }

    /// The parameter of `run` (its half in front, for [`Run::Over`]) where the arc's point at
    /// `s` stands at the height `z`: the height of that point rises with the centre's.
    pub(super) fn at_level(&self, run: Run, s: f64, z: f64) -> Option<f64> {
        let param = |h: f64| match run {
            Run::Half { .. } => h,
            Run::Over => positive_or_zero(self.saddle() - h).sqrt(),
        };
        let above = |h: f64| Some(self.station(run, param(h))?.on_arc(s).z - z);
        // the contact with a wall is as far below the centre at every height
        if s.abs() == 1.0 {
            let i = usize::from(s < 0.0);
            return Some(param(z + self.size * self.sine(i)));
        }
        if let Some(law) = self.law {
            return super::height::at_level(above, z, law.at(z));
        }
        let least = self.sine(0).min(self.sine(1));
        let [from, to] = self.balls();
        let mut lo = z + self.size * least;
        if above(lo)? > 0.0 {
            lo = (z - self.size).max(from);
        }
        // on the half's own run there is no ball at the saddle itself
        let saddle = self.saddle();
        let hi = match run {
            Run::Over => (z + self.size).min(saddle).min(to),
            Run::Half { .. } => (z + self.size)
                .min(saddle - f64::EPSILON * saddle.abs())
                .min(to),
        };
        Some(param(root(above, lo, hi)?))
    }

    /// The heights between which the ball's centre is less far from one axis than from the other
    /// by no more than the axes are apart: outside them no ball touches both walls. Beside a flat
    /// wall that ends one way alone, where the ball touches the other wall on its far side.
    fn balls(&self) -> [f64; 2] {
        /// The share of the stretch kept off its ends, where the centre is on the plane.
        const INSIDE: f64 = 1e-12;
        let [a, b] = self.reaches(0.0);
        let [fa, fb] = self.flanks.map(|f| f.fall);
        let (dif, by) = (a - b, fa - fb);
        if by == 0.0 {
            return [f64::NEG_INFINITY, f64::INFINITY];
        }
        if let Some(i) = self.flat() {
            // where `across` has no more room
            let sign = if i == 0 { 1.0 } else { -1.0 };
            let end = (dif - sign * self.apart) / by;
            let inside = INSIDE * end.abs().max(self.apart / by.abs());
            return if sign * by > 0.0 {
                [end + inside, f64::INFINITY]
            } else {
                [f64::NEG_INFINITY, end - inside]
            };
        }
        let ends = [(dif - self.apart) / by, (dif + self.apart) / by];
        let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let inside = INSIDE * (hi - lo);
        [lo + inside, hi - inside]
    }

    /// The point at the height `z` of the arc at `s` in front or behind ([`Self::at_level`]).
    pub(super) fn level_point(&self, run: Run, s: f64, z: f64) -> Option<Vec3> {
        Some(self.station(run, self.at_level(run, s, z)?)?.on_arc(s))
    }

    /// Where on the arc over `p`, between its lowest point and the contact with side `i`, a
    /// point stands at the height `z`.
    pub(super) fn arc_at_level(&self, p: f64, i: usize, z: f64) -> Option<f64> {
        let station = self.station(Run::Over, p)?;
        let low = station.along_arc(station.lowest()?)?;
        let high = if i == 0 { 1.0 } else { -1.0 };
        root(|s| Some(station.on_arc(s).z - z), low, high)
    }

    /// The lowest place at which the round in front crosses the plane through both axes with the
    /// centre between the heights `low` and `high` (the saddle at most): there it meets the
    /// round of the same ball behind.
    ///
    /// The ball reaches that plane inside its arc where
    /// `(y^2 - r^2) (1 + x'^2) + (y y')^2 <= 0`, a polynomial of degree 6 in the height, and
    /// where the lowest direction square to the path lies between the two contacts.
    pub(super) fn crossing(&self, low: f64, high: f64) -> Option<Crossing> {
        let width = high - low;
        positive(width)?;
        let [a, b] = self.reaches(low);
        let [fa, fb] = self.flanks.map(|f| f.fall * width);
        let (sum, dif) = ([a + b, -(fa + fb)], [a - b, -(fa - fb)]);
        let apart = self.apart;
        let (x, y2) = if let Some(i) = self.flat() {
            // x is a line and y^2 the product of two
            let ([s, s1], [d, d1]) = (sum, dif);
            let sign = if i == 0 { -1.0 } else { 1.0 };
            let x = if i == 0 {
                vec![a, -fa]
            } else {
                vec![apart - b, fb]
            };
            let y2 = product(&[s - apart, s1], &[apart + sign * d, sign * d1]);
            (x, y2)
        } else {
            let square = |l: [f64; 2]| product(&l, &l);
            let mut up = square(sum);
            let mut room = square(dif).iter().map(|c| -c).collect::<Vec<_>>();
            if let (Some(u), Some(r)) = (up.first_mut(), room.first_mut()) {
                *u -= apart * apart;
                *r += apart * apart;
            }
            let scale = 1.0 / (4.0 * apart * apart);
            let y2: Vec<f64> = product(&up, &room).iter().map(|c| c * scale).collect();
            let mut x: Vec<f64> = product(&sum, &dif)
                .iter()
                .map(|c| c / (2.0 * apart))
                .collect();
            if let Some(x) = x.first_mut() {
                *x += 0.5 * apart;
            }
            (x, y2)
        };
        let slope = |c: &[f64]| -> Vec<f64> {
            c.iter()
                .enumerate()
                .skip(1)
                .map(|(i, c)| c * i as f64 / width)
                .collect()
        };
        let (dx, dy2) = (slope(&x), slope(&y2));
        let mut lift = product(&dx, &dx);
        let mut deep = y2.clone();
        if let (Some(l), Some(d)) = (lift.first_mut(), deep.first_mut()) {
            *l += 1.0;
            *d -= self.size * self.size;
        }
        let turn = product(&dy2, &dy2);
        let inside: Vec<f64> = product(&deep, &lift)
            .iter()
            .zip(turn.iter().chain(std::iter::repeat(&0.0)))
            .map(|(p, t)| p + 0.25 * t)
            .collect();
        let roots = bernstein_roots(&bernstein(&inside), 0.0, 1.0, RootLimits::DEFAULT);
        let mut cuts = vec![0.0];
        cuts.extend(
            roots
                .places
                .iter()
                .copied()
                .filter(|t| *t > 0.0 && *t < 1.0),
        );
        cuts.push(1.0);
        let run = Run::Half { behind: false };
        let mut found: Option<Crossing> = None;
        for (t0, t1) in cuts.iter().zip(cuts.iter().skip(1)) {
            let mid = 0.5 * (t0 + t1);
            if value(&inside, mid) > 0.0 {
                continue;
            }
            // between two of its roots the direction does not leave the arc: it would do so at a
            // contact, which lies on a wall, in front of the plane
            let crosses = self
                .station(run, low + width * mid)
                .is_some_and(|s| s.lowest().and_then(|d| s.along_arc(d)).is_some());
            if !crosses {
                continue;
            }
            let depth = |t: f64| {
                let below = positive_or_zero(self.size * self.size - value(&y2, t));
                low + width * t - below.sqrt()
            };
            let t = lowest_of(depth, *t0, *t1);
            let here = Crossing {
                x: value(&x, t),
                z: depth(t),
            };
            if found.is_none_or(|f| here.z < f.z) {
                found = Some(here);
            }
        }
        found
    }

    /// How far along [`Run::Over`] the ridge over the gap reaches down, `None` without one: the
    /// arcs over the saddle and beside it cross the plane through both axes as far as `far` at
    /// most, and this is the last that does.
    pub(super) fn ridge(&self, far: f64) -> Option<f64> {
        let clear = |p: f64| {
            let [mid, side] = self.station(Run::Over, p)?.back.map(|b| b * self.size);
            Some(1.0 - (mid * mid + side * side).sqrt())
        };
        let last = root(clear, 0.0, far)?;
        (last > 0.0 && last < far).then_some(last)
    }

    /// Where the arc at `p` of [`Run::Over`] meets the plane through both axes, towards the
    /// contacts with A and with B.
    pub(super) fn ridge_at(&self, p: f64) -> Option<[f64; 2]> {
        self.station(Run::Over, p)?.at_plane()
    }

    /// The `p` of [`Run::Over`] from `first` to `last` of the arc that meets the plane through both
    /// axes at `s`: `first` where that one reaches no nearer to the contact, beside the ridge.
    pub(super) fn crest(&self, [first, last]: [f64; 2], s: f64) -> Option<f64> {
        let before = |p| Some(self.station(Run::Over, p)?.before_plane(s));
        root(before, first, last)
    }

    /// Where on the arc at `p` of [`Run::Over`] its lowest point is.
    pub(super) fn falls_to(&self, p: f64) -> Option<f64> {
        let station = self.station(Run::Over, p)?;
        station.along_arc(station.lowest()?)
    }

    /// Whether this ball's round in front, at the height `z`, stays in front of `other`'s round
    /// behind: the least thickness left between them, and where along the axes' distance.
    pub(super) fn thickness(&self, other: &Self, runs: [Run; 2], z: f64) -> Option<[f64; 2]> {
        /// How many points each round is read at before the thinnest place is refined.
        const READ: usize = 65;
        let [front, behind] = runs;
        let ys = |x: f64| -> Option<f64> {
            let f = self.y_at(front, x, z)?;
            let b = match behind {
                // the half behind mirrors the one in front
                Run::Over => -other.y_at(behind, x, z)?,
                Run::Half { .. } => other.y_at(behind, x, z)?,
            };
            Some(f - b)
        };
        let ends = |t: &Self, run: Run| -> Option<[f64; 2]> {
            Some([
                t.level_point(run, 1.0, z)?.x,
                t.level_point(run, -1.0, z)?.x,
            ])
        };
        let ([a, b], [c, d]) = (ends(self, front)?, ends(other, behind)?);
        let (lo, hi) = (a.max(c), b.min(d));
        if hi <= lo {
            return Some([f64::INFINITY, 0.5 * (lo + hi)]);
        }
        let step = (hi - lo) / (READ - 1) as f64;
        let mut thin = (f64::INFINITY, lo);
        for i in 0..READ {
            let x = lo + step * i as f64;
            let t = ys(x)?;
            if t < thin.0 {
                thin = (t, x);
            }
        }
        let near = |x: f64| ys(x).unwrap_or(f64::INFINITY);
        let x = lowest_of(near, (thin.1 - step).max(lo), (thin.1 + step).min(hi));
        Some([near(x).min(thin.0), x])
    }

    /// The `y` at which the round of `run` passes `x` at the height `z`: `x` runs from wall to
    /// wall along the arcs.
    fn y_at(&self, run: Run, x: f64, z: f64) -> Option<f64> {
        let s = root(|s| Some(x - self.level_point(run, s, z)?.x), -1.0, 1.0)?;
        Some(self.level_point(run, s, z)?.y)
    }
}

/// `x` where it is above zero.
fn positive(x: f64) -> Option<f64> {
    (x > 0.0 && x.is_finite()).then_some(x)
}

/// `x`, or zero where a rounding left it below.
fn positive_or_zero(x: f64) -> f64 {
    x.max(0.0)
}

/// The product of two polynomials, lowest power first.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; (a.len() + b.len()).saturating_sub(1)];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            if let Some(c) = out.get_mut(i + j) {
                *c += x * y;
            }
        }
    }
    out
}

/// The polynomial `c`, lowest power first, at `t`.
fn value(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0.0, |v, c| v * t + c)
}

/// The Bernstein coefficients on `[0, 1]` of the polynomial `c`, lowest power first:
/// `b_j = sum over i <= j of (j over i) / (n over i) c_i`.
fn bernstein(c: &[f64]) -> Vec<f64> {
    let n = c.len().saturating_sub(1);
    (0..=n)
        .map(|j| {
            let (mut sum, mut share) = (0.0, 1.0);
            for (i, c) in c.iter().take(j + 1).enumerate() {
                sum += share * c;
                share *= (j - i) as f64 / (n - i).max(1) as f64;
            }
            sum
        })
        .collect()
}

/// The root of `f` between `a`, where it is at most zero, and `b`, where it is at least zero:
/// by inverse quadratic steps where the last three points allow one (Chandrupatla 1997), by
/// halves otherwise. An end where `f` is not on its side within rounding is the root.
pub(super) fn root(f: impl Fn(f64) -> Option<f64>, a: f64, b: f64) -> Option<f64> {
    let (mut a, mut b) = (a, b);
    let (mut fa, mut fb) = (f(a)?, f(b)?);
    if fa >= 0.0 {
        return Some(a);
    }
    if fb <= 0.0 {
        return Some(b);
    }
    let mut step = 0.5;
    for _ in 0..HALVINGS {
        let x = a + step * (b - a);
        let fx = f(x)?;
        let (c, fc) = if (fx > 0.0) == (fa > 0.0) {
            (a, fa)
        } else {
            let past = (b, fb);
            (b, fb) = (a, fa);
            past
        };
        (a, fa) = (x, fx);
        let least = if fa.abs() < fb.abs() { a } else { b };
        let near = 2.0 * f64::EPSILON * least.abs().max(f64::MIN_POSITIVE) / (b - a).abs();
        if fa == 0.0 || near > 0.5 {
            return Some(least);
        }
        let (xi, phi) = ((a - b) / (c - b), (fa - fb) / (fc - fb));
        step = if phi * phi < xi && (1.0 - phi) * (1.0 - phi) < 1.0 - xi {
            fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb)
        } else {
            0.5
        };
        step = step.clamp(near, 1.0 - near);
    }
    Some(if fa.abs() < fb.abs() { a } else { b })
}

/// Where `f`, with one low between `lo` and `hi`, is lowest: by thirds.
pub(super) fn lowest_of(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..HALVINGS {
        let third = (hi - lo) / 3.0;
        let (a, b) = (lo + third, hi - third);
        if f(a) <= f(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use scx_num::fmath;

    use super::{Flank, Run, Track};

    /// Walls of radius 25 at the plate that taper to 10 over a height of 30, 60 apart.
    fn tapered(size: f64) -> Track<'static> {
        let flank = Flank {
            radius: 25.0,
            fall: 0.5,
            flat: false,
        };
        Track {
            law: None,
            flanks: [flank; 2],
            apart: 60.0,
            size,
        }
    }

    #[test]
    fn the_saddle_of_equal_walls() {
        // the centre stands 30 from each axis there: 25 - h / 2 + 14 sqrt(1.25) = 30
        let t = tapered(14.0);
        let h = 2.0 * (14.0 * 1.25_f64.sqrt() - 5.0);
        assert!((t.saddle() - h).abs() < 1e-12);
        assert!((t.saddle_floor() - (h - 14.0)).abs() < 1e-12);
        // the centre's path is a hyperbola that turns with t D / 2 = 15 at its tip
        assert!((t.saddle_turn() - 15.0).abs() < 1e-12);
    }

    #[test]
    fn a_station_touches_both_walls() {
        let t = Track {
            law: None,
            flanks: [
                Flank {
                    radius: 22.0,
                    fall: 0.4,
                    flat: false,
                },
                Flank {
                    radius: 15.0,
                    fall: -0.1,
                    flat: false,
                },
            ],
            apart: 50.0,
            size: 11.0,
        };
        for (run, p) in [
            (Run::Half { behind: false }, 6.0),
            (Run::Half { behind: true }, 3.0),
            (Run::Over, 0.0),
            (Run::Over, 2.5),
            (Run::Over, -1.5),
        ] {
            let s = t.station(run, p).expect("a ball");
            for (i, (foot, axis)) in s.feet.iter().zip([0.0, 50.0]).enumerate() {
                let from = fmath::hypot(foot.x - axis, foot.y);
                let flank = t.flanks[i];
                assert!((from - flank.at(foot.z)).abs() < 1e-10, "{run:?} {p}");
                assert!(((s.centre - *foot).length() - 11.0).abs() < 1e-10);
                // square to the path, and on the arc's end
                assert!((s.centre - *foot).dot(s.along).abs() < 1e-9 * s.along.length());
                let end = if i == 0 { 1.0 } else { -1.0 };
                assert!((s.on_arc(end) - *foot).length() < 1e-10);
            }
            // the path's direction against its own difference
            let e = 1e-5;
            let (a, b) = (t.station(run, p - e), t.station(run, p + e));
            let (a, b) = (a.expect("a ball"), b.expect("a ball"));
            let by = (b.centre - a.centre) * (0.5 / e);
            assert!((by - s.along).length() < 1e-6, "{run:?} {p}");
        }
    }

    #[test]
    fn where_equal_walls_leave_a_ridge() {
        // walls of radius 16 with a fall of 0.2, 40 apart, and a ball of 8: the rounds meet over
        // the middle where 1.04 y^2 = 48, at the height 10.956 (issue 610)
        let flank = Flank {
            radius: 16.0,
            fall: 0.2,
            flat: false,
        };
        let t = Track {
            law: None,
            flanks: [flank; 2],
            apart: 40.0,
            size: 8.0,
        };
        let c = t.crossing(0.0, t.saddle()).expect("a ridge");
        // the centre there stands y from the plane and 20 from each axis along x
        let reach = 16.0 + 8.0 * 1.04_f64.sqrt();
        let rho = (464.0_f64 / 1.04).sqrt();
        let z = (reach - rho) / 0.2 - 0.2 * rho;
        assert!((c.x - 20.0).abs() < 1e-9);
        assert!((c.z - z).abs() < 1e-9, "{} {z}", c.z);
        assert!((z - 10.956).abs() < 5e-4);
        // and none for a ball below the turn of its path
        assert!(
            tapered(14.0)
                .crossing(-5.0, tapered(14.0).saddle())
                .is_none()
        );
    }

    #[test]
    fn the_rounds_at_a_level() {
        let t = tapered(14.0);
        for z in [0.0, 3.0, 7.0] {
            for s in [-1.0, -0.4, 0.0, 0.7, 1.0] {
                let p = t.level_point(Run::Over, s, z).expect("a point");
                assert!((p.z - z).abs() < 1e-10);
                assert!(p.y > 0.0);
            }
            let [thin, x] = t
                .thickness(&t, [Run::Over; 2], z)
                .expect("both rounds are there");
            let mid = t.level_point(Run::Over, 0.0, z).expect("a point");
            assert!((thin - 2.0 * mid.y).abs() < 1e-9 && (x - 30.0).abs() < 1e-3);
        }
    }
}
