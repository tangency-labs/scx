// Written for solidcorex. Apache-2.0.
//! Rigid motions of space compared and shown on the way: whether two placements differ by a
//! turn about a line, how far apart they put the points of a part, and the pose part of the way
//! from one to another.
//!
//! SolidCraft's `cad_geom::affine` (`turned_about_axis`, `eased_pose`; pin 54472e42f5) on [`Affine`]:
//! its answers but for the last bits of sines, cosines and unit vectors. [`Affine::most_apart`] is
//! scx's own.

use crate::fmath;
use crate::interval::Ivl;
use crate::math::Affine;
use crate::vector3d::{Point3, Vec3};

/// Quaternions whose dot product is above this are mixed straight: their arc is too short to
/// divide by its sine.
const NEARLY_EQUAL: f64 = 0.9995;

impl Affine {
    /// Whether the rigid placement `to` places a body as this rigid placement does but for a turn
    /// about the line through `on` along `dir` (any length above zero), both in the body's own
    /// frame: two points of that line `reach` apart stay within `tol` of where this map put
    /// them, and a point `reach` off it stays as far from each of them, within `tol`. A solid of
    /// revolution about that line, no larger than `reach`, fills the same space under both, to
    /// that tolerance.
    ///
    /// Neither map is checked to be rigid; the answer means nothing for one that is not. `false`
    /// where the question cannot be put: a number not finite (`tol` included), a `dir` with no
    /// length, or a `reach` not above zero or too short to move `on` by its rounding.
    #[must_use]
    pub fn turned_about_line(
        &self,
        to: &Self,
        on: Point3,
        dir: Vec3,
        reach: f64,
        tol: f64,
    ) -> bool {
        let Some((_, dir)) = dir.length_and_unit() else {
            return false;
        };
        let Ok([along, side, _]) = dir.make_unit_ortho_vectors(None) else {
            return false;
        };
        let (far, off) = (on + *along * reach, on + *side * reach);
        if !(tol.is_finite() && reach > 0.0 && far.is_finite() && off.is_finite())
            || far == on
            || off == on
        {
            return false;
        }
        let still = |p: Point3| self.apply(p).distance(to.apply(p)) <= tol;
        let (off_from, off_to) = (self.apply(off), to.apply(off));
        let as_far = |p: Point3| {
            let p = self.apply(p);
            (off_from.distance(p) - off_to.distance(p)).abs() <= tol
        };
        still(on) && still(far) && as_far(on) && as_far(far)
    }

    /// A bound on how far apart this rigid placement and `to` put a point of a part: no point
    /// within `reach` of `centre`, both in the part's own frame, has images farther apart. It is
    /// proved, rounding included, for the maps as they are stored and their images taken exactly.
    ///
    /// It is the distance of `centre`'s images plus `reach` times the largest stretch of the
    /// difference of the linear parts. One map takes the part into the other's place by a turn
    /// about an axis and a slide along it. Without a slide the bound is the largest distance
    /// itself, and with one it is over by less than the slide. The rounding adds a few times
    /// `f64::EPSILON` of the coordinates and of `reach`.
    ///
    /// Neither map is checked to be rigid. The answer holds for any two, but where one scales or
    /// shears, the stretch may be taken up to `sqrt(3)` times too large, before the outward rounding.
    /// It is infinite, which says nothing, where a number is not finite or `reach` is below 0, and
    /// can be where one is very large.
    ///
    /// ```
    /// use scx_num::math::Affine;
    /// use scx_num::vector3d::{Point3, Vec3};
    ///
    /// let turned = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.01)?;
    /// let apart = Affine::IDENTITY.most_apart(&turned, Point3::ORIGIN, 10.0);
    /// let exact = 20.0 * 0.005_f64.sin();
    /// assert!(exact <= apart && apart <= exact + 1e-12);
    /// # Ok::<(), scx_num::error::NumError>(())
    /// ```
    #[must_use]
    pub fn most_apart(&self, to: &Self, centre: Point3, reach: f64) -> f64 {
        let finite = [centre.x, centre.y, centre.z, reach].map(f64::is_finite) == [true; 4];
        if !(finite && self.is_finite() && to.is_finite() && reach >= 0.0) {
            return f64::INFINITY;
        }
        let columns = |m: &Self| [m.x_axis(), m.y_axis(), m.z_axis()].map(Vec3::to_array);
        let apart = |a: [f64; 3], b: [f64; 3]| {
            let ([ax, ay, az], [bx, by, bz]) = (a, b);
            [
                Ivl::difference(ax, bx),
                Ivl::difference(ay, by),
                Ivl::difference(az, bz),
            ]
        };
        let ([ax, ay, az], [bx, by, bz]) = (columns(self), columns(to));
        let [dx, dy, dz] = [apart(ax, bx), apart(ay, by), apart(az, bz)];
        let shift = apart(
            self.translation_part().to_array(),
            to.translation_part().to_array(),
        );
        let [cx, cy, cz] = [centre.x, centre.y, centre.z].map(Ivl::from);
        let mut moved = shift;
        for (column, c) in [(dx, cx), (dy, cy), (dz, cz)] {
            for (sum, d) in moved.iter_mut().zip(column) {
                *sum = *sum + d * c;
            }
        }
        let most = length(moved) + Ivl::from(reach) * Ivl::from(stretch([dx, dy, dz], self, to));
        // an overflow leaves no bound
        if most.hi.is_nan() {
            f64::INFINITY
        } else {
            most.hi
        }
    }

    /// The pose an eased move from this rigid map to the rigid map `to` shows at `t`, 0 to 1 of
    /// its time. It eases out: `1 - (1 - t)^3` of the way, the turn by the shortest arc and
    /// `centre` (the moved bodies' middle) along a straight line. `to` itself from `t = 1` on;
    /// this map, to rounding, up to 0.
    #[must_use]
    pub fn eased_towards(&self, to: &Self, centre: Point3, t: f64) -> Self {
        if t >= 1.0 {
            return *to;
        }
        let left = 1.0 - t.max(0.0);
        let part = 1.0 - left * left * left;
        let [x, y, z] = Turn::of(self).towards(Turn::of(to), part).axes();
        let (a, b) = (self.apply(centre), to.apply(centre));
        let at = a + (b - a) * part;
        let turned = x * centre.x + y * centre.y + z * centre.z;
        Self::from_axes(x, y, z, at - turned)
    }
}

/// A turn of space as a unit quaternion `[w, x, y, z]`.
#[derive(Clone, Copy)]
struct Turn([f64; 4]);

impl Turn {
    /// The turn of a rigid map, from the largest of its four squared components.
    fn of(m: &Affine) -> Self {
        let (a, b, c) = (m.x_axis(), m.y_axis(), m.z_axis());
        let trace = a.x + b.y + c.z;
        Self::unit(if trace > 0.0 {
            let s = (trace + 1.0).sqrt() * 2.0;
            [0.25 * s, (b.z - c.y) / s, (c.x - a.z) / s, (a.y - b.x) / s]
        } else if a.x > b.y && a.x > c.z {
            let s = (1.0 + a.x - b.y - c.z).sqrt() * 2.0;
            [(b.z - c.y) / s, 0.25 * s, (b.x + a.y) / s, (c.x + a.z) / s]
        } else if b.y > c.z {
            let s = (1.0 + b.y - a.x - c.z).sqrt() * 2.0;
            [(c.x - a.z) / s, (b.x + a.y) / s, 0.25 * s, (c.y + b.z) / s]
        } else {
            let s = (1.0 + c.z - a.x - b.y).sqrt() * 2.0;
            [(a.y - b.x) / s, (c.x + a.z) / s, (c.y + b.z) / s, 0.25 * s]
        })
    }

    fn unit(q: [f64; 4]) -> Self {
        let l = dot(q, q).sqrt();
        Self(if l > 0.0 {
            q.map(|v| v / l)
        } else {
            [1.0, 0.0, 0.0, 0.0]
        })
    }

    /// The turn `t` of the way to `to`, by the shortest arc.
    fn towards(self, to: Self, t: f64) -> Self {
        let d = dot(self.0, to.0);
        // `q` and `-q` are one turn: the one on this side is the nearer.
        let (d, to) = if d < 0.0 {
            (-d, to.0.map(|v| -v))
        } else {
            (d, to.0)
        };
        let mix = |ka: f64, kb: f64| {
            let ([aw, ax, ay, az], [bw, bx, by, bz]) = (self.0, to);
            Self::unit([
                aw * ka + bw * kb,
                ax * ka + bx * kb,
                ay * ka + by * kb,
                az * ka + bz * kb,
            ])
        };
        if d > NEARLY_EQUAL {
            return mix(1.0 - t, t);
        }
        let arc = fmath::acos(d.clamp(-1.0, 1.0));
        let s = fmath::sin(arc);
        mix(fmath::sin((1.0 - t) * arc) / s, fmath::sin(t * arc) / s)
    }

    /// The images of the X, Y and Z axes.
    fn axes(self) -> [Vec3; 3] {
        let [w, x, y, z] = self.0;
        [
            Vec3::new(
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y + w * z),
                2.0 * (x * z - w * y),
            ),
            Vec3::new(
                2.0 * (x * y - w * z),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z + w * x),
            ),
            Vec3::new(
                2.0 * (x * z + w * y),
                2.0 * (y * z - w * x),
                1.0 - 2.0 * (x * x + y * y),
            ),
        ]
    }
}

fn dot(a: [f64; 4], b: [f64; 4]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

/// The length of `v`.
fn length([x, y, z]: [Ivl; 3]) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

/// No less than the most that the matrix of `columns`, the linear part of `a` less that of `b`,
/// stretches a vector.
///
/// The root of the sum of its squared entries, `F`, is such a bound for any matrix. Two turns
/// differ by a matrix that stretches every vector square to one axis alike and takes that axis to
/// nothing, so `F` is `sqrt(2)` times its stretch. A stored linear part `A` is not quite a turn:
/// the nearest one is within `e`, the root of the summed squares of `A^T A - I`, of it (of a
/// singular value `s`, `|s - 1| <= |s^2 - 1|`). So the stretch is at most
/// `(F + e_a + e_b) / sqrt(2) + e_a + e_b`, where both keep the hand or both change it: two
/// mirrored maps are turns with every sign changed.
fn stretch(columns: [[Ivl; 3]; 3], a: &Affine, b: &Affine) -> f64 {
    let any = length(columns.map(length));
    let hand = |m: &Affine| {
        let [x, y, z] = [m.x_axis(), m.y_axis(), m.z_axis()].map(enclosed);
        let det = dot3(cross3(x, y), z);
        if det.lo > 0.0 {
            Some(true)
        } else if det.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    if hand(a).is_none() || hand(a) != hand(b) {
        return any.hi;
    }
    let off = off_turn(a) + off_turn(b);
    let turns = (any + off) * Ivl::from(0.5).sqrt() + off;
    any.hi.min(turns.hi)
}

/// The root of the summed squares of `A^T A - I`, `A` the linear part of `m`.
fn off_turn(m: &Affine) -> Ivl {
    let [x, y, z] = [m.x_axis(), m.y_axis(), m.z_axis()].map(enclosed);
    let one = Ivl::from(1.0);
    let on = [dot3(x, x) - one, dot3(y, y) - one, dot3(z, z) - one];
    let across = [dot3(x, y), dot3(y, z), dot3(z, x)];
    length([length(on), length(across), length(across)])
}

fn enclosed(v: Vec3) -> [Ivl; 3] {
    v.to_array().map(Ivl::from)
}

fn dot3([ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]) -> Ivl {
    ax * bx + ay * by + az * bz
}

fn cross3([ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]) -> [Ivl; 3] {
    [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_PI_2, PI};
    use scx_base::hash::Rng;

    fn near(a: &Affine, b: &Affine) -> bool {
        let close = |u: Vec3, v: Vec3| (u - v).length() < 1e-12;
        close(a.x_axis(), b.x_axis())
            && close(a.y_axis(), b.y_axis())
            && close(a.z_axis(), b.z_axis())
            && close(a.translation_part(), b.translation_part())
    }

    /// A quarter turn about Z, then 5 along X.
    fn quarter() -> Affine {
        Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(5.0, 0.0, 0.0))
    }

    #[test]
    fn the_ends_of_an_eased_move_are_the_two_poses() {
        let (to, c) = (quarter(), Point3::new(1.0, 2.0, 3.0));
        assert_eq!(Affine::IDENTITY.eased_towards(&to, c, 1.0), to);
        for t in [0.0, -1.0] {
            let start = Affine::IDENTITY.eased_towards(&to, c, t);
            assert!(near(&start, &Affine::IDENTITY), "{start:?}");
        }
    }

    #[test]
    fn halfway_is_the_eased_part_of_the_turn_with_the_centre_on_its_line() {
        let (from, to, c) = (Affine::IDENTITY, quarter(), Point3::new(1.0, 2.0, 3.0));
        let part = 1.0 - 0.5_f64 * 0.5 * 0.5;
        let m = from.eased_towards(&to, c, 0.5);
        let angle = part * FRAC_PI_2;
        let x = Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
        assert!((m.x_axis() - x).length() < 1e-12, "{m:?}");
        let at = c + (to.apply(c) - c) * part;
        assert!(m.apply(c).distance(at) < 1e-12, "{m:?}");
    }

    /// From each branch of the quaternion's reading (half turns about X, Y and Z have a trace
    /// of -1), the way starts at its start, and a further turn about the same axis goes on by
    /// the eased part of it.
    #[test]
    fn a_half_turn_about_any_axis_is_read_right() {
        for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
            let turn = |a: f64| Affine::rotation(Point3::ORIGIN, axis, a).unwrap();
            let m = turn(PI).eased_towards(&turn(PI + 1.0), Point3::ORIGIN, 0.5);
            assert!(near(&m, &turn(PI + 0.875)), "{axis:?}: {m:?}");
        }
    }

    /// A turn about the line through (5, 0, 0) along Z leaves that line where it was; the same
    /// turn about the origin moves it, and so does a shift along X.
    #[test]
    fn only_a_turn_about_the_line_keeps_it() {
        let (on, dir) = (Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 2.0));
        let kept = |m: &Affine, dir: Vec3, tol: f64| {
            Affine::IDENTITY.turned_about_line(m, on, dir, 50.0, tol)
        };
        assert!(kept(&Affine::rotation(on, dir, 1.0).unwrap(), dir, 1e-9));
        let origin = Affine::rotation(Point3::ORIGIN, dir, 1.0).unwrap();
        assert!(!kept(&origin, dir, 1e-6));
        let shifted = Affine::translation(Vec3::new(0.01, 0.0, 0.0));
        assert!(!kept(&shifted, dir, 1e-3));
        assert!(!kept(&Affine::IDENTITY, Vec3::ZERO, 1e-3));
    }

    /// A direction of any length above zero names the line; a question that cannot be put is not
    /// answered yes, even of a map against itself.
    #[test]
    fn a_line_and_reach_that_name_no_turn_are_refused() {
        let (id, on, z) = (Affine::IDENTITY, Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let kept = |m: &Affine, on, dir, reach, tol| id.turned_about_line(m, on, dir, reach, tol);
        for length in [1e-300, 1e-14, 1.0, 1e300] {
            let dir = z * length;
            assert!(kept(&id, on, dir, 50.0, 0.0), "{length}");
            let turn = Affine::rotation(on, z, 1.0).unwrap();
            assert!(kept(&turn, on, dir, 50.0, 1e-9), "{length}");
        }
        for bad in [f64::NAN, f64::INFINITY] {
            assert!(!kept(&id, on, z, 50.0, bad), "tolerance {bad}");
            assert!(!kept(&id, on, z, bad, 1e-9), "reach {bad}");
            assert!(!kept(&id, on, z * bad, 50.0, 1e-9), "direction {bad}");
            let off = Point3::new(bad, 0.0, 0.0);
            assert!(!kept(&id, off, z, 50.0, 1e-9), "point {bad}");
        }
        for reach in [0.0, -50.0] {
            assert!(!kept(&id, on, z, reach, 1e-9), "reach {reach}");
        }
        // At 2^53 along the line a tenth is lost in rounding.
        let far = Point3::new(0.0, 0.0, 9_007_199_254_740_992.0);
        assert!(!kept(&id, far, z, 0.1, 1e-9));
    }

    /// Both placements may move the body: only how the second differs from the first counts.
    #[test]
    fn a_common_placement_cancels() {
        let (on, dir) = (Point3::new(0.0, 3.0, 0.0), Vec3::X);
        let at = Point3::new(1.0, 2.0, 3.0);
        let place = Affine::rotation(at, Vec3::new(0.0, 1.0, 1.0), 0.7).unwrap();
        let turned = place * Affine::rotation(on, dir, 2.5).unwrap();
        assert!(place.turned_about_line(&turned, on, dir, 20.0, 1e-9));
    }

    /// The largest distance of the five pairs known in closed form (#3479): never under it, and
    /// over it by rounding alone.
    #[test]
    fn the_most_two_placements_part_a_ball_is_the_closed_form() {
        let still = Affine::IDENTITY;
        let turn = |a: f64| Affine::rotation(Point3::ORIGIN, Vec3::Z, a).unwrap();
        let (o, off) = (Point3::ORIGIN, Point3::new(100.0, 0.0, 0.0));
        let small = 2.0 * fmath::sin(0.005);
        for (to, centre, most) in [
            (still, o, 0.0),
            (Affine::translation(Vec3::new(3.0, 4.0, 0.0)), o, 5.0),
            (turn(0.01), o, 10.0 * small),
            (turn(0.01), off, 110.0 * small),
            (turn(PI), o, 20.0),
        ] {
            for (a, b) in [(still, to), (to, still)] {
                let bound = a.most_apart(&b, centre, 10.0);
                assert!(bound >= most && bound <= most + 1e-12, "{bound} for {most}");
            }
        }
    }

    /// Turns about any axis, from 1e-8 to half a turn, and a second placement before both: no
    /// point within the reach goes beyond the bound, and some point all but gets there.
    #[test]
    fn no_point_within_the_reach_parts_by_more_than_the_bound() {
        let mut rng = Rng::new(3479);
        let mut signed = || rng.next_signed_unit();
        for k in 0..60 {
            let mut v = |by: f64| Vec3::new(signed(), signed(), signed()) * by;
            let angle = PI * fmath::powf(1e-8 / PI, f64::from(k % 20) / 19.0);
            let (on, axis, centre) = (v(50.0).to_point(), v(1.0), v(50.0).to_point());
            let first = Affine::rotation(v(50.0).to_point(), v(1.0), 2.0).unwrap();
            let second = Affine::rotation(on, axis, angle).unwrap() * first;
            let reach = 10.0;
            let bound = first.most_apart(&second, centre, reach);
            // coordinates under 300 on each side, rounded a few times
            let rounding = 1e-12;
            let mut most = 0.0_f64;
            for _ in 0..400 {
                let Some(way) = v(1.0).normalized() else {
                    continue;
                };
                let p = centre + *way * reach;
                most = most.max(first.apply(p).distance(second.apply(p)));
            }
            assert!(most <= bound + rounding, "{angle}: {most} over {bound}");
            assert!(
                most >= 0.98 * bound - rounding,
                "{angle}: {most} under {bound}"
            );
        }
    }

    /// Maps that are not rigid keep the bound: stretched, sheared, mirrored, and squashed flat.
    #[test]
    fn a_map_that_is_not_rigid_keeps_the_bound() {
        let map = |x: [f64; 3], y: [f64; 3], z: [f64; 3]| {
            let v = Vec3::from_array;
            Affine::from_axes(v(x), v(y), v(z), Point3::new(1.0, 2.0, 3.0))
        };
        let maps = [
            Affine::IDENTITY,
            map([2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            map([1.0, 0.0, 0.0], [0.5, 1.0, 0.0], [0.0, 0.0, 1.0]),
            map([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]),
            map([0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            map([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]),
        ];
        let mut rng = Rng::new(9743);
        let mut signed = || rng.next_signed_unit();
        for a in &maps {
            for b in &maps {
                let bound = a.most_apart(b, Point3::ORIGIN, 1.0);
                let mut most = 0.0_f64;
                for _ in 0..400 {
                    if let Some(way) = Vec3::new(signed(), signed(), signed()).normalized() {
                        let p = way.as_vec().to_point();
                        most = most.max(a.apply(p).distance(b.apply(p)));
                    }
                }
                assert!(most <= bound + 1e-14, "{a:?} {b:?}: {most} over {bound}");
            }
        }
    }

    #[test]
    fn placements_that_say_nothing_have_no_bound() {
        let still = Affine::IDENTITY;
        let far = Affine::translation(Vec3::new(f64::INFINITY, 0.0, 0.0));
        let o = Point3::ORIGIN;
        for bound in [
            still.most_apart(&far, o, 1.0),
            still.most_apart(&still, o, -1.0),
            still.most_apart(&still, o, f64::NAN),
            still.most_apart(&still, Point3::new(f64::NAN, 0.0, 0.0), 1.0),
        ] {
            assert_eq!(bound, f64::INFINITY);
        }
    }
}
