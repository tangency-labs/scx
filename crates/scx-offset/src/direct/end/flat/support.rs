// Written for solidcorex. Apache-2.0.
//! How far a round bar reaches past a plane, enclosed.
//!
//! Every length is read from differences of stored points along the measured direction, so a
//! bar far from the origin compares as it does beside it. Each operation rounds outward only
//! where it rounds: on stored numbers that leave no remainder an enclosure is one double, and
//! a flat moved exactly to tangency is read as exactly there.

use scx_num::eft::{two_prod, two_sum};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

type V = [Ivl; 3];

/// `x`, or its neighbour on the side its rounding `error` (exact less `x`) lies.
fn down(x: f64, error: f64) -> f64 {
    if error < 0. { x.next_down() } else { x }
}

fn up(x: f64, error: f64) -> f64 {
    if error > 0. { x.next_up() } else { x }
}

/// The ends, or the whole line where one overflowed.
fn ends(lo: f64, hi: f64) -> Ivl {
    let out = Ivl::new(lo, hi);
    if out.is_finite() { out } else { Ivl::whole() }
}

fn add(a: Ivl, b: Ivl) -> Ivl {
    let ((lo, e), (hi, f)) = (two_sum(a.lo, b.lo), two_sum(a.hi, b.hi));
    ends(down(lo, e), up(hi, f))
}

fn neg(a: Ivl) -> Ivl {
    Ivl::new(-a.hi, -a.lo)
}

fn sub(a: Ivl, b: Ivl) -> Ivl {
    add(a, neg(b))
}

/// Below this a product's remainder may itself be rounded ([`two_prod`]).
const SMALL: f64 = 1e-290;

fn mul(a: Ivl, b: Ivl) -> Ivl {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (x, y) in [(a.lo, b.lo), (a.lo, b.hi), (a.hi, b.lo), (a.hi, b.hi)] {
        if x == 0. || y == 0. {
            (lo, hi) = (lo.min(0.), hi.max(0.));
            continue;
        }
        let (p, e) = two_prod(x, y);
        if !p.is_finite() {
            return Ivl::whole();
        }
        let (l, h) = if p.abs() < SMALL {
            (p.next_down(), p.next_up())
        } else {
            (down(p, e), up(p, e))
        };
        (lo, hi) = (lo.min(l), hi.max(h));
    }
    ends(lo, hi)
}

fn sqrt(a: Ivl) -> Ivl {
    if !a.is_finite() || a.hi < 0. {
        return Ivl::whole();
    }
    let root = |x: f64| {
        let s = scx_num::vector3d::sqrt(x.max(0.));
        let (p, e) = two_prod(s, s);
        // What is left of x: the difference is exact, and no less than e where it is not 0.
        let error = if x > 0. && x < SMALL {
            f64::NAN
        } else {
            (x.max(0.) - p) - e
        };
        (s, error)
    };
    let ((lo, e), (hi, f)) = (root(a.lo), root(a.hi));
    let lo = if e.is_nan() {
        lo.next_down()
    } else {
        down(lo, e)
    };
    let hi = if f.is_nan() { hi.next_up() } else { up(hi, f) };
    ends(lo.max(0.), hi)
}

fn stored(v: Vec3) -> V {
    [v.x, v.y, v.z].map(Ivl::from)
}

fn between(a: Point3, b: Point3) -> V {
    [(b.x, a.x), (b.y, a.y), (b.z, a.z)].map(|(b, a)| sub(b.into(), a.into()))
}

fn dot([a, b, c]: V, [x, y, z]: V) -> Ivl {
    add(add(mul(a, x), mul(b, y)), mul(c, z))
}

fn cross([a, b, c]: V, [x, y, z]: V) -> V {
    let minor = |p, q, r, s| sub(mul(p, q), mul(r, s));
    [minor(b, z, c, y), minor(c, x, a, z), minor(a, y, b, x)]
}

fn scaled(a: V, k: Ivl) -> V {
    a.map(|x| mul(x, k))
}

fn plus([a, b, c]: V, [x, y, z]: V) -> V {
    [add(a, x), add(b, y), add(c, z)]
}

fn hypot(a: Ivl, b: Ivl) -> Ivl {
    // A square is never below 0, which `mul` cannot see for an enclosure that holds it.
    let square = |x: Ivl| mul(Ivl::new(x.mig(), x.mag()), Ivl::new(x.mig(), x.mag()));
    sqrt(add(square(a), square(b)))
}

fn length([x, y, z]: V) -> Ivl {
    hypot(hypot(x, y), z)
}

/// A plane as stored: a point on it and its outward normal.
pub(super) type Side = (Point3, Vec3);

/// The wall of a round bar.
pub(super) struct Wall {
    o: Point3,
    x: V,
    y: V,
    z: V,
    r: Ivl,
}

impl Wall {
    pub(super) fn new(at: &Frame, r: f64) -> Self {
        Self {
            o: at.origin(),
            x: stored(at.x().as_vec()),
            y: stored(at.y().as_vec()),
            z: stored(at.z().as_vec()),
            r: r.into(),
        }
    }

    /// The radius times the part of `w` across the axis. The stored axes are unit and square
    /// to rounding only, so it is read both off the wall's points and as a distance from the
    /// axis, and holds the two.
    fn across(&self, w: V) -> Ivl {
        let points = hypot(dot(self.x, w), dot(self.y, w));
        let distance = length(cross(self.z, w)).div_ulp(length(self.z));
        mul(self.r, points.hull(distance))
    }

    /// The highest value of `(y - o) . u` on the end cut by the plane `cap`: its value where
    /// the axis meets the plane, and what the rim adds.
    ///
    /// The end is an ellipse where the plane is not quite square to the axis. A point `r e`
    /// off the axis then stands `-r e.m / z.m` along it, which turns `u` into
    /// `u - m (z.u) / z.m` for the rim.
    fn top(&self, (q, m): Side, u: V) -> [Ivl; 2] {
        let mut m = stored(m);
        if dot(self.z, m).hi < 0. {
            m = m.map(neg);
        }
        let (along, square) = (dot(self.z, u), dot(self.z, m));
        let station = dot(between(self.o, q), m).div_ulp(square);
        let w = plus(u, scaled(m, neg(along.div_ulp(square))));
        [mul(along, station), self.across(w)]
    }

    /// How far the end `cap` reaches past the plane `side`, and how far its rim reaches past
    /// its centre in that direction.
    pub(super) fn height(&self, cap: Side, (p, n): Side) -> [Ivl; 2] {
        let n = stored(n);
        let [centre, rim] = self.top(cap, n);
        let h = add(add(centre, dot(between(p, self.o), n)), rim);
        [h, rim].map(|x| x.div_ulp(length(n)))
    }

    /// Whether nothing of the bar at `cap` lies past both planes, by more than `clear`. A
    /// point past both has `(y - p).n u + (y - q).m v >= 0` for any weights `u, v >= 0`.
    pub(super) fn apart(
        &self,
        cap: Side,
        (p, n): Side,
        (q, m): Side,
        [u, v]: [f64; 2],
        clear: f64,
    ) -> bool {
        let (n, m) = (scaled(stored(n), u.into()), scaled(stored(m), v.into()));
        let [centre, rim] = self.top(cap, plus(n, m));
        let to = add(dot(between(p, self.o), n), dot(between(q, self.o), m));
        add(add(centre, rim), to).hi < -clear
    }

    /// Upper bounds for what lies between the end `cap` and a plane of normal `n` that it
    /// reaches past by no more than `left`: the area of its face on that plane, and its
    /// volume. A wedge over a segment of the disk, no deeper than the segment across the
    /// axis and no higher than `left` along it.
    pub(super) fn wedge(&self, left: Ivl, cap: Side, n: Vec3) -> [f64; 2] {
        let n = stored(n);
        let left = Ivl::new(left.lo.max(0.), left.hi);
        let size = length(n);
        let [_, rim] = self.top(cap, n);
        // The rim is the radius times how fast the gap closes across the axis.
        let depth = mul(mul(left, size), self.r).div_ulp(rim);
        let two = Ivl::from(2.);
        let chord = mul(two, sqrt(mul(depth, sub(mul(two, self.r), depth))));
        let slope = dot(self.z, n).div_ulp(mul(size, length(self.z)));
        let area = mul(chord, depth).div_ulp(slope);
        [area.hi, mul(area, left).hi]
    }

    /// Upper bounds for a segment of the wall no higher than `left` past a plane of normal
    /// `n`, from one end of the bar to the other: the area of its flat, and its volume. It
    /// lies in the rectangle of its deepest chord and its depth at every station.
    pub(super) fn segment(&self, left: Ivl, n: Vec3, caps: [Side; 2]) -> [f64; 2] {
        let n = stored(n);
        let tilt = length(cross(self.z, n)).div_ulp(mul(length(self.z), length(n)));
        let depth = Ivl::new(left.lo.max(0.), left.hi).div_ulp(tilt);
        let two = Ivl::from(2.);
        let chord = mul(two, sqrt(mul(depth, sub(mul(two, self.r), depth))));
        // Each end's plane leans away from square by what its normal holds across the axis.
        let mut long = Ivl::from(0.);
        for (q, m) in caps {
            let m = stored(m);
            let square = dot(self.z, m);
            // Outward from the frame's origin, whichever way the end faces: below 0 where the
            // origin lies past this end, and then the largest divisor gives the upper bound.
            let square = Ivl::new(square.mig(), square.mag());
            let station = dot(between(self.o, q), m).div_ulp(square);
            let lean = self.across(m).div_ulp(square);
            long = add(long, add(station, lean));
        }
        let long = mul(long, length(self.z));
        let area = mul(chord, long).div_ulp(tilt);
        [area.hi, mul(mul(chord, depth), long).hi]
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn an_operation_that_does_not_round_leaves_one_double() {
        let i = Ivl::from;
        assert_eq!(add(i(-11.5), i(1.)), i(-10.5));
        assert_eq!(mul(i(11.), i(-1.)), i(-11.));
        assert_eq!(sqrt(i(121.)), i(11.));
        for x in [add(i(1.), i(1e-20)), mul(i(0.1), i(0.1)), sqrt(i(2.))] {
            assert_eq!(x.lo.next_up(), x.hi);
        }
    }

    /// A bar of radius 11 with a side plane 11 less 2^-44 from its axis reaches 2^-44 past it,
    /// exactly, wherever along its axis it stands, and exactly 0 past the tangent plane.
    #[test]
    fn a_bar_reaches_past_a_plane_by_the_same_anywhere_along_its_axis() {
        for z in [0., 2e5, 1e8] {
            let at = Frame::new(Point3::new(-1., 1., z), Vec3::Z, Vec3::X).unwrap();
            let wall = Wall::new(&at, 11.);
            let caps = [
                (Point3::new(3., 4., z - 1.), -Vec3::Z),
                (Point3::new(0., 0., z + 16.), Vec3::Z),
            ];
            for left in [0., 256. * f64::EPSILON] {
                let side = (Point3::new(left - 12., 7., 0.), -Vec3::X);
                for cap in caps {
                    assert_eq!(wall.height(cap, side), [left, 11.].map(Ivl::from));
                }
            }
            let [area, bound] = wall.segment(1e-5.into(), -Vec3::X, caps);
            let chord = 2. * (1e-5 * (22. - 1e-5_f64)).sqrt();
            assert!(area >= chord * 17. && area < chord * 17. * (1. + 1e-12));
            assert!(bound >= area * 1e-5 && bound < area * 1e-5 * (1. + 1e-12));
        }
    }

    /// Both ends on one side of the frame's origin, the nearer one read backward: its distance
    /// is taken away, so a divisor rounded the wrong way would leave the flat too short. The
    /// axis is a hair over unit length, and the ends 16 apart along it to 1e-13.
    #[test]
    fn a_segment_is_as_long_as_the_bar_with_the_origin_past_either_end() {
        let a = scx_num::fmath::powi(2., -26);
        let t = scx_num::fmath::powi(2., -50);
        let near = 1.875 * scx_num::fmath::powi(2., 30);
        let c = std::f64::consts::FRAC_1_SQRT_2;
        let (x, z) = (Vec3::new(0., c, -c), Vec3::new(1., a, a));
        let depth = scx_num::fmath::powi(2., -17);
        let flat = 2. * (depth * (2. - depth)).sqrt() * 16.;
        for axis in [z, -z] {
            let wall = Wall::new(&Frame::from_axes(Point3::ORIGIN, x, axis).unwrap(), 1.);
            for s in [1., -1.] {
                let caps = [
                    (
                        Point3::new(s * near, 0., 0.),
                        Vec3::new(1., a - t, a - t) * -s,
                    ),
                    (Point3::new(s * (near + 16.), 0., 0.), z * s),
                ];
                let [area, bound] = wall.segment(depth.into(), x, caps);
                assert!(area >= flat * (1. - 1e-12), "{area} {flat}");
                assert!(area <= flat * (1. + 1e-6), "{area} {flat}");
                assert!(bound >= flat * depth * (1. - 1e-12));
            }
        }
    }
}
