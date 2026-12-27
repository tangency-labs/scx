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

pub(in crate::direct::end) type V = [Ivl; 3];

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

pub(in crate::direct::end) fn add(a: Ivl, b: Ivl) -> Ivl {
    let ((lo, e), (hi, f)) = (two_sum(a.lo, b.lo), two_sum(a.hi, b.hi));
    ends(down(lo, e), up(hi, f))
}

fn neg(a: Ivl) -> Ivl {
    Ivl::new(-a.hi, -a.lo)
}

pub(in crate::direct::end) fn sub(a: Ivl, b: Ivl) -> Ivl {
    add(a, neg(b))
}

/// Below this a product's remainder may itself be rounded ([`two_prod`]).
const SMALL: f64 = 1e-290;

pub(in crate::direct::end) fn mul(a: Ivl, b: Ivl) -> Ivl {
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

pub(in crate::direct::end) fn sqrt(a: Ivl) -> Ivl {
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

pub(in crate::direct::end) fn stored(v: Vec3) -> V {
    [v.x, v.y, v.z].map(Ivl::from)
}

pub(in crate::direct::end) fn between(a: Point3, b: Point3) -> V {
    [(b.x, a.x), (b.y, a.y), (b.z, a.z)].map(|(b, a)| sub(b.into(), a.into()))
}

pub(in crate::direct::end) fn dot([a, b, c]: V, [x, y, z]: V) -> Ivl {
    add(add(mul(a, x), mul(b, y)), mul(c, z))
}

pub(in crate::direct::end) fn cross([a, b, c]: V, [x, y, z]: V) -> V {
    let minor = |p, q, r, s| sub(mul(p, q), mul(r, s));
    [minor(b, z, c, y), minor(c, x, a, z), minor(a, y, b, x)]
}

pub(in crate::direct::end) fn scaled(a: V, k: Ivl) -> V {
    a.map(|x| mul(x, k))
}

pub(in crate::direct::end) fn plus([a, b, c]: V, [x, y, z]: V) -> V {
    [add(a, x), add(b, y), add(c, z)]
}

fn hypot(a: Ivl, b: Ivl) -> Ivl {
    // A square is never below 0, which `mul` cannot see for an enclosure that holds it.
    let square = |x: Ivl| mul(Ivl::new(x.mig(), x.mag()), Ivl::new(x.mig(), x.mag()));
    sqrt(add(square(a), square(b)))
}

pub(in crate::direct::end) fn length([x, y, z]: V) -> Ivl {
    hypot(hypot(x, y), z)
}

/// A plane as stored: a point on it and its outward normal.
pub(in crate::direct::end) type Side = (Point3, Vec3);

/// How far `x` stands over the plane `to`.
pub(super) fn over(x: Point3, (q, m): Side) -> Ivl {
    dot(between(q, x), stored(m))
}

/// A point past both sides would be past any positive combination of
/// them. Use the *same* weights at every end, so the bound holds on
/// their whole convex hull, including a cap that moves between stations.
pub(in crate::direct::end) fn separated<'a>(
    disks: impl Iterator<Item = (&'a Wall, Side)> + Clone,
    axis: Vec3,
    first: Side,
    other: Side,
    clear: f64,
) -> bool {
    let mut candidates = disks.clone();
    let proves = move |by| {
        disks
            .clone()
            .all(|(wall, cap)| wall.apart(cap, first, other, by, clear))
    };
    if proves([1., 1.]) {
        return true;
    }
    let (a, b) = (axis.cross(first.1), axis.cross(other.1));
    if proves([b.length(), a.length()]) {
        return true;
    }
    // With unequal chords the bisector can still cross the disk. Try
    // the direction of their intersection from the centre instead.
    // In the end section solve the two normal equations for the
    // coefficients of that direction, dropping the common determinant.
    // Rounding only chooses weights. The enclosure above decides.
    candidates.any(|(wall, cap)| {
        let chord = |(p, n): Side| {
            let (centre, normal) = wall.end(cap, stored(n));
            let h = sub(dot(between(wall.o, p), stored(n)), centre).mid();
            (
                h,
                Vec3::new(normal[0].mid(), normal[1].mid(), normal[2].mid()),
            )
        };
        let ((h, a), (k, b)) = (chord(first), chord(other));
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let (u, v) = (bb * h - ab * k, aa * k - ab * h);
        let sum = u + v;
        u > 0. && v > 0. && sum.is_finite() && proves([u / sum, v / sum])
    })
}

/// The wall of a round bar.
pub(in crate::direct::end) struct Wall {
    o: Point3,
    x: V,
    y: V,
    z: V,
    r: Ivl,
}

impl Wall {
    pub(in crate::direct::end) fn new(at: &Frame, r: f64) -> Self {
        Self {
            o: at.origin(),
            x: stored(at.x().as_vec()),
            y: stored(at.y().as_vec()),
            z: stored(at.z().as_vec()),
            r: r.into(),
        }
    }

    /// The wall of the cylinder through the rim where the plane `cap`, square to the axis to
    /// rounding, ends a cone: `radius` at the frame's origin and `slope` along its axis.
    pub(super) fn taper(at: &Frame, [radius, slope]: [f64; 2], cap: Side) -> Self {
        let mut wall = Self::new(at, radius);
        let mut m = stored(cap.1);
        if dot(wall.z, m).hi < 0. {
            m = m.map(neg);
        }
        let square = dot(wall.z, m);
        let station = dot(between(wall.o, cap.0), m).div_ulp(square);
        let r = add(wall.r, mul(slope.into(), station));
        // A rim point stands off that station by no more than its radius times the lean, and
        // twice that covers what the slope makes of it for a lean of rounding.
        let lean = length(cross(wall.z, m)).div_ulp(square).hi;
        let off = 2. * lean * slope.abs() * r.hi.abs();
        wall.r = add(r, Ivl::new(-off, off));
        wall
    }

    pub(super) fn radius(&self) -> Ivl {
        self.r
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
    fn top(&self, cap: Side, u: V) -> [Ivl; 2] {
        let (centre, w) = self.end(cap, u);
        [centre, self.across(w)]
    }

    /// `u` on the end `cap`: its value where the axis meets the plane, and the direction that
    /// gives its change from there to the rim.
    fn end(&self, (q, m): Side, u: V) -> (Ivl, V) {
        let mut m = stored(m);
        if dot(self.z, m).hi < 0. {
            m = m.map(neg);
        }
        let (along, square) = (dot(self.z, u), dot(self.z, m));
        let station = dot(between(self.o, q), m).div_ulp(square);
        let w = plus(u, scaled(m, neg(along.div_ulp(square))));
        (mul(along, station), w)
    }

    /// How far the end `cap` reaches past the plane `side`, and how far its rim reaches past
    /// its centre in that direction.
    pub(in crate::direct::end) fn height(&self, cap: Side, (p, n): Side) -> [Ivl; 2] {
        let n = stored(n);
        let [centre, rim] = self.top(cap, n);
        let h = add(add(centre, dot(between(p, self.o), n)), rim);
        [h, rim].map(|x| x.div_ulp(length(n)))
    }

    /// As [`Self::height`], for the part of the end `cap` on the inner side of the plane
    /// `flat`. None unless that plane is known to cut the rim and to take away the point that
    /// reaches furthest: the furthest one left is then an end of the chord it cuts.
    pub(super) fn clipped(&self, cap: Side, (p, n): Side, (s, w): Side) -> Option<Ivl> {
        let (n, w) = (stored(n), stored(w));
        let (centre, a) = self.end(cap, n);
        let base = add(centre, dot(between(p, self.o), n));
        let (centre, b) = self.end(cap, w);
        let room = neg(add(centre, dot(between(s, self.o), w)));
        // Points of the unit circle with e.b r <= room: the most of e.a is on the chord.
        let most = |a: V, b: V| {
            let size = length(b);
            let t = room.div_ulp(mul(self.r, size));
            let along = dot(a, b).div_ulp(size);
            if t.mag() < 1. && along.lo > mul(t, length(a)).hi {
                let square = mul(Ivl::new(t.mig(), t.mag()), Ivl::new(t.mig(), t.mag()));
                let half = sqrt(sub(1_f64.into(), square));
                let off = length(cross(a, b)).div_ulp(size);
                Some(mul(self.r, add(mul(t, along), mul(half, off))))
            } else {
                None
            }
        };
        // The two readings of the wall, as in `across`.
        let on = |u: V| [dot(self.x, u), dot(self.y, u), 0_f64.into()];
        let size = length(self.z);
        let from_axis = |u: V| cross(self.z, u).map(|x| x.div_ulp(size));
        let rim = most(on(a), on(b))?.hull(most(from_axis(a), from_axis(b))?);
        let h = add(base, rim).div_ulp(length(n));
        h.is_finite().then_some(h)
    }

    /// Whether nothing of the bar at `cap` lies past both planes, by more than `clear`. A
    /// point past both has `(y - p).n u + (y - q).m v >= 0` for any weights `u, v >= 0`.
    fn apart(&self, cap: Side, (p, n): Side, (q, m): Side, [u, v]: [f64; 2], clear: f64) -> bool {
        let (n, m) = (scaled(stored(n), u.into()), scaled(stored(m), v.into()));
        let [centre, rim] = self.top(cap, plus(n, m));
        let to = add(dot(between(p, self.o), n), dot(between(q, self.o), m));
        add(add(centre, rim), to).hi < -clear
    }

    /// Upper bounds for what lies between the end `cap` and a plane of normal `n` that it
    /// reaches past by no more than `left`, and by `full` where side flats take nothing from
    /// it: the area of its face on that plane, and its volume. A wedge over a segment of the
    /// disk, no deeper than `left` allows across the axis and no higher than that along it,
    /// and no wider than the whole disk is past the plane. `n` may point either way along the
    /// stored axis. None where no bound is known.
    pub(super) fn wedge(&self, [left, full]: [Ivl; 2], cap: Side, n: Vec3) -> Option<[f64; 2]> {
        let n = stored(n);
        let left = Ivl::new(left.lo.max(0.), left.hi);
        let size = length(n);
        let [_, rim] = self.top(cap, n);
        // The rim is the radius times how fast the gap closes across the axis.
        let deep = |x: Ivl| mul(mul(x, size), self.r).div_ulp(rim);
        let depth = deep(left);
        // Past the middle of the disk its width no longer grows.
        let most = deep(Ivl::new(full.lo.max(0.), full.hi));
        let most = Ivl::new(most.lo.min(self.r.lo), most.hi.min(self.r.hi));
        let two = Ivl::from(2.);
        let chord = mul(two, sqrt(mul(most, sub(mul(two, self.r), most))));
        let slope = dot(self.z, n);
        let slope = Ivl::new(slope.mig(), slope.mag()).div_ulp(mul(size, length(self.z)));
        if slope.lo <= 0. {
            return None;
        }
        let area = mul(chord, depth).div_ulp(slope);
        known([area.hi, mul(area, left).hi])
    }

    /// Upper bounds for a segment of the wall no higher than `left` past a plane of normal
    /// `n`, from one end of the bar to the other: the area of its flat, and its volume. It
    /// lies in the rectangle of its deepest chord and its depth at every station. None where no
    /// bound is known.
    pub(in crate::direct::end) fn segment(
        &self,
        left: Ivl,
        n: Vec3,
        caps: [Side; 2],
    ) -> Option<[f64; 2]> {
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
        known([area.hi, mul(mul(chord, depth), long).hi])
    }
}

/// A ball, or a ring torus: the points within `minor` of a circle of radius `major` about `o`,
/// square to `z`. A ball's circle is its centre.
pub(super) struct Round {
    o: Point3,
    z: V,
    major: Ivl,
    minor: Ivl,
}

impl Round {
    pub(super) fn ball(at: &Frame, r: f64) -> Self {
        Self::ring(at, 0., r)
    }

    pub(super) fn ring(at: &Frame, major: f64, minor: f64) -> Self {
        Self {
            o: at.origin(),
            z: stored(at.z().as_vec()),
            major: major.into(),
            minor: minor.into(),
        }
    }

    /// The highest value of `(y - o) . w` on it.
    fn reach(&self, w: V) -> Ivl {
        let across = length(cross(self.z, w)).div_ulp(length(self.z));
        add(mul(self.major, across), mul(self.minor, length(w)))
    }

    /// How far it reaches past the plane, and past its centre in that direction.
    pub(super) fn height(&self, (p, n): Side) -> [Ivl; 2] {
        let n = stored(n);
        let reach = self.reach(n);
        [add(dot(between(p, self.o), n), reach), reach].map(|x| x.div_ulp(length(n)))
    }

    /// As [`Wall::apart`], for the whole of it and equal weights.
    pub(super) fn apart(&self, (p, n): Side, (q, m): Side, clear: f64) -> bool {
        let (n, m) = (stored(n), stored(m));
        let to = add(dot(between(p, self.o), n), dot(between(q, self.o), m));
        add(self.reach(plus(n, m)), to).hi < -clear
    }

    /// Upper bounds for what lies past a plane along the axis, no higher than `left`: the area
    /// of its flat, and its volume. The flat lies in the rectangle of the half chords that the
    /// outer circle and the tube have at that depth, `sqrt(2 r left)` for each radius `r`. None
    /// where no bound is known.
    pub(super) fn cap(&self, left: Ivl) -> Option<[f64; 2]> {
        let left = Ivl::new(left.lo.max(0.), left.hi.max(0.));
        let radii = mul(add(self.major, self.minor), self.minor);
        let area = mul(8_f64.into(), mul(left, sqrt(radii)));
        known([area.hi, mul(area, left).hi])
    }
}

/// The upper bounds of an area and a volume, where they are ones.
fn known(bounds: [f64; 2]) -> Option<[f64; 2]> {
    bounds
        .iter()
        .all(|x| x.is_finite() && *x >= 0.)
        .then_some(bounds)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn one_separator_must_hold_at_both_ends() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let wall = Wall::new(&frame, 10.);
        let ends = [
            (Point3::new(0., 0., -8.), -Vec3::Z),
            (Point3::new(0., 0., 8.), Vec3::Z),
        ];
        let apart = |a, b| {
            separated(
                ends.into_iter().map(|end| (&wall, end)),
                Vec3::Z,
                a,
                b,
                1e-6,
            )
        };
        let y = (Point3::new(0., 9.8, 0.), Vec3::Y);
        for (x, clear) in [(2.1, true), (1.9, false)] {
            let side = (Point3::new(x, 0., 0.), Vec3::X);
            assert_eq!(apart(y, side), clear);
            assert_eq!(apart(side, y), clear);
        }
        // At the ends these planes cut at (9.9, 1.9) and (1.9, 9.9),
        // both outside the disk. In the middle they meet at (5.9, 5.9).
        let a = (
            Point3::new(5.9, 0., 0.),
            Vec3::new(2., 0., 1.) / 5_f64.sqrt(),
        );
        let b = (
            Point3::new(0., 5.9, 0.),
            Vec3::new(0., 2., -1.) / 5_f64.sqrt(),
        );
        assert!(!apart(a, b));
    }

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
            let [area, bound] = wall.segment(1e-5.into(), -Vec3::X, caps).unwrap();
            let chord = 2. * (1e-5 * (22. - 1e-5_f64)).sqrt();
            assert!(area >= chord * 17. && area < chord * 17. * (1. + 1e-12));
            assert!(bound >= area * 1e-5 && bound < area * 1e-5 * (1. + 1e-12));
        }
    }

    /// The end is the disk of radius 11 about (-1, 1). A flat 8 from its centre leaves 8 where it
    /// faces the plane, and the end of its chord where it stands across it; one that leaves the
    /// furthest point says nothing.
    #[test]
    fn a_side_flat_shortens_the_reach_of_an_end() {
        for z in [0., 1e8] {
            let at = Frame::new(Point3::new(-1., 1., z), Vec3::Z, Vec3::X).unwrap();
            let wall = Wall::new(&at, 11.);
            let cap = (Point3::new(0., 0., z + 16.), Vec3::Z);
            let plane = (Point3::new(4., 9., 3.), Vec3::X);
            let clipped = |s, w| wall.clipped(cap, plane, (s, w));
            let facing = clipped(Point3::new(7., -2., 5.), Vec3::X).unwrap();
            assert!(facing.lo <= 3. && 3. <= facing.hi && facing.hi - facing.lo < 1e-13);
            // One at 45 degrees, 6 from the centre: 6 / sqrt 2 along X, and half its chord over
            // sqrt 2. At 8 it misses the furthest point, which is 7.78 along its normal.
            let foot = |h: f64| Point3::new(-1., 1. + h * 2_f64.sqrt(), 0.);
            let slanted = clipped(foot(6.), Vec3::new(1., 1., 0.)).unwrap();
            let want = (6. + 85_f64.sqrt()) / 2_f64.sqrt() - 5.;
            assert!(clipped(foot(8.), Vec3::new(1., 1., 0.)).is_none());
            assert!((slanted.mid() - want).abs() < 1e-14 * 11. && slanted.hi - slanted.lo < 1e-13);
            assert!(clipped(Point3::new(0., 9., 0.), Vec3::Y).is_none());
            assert!(clipped(Point3::new(-9., 1., 0.), -Vec3::X).is_none());
        }
    }

    /// PF7683. What an oblique plane leaves of a unit disk behind a side flat, 5e-6 of it, is
    /// bounded from above whichever way the wall's axis is stored. The piece is a triangle on the
    /// disk to 1e-4 of itself: the flat `x + y = 0.6` and the circle close at its tip.
    #[test]
    fn a_wedge_has_the_same_bounds_whichever_way_the_axis_points() {
        let tip = (0.6 + 1.64_f64.sqrt()) / 2.;
        let left = 5e-6;
        let n = Vec3::new(0.2, 0., 1.);
        let long = left * 1.04_f64.sqrt() / 0.2;
        let across = 1. + tip / (1. - tip * tip).sqrt();
        let area = across * long * long / 2. * 1.04_f64.sqrt();
        let volume = across * 0.2 * long * long * long / 6.;
        let cap = (Point3::new(0., 0., 10.), Vec3::Z);
        let plane = (Point3::new(tip - long, 0., 10.), n);
        let side = (Point3::new(0.6, 0., 0.), Vec3::new(1., 1., 0.));
        let said = [(0., Vec3::Z), (10., -Vec3::Z)].map(|(z, axis)| {
            let at = Frame::new(Point3::new(0., 0., z), axis, Vec3::X).unwrap();
            let wall = Wall::new(&at, 1.);
            let [full, _] = wall.height(cap, plane);
            let clipped = wall.clipped(cap, plane, side).unwrap();
            assert!((clipped.mid() - left).abs() < 1e-12 && full.lo > 0.0117);
            let [a, v] = wall.wedge([clipped, full], cap, n).unwrap();
            assert!(a >= area * 0.999 && v >= volume * 0.999, "{a} {v}");
            // Its rectangle is as wide as the whole disk is past the plane.
            assert!(a < 1e-4 && v < 1e-9, "{a} {v}");
            // A plane along the axis leaves no wedge over the disk.
            assert!(wall.wedge([clipped, full], cap, Vec3::X).is_none());
            [a, v]
        });
        for (up, down) in said[0].iter().zip(&said[1]) {
            assert!((up - down).abs() <= 1e-6 * up, "{said:?}");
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
                let [area, bound] = wall.segment(depth.into(), x, caps).unwrap();
                assert!(area >= flat * (1. - 1e-12), "{area} {flat}");
                assert!(area <= flat * (1. + 1e-6), "{area} {flat}");
                assert!(bound >= flat * depth * (1. - 1e-12));
            }
        }
    }

    /// A cone of radius 11 at its base and 10 at 16 above it, and a ball of radius 11: each ends
    /// exactly at the plane that touches it, wherever along the plane that one is anchored.
    #[test]
    fn a_taper_and_a_ball_end_at_the_plane_that_touches_them() {
        for y in [0., 1e8] {
            let foot = Frame::new(Point3::new(-1., 1., 0.), Vec3::Z, Vec3::X).unwrap();
            for (z, r) in [(0., 11.), (16., 10.)] {
                let cap = (Point3::new(4., 5., z), Vec3::Z);
                let disk = Wall::taper(&foot, [11., -0.0625], cap);
                assert_eq!(disk.radius(), Ivl::from(r));
                let side = (Point3::new(r - 1., y, 3.), Vec3::X);
                assert_eq!(disk.height(cap, side), [0., r].map(Ivl::from));
            }
            let ball = Round::ball(&foot, 11.);
            let side = (Point3::new(10., y, 3.), Vec3::X);
            assert_eq!(ball.height(side), [0., 11.].map(Ivl::from));
            // Planes 9 from the centre and square to each other: a point past both would be
            // 9 sqrt 2 = 12.7 from it. At 7 they meet inside the ball.
            for (h, apart) in [(9., true), (7., false)] {
                let one = (Point3::new(h - 1., y, 0.), Vec3::X);
                let two = (Point3::new(0., 1. + h, 0.), Vec3::Y);
                assert_eq!(ball.apart(one, two, 1e-5), apart);
            }
            // The cap of height h has the area pi h (2 r - h) and less than h times that.
            let [area, bound] = ball.cap(1e-5.into()).unwrap();
            assert!(
                area > 22e-5 * core::f64::consts::PI && area < 1.3 * 22e-5 * core::f64::consts::PI
            );
            assert!(bound >= area * 1e-5 && bound < area * 1e-5 * (1. + 1e-12));
        }
    }
}
