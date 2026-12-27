// Written for solidcorex. Apache-2.0.
//! How near and how far a shape stands from a plane that runs on for ever (PF5069, research 107
//! slice S3; the measuring half of SolidCraft's `cad_geom::plane_geom`, whole).
//!
//! | SolidCraft (`cad_geom::plane_geom`) | here |
//! |---|---|
//! | a plane as `(point, normal)` | [`Endless`] |
//! | `(distance, on plane, on shape)` | [`Stand`] |
//! | `gap_to_plane`, `farthest_from_plane` (`None` for no input or one not finite) | [`Endless::nearest_of`], [`Endless::farthest_of`] ([`PlaneGapError`]) |
//! | `gap_of_levels -> (gap, ±1 or 0)` | [`gap_of_levels`] ([`Gap`]) |
//! | `lowest_point_in_box`, `point_on_both_in_box`, `farthest_from_plane_in_box` | [`Endless::lowest_in`], [`Endless::meet_in`], [`Endless::farthest_in`] |
//! | `lowest_point`, `point_on_both` (one search each, unchecked) | private: only an answer checked against its level leaves |
//! | `same_cut` | [`Endless::is_same_cut`] |
//!
//! The searches walk a surface through its closest-point answer. What they return is checked:
//! a point the surface itself gave, within a stated height of the level asked for. A search
//! that ends elsewhere is no answer.
//!
//! **No answer is inconclusive.** Nine starts can all miss: over a wide flat sheet with one narrow
//! trough far to a side, every search can stay on the flat. `None` from [`Endless::lowest_in`],
//! [`Endless::farthest_in`] or [`Endless::meet_in`] says that no search came there, never that the
//! surface does not reach the level or stands clear of the plane. The levels asked for must come
//! from elsewhere (a bound of the shape), and so must a claim that two shapes are apart.

use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, UnitVec3};

/// Far enough behind a plane (mm) that the step across a surface is small beside the step down
/// (the pin's `BEHIND`).
const BEHIND: f64 = 1e4;
/// Most steps of one search (the pin's).
const STEPS: usize = 32;
/// How near its level (mm) a search down stops (the pin's).
const LEVEL_REACHED: f64 = 1e-9;
/// How near its level (mm) a lowest point is accepted (the pin's).
const LEVEL_HELD: f64 = 1e-6;
/// How near the plane (mm) a surface's point is on both (the pin's).
const ON_BOTH: f64 = 1e-7;
/// How far apart two stored cuts are one, relative to their distance from the origin, and in
/// their normals (the pin's).
const SAME_CUT: f64 = 1e-9;

/// Why a shape has no distance from a plane.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlaneGapError {
    /// The shape has no point.
    Empty,
    /// A point of the shape, or the plane's, is not finite, or its height above the plane,
    /// or a point of the answer, is past the largest double.
    NotFinite,
}

impl PlaneGapError {
    /// Always [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Empty => "plane_gap_empty",
            Self::NotFinite => "plane_gap_not_finite",
        }
    }
}

impl core::fmt::Display for PlaneGapError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Empty => "the shape has no point to measure",
            Self::NotFinite => {
                "a point of the shape or of the plane is not finite, or too far off to measure"
            }
        })
    }
}

impl core::error::Error for PlaneGapError {}

/// A plane that runs on for ever: a point on it and the side it looks to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Endless {
    /// A point on the plane.
    pub point: Point3,
    /// Its normal.
    pub normal: UnitVec3,
}

/// Where a shape stands off a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stand {
    /// The distance, never negative.
    pub distance: f64,
    /// The point on the plane.
    pub on_plane: Point3,
    /// The point on the shape; the point on the plane itself where the two cross.
    pub on_shape: Point3,
}

/// The gap between a plane and a connected shape, from the levels it reaches between.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Gap {
    /// The shape stands this far above the plane.
    Above(f64),
    /// The shape stands this far below the plane.
    Below(f64),
    /// The shape reaches the plane.
    Meets,
}

/// The [`Gap`] of a connected shape that reaches from level `low` to level `high` along a
/// plane's normal.
#[must_use]
pub fn gap_of_levels(low: f64, high: f64) -> Gap {
    if low > 0.0 {
        Gap::Above(low)
    } else if high < 0.0 {
        Gap::Below(-high)
    } else {
        Gap::Meets
    }
}

impl Endless {
    /// The signed height of `p` above the plane.
    #[must_use]
    pub fn height(&self, p: Point3) -> f64 {
        p.distance_along(self.point, *self.normal)
    }

    /// The plane through the level `far` along the normal, looking back at this one.
    fn facing_back(&self, far: f64) -> Self {
        Self {
            point: self.point + self.normal * far,
            normal: if far < 0.0 { self.normal } else { -self.normal },
        }
    }

    fn checked_height(&self, p: Point3) -> Result<f64, PlaneGapError> {
        let h = self.height(p);
        h.is_finite().then_some(h).ok_or(PlaneGapError::NotFinite)
    }

    /// [`Endless::height`] of any two finite points whose height is itself a double, worked on
    /// quarters (the pin's `height_above`). `p / 4 - point / 4` is at most half the largest double
    /// `M` on each axis, where `p - point` can pass it, and along a unit normal
    /// (`|x| + |y| + |z| <= sqrt 3`) every partial sum is at most `sqrt 3 / 2 M`, so nothing
    /// overflows before the last product by 4. The height is the plain one's bit for bit where that
    /// is finite and every number on the way, here and there, is zero or normal. A quarter below
    /// the least normal double is rounded, so a height near that can differ in its last bits.
    fn wide_height(&self, p: Point3) -> Result<f64, PlaneGapError> {
        let quarters = p.to_vec() * 0.25 - self.point.to_vec() * 0.25;
        let h = quarters.dot(*self.normal) * 4.0;
        h.is_finite().then_some(h).ok_or(PlaneGapError::NotFinite)
    }

    /// The stand of `p` at height `h`. A finite height does not make its foot finite: on a slanted
    /// plane the foot can lie further out along an axis than `p`.
    fn stand(&self, h: f64, p: Point3) -> Result<Stand, PlaneGapError> {
        let on_plane = p - self.normal * h;
        if !(h.is_finite() && p.is_finite() && on_plane.is_finite()) {
            return Err(PlaneGapError::NotFinite);
        }
        Ok(Stand {
            distance: h.abs(),
            on_plane,
            on_shape: p,
        })
    }

    /// The gap to a shape given as triangles (a segment is `[a, b, b]`, a point `[p, p, p]`): 0
    /// where one triangle reaches both sides of the plane or has a corner on it, else the
    /// height of the nearest corner. Pieces on opposite sides that never meet the plane are not
    /// a crossing.
    ///
    /// # Errors
    ///
    /// [`PlaneGapError::Empty`] for no triangle, [`PlaneGapError::NotFinite`].
    pub fn nearest_of(
        &self,
        triangles: impl IntoIterator<Item = [Point3; 3]>,
    ) -> Result<Stand, PlaneGapError> {
        let mut nearest: Option<(f64, Point3)> = None;
        let mut crossing: Option<Point3> = None;
        for [a, b, c] in triangles {
            let a = (a, self.checked_height(a)?);
            let b = (b, self.checked_height(b)?);
            let c = (c, self.checked_height(c)?);
            for (p, h) in [a, b, c] {
                if nearest.is_none_or(|(best, _)| h.abs() < best.abs()) {
                    nearest = Some((h, p));
                }
            }
            for ((p, hp), (q, hq)) in [(a, b), (b, c), (c, a)] {
                if crossing.is_none() && ((hp < 0.0 && hq > 0.0) || (hp > 0.0 && hq < 0.0)) {
                    // two finite heights on opposite sides can be more than the largest double
                    // apart, and half of each is not
                    let across = hp - hq;
                    let t = if across.is_finite() {
                        hp / across
                    } else {
                        0.5 * hp / (0.5 * hp - 0.5 * hq)
                    };
                    crossing = Some(p + (q - p) * t);
                }
            }
        }
        let (h, p) = nearest.ok_or(PlaneGapError::Empty)?;
        crossing.map_or_else(|| self.stand(h, p), |x| self.stand(0.0, x))
    }

    /// The one of `points` (a shape's corners, or samples along it) farthest from the plane, on
    /// either side. Points whose coordinates differ from the plane's by more than the largest
    /// double are measured where the distance and the foot on the plane are doubles.
    ///
    /// # Errors
    ///
    /// [`PlaneGapError::Empty`] for no point, [`PlaneGapError::NotFinite`].
    pub fn farthest_of(
        &self,
        points: impl IntoIterator<Item = Point3>,
    ) -> Result<Stand, PlaneGapError> {
        let mut farthest: Option<(f64, Point3)> = None;
        for p in points {
            let h = self.wide_height(p)?;
            if farthest.is_none_or(|(best, _)| h.abs() > best.abs()) {
                farthest = Some((h, p));
            }
        }
        let (h, p) = farthest.ok_or(PlaneGapError::Empty)?;
        self.stand(h, p)
    }

    /// The point of a surface inside `bounds` farthest from the plane, where the surface is
    /// known to reach from level `low` to level `high` along the normal: searched on the
    /// surface itself, as [`Endless::lowest_in`]. `None` where no search comes within 1e-6 of
    /// the farther level, which says nothing of the surface (see the module).
    #[must_use]
    pub fn farthest_in(
        &self,
        bounds: &Extent3d,
        low: f64,
        high: f64,
        closest: impl Fn(Point3) -> Option<Point3>,
    ) -> Option<Stand> {
        let far = if high.abs() >= low.abs() { high } else { low };
        // The farthest point is the one nearest a plane through that level, looking back.
        let p = self.facing_back(far).lowest_in(bounds, 0.0, closest)?;
        // That plane's own point is rounded, by more than the level is held to where this
        // one's lies far from the origin: the answer is held to the level asked for, by this one.
        let h = self.height(p);
        if (h - far).abs() > LEVEL_HELD {
            return None;
        }
        self.stand(h, p).ok()
    }

    /// The point of a surface inside `bounds` nearest the plane, where the surface is known to
    /// come down to `level` above it: within 1e-6 of that level. `closest` gives the surface's
    /// nearest point to a point in space; asked from far behind the plane, under the best point
    /// so far, it steps down to the surface's lowest point.
    ///
    /// A surface with more than one low place is searched from below the box's middle, then
    /// below each corner, until one search comes down to `level` (the pin's starts). `None`
    /// where none does, which says nothing of the surface (see the module).
    #[must_use]
    pub fn lowest_in(
        &self,
        bounds: &Extent3d,
        level: f64,
        closest: impl Fn(Point3) -> Option<Point3>,
    ) -> Option<Point3> {
        starts(bounds).find_map(|seed| {
            let start = closest(seed - self.normal * (self.height(seed) + BEHIND))?;
            let p = self.step_down(start, level, &closest);
            ((self.height(p) - level).abs() <= LEVEL_HELD).then_some(p)
        })
    }

    /// One search down from `start`, a point of the surface: the lowest point it reached.
    fn step_down(
        &self,
        start: Point3,
        level: f64,
        closest: impl Fn(Point3) -> Option<Point3>,
    ) -> Point3 {
        let mut p = start;
        for _ in 0..STEPS {
            let h = self.height(p);
            if h - level <= LEVEL_REACHED {
                break;
            }
            match closest(p - self.normal * (h + BEHIND)) {
                Some(next) if self.height(next) < h => p = next,
                _ => break,
            }
        }
        p
    }

    /// A point of a surface inside `bounds` that lies on the plane, within 1e-7: the surface's
    /// nearest point (`closest`) and the plane's are taken in turn until they are one, from
    /// the box's middle and then its corners, each dropped onto the plane (the pin's starts).
    /// `None` where no search comes together, which does not say that they are apart (see the
    /// module).
    #[must_use]
    pub fn meet_in(
        &self,
        bounds: &Extent3d,
        closest: impl Fn(Point3) -> Option<Point3>,
    ) -> Option<Point3> {
        starts(bounds).find_map(|seed| self.step_together(seed, &closest))
    }

    /// One search for a point on both, from under `start`.
    fn step_together(
        &self,
        start: Point3,
        closest: impl Fn(Point3) -> Option<Point3>,
    ) -> Option<Point3> {
        let mut from = start - self.normal * self.height(start);
        for _ in 0..STEPS {
            let p = closest(from)?;
            let h = self.height(p);
            if h.abs() <= ON_BOTH {
                return Some(p);
            }
            from = p - self.normal * h;
        }
        None
    }

    /// Whether the two planes are one cut as stored: the points within 1e-9 of each other,
    /// relative to how far from the origin they lie, and the normals within 1e-9. Planes copied
    /// from one another, or read back from a saved number, are; the same plane through another
    /// of its points is not.
    #[must_use]
    pub fn is_same_cut(&self, other: &Self) -> bool {
        let far = |p: Point3| p.to_vec().length();
        let tol = SAME_CUT * (1.0 + far(self.point).max(far(other.point)));
        self.point.distance(other.point) <= tol
            && (*self.normal - *other.normal).length() <= SAME_CUT
    }
}

/// Where a surface inside `bounds` is searched from: the box's middle, then its corners.
fn starts(bounds: &Extent3d) -> impl Iterator<Item = Point3> {
    core::iter::once(bounds.mid()).chain(bounds.corners())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::Vec3;

    const GROUND: Endless = Endless {
        point: Point3::ORIGIN,
        normal: UnitVec3::Z,
    };

    /// A height is a double however far apart the coordinates: twice the largest on every axis,
    /// along (1, 1, -1.2), the first two products alone pass it and the third brings the sum back
    /// to 1.6 / sqrt(3.44) of it. (The foot is not: `farthest_of` refuses this point.)
    #[test]
    fn a_height_is_found_past_partial_sums_that_would_overflow() {
        let m = f64::MAX;
        let normal = Vec3::new(1.0, 1.0, -1.2).normalized().expect("a direction");
        let plane = Endless {
            point: Point3::new(-m, -m, -m),
            normal,
        };
        let h = plane.wide_height(Point3::new(m, m, m)).expect("a double");
        assert!((h / m - 1.6 / 3.44_f64.sqrt()).abs() < 1e-12, "{}", h / m);
    }

    /// On quarters a height is the plain one to the bit, until a quarter is subnormal: the double
    /// after the least normal one loses its last bit.
    #[test]
    fn a_height_on_quarters_is_the_plain_one_among_normal_doubles() {
        let normal = Vec3::new(0.3, -0.5, 0.8).normalized().expect("a direction");
        let plane = Endless {
            point: Point3::new(0.1, -7.3, 1e5),
            normal,
        };
        for scale in [1e-200, 1e-3, 1.0, 1e7, 1e200] {
            let p = Point3::new(12.7 * scale, 0.1 * scale, -3.3 * scale);
            let wide = plane.wide_height(p).map(f64::to_bits);
            assert_eq!(wide, Ok(plane.height(p).to_bits()), "{scale:e}");
        }
        let across = Endless {
            point: Point3::ORIGIN,
            normal: UnitVec3::X,
        };
        let least = f64::MIN_POSITIVE;
        for (x, wide) in [
            (4.0 * least.next_up(), 4.0 * least.next_up()),
            (least.next_up(), least),
        ] {
            let p = Point3::new(x, 0.0, 0.0);
            assert_eq!(across.height(p).to_bits(), x.to_bits());
            assert_eq!(across.wide_height(p).map(f64::to_bits), Ok(wide.to_bits()));
        }
    }

    /// Two heights that are doubles but whose difference is not: the edge still crosses the plane
    /// at its middle, not at its first corner.
    #[test]
    fn an_edge_crosses_the_plane_where_the_heights_differ_by_more_than_a_double() {
        let normal = Vec3::new(1.0, 1.0, 1.0).normalized().expect("a direction");
        let plane = Endless {
            point: Point3::ORIGIN,
            normal,
        };
        let c = 7.5e307;
        let (p, q) = (Point3::new(c, c, c), Point3::new(-c, -c, -c));
        assert_eq!(plane.height(p) - plane.height(q), f64::INFINITY);
        let stand = plane.nearest_of([[p, q, q]]).expect("they cross");
        assert_eq!((stand.distance, stand.on_shape), (0.0, Point3::ORIGIN));
    }

    /// The pin's `the_nearest_point_of_a_ball_is_found_from_any_point_of_it`: one search from
    /// the side of a ball of radius 5 about (7, 0, 20) reaches its lowest point, (7, 0, 15).
    #[test]
    fn one_search_comes_down_a_ball_from_its_side() {
        let centre = Point3::new(7.0, 0.0, 20.0);
        let ball = |p: Point3| Some(centre + (p - centre) * (5.0 / p.distance(centre)));
        let p = GROUND.step_down(Point3::new(12.0, 0.0, 20.0), 15.0, ball);
        assert!(p.distance(Point3::new(7.0, 0.0, 15.0)) < 1e-3, "{p:?}");
        assert!((p.z - 15.0).abs() <= 1e-8, "{p:?}");
    }

    /// The pin's `a_point_on_both_a_ball_and_a_plane`: the ball about (7, 0, 3) meets the
    /// ground; the one about (7, 0, 30) does not.
    #[test]
    fn one_search_finds_a_point_on_a_ball_and_the_ground() {
        let ball = |z: f64| {
            let centre = Point3::new(7.0, 0.0, z);
            move |p: Point3| Some(centre + (p - centre) * (5.0 / p.distance(centre)))
        };
        let p = GROUND
            .step_together(Point3::ORIGIN + Vec3::new(12.0, 1.0, 0.0), ball(3.0))
            .expect("they meet");
        assert!(p.z.abs() <= 1e-7, "{p:?}");
        let r = p.distance(Point3::new(7.0, 0.0, 3.0));
        assert!((r - 5.0).abs() <= 1e-7, "{r}");
        assert!(GROUND.step_together(Point3::ORIGIN, ball(30.0)).is_none());
    }
}
