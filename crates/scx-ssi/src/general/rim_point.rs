// Written for solidcorex. Apache-2.0.
//! Whether a curve of the intersection starts at a point where a patch's side meets the
//! other patch, or the two only touch there (row PF693): the pin's `classify_boundary_point`
//! with its gap walk.
//!
//! Where the normals differ the curve's direction is `n_a x n_b`, and the point is a touch
//! when a small step leaves a patch both ways, or when a side tangent to the other surface
//! opens away from it both ways: the gap between the side and the other surface, read at
//! steps of 1, 5, 25 and so on, grows faster than its length while the other surface is past
//! its own end or behind the side.
//!
//! Where the normals are parallel and no direction leads into both patches, they only touch,
//! whatever their curvatures: two pieces of one smooth wall that meet in a corner. The pin
//! intersects whole surfaces and does not meet such a pair.
//!
//! Otherwise the relative second form decides (the pin compares the two
//! Dupin indicatrices, which is the same question): definite is a touch, of rank one is a
//! curve along its null direction, anything else is a start.
//!
//! A side that is the seam of a closed patch is walked the same way, and the walk also asks
//! whether the seam *passes* the other surface there (row PF90, the pin's `beside_seam`): the
//! point's two surface points are apart (by more than rounding), and the gap grows from that
//! offset in its own direction. Where it passes both ways and the point is not a touch, the
//! point is the seam's closest approach to the other surface, which it passes without meeting
//! it: no point of the intersection, so neither a touch nor a start ([`Class::Beside`]). The
//! curve it runs beside is marched from its own starts or found by the search.
//!
//! So is a point where the patches do not meet and a side runs along the crossing, which lies
//! past it, off its patch ([`runs_past`], row PF7890).

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::{EFF_ZERO, EFF_ZERO_RAD, EFF_ZERO_SQRT};
use scx_num::matrix::Matrix;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::closure::{Tol, closes};
use scx_surface::Surface;

use super::loops;
use super::rims::{Cut, RimPoint, normal};

/// The most samples the gap walk takes on one side (the pin's `MAX_GAP_SAMPLES`).
const MAX_GAP_SAMPLES: usize = 2000;

/// How far from square a side's tangent and the other surface's normal may be, in radians:
/// the pin's `deg2rad(2.0)`, which its test reads as degrees.
const SQUARE: f64 = (2.0 * core::f64::consts::PI / 180.0) * core::f64::consts::PI / 180.0;

/// A surface at the point: its parameters, partials and normal.
#[derive(Clone, Copy)]
struct Here<'s> {
    s: &'s Surface,
    e: &'s Extent2d,
    uv: Point2,
    point: Point3,
    du: Vec3,
    dv: Vec3,
    n: Vec3,
}

impl<'s> Here<'s> {
    fn at(s: &'s Surface, e: &'s Extent2d, uv: Point2) -> Option<Self> {
        let j = s.jet::<1>(uv, [Approach::Above; 2]);
        Some(Self {
            s,
            e,
            uv,
            point: s.point(uv),
            du: j.get(1, 0)?,
            dv: j.get(0, 1)?,
            n: normal(s, uv)?,
        })
    }

    /// The parameters' change along `d`, a direction in the tangent plane.
    fn drop(&self, d: Vec3) -> Option<Vec2> {
        let (e, f, g) = (
            self.du.dot(self.du),
            self.du.dot(self.dv),
            self.dv.dot(self.dv),
        );
        let det = e * g - f * f;
        let (x, y) = (d.dot(self.du), d.dot(self.dv));
        (det > 0.0).then(|| Vec2::new((g * x - f * y) / det, (e * y - f * x) / det))
    }

    /// The sides the point is on: the unit direction square to each into the patch, in the
    /// tangent plane, and the unit tangent along it.
    fn walls(&self) -> Option<Vec<(Vec3, Vec3)>> {
        let mut out = Vec::new();
        for (at, ivl, inward, along) in [
            (self.uv.x, self.e.x_interval(), self.du, self.dv),
            (self.uv.y, self.e.y_interval(), self.dv, self.du),
        ] {
            let along = along.normalized()?.as_vec();
            let square = (inward - along * inward.dot(along)).normalized()?.as_vec();
            if (at - ivl.min()).abs() <= EFF_ZERO {
                out.push((square, along));
            }
            if (at - ivl.max()).abs() <= EFF_ZERO {
                out.push((-square, along));
            }
        }
        Some(out)
    }

    /// The sides the point is on that are tangent to the other surface, u's first: the
    /// direction into the patch, the side's tangent, and whether the side is a seam.
    fn tangent_sides(&self, other: Vec3, tol: f64) -> Vec<(Vec3, Vec3, bool)> {
        let mut out = Vec::new();
        for (axis, at, ivl, inward, along) in [
            (
                ParamAxis::U,
                self.uv.x,
                self.e.x_interval(),
                self.du,
                self.dv,
            ),
            (
                ParamAxis::V,
                self.uv.y,
                self.e.y_interval(),
                self.dv,
                self.du,
            ),
        ] {
            let inward = if (at - ivl.min()).abs() <= EFF_ZERO {
                inward
            } else if (at - ivl.max()).abs() <= EFF_ZERO {
                -inward
            } else {
                continue;
            };
            let square = other
                .angle_between(along)
                .is_ok_and(|a| (a - core::f64::consts::FRAC_PI_2).abs() < SQUARE);
            if !square {
                continue;
            }
            let seam = match self.s {
                Surface::Nurbs(n) => closes(n, axis, Tol::Within(tol)),
                _ => false,
            };
            out.push((inward, along, seam));
        }
        out
    }
}

/// What a point where a patch's side meets the other patch is (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Class {
    /// The patches only touch there.
    Touch,
    /// A curve of the intersection starts there.
    Start,
    /// A seam's closest approach to the other surface, which it passes without meeting it, or a
    /// place on a side the crossing runs along, off the patch.
    Beside,
}

/// What the two patches do at `p` (module docs). `s` and `e` are in the order of `p.uv`, `tol`
/// the tolerance.
pub(super) fn classify(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    p: &RimPoint,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Class, Cut> {
    let [ua, ub] = p.uv;
    let a = Here::at(s[0], e[0], ua).ok_or(Cut::Undecided)?;
    let b = Here::at(s[1], e[1], ub).ok_or(Cut::Undecided)?;
    let across = a.n.cross(b.n);
    let (dir, crosses) = if across.length() > EFF_ZERO_RAD {
        (across * (1.0 / across.length()), true)
    } else if apart(&a, &b).ok_or(Cut::Undecided)? {
        return Ok(Class::Touch);
    } else {
        match contact(&a, &b)? {
            Shape::Point => return Ok(Class::Touch),
            Shape::Along(d) => (d, false),
            Shape::Other => return Ok(Class::Start),
        }
    };
    let (da, db) = (
        a.drop(dir).ok_or(Cut::Undecided)?,
        b.drop(dir).ok_or(Cut::Undecided)?,
    );
    let inside = |step: f64| {
        a.e.contains_point(a.uv + da * step, 10.0 * EFF_ZERO)
            && b.e.contains_point(b.uv + db * step, 10.0 * EFF_ZERO)
    };
    let ways = [1.0, -1.0].map(|w| (w, inside(w * EFF_ZERO_SQRT)));
    if ways.iter().all(|(_, inside)| !inside) {
        return Ok(Class::Touch);
    }
    if !crosses {
        return Ok(Class::Start);
    }
    // A side that goes through the other surface at the point, at any angle past the rounding,
    // is on a curve of the intersection there: the normals differ, so the curve runs along
    // `dir`, and a way along it leads into both patches. The walk below reads a side within
    // the pin's limit of tangent by how the gap opens, and takes a crossing under that angle for
    // a touch (row PF7324: two patches crossing along a millimetre at 1e-4).
    // Not where the point is also on a side, of either patch, that runs along the curve: whether the
    // curve stays on that patch is told by how the two bend apart, which the walk reads.
    if goes_through(&a, &b, p)
        && [&a, &b].iter().all(|h| {
            h.walls()
                .is_some_and(|w| w.iter().all(|&(_, along)| runs_across(along, dir)))
        })
    {
        return Ok(Class::Start);
    }
    if !p.meets && runs_past([&a, &b], across).ok_or(Cut::Undecided)? {
        return Ok(Class::Beside);
    }
    let mut beside = false;
    for (on, d, other, od) in [(&a, da, &b, db), (&b, db, &a, da)] {
        let Some(&(inward, along, seam)) = on.tangent_sides(other.n, tol).first() else {
            continue;
        };
        let walk = Walk {
            on,
            d,
            other,
            od,
            inward,
            along,
            seam,
            tol,
        };
        let stride = 100.0 * (tol / along.length() / 2.0);
        // A way that leaves a patch at once opens, and does not pass.
        let (mut opens, mut passes) = (true, true);
        for (way, inside) in ways {
            let side = if inside {
                walk.side(way * stride, budget, stop)?
            } else {
                Side {
                    opens: true,
                    passes: false,
                }
            };
            opens &= side.opens;
            passes &= side.passes;
        }
        beside |= passes;
        if opens {
            return Ok(Class::Touch);
        }
    }
    Ok(if beside { Class::Beside } else { Class::Start })
}

/// Whether two surfaces whose unit normals' cross product is `across` cut across a side with the
/// tangent `along`: they do not run along it within the pin's limit ([`SQUARE`]). The product must
/// outweigh its own rounding for that, and no more: the direction of a crossing far under
/// `EFF_ZERO_RAD`, where the normals are taken for parallel, is still read.
pub(super) fn runs_across(along: Vec3, across: Vec3) -> bool {
    along.cross(across).length() > along.length() * (SQUARE * across.length() + gamma(64))
}

/// Whether the point is on a side of either patch that the crossing, along `across`, runs along
/// ([`runs_across`]) and past: by the tangent planes there the two surfaces cross on the side's
/// outer hand, for going in from it the one parts further from the other. No curve enters the patch
/// at the point; one that bends back into it goes through the side at a point of its own (row
/// PF7890: a plane `5e-8` off the foot of a wall that leans away from it, crossing the wall's
/// surface `2e-6` below that foot).
fn runs_past(pair: [&Here; 2], across: Vec3) -> Option<bool> {
    let [a, b] = pair;
    for (on, other) in [(a, b), (b, a)] {
        let height = (on.point - other.point).dot(other.n);
        let past = |&(inward, along): &(Vec3, Vec3)| {
            !runs_across(along, across) && height * inward.dot(other.n) > 0.0
        };
        if on.walls()?.iter().any(past) {
            return Some(true);
        }
    }
    Some(false)
}

/// Whether the side `p` is on meets the other surface at `p`, to the rounding of their
/// distance, and goes through it there: its tangent off the other surface's plane by more than
/// the angle at which the normals are read as parallel (`EFF_ZERO_RAD`).
fn goes_through(a: &Here, b: &Here, p: &RimPoint) -> bool {
    let (own, side) = p.on;
    let (on, other) = if own == 0 { (a, b) } else { (b, a) };
    let along = match side {
        loops::Side::ULow | loops::Side::UHigh => on.dv,
        loops::Side::VLow | loops::Side::VHigh => on.du,
    };
    p.meets && along.dot(other.n).abs() > EFF_ZERO_RAD * along.length()
}

/// What the gap walk found one way from the point.
#[derive(Clone, Copy)]
struct Side {
    /// No curve leaves that way.
    opens: bool,
    /// A seam passes the other surface that way without meeting it (module docs).
    passes: bool,
}

/// Whether no direction of the tangent plane the two share leads into both patches, or along a
/// side of either into the other. A common part of the two would have such a direction at the
/// point.
fn apart(a: &Here, b: &Here) -> Option<bool> {
    let mut sides = a.walls()?;
    sides.extend(b.walls()?);
    // If any direction does, so does one along a side. Directions within the pin's zero angle
    // (`EFF_ZERO_RAD`, at which the normals were read as parallel) are one: a side within it of
    // the other patch's is shared.
    let met = sides.iter().any(|&(_, along)| {
        [along, -along].iter().any(|d| {
            sides
                .iter()
                .all(|(inward, _)| d.dot(*inward) >= -EFF_ZERO_RAD)
        })
    });
    Some(!sides.is_empty() && !met)
}

/// How two surfaces with one tangent plane stand to each other at the point.
enum Shape {
    /// They part every way.
    Point,
    /// They stay together along this direction, to second order.
    Along(Vec3),
    /// They cross there, or agree to second order.
    Other,
}

/// The relative second form's shape, its eigenvalues read as zero up to `EFF_ZERO_SQRT` times
/// one more than the larger curvature.
fn contact(a: &Here, b: &Here) -> Result<Shape, Cut> {
    let x = a.du.normalized().ok_or(Cut::Undecided)?.as_vec();
    let y = a.n.cross(x);
    let sign = if a.n.dot(b.n) < 0.0 { -1.0 } else { 1.0 };
    let mut size = 0.0_f64;
    let mut form = |d: Vec3| {
        let [ka, kb] = [a, b].map(|h| {
            h.s.normal_curvature(h.uv, [Approach::Above; 2], d)
                .map(|k| k.along)
                .filter(|k| k.is_finite())
        });
        let (ka, kb) = (ka.ok_or(Cut::Undecided)?, kb.ok_or(Cut::Undecided)?);
        size = size.max(ka.abs()).max(kb.abs());
        Ok::<f64, Cut>(ka - sign * kb)
    };
    let (xx, yy) = (form(x)?, form(y)?);
    let xy = form(x + y)? - 0.5 * (xx + yy);
    let (mean, r) = (0.5 * (xx + yy), fmath::hypot(0.5 * (xx - yy), xy));
    let zero = EFF_ZERO_SQRT * (1.0 + size);
    let [high, low] = [mean + r, mean - r];
    Ok(match (high.abs() <= zero, low.abs() <= zero) {
        (false, false) if (high > 0.0) == (low > 0.0) => Shape::Point,
        (true, true) | (false, false) => Shape::Other,
        (high_is_zero, _) => {
            // The direction of the larger eigenvalue, then the one square to it.
            let angle = 0.5 * fmath::atan2(2.0 * xy, xx - yy);
            let (c, s) = (fmath::cos(angle), fmath::sin(angle));
            Shape::Along(if high_is_zero {
                x * c + y * s
            } else {
                y * c - x * s
            })
        }
    })
}

/// The gap between a patch's side and the other surface, walked from the point.
struct Walk<'w> {
    on: &'w Here<'w>,
    /// The curve's direction in `on`'s parameters, and in `other`'s.
    d: Vec2,
    other: &'w Here<'w>,
    od: Vec2,
    /// Into the patch from the side, and along the side.
    inward: Vec3,
    along: Vec3,
    /// The side is a seam.
    seam: bool,
    tol: f64,
}

impl Walk<'_> {
    /// The gap one way from the point, by the sign of `delta`: whether it opens, so that no
    /// curve leaves that way, and whether a seam passes the other surface there.
    fn side(&self, mut delta: f64, budget: &mut Budget, stop: &Stop) -> Result<Side, Cut> {
        let neither = Side {
            opens: false,
            passes: false,
        };
        let own = self.other.point - self.on.point;
        let zero_gap = EFF_ZERO * (1.0 + self.on.point.to_vec().max_dimension());
        let (mut zero, mut grows, mut faster) = (true, true, true);
        let mut last = Vec3::ZERO;
        let mut reached = 0.0;
        for i in 1..=MAX_GAP_SAMPLES {
            let Some((c, foot)) = self.sample(delta, budget, stop)? else {
                return Ok(Side {
                    opens: i < 3
                        || (grows
                            && faster
                            && self.inward.dot(last) > 0.0
                            && reached < 10.0 * self.tol),
                    passes: false,
                });
            };
            reached = (c - self.on.point).length();
            let gap = (foot.point - c) - own;
            let g = gap.length();
            if i >= 2 {
                zero = zero && g <= zero_gap;
                if !zero {
                    // The gaps before: the last sample's, and the point's own, which is zero.
                    let before = last.length();
                    grows = grows && gap.dot(last) > 0.0;
                    faster = faster && g != 0.0 && g >= before + 1.0001 * before;
                }
                if !(grows && faster) {
                    return Ok(neither);
                }
                if !zero {
                    // The point's two surface points are apart, and the gap grows from that
                    // offset in its own direction: the seam passes the other surface.
                    let passes = self.seam && own.length() > zero_gap && own.dot(gap) > 0.0;
                    return Ok(Side {
                        opens: self.is_open(c, &foot),
                        passes,
                    });
                }
            }
            last = gap;
            delta *= 5.0;
        }
        Err(Cut::Undecided)
    }

    /// The point of the patch at `delta` along the curve's direction, and the other surface at
    /// the nearest point of its patch to it; `None` past either patch's end.
    fn sample(
        &self,
        delta: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, Here<'_>)>, Cut> {
        let uv = self.on.uv + self.d * delta;
        let ov = self.other.uv + self.od * delta;
        if !self.on.e.contains_point(uv, 10.0 * EFF_ZERO)
            || !self.other.e.contains_point(ov, 10.0 * EFF_ZERO)
        {
            return Ok(None);
        }
        let c = self.on.s.point(uv);
        let foot = self
            .other
            .s
            .invert(c, Some(ov), Some(self.other.e), budget, stop)?
            .into_foot();
        Ok(Here::at(self.other.s, self.other.e, foot.at).map(|h| (c, h)))
    }

    /// Whether the planes of the side at `c` (across it, through `along` and `inward`) and of
    /// the other surface at its foot meet past the other patch's end, or behind the side.
    /// Parallel planes do not meet, which is open.
    fn is_open(&self, c: Point3, foot: &Here) -> bool {
        let across = self.inward.cross(self.along);
        let (su, sv, sc) = (foot.du, foot.dv, foot.point - c);
        let rows = vec![
            2.0 * su.dot(su),
            2.0 * su.dot(sv),
            -across.dot(su),
            2.0 * sv.dot(su),
            2.0 * sv.dot(sv),
            -across.dot(sv),
            across.dot(su),
            across.dot(sv),
            0.0,
        ];
        let rhs = [-2.0 * sc.dot(su), -2.0 * sc.dot(sv), -across.dot(sc)];
        let solved = Matrix::from_row_major(3, 3, rows).and_then(|m| m.solve_linear_system(&rhs));
        match solved {
            Ok(x) if !x.near_singular => match x.x.as_slice() {
                &[u, v, _] => {
                    let at = sc + su * u + sv * v;
                    !self
                        .other
                        .e
                        .contains_point(foot.uv + Vec2::new(u, v), EFF_ZERO)
                        || at.dot(self.inward) < -EFF_ZERO
                }
                _ => true,
            },
            _ => true,
        }
    }
}
