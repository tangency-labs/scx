// Written for solidcorex. Apache-2.0.
//! The side of a net with its rounded poles made points (row `PF7505`).
//!
//! A ball's pole row is one control point, but its stored products `w P` round apart, so the stored
//! surface may face the other way beside it and its side there is owed ([`Owed::RoundedPole`](
//! scx_num::cert::Owed::RoundedPole)). That debt stands: nothing here is a claim of the stored surface.
//! Where the stored numbers of each such row are one point's products rounded
//! ([`NurbsSurface::rows_rounding`](scx_nurbs_surface::NurbsSurface::rows_rounding)), the surface less
//! those errors, every row at once, is another surface: it has the points themselves, lies within
//! the errors' bound of the stored one, and is proved here to take one side over the whole extent. A
//! caller that replaces the net may take that repaired surface for it, and says so.
//!
//! One surface is signed on every piece. Its point and partials are enclosed as the stored
//! surface's less the errors', so `w Q` is never rounded again. A row's error reaches every span its basis
//! functions do, so each piece asks the errors' own jet; where that is zero the two surfaces are one
//! there and the stored normal is read. Nothing is left out: a piece not signed, the sphere's
//! own centre and a sliver span included, declines.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Forward, Poles, boxed, normal_sign, split};
use crate::error::SurfaceError;
use crate::normal_angle::{ANGLE_SPLITS, cuts};
use crate::surface::Surface;

/// A net with its rounded poles made points, and the side it takes ([`crate::repaired_side`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RepairedSide {
    /// Whether the repaired net's normals oppose the sphere's, over the whole extent.
    pub opposed: bool,
    /// How far at most the repaired surface is from the stored one, at any point of the extent.
    pub by: Length,
    /// The extent's ends that are drawn to a point.
    pub poles: Vec<RepairedPole>,
}

/// An end of an extent a net is drawn to a point at ([`RepairedSide::poles`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct RepairedPole {
    /// The direction the end runs along.
    pub along: ParamAxis,
    /// The other parameter's value on it.
    pub at: f64,
    /// The point: the one whose rounded products the row stores where it was `made`, else the net's own.
    pub point: Point3,
    /// Whether the net was a point there by rounding alone, and was made this point.
    pub made: bool,
}

/// The poles of a net over an extent, those by rounding alone made points.
struct Made {
    poles: Poles,
    ends: Vec<RepairedPole>,
    /// The errors taken off ([`scx_nurbs_surface::RowsRounding::net`]).
    errors: Surface,
    by: f64,
}

/// `None` where no end is a point by rounding alone, one of those is not one point's products
/// rounded, or two ends of different directions are drawn to points; and where `over` leaves the
/// net's knots. The errors' bound is a mean of their quotients by positive weights, which holds
/// between the knots alone: run on past them the basis is no longer positive.
fn made(given: &Surface, n: &NurbsSurface<3>, over: &Extent2d) -> Option<Made> {
    if n.domain().union(*over) != n.domain() {
        return None;
    }
    let mut poles = Poles::of(given, over);
    let along = poles.0.first()?.along;
    if poles.0.iter().any(|l| l.along != along) {
        return None;
    }
    let ats: Vec<f64> = poles.0.iter().filter(|l| !l.exact).map(|l| l.at).collect();
    if ats.is_empty() {
        return None;
    }
    let r = n.rows_rounding(along, &ats)?;
    let mut points = r.points.iter();
    let mid = over.mid();
    let ends = poles
        .0
        .iter()
        .map(|l| {
            let point = if l.exact {
                given.point(match along {
                    ParamAxis::U => Point2::new(mid.x, l.at),
                    ParamAxis::V => Point2::new(l.at, mid.y),
                })
            } else {
                let &[x, y, z] = points.next()?;
                Point3::new(x, y, z)
            };
            Some(RepairedPole {
                along,
                at: l.at,
                point,
                made: !l.exact,
            })
        })
        .collect::<Option<Vec<_>>>()?;
    for l in &mut poles.0 {
        l.exact = true;
    }
    Some(Made {
        poles,
        ends,
        errors: Surface::from(r.net),
        by: r.by,
    })
}

/// [`crate::repaired_side`], against `forward`, which the sphere's sense turns where `turned`.
pub(in crate::recognize) fn side(
    given: &Surface,
    over: &Extent2d,
    (forward, turned): (Forward, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RepairedSide>, SurfaceError> {
    let Surface::Nurbs(n) = given else {
        return Ok(None);
    };
    let Some(m) = made(given, n, over) else {
        return Ok(None);
    };
    let (lo, hi) = (over.min(), over.max());
    let mut stack = Vec::new();
    for x in cuts(lo.x, hi.x, Some(n.knots(ParamAxis::U))) {
        for y in cuts(lo.y, hi.y, Some(n.knots(ParamAxis::V))) {
            stack.extend(Extent2d::from_bounds(x[0], y[0], x[1], y[1]).map(|r| (r, [0, 0], None)));
        }
    }
    let mut side = None;
    // perf: a second sign proof of the net, for a sphere the first left a rounded pole of
    while let Some((r, splits, len)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        match sign(given, &m, &r, forward) {
            Some(neg) if side.is_none_or(|s| s == neg) => side = Some(neg),
            Some(_) => return Ok(None),
            None if splits.iter().all(|&k| k >= ANGLE_SPLITS) => return Ok(None),
            None => stack.extend(split(r, splits, len)),
        }
    }
    Ok(side.map(|neg| RepairedSide {
        opposed: neg != turned,
        by: Length::from_mm(m.by),
        poles: m.ends,
    }))
}

/// The sign of the repaired surface's normal over `r` against the field, `None` where not proved.
fn sign(given: &Surface, m: &Made, r: &Extent2d, forward: Forward) -> Option<bool> {
    let off = m.errors.swept_jet_over(*r)?;
    let f = forward.over(boxed(given.box_over(*r)?) - off.p);
    let zero = |v: Vec3<Ivl>| [v.x, v.y, v.z].iter().all(|x| x.lo == 0.0 && x.hi == 0.0);
    let n = if zero(off.su) && zero(off.sv) {
        given.normal_direction_over(*r)
    } else {
        given
            .swept_jet_over(*r)
            .map(|j| (j.su - off.su).cross(j.sv - off.sv))
    };
    let jet = |e: Extent2d| {
        let (j, off) = (given.swept_jet_over(e)?, m.errors.swept_jet_over(e)?);
        Some([j.su - off.su, j.sv - off.sv, j.suv - off.suv])
    };
    normal_sign(jet, r, f, n, &m.poles)
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// t2's control (1260X): the bound on what the repair moves holds between the knots alone. The
    /// row `v = 0` is `(0.1, 0, 1)` at weights 2.5 and 1, its first product off by `e`. Run on to
    /// `u = -0.5` the errors' net is `1.5 e / (1.5 * 2.5 - 0.5)` there, past `e / 2.5`: no repair is given.
    #[test]
    fn no_repair_is_given_past_the_nets_knots() {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = [
            [[0.25, 0.0, 2.5, 2.5], [0.0, 2.5, 2.5, 2.5]],
            [[0.1, 0.0, 1.0, 1.0], [1.0, 1.0, 1.0, 1.0]],
        ];
        let at = rows.as_flattened().iter();
        let n = NurbsSurface::from_homogeneous(
            k(),
            k(),
            Net::new(2, 2, at.clone().map(|h| [h[0], h[1], h[2]]).collect()).unwrap(),
            Net::new(2, 2, at.map(|h| h[3]).collect()).unwrap(),
        )
        .unwrap();
        let s = Surface::from(n.clone());
        let over = |u: f64, v: f64| Extent2d::from_bounds(u, 0.0, 1.0, v).unwrap();
        let m = made(&s, &n, &over(0.0, 1.0)).unwrap();
        let e = f64::EPSILON / 16.0;
        assert!(
            m.by >= e / 2.5 && m.by <= e / 2.5 * (1.0 + 1e-14),
            "{}",
            m.by
        );
        let [end] = m.ends.as_slice() else {
            panic!("{:?}", m.ends)
        };
        assert!(end.made && end.at == 0.0);
        assert_eq!(end.point, Point3::new(0.1, 0.0, 1.0));
        let on = m.errors.point(Point2::new(-0.5, 0.0)).x.abs();
        assert!(on > m.by, "{on} within {}", m.by);
        for past in [over(-0.5, 1.0), over(-1e-12, 1.0), over(0.0, 1.5)] {
            assert!(made(&s, &n, &past).is_none(), "{past:?}");
        }
    }
}
