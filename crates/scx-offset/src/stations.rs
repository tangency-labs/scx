// Written for solidcorex. Apache-2.0.
//! A crease's meet solved station by station on the exact offsets of its two faces (rows
//! `PF1465`, `PF1511`).
//!
//! Where two faces meet at a crease that turns tangent at an end, their offsets touch there
//! and cross at a vanishing angle near it, so a meet of their certified nets moves by the
//! nets' gap over that angle: far past the tolerance. The meet is solved instead on the exact
//! offsets the nets stand in for, in the plane across the source crease at each station
//! ([`station`]), and a cubic is interpolated through the stations ([`station_meet`]). Between
//! stations the cubic is sampled, not proved: it is recorded `Owed::CreaseStations`.
//!
//! The route is chosen up front from the geometry: thicken asks it for a crease between two
//! spline faces whose up sides agree at both ends ([`crate::thicken`]); the extended join
//! ([`crate::join`]) for a crease between two moved spline faces whose moves agree at one end
//! or both ([`creases`]). Beyond the pin, which marches the nets' (or the extended offsets')
//! intersection by its surface intersector; ruled 12-06 ("PF1465 ROUTE, follow-up" and
//! "PF1511 16806 SHELL: TANGENT-ENDED CREASE ROUTE"), since the exact offsets are the truth the
//! nets approximate.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{OffsetDefect, OffsetError};

/// The far end of a station meet ([`station_meet`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Far {
    /// The meet ends at this point, exact (the faces' ups or moves agree there too).
    At(Point3),
    /// The meet crosses the faces transversely there: its far end is not known here (the
    /// replacement meets it with the faces round the vertex), so the stations run on past
    /// the source crease's end by this length, along its end tangent, over which both
    /// offsets are extended.
    Past(f64),
}

/// A crease's meet solved at stations: the cubic, over the source crease's parameters (run on
/// past its end where [`Far::Past`]), and its record.
pub(crate) struct Stations {
    pub(crate) curve: Curve,
    pub(crate) record: Arc<Recorded>,
}

/// One station of a tangent-ended crease's meet: the point on both offsets `[sa, sb]` in the
/// plane through `at` across `along`, by Newton's method on the four parameters from `near`
/// (the last station's). Newton runs while its step shrinks (to rounding, which the bend's
/// small angle magnifies); the station is its last point, taken where both offsets lie within
/// `within` of it. `None` where it does not settle there.
fn station(
    [sa, sb]: [&Surface; 2],
    at: Point3,
    along: Vec3,
    near: [f64; 4],
    within: f64,
) -> Option<([f64; 4], Point3)> {
    use scx_num::vector2d::Point2;
    let side = [Approach::Above; 2];
    let mut x = near;
    let mut last = f64::INFINITY;
    // each pass shrinks the step or ends the solve; a double has no more bits to settle
    for _ in 0..f64::MANTISSA_DIGITS {
        let ja = sa.jet::<1>(Point2::new(x[0], x[1]), side);
        let jb = sb.jet::<1>(Point2::new(x[2], x[3]), side);
        let (pa, pb) = (ja.point(), jb.point());
        let (au, av) = (ja.get(1, 0)?, ja.get(0, 1)?);
        let (bu, bv) = (jb.get(1, 0)?, jb.get(0, 1)?);
        let gap = pa - pb;
        let off = (Point3::new(pa.x, pa.y, pa.z) - at).dot(along);
        let m = [
            [au.x, av.x, -bu.x, -bv.x],
            [au.y, av.y, -bu.y, -bv.y],
            [au.z, av.z, -bu.z, -bv.z],
            [au.dot(along), av.dot(along), 0.0, 0.0],
        ];
        let Ok(inv) = scx_num::small_matrix::inverse_4x4(&m) else {
            return None;
        };
        let r = [gap.x, gap.y, gap.z, off];
        let dx = inv.map(|row| row.iter().zip(r).map(|(m, ri)| m * ri).sum::<f64>());
        let step = dx.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
        if step >= last {
            return (gap.length() <= within && off.abs() <= within)
                .then(|| (x, Point3::new(pa.x, pa.y, pa.z)));
        }
        last = step;
        for (xi, d) in x.iter_mut().zip(dx) {
            *xi -= d;
        }
    }
    None
}

/// Where the exact offsets `[sa, sb]` of two faces meet along their crease `(curve, interval)`
/// from the end at its start, `from` (exact: the faces' ups or moves agree there), to `to`:
/// the meet solved at stations along the source crease, each in the plane across it
/// ([`station`]), and a cubic interpolated through them. Past the source crease's end
/// ([`Far::Past`]) the stations run along its end tangent. The stations double until the
/// meet solved at each span's middle lies within the approximation tolerance of the cubic (a
/// refinement by that stated bound, not a retry; it stops, refused, where a doubling no
/// longer lowers the deviation). The cubic is sampled between stations: recorded
/// `Owed::CreaseStations` with its largest deviation plus `bound`.
///
/// `bound` is the gap of the certified nets that carry the faces: the exact offsets cross at
/// a vanishing angle towards a tangent end, so a meet of the nets moves by their gap over that
/// angle, while a point of the exact meet is within `bound` of each net. So the cubic is
/// within its deviation plus `bound` of the faces that carry it.
///
/// `None` (the crease refused) where a station does not settle or the fit is refused.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a station.
/// [`OffsetDefect::NotFinite`] where the cubic deviates by no finite distance (PF1549).
#[allow(clippy::too_many_arguments)]
pub(crate) fn station_meet(
    [sa, sb]: [&Surface; 2],
    bound: f64,
    (curve, interval): (&Curve, Extent1d),
    (from, back): (Point3, f64),
    to: Far,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stations>, OffsetError> {
    let within = res.approx().mm();
    let foot = |s: &Surface, p: Point3, budget: &mut Budget| {
        s.invert(p, None, None, budget, stop)
            .ok()
            .map(|i| i.foot().at)
    };
    let (Some(fa), Some(fb)) = (foot(sa, from, budget), foot(sb, from, budget)) else {
        return Ok(None);
    };
    // The source crease run on past its ends along its end tangents.
    let (lo, hi) = (interval.min(), interval.max());
    let (Some(&lo_d), Some(&hi_d)) = (
        curve.jet::<1>(lo, Approach::Above).d.first(),
        curve.jet::<1>(hi, Approach::Below).d.first(),
    ) else {
        return Ok(None);
    };
    let (lo_speed, hi_speed) = (lo_d.length(), hi_d.length());
    if !(lo_speed > 0.0 && hi_speed > 0.0) {
        return Ok(None);
    }
    let (last_t, to_point) = match to {
        Far::At(p) => (hi, Some(p)),
        Far::Past(len) => (hi + len / hi_speed, None),
    };
    let first_t = lo - back / lo_speed;
    let path = |t: f64| -> Option<(Point3, Vec3)> {
        if t > hi {
            return Some((curve.point(hi) + hi_d * (t - hi), hi_d));
        }
        if t < lo {
            return Some((curve.point(lo) + lo_d * (t - lo), lo_d));
        }
        let jet = curve.jet::<1>(t, Approach::Above);
        Some((curve.point(t), *jet.d.first()?))
    };
    let start = [fa.x, fa.y, fb.x, fb.y];
    let lift0 = from - curve.point(lo);
    let mut n: usize = 2;
    let mut last = f64::INFINITY;
    loop {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        // the stations at `2 n` steps each way from the start: even ones are the fit's, odd
        // ones check its spans
        let steps = 2 * n;
        let ahead: Vec<f64> = (1..=steps)
            .map(|k| lo + (last_t - lo) * (k as f64) / (steps as f64))
            .collect();
        let behind: Vec<f64> = if back > 0.0 {
            (1..=steps)
                .map(|k| lo + (first_t - lo) * (k as f64) / (steps as f64))
                .collect()
        } else {
            Vec::new()
        };
        let mut sides: [Vec<(f64, Point3)>; 2] = [Vec::new(), Vec::new()];
        for (slot, (ts, end)) in sides.iter_mut().zip([(&behind, None), (&ahead, to_point)]) {
            let mut side = Vec::with_capacity(ts.len());
            let mut near = start;
            // the last station's offset from the source crease, carried to the next as its
            // guess
            let mut lift = lift0;
            for (k, &t) in ts.iter().enumerate() {
                budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
                if k + 1 == ts.len()
                    && let Some(p) = end
                {
                    side.push((t, p));
                    continue;
                }
                let Some((at, along)) = path(t) else {
                    return Ok(None);
                };
                let Some(dir) = along.normalized() else {
                    return Ok(None);
                };
                // Newton starts from the guess's feet on both offsets (warm from the last
                // station's): from the last station alone it would start, next to a tangent
                // end, where the offsets touch and the solve is singular
                let guess = at + lift;
                let warm = |s: &Surface, uv: [f64; 2], budget: &mut Budget| {
                    let near = scx_num::vector2d::Point2::new(uv[0], uv[1]);
                    s.invert(guess, Some(near), None, budget, stop)
                        .ok()
                        .map(|i| i.foot().at)
                };
                let (Some(ga), Some(gb)) = (
                    warm(sa, [near[0], near[1]], budget),
                    warm(sb, [near[2], near[3]], budget),
                ) else {
                    return Ok(None);
                };
                let guessed = [ga.x, ga.y, gb.x, gb.y];
                let Some((x, p)) = station([sa, sb], at, dir.as_vec(), guessed, within) else {
                    return Ok(None);
                };
                near = x;
                lift = p - at;
                side.push((t, p));
            }
            *slot = side;
        }
        let [behind, ahead] = sides;
        let points: Vec<(f64, Point3)> = behind
            .into_iter()
            .rev()
            .chain(std::iter::once((lo, from)))
            .chain(ahead)
            .collect();
        let fit: Vec<[f64; 3]> = points
            .iter()
            .step_by(2)
            .map(|(_, p)| [p.x, p.y, p.z])
            .collect();
        let ts: Vec<f64> = points.iter().step_by(2).map(|(t, _)| *t).collect();
        let fixed = scx_nurbs::fit::End::Point;
        let Ok(spline) =
            scx_nurbs::fit::interpolate(&fit, &ts, 3.min(fit.len() - 1), &fixed, &fixed)
        else {
            return Ok(None);
        };
        let Ok(c) = spline.into_curve() else {
            return Ok(None);
        };
        let c = Curve::Nurbs(Arc::new(c));
        let dev = points
            .iter()
            .skip(1)
            .step_by(2)
            .map(|(t, p)| (c.point(*t) - *p).length())
            .fold(0.0_f64, f64::max);
        if dev <= within {
            let record = sampled_record(dev + bound, Owed::CreaseStations)?;
            return Ok(Some(Stations { curve: c, record }));
        }
        // a cubic's error falls with the spans; where doubling them no longer brings it down
        // the stations are at their rounding, and the meet is refused
        if dev >= last {
            return Ok(None);
        }
        last = dev;
        n *= 2;
    }
}

/// The creases of `body` the extended join meets by stations (row `PF1511`, [`station_meet`]),
/// decided up front from the geometry: an edge between two faces that both move onto a
/// certified net (their exact offsets in `exact`), not given already (`given`), whose moves
/// (`alongs` times the faces' natural normals) agree at one end or both, to the zone, and part
/// between them (else the edge is smooth, [`crate::smooth::moved_edges`]). Its meet starts at
/// such an end, exactly at the vertex moved there; the other end is the same where the moves
/// agree there too, else the stations run past it by the shorter of the two faces' extension
/// margins (`margins`), and the replacement meets it with the faces round that vertex.
///
/// Each crease's curve runs as the old edge does, with its record: its stations' deviation
/// plus `bound`, the nets' gap, owing `Owed::CreaseStations`.
///
/// # Errors
///
/// [`OffsetError::Unsupported`] ([`crate::OffsetUnsupported::Join`] with
/// [`crate::JoinWhy::Crease`]) where the meet of such a crease does not settle;
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn creases(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    exact: &BTreeMap<FaceId, Surface>,
    margins: &BTreeMap<FaceId, f64>,
    given: &BTreeMap<EdgeId, Curve>,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, Stations>, OffsetError> {
    let res = body.resolution();
    let tol = res.zone().mm();
    let mut out = BTreeMap::new();
    for edge in body.edges() {
        if given.contains_key(&edge.id()) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        if fa == fb {
            continue;
        }
        let (Some(xa), Some(xb), Some(&da), Some(&db)) = (
            exact.get(&fa),
            exact.get(&fb),
            alongs.get(&fa),
            alongs.get(&fb),
        ) else {
            continue;
        };
        let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
            (ua.geom(), ub.geom())
        else {
            continue;
        };
        let (oa, ob) = (ua.face().surface(), ub.face().surface());
        // each face's move at the parameter `t` of the edge, from inside the edge
        let moves = |t: f64, side: Approach| -> Option<(Vec3, Vec3)> {
            let na = oa.normal(pa.point(t), [side; 2])?.as_vec() * da;
            let nb = ob.normal(pb.point(t), [side; 2])?.as_vec() * db;
            Some((na, nb))
        };
        let (lo, hi) = (interval.min(), interval.max());
        let at_lo = moves(lo, Approach::Above);
        let at_hi = moves(hi, Approach::Below);
        let agreed = |m: Option<(Vec3, Vec3)>| m.filter(|&(a, b)| (a - b).length() <= tol);
        let (agree_lo, agree_hi) = (agreed(at_lo), agreed(at_hi));
        // exactly one end where the moves agree: there the offsets touch, and the meet runs
        // on through that point to the faces round the vertex
        if agree_lo.is_some() == agree_hi.is_some() {
            continue;
        }
        let [va, vb] = edge.ends();
        let point = |v| body.vertex(v).map(scx_brep::Vertex::point);
        let (Some(pa0), Some(pb0)) = (point(va), point(vb)) else {
            continue;
        };
        let past = margins
            .get(&fa)
            .copied()
            .unwrap_or(0.0)
            .min(margins.get(&fb).copied().unwrap_or(0.0));
        let meet = (curve, *interval);
        // the meet starts at an end where the moves agree: the start, or the end with the
        // crease run the other way (and its meet turned back)
        let made = match (agree_lo, agree_hi) {
            (Some((a, _)), _) => {
                let from = (pa0 + a, past);
                station_meet(
                    [xa, xb],
                    bound,
                    meet,
                    from,
                    Far::Past(past),
                    res,
                    budget,
                    stop,
                )?
            }
            (None, Some((b, _))) => {
                let back = (&curve.reversed(), interval.negated());
                let from = (pb0 + b, past);
                station_meet(
                    [xa, xb],
                    bound,
                    back,
                    from,
                    Far::Past(past),
                    res,
                    budget,
                    stop,
                )?
                .map(|s| Stations {
                    curve: s.curve.reversed(),
                    record: s.record,
                })
            }
            (None, None) => continue,
        };
        let made = made.ok_or_else(|| {
            OffsetError::Unsupported(crate::error::OffsetUnsupported::Join {
                edge: Some(edge.id()),
                why: crate::error::JoinWhy::Crease,
            })
        })?;
        out.insert(edge.id(), made);
    }
    Ok(out)
}

/// The record of a sampled curve that deviates `dev_mm` from its samples, owed `owed`.
///
/// # Errors
///
/// [`OffsetDefect::NotFinite`] where `dev_mm` is not finite: the sampling failed, which says
/// nothing of whether the faces meet, so it is neither a missing meet nor a zero (exact)
/// claim (PF1549).
pub(crate) fn sampled_record(dev_mm: f64, owed: Owed) -> Result<Arc<Recorded>, OffsetError> {
    let acc = Accuracy::new(Length::from_mm(dev_mm))
        .ok_or(OffsetError::Defect(OffsetDefect::NotFinite { owed }))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line;
    use scx_num::frame::Frame;
    use scx_surface::Plane;

    /// Two planes crossing along the y axis, met from an exact start and run on past the
    /// source crease's end (`Far::Past`): the cubic lies on the y axis out to the end plus the
    /// length asked, and is recorded Sampled owing `Owed::CreaseStations`.
    #[test]
    fn a_crease_met_past_its_transverse_end_runs_on_by_the_length_asked() {
        let ground = Surface::Plane(Plane::new(Frame::WORLD));
        let wall = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
        ));
        let source =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let span = Extent1d::new(0.0, 4.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let met = station_meet(
            [&ground, &wall],
            0.0,
            (&source, span),
            (Point3::ORIGIN, 0.0),
            Far::Past(1.5),
            res,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            met.record.basis,
            Basis::Sampled {
                owed: Owed::CreaseStations
            }
        );
        assert!(met.record.acc.length().mm() <= res.approx().mm());
        for i in 0..=11 {
            let t = 5.5 * f64::from(i) / 11.0;
            let p = met.curve.point(t);
            assert!(
                (p - Point3::new(0.0, t, 0.0)).length() <= 1e-9,
                "{t}: {p:?}"
            );
        }
    }

    #[test]
    fn a_non_finite_deviation_is_a_defect_not_a_missing_meet() {
        for dev in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for owed in [Owed::TracedSpan, Owed::CreaseStations] {
                assert_eq!(
                    sampled_record(dev, owed),
                    Err(OffsetError::Defect(OffsetDefect::NotFinite { owed }))
                );
            }
        }
        let r = sampled_record(0.25, Owed::TracedSpan).unwrap();
        assert!((r.acc.length().mm() - 0.25).abs() < 1e-15);
        assert!(matches!(
            r.basis,
            Basis::Sampled {
                owed: Owed::TracedSpan
            }
        ));
    }
}
