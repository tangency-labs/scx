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

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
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
    let start = interval.min();
    station_meet_from(
        [sa, sb],
        bound,
        (curve, interval),
        (from, start, back),
        to,
        res,
        budget,
        stop,
    )
}

/// [`station_meet`] from `from`, the meet at the parameter `start` of the source crease (its
/// start or a point inside it, row `PF2468`): the stations run from there both ways, back
/// past the crease's start by `back` and on to `to`.
#[allow(clippy::too_many_arguments)]
fn station_meet_from(
    [sa, sb]: [&Surface; 2],
    bound: f64,
    (curve, interval): (&Curve, Extent1d),
    (from, start_t, back): (Point3, f64, f64),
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
    // The source crease's own parameters on both offsets at a point of it (its feet there:
    // an offset stands over its base along the normal, so the foot of a point of the base
    // on the offset has that point's parameters), warm from `near`.
    let feet = |at: Point3, near: [f64; 4], budget: &mut Budget| -> Option<[f64; 4]> {
        let warm = |s: &Surface, uv: [f64; 2], budget: &mut Budget| {
            let near = scx_num::vector2d::Point2::new(uv[0], uv[1]);
            s.invert(at, Some(near), None, budget, stop)
                .ok()
                .map(|i| i.foot().at)
        };
        let ga = warm(sa, [near[0], near[1]], budget)?;
        let gb = warm(sb, [near[2], near[3]], budget)?;
        Some([ga.x, ga.y, gb.x, gb.y])
    };
    let Some(crease0) = feet(curve.point(start_t), start, budget) else {
        return Ok(None);
    };
    let mut n: usize = 2;
    let mut last = f64::INFINITY;
    loop {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        // the stations at `2 n` steps each way from the start: even ones are the fit's, odd
        // ones check its spans
        let steps = 2 * n;
        let ahead: Vec<f64> = (1..=steps)
            .map(|k| start_t + (last_t - start_t) * (k as f64) / (steps as f64))
            .collect();
        let behind: Vec<f64> = if first_t < start_t {
            (1..=steps)
                .map(|k| start_t + (first_t - start_t) * (k as f64) / (steps as f64))
                .collect()
        } else {
            Vec::new()
        };
        let mut sides: [Vec<(f64, Point3)>; 2] = [Vec::new(), Vec::new()];
        for (slot, (ts, end)) in sides.iter_mut().zip([(&behind, None), (&ahead, to_point)]) {
            let mut side = Vec::with_capacity(ts.len());
            let mut near = start;
            // the source crease's feet at the last station: the meet's parameters less these
            // are carried to the next station as its guess
            let mut crease = crease0;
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
                // Newton starts from the source crease's feet here moved as far, in each
                // face's parameters, as the last station lay from the crease's feet there.
                // Not from the last station alone: next to a tangent end the offsets touch
                // and the solve is singular. Not from the last station's lift in space
                // either: where the faces' normals turn along the crease a stale lift lands
                // between two nearby meets (a lens of the offsets), where the solve is
                // singular again (row `PF1951`, the hood corner).
                let Some(here) = feet(at, crease, budget) else {
                    return Ok(None);
                };
                let mut guessed = here;
                for ((g, n), c) in guessed.iter_mut().zip(near).zip(crease) {
                    *g += n - c;
                }
                let Some((x, p)) = station([sa, sb], at, dir.as_vec(), guessed, within) else {
                    return Ok(None);
                };
                near = x;
                crease = here;
                side.push((t, p));
            }
            *slot = side;
        }
        let [behind, ahead] = sides;
        let points: Vec<(f64, Point3)> = behind
            .into_iter()
            .rev()
            .chain(std::iter::once((start_t, from)))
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
/// decided up front from the geometry: an edge between two faces that move onto a certified
/// net (their exact offsets in `exact`), or one onto a net and one onto a closed form (its own
/// exact offset, in `closed`; row `PF770`), not given already (`given`), whose moves (`alongs`
/// times the faces' natural normals) agree at one end or both, to the zone.
/// - At both ends: where the moves agree all along, the edge is carried, not met
///   ([`smooth_image`]); where they part between the ends it is left to the replacement. The
///   carried image runs on past an end whose vertex does not go to its image by the shorter
///   of the two faces' extension margins, where the source edge's end tangent runs on along
///   both faces' continued surfaces (row `PF2722`).
/// - At one end, the touch end: where its vertex goes to its image (`images`,
///   [`crate::smooth::vertex_images`]: every face there moves alike), the meet ends at that
///   image and the replacement's march meets the crease, the touch end a proved one (row
///   `PF1102`). Else the faces round the vertex may cut the meet past the touch point, and the
///   meet runs on through it: it is solved from that end, exactly at the vertex moved there,
///   back through it and past the other end by the shorter of the two faces' extension margins
///   (`margins`), and the replacement meets it with the faces round those vertices.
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
    (exact, closed): (&BTreeMap<FaceId, Surface>, &BTreeMap<FaceId, &Surface>),
    (margins, images): (&BTreeMap<FaceId, f64>, &BTreeMap<VertexId, Point3>),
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
        // at least one face on a net: two closed forms meet in closed form
        if !(exact.contains_key(&fa) || exact.contains_key(&fb)) {
            continue;
        }
        let offset = |f: FaceId| exact.get(&f).or_else(|| closed.get(&f).copied());
        // each face's surface continued as far as its offset is: an exact offset's base (the
        // face's surface grown by its extension margin), a closed form's own surface
        let base_of = |f: FaceId| match exact.get(&f) {
            Some(Surface::Procedural(p)) => match p.definition() {
                scx_surface::Definition::Offset(o) => Some(o.base()),
                _ => None,
            },
            Some(_) => None,
            None => body.face(f).map(scx_brep::Face::surface),
        };
        let (Some(xa), Some(xb), Some(&da), Some(&db)) =
            (offset(fa), offset(fb), alongs.get(&fa), alongs.get(&fb))
        else {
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
        // the moves agree at both ends: where they agree all along the faces are tangent
        // there and their offsets touch along the edge moved, which is not met but carried
        // ([`smooth_image`]), as `crate::smooth::moved_edges` carries a line or circle
        if agree_lo.is_some() && agree_hi.is_some() {
            // An end whose vertex does not go to its image is where the faces round it cut
            // the image, which may be past the source edge's end: a wall's moved edge reaches
            // an open face's plane only beyond its moved end where the wall leans over it
            // (row `PF2722`, a loft's tangent corner ruling under its open top). The image
            // runs on past such an end, as a one-ended crease's meet does ([`Far::Past`]),
            // where the source edge's end tangent runs on along both faces' continued
            // surfaces (a ruling of two walls tangent along it); the replacement meets it
            // with the faces round the vertex.
            let past = margins
                .get(&fa)
                .copied()
                .unwrap_or(0.0)
                .min(margins.get(&fb).copied().unwrap_or(0.0));
            let bases = base_of(fa).zip(base_of(fb));
            let run_moves = |p: Point3, budget: &mut Budget| -> Option<(Vec3, Vec3)> {
                let (ba, bb) = bases?;
                let mv = |s: &Surface, d: f64, budget: &mut Budget| -> Option<Vec3> {
                    let i = s.invert(p, None, None, budget, stop).ok()?;
                    (i.foot().distance <= tol)
                        .then(|| s.normal(i.foot().at, [Approach::Above; 2]))
                        .flatten()
                        .map(|n| n.as_vec() * d)
                };
                Some((mv(ba, da, budget)?, mv(bb, db, budget)?))
            };
            let [va, vb] = edge.ends();
            let run_end = |v: VertexId, t: f64, side: Approach, budget: &mut Budget| -> f64 {
                if past <= 0.0 || bases.is_none() || images.contains_key(&v) {
                    return 0.0;
                }
                let Some(&d) = curve.jet::<1>(t, side).d.first() else {
                    return 0.0;
                };
                let Some(dir) = d.normalized() else {
                    return 0.0;
                };
                let dir = if side == Approach::Above {
                    -dir.as_vec()
                } else {
                    dir.as_vec()
                };
                // decided up front: the run-on lies on both continued faces, which move it
                // alike (to the pin's tangent sector), at its middle and its far end
                let on = [0.5, 1.0].iter().all(|&k| {
                    run_moves(curve.point(t) + dir * (past * k), budget)
                        .is_some_and(|(a, b)| crate::smooth::near_tangent(a, b, tol))
                });
                if on { past } else { 0.0 }
            };
            let back = run_end(va, interval.min(), Approach::Above, budget);
            let ahead = run_end(vb, interval.max(), Approach::Below, budget);
            let run_on = RunOn {
                back,
                ahead,
                moves: &run_moves,
            };
            let breaks = moved_breaks(curve, [(oa, pa), (ob, pb)], *interval);
            let image = smooth_image(
                (curve, *interval),
                &breaks,
                &|t: f64| moves(t, Approach::Above),
                (back > 0.0 || ahead > 0.0).then_some(&run_on),
                [xa, xb],
                bound,
                res,
                budget,
                stop,
            )?;
            match image {
                Smooth::Parts => {}
                Smooth::Image(made) => {
                    out.insert(edge.id(), made);
                }
                Smooth::Refused => {
                    return Err(OffsetError::Unsupported(
                        crate::error::OffsetUnsupported::Join {
                            edge: Some(edge.id()),
                            why: crate::error::JoinWhy::Crease,
                        },
                    ));
                }
            }
            continue;
        }
        let past = || {
            margins
                .get(&fa)
                .copied()
                .unwrap_or(0.0)
                .min(margins.get(&fb).copied().unwrap_or(0.0))
        };
        // the moves agree at neither end: where the crease turns from concave to convex at one
        // point inside it, proved the only one, the faces are tangent there and their offsets
        // touch; the meet is solved from that point both ways, on past both ends (row PF2468)
        if agree_lo.is_none() && agree_hi.is_none() {
            let Some(t0) = interior_touch((curve, *interval), [(oa, pa), (ob, pb)], budget)? else {
                continue;
            };
            let Some((a, _)) = agreed(moves(t0, Approach::Above)) else {
                continue;
            };
            let past = past();
            let made = station_meet_from(
                [xa, xb],
                bound,
                (curve, *interval),
                (curve.point(t0) + a, t0, past),
                Far::Past(past),
                res,
                budget,
                stop,
            )?
            .ok_or_else(|| {
                OffsetError::Unsupported(crate::error::OffsetUnsupported::Join {
                    edge: Some(edge.id()),
                    why: crate::error::JoinWhy::Crease,
                })
            })?;
            out.insert(edge.id(), made);
            continue;
        }
        // exactly one end where the moves agree: there the offsets touch, and the meet runs
        // on through that point to the faces round the vertex
        let [va, vb] = edge.ends();
        // A touch end whose vertex goes to its image ([`crate::smooth::vertex_images`], row
        // `PF6`: every face there moves alike, so every offset passes through the image) is
        // the end of the meet, met there by the replacement's march as a proved touch end (row
        // `PF1102`). The stations are for a touch end the faces round it cut past the touch
        // point (16806: 0.15 past it), where the meet runs on through the node, which the march
        // does not (#21215 edge 10, the tube's round beside the flare's, touches at an image).
        let touch = if agree_lo.is_some() { va } else { vb };
        if images.contains_key(&touch) {
            continue;
        }
        let point = |v| body.vertex(v).map(scx_brep::Vertex::point);
        let (Some(pa0), Some(pb0)) = (point(va), point(vb)) else {
            continue;
        };
        let past = past();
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

/// The one point inside the crease `(curve, interval)` between the faces on `[(surface,
/// pcurve); 2]` where they are tangent (row PF2468): where the crease is concave at one end
/// and convex at the other, its parameter, found up front from the geometry.
///
/// The signed turn `(n_a x n_b) . T` of the faces' normals about the crease's tangent changes
/// sign between the ends, so the normals are parallel at some point inside: bisected to
/// rounding. That it is the only such point is proved by intervals, the crease cut in halves
/// (a refinement by a stated test, not a retry): on each part either the normals' cross
/// product is enclosed away from zero (no touch there), or `k = (N_a x N_b) . e`, `N` the
/// surfaces' unnormalized normals `S_u x S_v` and `e` the tangent at the bisected point, has a
/// derivative enclosed away from zero. The parts of the second kind must be one run, their
/// derivatives of one sign: `k` is monotone over it, so its one zero is the one touch.
///
/// `None` where the turn does not change sign, a surface is not a NURBS surface, a pcurve is
/// not affine (a line, or a NURBS line of two points), or the proof fails before the parts
/// reach rounding.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]: one unit a part.
fn interior_touch(
    (curve, interval): (&Curve, Extent1d),
    faces: [(&Surface, &scx_curve::Curve2); 2],
    budget: &mut Budget,
) -> Result<Option<f64>, OffsetError> {
    use scx_num::interval::Ivl;
    use scx_nurbs_surface::About;
    let side = [Approach::Above; 2];
    // the signed turn at `t`, read on the faces' surfaces
    let turn = |t: f64| -> Option<f64> {
        let [na, nb] = faces.map(|(s, pc)| s.normal(pc.point(t), side).map(UnitVec3::as_vec));
        let d = *curve.jet::<1>(t, Approach::Above).d.first()?;
        Some(na?.cross(nb?).dot(d))
    };
    let (mut lo, mut hi) = (interval.min(), interval.max());
    let (Some(at_lo), Some(at_hi)) = (turn(lo), turn(hi)) else {
        return Ok(None);
    };
    if at_lo * at_hi >= 0.0 || (at_lo * at_hi).is_nan() {
        return Ok(None);
    }
    loop {
        let mid = 0.5 * (lo + hi);
        if !(lo < mid && mid < hi) {
            break;
        }
        let Some(m) = turn(mid) else {
            return Ok(None);
        };
        if m == 0.0 {
            (lo, hi) = (mid, mid);
            break;
        }
        if (m < 0.0) == (at_lo < 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t0 = 0.5 * (lo + hi);
    let Some(e) = curve
        .jet::<1>(t0, Approach::Above)
        .d
        .first()
        .and_then(|d| d.normalized())
    else {
        return Ok(None);
    };
    let e = [e.x, e.y, e.z].map(Ivl::from);
    // each face's surface and its pcurve as `p + v t`, in intervals
    let mut affine = Vec::with_capacity(2);
    for (s, pc) in faces {
        let Surface::Nurbs(net) = s else {
            return Ok(None);
        };
        let (p, v) = match pc {
            scx_curve::Curve2::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                (
                    [Ivl::from(o.x), Ivl::from(o.y)],
                    [Ivl::from(d.x), Ivl::from(d.y)],
                )
            }
            scx_curve::Curve2::Nurbs(n)
                if n.degree() == 1 && n.points().len() == 2 && n.weights().is_none() =>
            {
                let (k0, k1) = (n.domain().min(), n.domain().max());
                let [[ax, ay], [bx, by]] = *n.points() else {
                    return Ok(None);
                };
                let span = Ivl::from(k1) - Ivl::from(k0);
                let ends = [(ax, bx), (ay, by)];
                let v = ends.map(|(a, b)| (Ivl::from(b) - Ivl::from(a)) / span);
                let [vx, vy] = v;
                let p = [(ends[0].0, vx), (ends[1].0, vy)]
                    .map(|(a, v)| Ivl::from(a) - v * Ivl::from(k0));
                (p, v)
            }
            _ => return Ok(None),
        };
        affine.push((net, p, v));
    }
    let cross = |a: [Ivl; 3], b: [Ivl; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let add = |a: [Ivl; 3], b: [Ivl; 3]| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let scale = |a: [Ivl; 3], k: Ivl| [a[0] * k, a[1] * k, a[2] * k];
    let zero_in = |x: Ivl| x.lo <= 0.0 && 0.0 <= x.hi;
    // each surface's unnormalized normal over the part `t`, and its derivative along the crease
    let normals = |t: Ivl| -> Option<[([Ivl; 3], [Ivl; 3]); 2]> {
        let mut out = [([Ivl::from(0.0); 3], [Ivl::from(0.0); 3]); 2];
        for (slot, (net, p, v)) in out.iter_mut().zip(&affine) {
            // the pcurve lies on the face, inside its surface's domain: the rounding outward of
            // its enclosure is cut back there
            let on = |axis: scx_nurbs_surface::ParamAxis, x: Ivl| match net.param_domain(axis) {
                scx_num::domain::ParamDomain::Bounded(d) => {
                    Ivl::new(x.lo.max(d.min()), x.hi.min(d.max()))
                }
                _ => x,
            };
            let uv = [
                on(scx_nurbs_surface::ParamAxis::U, p[0] + v[0] * t),
                on(scx_nurbs_surface::ParamAxis::V, p[1] + v[1] * t),
            ];
            let j = net.partials_over::<2>(uv, 0, About::Middle).ok()?;
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
            let du = add(scale(suu, v[0]), scale(suv, v[1]));
            let dv = add(scale(suv, v[0]), scale(svv, v[1]));
            *slot = (cross(su, sv), add(cross(du, sv), cross(su, dv)));
        }
        Some(out)
    };
    // the parts where `k` is monotone, with the sign of its derivative
    let mut monotone: Vec<(f64, f64, bool)> = Vec::new();
    let mut parts = vec![(interval.min(), interval.max())];
    while let Some((a, b)) = parts.pop() {
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let Some([(na, da), (nb, db)]) = normals(Ivl::new(a, b)) else {
            return Ok(None);
        };
        if !cross(na, nb).into_iter().all(zero_in) {
            continue;
        }
        let dk = dot(add(cross(da, nb), cross(na, db)), e);
        if !zero_in(dk) {
            monotone.push((a, b, dk.lo > 0.0));
            continue;
        }
        let mid = 0.5 * (a + b);
        if !(a < mid && mid < b) {
            return Ok(None);
        }
        parts.push((a, mid));
        parts.push((mid, b));
    }
    monotone.sort_by(|x, y| x.0.total_cmp(&y.0));
    let one_run = monotone
        .windows(2)
        .all(|w| matches!(w, [x, y] if x.1 == y.0 && x.2 == y.2));
    let holds =
        monotone.first().is_some_and(|f| f.0 <= t0) && monotone.last().is_some_and(|l| t0 <= l.1);
    Ok((one_run && holds).then_some(t0))
}

/// How far a smooth edge's image runs on past each end of its source edge ([`smooth_image`],
/// row `PF2722`), along the source's end tangents: `back` past its start and `ahead` past its
/// end, in model length. `moves(p)` is each face's move at a point `p` of that run-on, read on
/// the face's surface continued there (the base its exact offset is made on), `None` where
/// `p` is not on both.
struct RunOn<'a> {
    back: f64,
    ahead: f64,
    moves: &'a RunMoves<'a>,
}

/// The two faces' moves at a point of a run-on ([`RunOn::moves`]).
type RunMoves<'a> = dyn Fn(Point3, &mut Budget) -> Option<(Vec3, Vec3)> + 'a;

/// What [`smooth_image`] makes of an edge whose faces' moves agree at both ends.
enum Smooth {
    /// The moves part between the ends: no smooth edge (left to the replacement's meet).
    Parts,
    /// The edge moved, a cubic through its stations, with its record.
    Image(Stations),
    /// The cubic does not come within the approximation tolerance of the stations.
    Refused,
}

/// A smooth edge `(curve, interval)` between two faces on certified nets, or one on a net and
/// one on a closed form, moved by the offset (row `PF770`, #24797's chamfer pieces on the
/// rounded edge, two nets tangent along a ruling). `moves(t)` is each face's move at the
/// edge's parameter `t` (its distance times its natural normal there); where they agree to the
/// zone at every station, the faces are tangent along the edge, their exact offsets `[sa, sb]`
/// touch along `curve(t) + move(t)`, and a meet of the two would be a touch the general
/// method cannot trace. The pin carries such an edge as a tangent sector (`EdgeuseOffset`,
/// the edge moved, never met), as [`crate::smooth::moved_edges`] does where the moved edge is
/// a line or a circle; here it is a cubic interpolated through the moved stations, one piece
/// for the edge and one for each run-on past its ends ([`RunOn`]), joined C0 at the source
/// edge's ends (row `PF2950`: the continued faces may move the run-on with a slope jump
/// there). In each piece the stations double until the moved edge at each span's middle lies within the approximation
/// tolerance of the cubic (a refinement by that stated bound, as [`station_meet`]'s, not a
/// retry: it stops, refused, where a doubling no longer lowers the deviation). Between
/// stations the cubic is sampled: recorded `Owed::CreaseStations` (the same proof owed as a
/// crease's stations: that the cubic lies within its record of both faces between them) with
/// its largest deviation plus `bound`, the nets' gap. Each station is checked on both exact
/// offsets to the approximation tolerance.
///
/// **Near-tangent** (row `PF2455`). The moves may part between the ends by more than the zone
/// yet stay within the pin's tangent sector ([`crate::smooth::near_tangent`], half a degree):
/// a round stored as its NURBS form alone (a STEP input, or a pin record's form) is tangent to
/// its walls only to its fit, its normal off theirs by about `1e-5` rad. The pin takes such an
/// edge as a tangent sector too and carries it (`EdgeuseOffset`). The station is then the
/// mean of the two moves, `h` (half their difference) from each exact offset: it is checked on
/// both to the approximation tolerance plus `h`, and the record adds the largest `h`. Moves
/// past the sector part, as before.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a station.
/// [`OffsetDefect::NotFinite`] where the cubic deviates by no finite distance (PF1549).
#[allow(clippy::too_many_arguments)]
fn smooth_image(
    (curve, interval): (&Curve, Extent1d),
    breaks: &[f64],
    moves: &dyn Fn(f64) -> Option<(Vec3, Vec3)>,
    run_on: Option<&RunOn<'_>>,
    [sa, sb]: [&Surface; 2],
    bound: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Smooth, OffsetError> {
    let tol = res.zone().mm();
    let within = res.approx().mm();
    let (lo, hi) = (interval.min(), interval.max());
    // the source edge run on past its ends along its end tangents (row `PF2722`), and the
    // parameters the stations span
    let ends = run_on.and_then(|r| {
        let lo_d = *curve.jet::<1>(lo, Approach::Above).d.first()?;
        let hi_d = *curve.jet::<1>(hi, Approach::Below).d.first()?;
        let (ls, hs) = (lo_d.length(), hi_d.length());
        (ls > 0.0 && hs > 0.0).then(|| (r, lo_d, hi_d, lo - r.back / ls, hi + r.ahead / hs))
    });
    let (first_t, last_t) = ends.map_or((lo, hi), |(_, _, _, a, b)| (a, b));
    // the edge moved at `t`, where both faces move it alike (to the zone: no allowance) or
    // within the pin's tangent sector (half the moves' difference allowed and recorded)
    let moved = |t: f64, budget: &mut Budget| -> Option<(Point3, f64)> {
        let (at, (a, b)) = match ends {
            Some((r, lo_d, _, _, _)) if t < lo => {
                let at = curve.point(lo) + lo_d * (t - lo);
                (at, (r.moves)(at, budget)?)
            }
            Some((r, _, hi_d, _, _)) if t > hi => {
                let at = curve.point(hi) + hi_d * (t - hi);
                (at, (r.moves)(at, budget)?)
            }
            _ => (curve.point(t), moves(t)?),
        };
        let apart = (a - b).length();
        let half = if apart <= tol { 0.0 } else { 0.5 * apart };
        crate::smooth::near_tangent(a, b, tol).then(|| (at + (a + b) * 0.5, half))
    };
    let on = |p: Point3, half: f64, budget: &mut Budget| {
        [sa, sb].iter().all(|s| {
            s.invert(p, None, None, budget, stop)
                .is_ok_and(|i| i.foot().distance <= within + half)
        })
    };
    // the stations' parameters in pieces (row `PF2950`): the run-on before the source edge,
    // the edge cut at its `breaks`, the run-on after it. The moved run-on meets the moved
    // edge with a slope jump where the faces' continuation is only G1 to them (the Ruled
    // continuation), and the moved edge's curvature jumps where the faces are only C2 (their
    // normals C1); one cubic through uniform stations across such a junction converges as
    // the square of the spacing or not at all and stalls short of the tolerance. Each piece
    // is fitted on its own and the pieces are joined C0, a knot of the cubic's degree at
    // each junction.
    let cuts: Vec<f64> = core::iter::once(first_t)
        .chain(core::iter::once(lo).filter(|&lo| first_t < lo))
        .chain(breaks.iter().copied().filter(|&t| lo < t && t < hi))
        .chain([hi])
        .chain(core::iter::once(last_t).filter(|&last| hi < last))
        .collect();
    let pieces = cuts.windows(2).filter_map(|w| match *w {
        [a, b] if a < b => Some((a, b)),
        _ => None,
    });
    let mut curve: Option<scx_nurbs::NurbsCurve<3>> = None;
    let (mut dev, mut apart, mut joint) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (a, b) in pieces {
        let piece = match smooth_piece((a, b), &moved, &on, within, budget, stop)? {
            Piece::Fitted(piece) => piece,
            Piece::Parts => return Ok(Smooth::Parts),
            Piece::Refused => return Ok(Smooth::Refused),
        };
        dev = dev.max(piece.dev);
        apart = apart.max(piece.apart);
        curve = Some(match curve {
            None => piece.curve,
            // the pieces share their junction's station (both read `moved` at the same
            // parameter), and each cubic meets it to its solve's rounding: the joint is their
            // ends' midpoint, half their distance from each, added to the record
            Some(c) => {
                let gap = match (c.points().last(), piece.curve.points().first()) {
                    (Some(p), Some(q)) => {
                        Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]))
                    }
                    _ => f64::INFINITY,
                };
                joint = joint.max(0.5 * gap);
                match c.joined(&piece.curve, gap) {
                    Ok(c) => c,
                    Err(_) => return Ok(Smooth::Refused),
                }
            }
        });
    }
    let Some(c) = curve else {
        return Ok(Smooth::Refused);
    };
    let record = sampled_record(dev + joint + bound + apart, Owed::CreaseStations)?;
    Ok(Smooth::Image(Stations {
        curve: Curve::Nurbs(Arc::new(c)),
        record,
    }))
}

/// The parameters strictly inside `interval` where the source edge `curve` moved by its
/// faces may fail to be three times differentiable, sorted (row `PF2950`): the curve's own
/// knots, each pcurve's knots, and where a straight pcurve (a line, or a NURBS line of one
/// span) crosses a knot line of its face's NURBS surface inside the surface's domain. Where a
/// face's surface is only C2 its normal is only C1, and the moved edge's curvature jumps. A
/// curved pcurve's crossings are not found: its fit converges more slowly across them and may
/// refuse, as before.
fn moved_breaks(
    curve: &Curve,
    faces: [(&Surface, &scx_curve::Curve2); 2],
    interval: Extent1d,
) -> Vec<f64> {
    use scx_curve::Curve2;
    use scx_nurbs_surface::ParamAxis;
    let (lo, hi) = (interval.min(), interval.max());
    let mut out: Vec<f64> = match curve {
        Curve::Nurbs(n) => n.knots().to_vec(),
        _ => Vec::new(),
    };
    for (surface, pcurve) in faces {
        let straight = match pcurve {
            Curve2::Line(_) => true,
            Curve2::Nurbs(n) => {
                out.extend_from_slice(n.knots());
                n.degree() == 1 && n.points().len() == 2
            }
            _ => false,
        };
        let Surface::Nurbs(net) = surface else {
            continue;
        };
        if !straight {
            continue;
        }
        // a straight pcurve is affine in `t`: its uv at the interval's ends give each knot
        // line's crossing
        let (a, b) = (pcurve.point(lo), pcurve.point(hi));
        for (axis, (x0, x1)) in [(ParamAxis::U, (a.x, b.x)), (ParamAxis::V, (a.y, b.y))] {
            if x0 == x1 {
                continue;
            }
            let knots = net.knots(axis);
            let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
                continue;
            };
            let (k0, k1) = (x0.min(x1), x0.max(x1));
            out.extend(
                knots
                    .iter()
                    .filter(|&&k| first < k && k < last && k0 < k && k < k1)
                    .map(|&k| lo + (hi - lo) * (k - x0) / (x1 - x0)),
            );
        }
    }
    distinct_breaks(out, (lo, hi))
}

/// `breaks` sorted, each kept only more than [`SAME_BREAK`] of the span inside `(lo, hi)` and
/// past the break kept before it. A crossing is read through a pcurve's affine map, so it may
/// fall a rounding away from the interval's end or another break (the spline prism's round:
/// one unit in the last place below its end), which would leave a piece too short to hold
/// stations; such a break is that end's or that break's junction.
fn distinct_breaks(mut breaks: Vec<f64>, (lo, hi): (f64, f64)) -> Vec<f64> {
    breaks.sort_by(f64::total_cmp);
    let near = SAME_BREAK * (hi - lo);
    let mut kept: Vec<f64> = Vec::with_capacity(breaks.len());
    for t in breaks {
        let after = kept.last().copied().unwrap_or(lo);
        if t - after > near && hi - t > near {
            kept.push(t);
        }
    }
    kept
}

/// How close, as a share of the edge's parameter span, two of [`moved_breaks`]' cuts are the
/// same junction: far above a parameter's rounding through a pcurve's map, far below any
/// span of the stations (the doubling stops long before a piece's spacing reaches it).
const SAME_BREAK: f64 = 1e-9;

/// The edge moved at `t`, with half the moves' difference there ([`smooth_piece`]).
type Moved<'a> = dyn Fn(f64, &mut Budget) -> Option<(Point3, f64)> + 'a;

/// One piece of [`smooth_image`]'s fit, over the parameters `(a, b)`.
enum Piece {
    /// A station's moves part: no smooth edge.
    Parts,
    /// The cubic does not come within the approximation tolerance of the stations, or a
    /// station is not on both exact offsets.
    Refused,
    /// The cubic through the piece's stations.
    Fitted(Fitted),
}

/// A piece's cubic ([`Piece::Fitted`]), its largest deviation from the stations between its
/// own, and the largest half-difference of the moves at its stations.
struct Fitted {
    curve: scx_nurbs::NurbsCurve<3>,
    dev: f64,
    apart: f64,
}

/// The cubic through the moved stations over `(a, b)`, one piece of [`smooth_image`]: the
/// stations double until the moved edge at each span's middle lies within `within` of the
/// cubic (a refinement by that stated bound, not a retry: it stops, refused, where a doubling
/// no longer lowers the deviation). `moved(t)` is the station at `t` with its half-difference,
/// `on(p, half)` whether `p` lies on both exact offsets.
fn smooth_piece(
    (a, b): (f64, f64),
    moved: &Moved<'_>,
    on: &dyn Fn(Point3, f64, &mut Budget) -> bool,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Piece, OffsetError> {
    let mut n: usize = 2;
    let mut last = f64::INFINITY;
    loop {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        // `2 n` spans: even stations are the fit's, odd ones check its spans
        let steps = 2 * n;
        let mut points: Vec<(f64, Point3)> = Vec::with_capacity(steps + 1);
        let mut halves: Vec<f64> = Vec::with_capacity(steps + 1);
        for k in 0..=steps {
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            // the piece's own ends exactly, so neighbouring pieces share their junction
            let t = if k == steps {
                b
            } else {
                a + (b - a) * (k as f64) / (steps as f64)
            };
            let Some((p, half)) = moved(t, budget) else {
                return Ok(Piece::Parts);
            };
            points.push((t, p));
            halves.push(half);
        }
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
            return Ok(Piece::Refused);
        };
        let Ok(c) = spline.into_curve() else {
            return Ok(Piece::Refused);
        };
        // a station the cubic cannot be read at is no finite distance from it
        let dev = points
            .iter()
            .skip(1)
            .step_by(2)
            .map(|(t, p)| {
                c.point(*t, Approach::Above).map_or(f64::INFINITY, |q| {
                    (Point3::new(q[0], q[1], q[2]) - *p).length()
                })
            })
            .fold(0.0_f64, f64::max);
        if dev <= within {
            if !points
                .iter()
                .zip(&halves)
                .all(|(&(_, p), &half)| on(p, half, budget))
            {
                return Ok(Piece::Refused);
            }
            let apart = halves.iter().copied().fold(0.0_f64, f64::max);
            return Ok(Piece::Fitted(Fitted {
                curve: c,
                dev,
                apart,
            }));
        }
        if dev >= last {
            return Ok(Piece::Refused);
        }
        last = dev;
        n *= 2;
    }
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

    /// A crossing a rounding below the edge's end (the spline prism's round, PF2950's CI)
    /// or beside another break is that junction, not a piece of its own: a piece of no
    /// width cannot hold stations and refused the edge. Breaks a real span apart stay.
    #[test]
    fn breaks_a_rounding_from_an_end_or_each_other_are_one_junction() {
        let (lo, hi): (f64, f64) = (15.932_909_142_557_94, 30.918_611_168_925_143);
        let breaks = vec![
            hi.next_down(),
            20.0,
            lo.next_up(),
            20.0_f64.next_up(),
            25.0,
            25.0,
        ];
        assert_eq!(distinct_breaks(breaks, (lo, hi)), vec![20.0, 25.0]);
    }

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

    /// The pin's hood corner (`issue_1502_thicken_rim_halves`): two rational patches stitched
    /// along the straight crease from `P20` to `P23`, tangent at its ends and bent by up to a
    /// degree between, each moved 2 along its natural normal. The offsets cross twice near
    /// each station: just off the crease (the meet) and again about a millimetre across it,
    /// and they lie closest between the two, where a station's solve is singular. A stale lift
    /// carried from the last station landed there (row `PF1951`); the crease's own feet moved
    /// by the last station's offset in parameters start at the meet. Every station settles,
    /// and the cubic lies on both offsets and within a few hundredths of the moved crease
    /// (the far crossing is a millimetre off).
    #[test]
    fn the_hood_corners_crease_meets_its_offsets_next_to_the_crease() {
        use scx_num::vector2d::Point2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        type P3 = [f64; 3];
        const P20: P3 = [31.680702858445635, 30.0, 23.592012766927596];
        const P23: P3 = [94.0, 60.0, 70.0];
        let patch = |rows: [[P3; 3]; 2], w: [[f64; 3]; 2], vm: f64| {
            let s = NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, vm, vm, vm]).unwrap(),
                Net::new(2, 3, rows.iter().flatten().copied().collect()).unwrap(),
                Some(Net::new(2, 3, w.iter().flatten().copied().collect()).unwrap()),
            )
            .unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        let a = patch(
            [
                [
                    P20,
                    [19.834329387008736, 30.0, 39.5],
                    [2.4186774283160227E-15, 30.0, 39.5],
                ],
                [P23, [47.0, 60.0, 70.0], [0.0, 60.0, 70.0]],
            ],
            [[1.0, 0.8936627288855027, 1.0], [1.0, 1.0, 1.0]],
            0.5,
        );
        let b = patch(
            [
                [
                    [33.260610741372545, 30.0, 21.306848033223808],
                    [32.510862160493126, 30.0, 22.47722741846382],
                    P20,
                ],
                [
                    [100.0, 59.151471862576145, 64.06030303803301],
                    [100.0, 60.0, 70.0],
                    P23,
                ],
            ],
            [
                [1.0, 1.0, 1.0],
                [1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0],
            ],
            1.0,
        );
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let moved = |s: &Surface, budget: &mut Budget| {
            let over = || match s {
                Surface::Nurbs(n) => Some(n.domain()),
                _ => None,
            };
            crate::surface::offset_over(s, Length::from_mm(2.0), over, 1e-7, budget, &stop)
                .unwrap()
                .surface
        };
        let (sa, sb) = (moved(&a, &mut budget), moved(&b, &mut budget));
        let (p20, p23) = (Point3::from(P20), Point3::from(P23));
        let source = Curve::Line(Line::through(p20, p23).unwrap());
        let span = Extent1d::new(0.0, 1.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        // the crease's ends moved: the faces' offsets agree there (tangent ends)
        let (from, to) = (
            sa.point(Point2::new(0.0, 0.0)),
            sa.point(Point2::new(1.0, 0.0)),
        );
        let met = station_meet(
            [&sa, &sb],
            0.0,
            (&source, span),
            (from, 0.0),
            Far::At(to),
            res,
            &mut budget,
            &stop,
        )
        .unwrap()
        .expect("every station settles");
        for i in 1..16 {
            let t = f64::from(i) / 16.0;
            let p = met.curve.point(t);
            for s in [&sa, &sb] {
                let foot = s.invert(p, None, None, &mut budget, &stop).unwrap();
                let gap = (s.point(foot.foot().at) - p).length();
                assert!(gap <= 1e-4, "{t}: {gap}");
            }
            // the crease moved by the mean of the two offsets' lifts there
            let c = source.point(t);
            let lift = |s: &Surface, budget: &mut Budget| {
                let f = s.invert(c, None, None, budget, &stop).unwrap().foot().at;
                s.point(f) - c
            };
            let mid = c + (lift(&sa, &mut budget) + lift(&sb, &mut budget)) * 0.5;
            assert!((p - mid).length() <= 0.05, "{t}: {:?}", p - mid);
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

    /// A plane and a cylinder tangent along the y axis (a round's side), both moved up by 0.5:
    /// the moved edge is carried, not met. Their offsets touch along the line `z = 0.5`, and
    /// the image is the cubic through the moved stations, recorded Sampled owing
    /// `Owed::CreaseStations`; where the moves part, the edge is no smooth one.
    #[test]
    fn a_smooth_edge_moved_alike_is_carried_onto_both_offsets() {
        let up = Vec3::new(0.0, 0.0, 0.5);
        let plane = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let round = Surface::Cylinder(
            scx_surface::Cylinder::new(
                Frame::new(
                    Point3::new(0.0, 0.0, 1.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                Length::from_mm(0.5),
                scx_num::frame::Sense::Forward,
            )
            .unwrap(),
        );
        let source =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let span = Extent1d::new(0.0, 4.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let alike = |_: f64| Some((up, up));
        let made = smooth_image(
            (&source, span),
            &[],
            &alike,
            None,
            [&plane, &round],
            0.0,
            res,
            &mut budget,
            &stop,
        )
        .unwrap();
        let Smooth::Image(made) = made else {
            panic!("not carried");
        };
        assert_eq!(
            made.record.basis,
            Basis::Sampled {
                owed: Owed::CreaseStations
            }
        );
        for i in 0..=8 {
            let t = 4.0 * f64::from(i) / 8.0;
            let p = made.curve.point(t);
            assert!(
                (p - Point3::new(0.0, t, 0.5)).length() <= 1e-9,
                "{t}: {p:?}"
            );
        }
        // moves that part between the ends: no smooth edge
        let parting = |t: f64| Some((up, up * (1.0 + t * (4.0 - t))));
        let made = smooth_image(
            (&source, span),
            &[],
            &parting,
            None,
            [&plane, &round],
            0.0,
            res,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(matches!(made, Smooth::Parts));
    }
}
