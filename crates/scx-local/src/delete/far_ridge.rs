// Written for solidcorex. Apache-2.0.
//! Where two flat sides close to parallel meet, past the work box (row `PF9592`).
//!
//! The sides of a lug whose round tip is deleted meet `r / sin(h)` from the tip's centre, `h` the
//! lean of each side: 573 mm at half a degree for a tip of 5. The work box is the body's box grown by
//! its diagonal, so what a deletion could close turned on how long the lug was. With four flat runs
//! round the gap the four places are known beforehand, and the box is grown to hold them.

use super::{EdgeId, LocalError, Run, Work, absent, metered, nth};
use scx_curve::Curve;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// Whether two flat faces with the unit normals `n1` and `n2` come nearer to each other over
/// `length`, along the faces and square to the line they meet in, by the resolution or more. Where
/// they do not, they are parallel as far as a part `length` long can tell.
#[must_use]
pub fn flats_close_up(n1: Vec3, n2: Vec3, length: f64, res: Resolution) -> bool {
    n1.cross(n2).length() * length >= res.zone().mm()
}

/// The pair of opposite runs (`0` for runs 0 and 2, `1` for 1 and 3) whose flat faces meet past the
/// work box `corners`, and that box grown to hold the places its four spokes end at. `None` where the
/// box stands as it is: a run is not flat or a spoke not straight, either pair already meets in the
/// box, or the faces are parallel over their spokes' length ([`flats_close_up`]). Where both pairs
/// meet past it, the one the spokes come to first.
pub(super) fn reach(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    corners: &[Point3; 8],
) -> Result<Option<(usize, [Point3; 8])>, LocalError> {
    let ([_, _, _, _], [_, _, _, _]) = (runs, spokes) else {
        return Ok(None);
    };
    metered(work.budget, work.stop, 4)?;
    let mut planes = Vec::with_capacity(4);
    for r in runs {
        let Surface::Plane(p) = work.surface_of(r.face)? else {
            return Ok(None);
        };
        planes.push((p.frame().origin(), p.frame().z().as_vec()));
    }
    let [low, .., high] = *corners;
    let inside = |p: Point3| {
        (low.x..=high.x).contains(&p.x)
            && (low.y..=high.y).contains(&p.y)
            && (low.z..=high.z).contains(&p.z)
    };
    let mut first: Option<(f64, usize, [Point3; 4])> = None;
    for t in 0..2 {
        let (near, far) = (*nth(&planes, t)?, *nth(&planes, t + 2)?);
        // Spokes t and t + 3 lie on run t's face, the other two on run t + 2's.
        let mut places = [Point3::ORIGIN; 4];
        let (mut way, mut length) = (0.0_f64, 0.0_f64);
        for (i, place) in places.iter_mut().enumerate() {
            let (e, curve) = nth(spokes, i)?;
            let Curve::Line(line) = curve else {
                return Ok(None);
            };
            let junction = nth(runs, i)?.junction;
            let edge = work.body.edge(*e).ok_or_else(|| absent((*e).into()))?;
            let [a, b] = [edge.start(), edge.end()];
            let (from, back) = if a.id() == junction {
                (a.point(), b.point())
            } else {
                (b.point(), a.point())
            };
            let along = line.direction().as_vec();
            let (o, n) = if i == t || i == (t + 3) % 4 {
                far
            } else {
                near
            };
            // (behind the spoke's end, the faces part the way the spokes go on)
            let on = along * ((o - from).dot(n) / along.dot(n));
            *place = from + on;
            if !on.length().is_finite() || on.dot(from - back) <= 0.0 {
                way = f64::INFINITY;
                break;
            }
            way = way.max(on.length());
            length = length.max((from - back).length());
        }
        if !way.is_finite() || !flats_close_up(near.1, far.1, length, work.res) {
            continue;
        }
        if places.into_iter().all(inside) {
            return Ok(None);
        }
        if first.as_ref().is_none_or(|f| way < f.0) {
            first = Some((way, t, places));
        }
    }
    let Some((_, t, places)) = first else {
        return Ok(None);
    };
    let (mut lo, mut hi) = (low, high);
    for p in places {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    let grown = core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    });
    Ok(Some((t, grown)))
}
