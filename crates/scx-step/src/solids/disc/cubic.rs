// Written for solidcorex. Apache-2.0.
//! Sweep a disc on one regular polynomial cubic. The station loft chooses
//! its own parameters. Check the resulting wall on those parameters.

mod wall;

use std::f64::consts::{PI, TAU};

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve};
use scx_make::loft::{StationEnds, StationFaces, sweep_stations};
use scx_make::{MakeError, PatchSide};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::taylor_model::Tm;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::curves::directrix::Cubic;
use crate::import::{BuildError, DirectrixFault, Note};

/// Bound the bend on every subinterval, including the end planes. With
/// q = |C'|² and h = |C' × C''|² the squared radius is q³/h. Test the
/// difference so a point of inflection needs no division by zero. A
/// witness below the limit is refined to the tightest bend within a zone.
///
/// Whether the path is one for [`tube`]: it is proved to bend less than the
/// disc is wide, and to turn by less than half a turn. Any other is for
/// [`super::free`], which looks at where it comes back or stops.
pub(super) fn turns_little(
    path: &Cubic,
    radius: f64,
    zone: f64,
    entity: u64,
    mut spend: impl FnMut(usize) -> Result<(), BuildError>,
) -> Result<bool, BuildError> {
    let fault = |cause| BuildError::Directrix { entity, cause };
    let limit = (radius + zone).next_up();
    let mut best = f64::INFINITY;
    let mut turn = Ivl::from(0.);
    let mut todo: Vec<_> = (0..32)
        .map(|i| ((f64::from(i) + 0.5) / 32., 1. / 64.))
        .collect();
    for _ in 0..2048 {
        let Some((mid, half)) = todo.pop() else {
            if best <= limit {
                return Err(fault(DirectrixFault::Tight(best)));
            }
            // Total turn below pi separates any two normal discs. Split
            // the arc between them at half its turn. Parallel transport
            // of each rim point moves forward along T (r k < 1), hence
            // forward across the middle plane on both halves.
            return Ok(turn.hi < PI);
        };
        spend(1)?;
        let [_, v, a] = path.jet(Tm::from_points(&[mid, half]));
        let cross = v.cross(a);
        let q = v.dot(v);
        let h = cross.dot(cross);
        let speed2 = q.range();
        if speed2.lo > 0. && speed2.is_finite() && h.range().is_finite() {
            for t in [-1., 0., 1.] {
                let (s, k) = (q.at(t), h.at(t));
                if k.lo > 0. {
                    best = best.min((s.square() * s / k).sqrt().hi);
                }
            }
            let target = if best <= limit {
                (best - zone * 0.25).max(0.)
            } else {
                limit
            };
            let margin = q * q * q - h.scale(Ivl::from(target).square());
            if margin.range().lo > 0. {
                turn = turn + Ivl::from(2. * half) * h.range().sqrt() / speed2;
                continue;
            }
        }
        // Every endpoint stays dyadic. A stop or a depleted caller
        // budget is distinct from failure to establish regularity.
        if half <= 1. / (1_u64 << 32) as f64 {
            break;
        }
        let d = half * 0.5;
        todo.extend([(mid - d, d), (mid + d, d)]);
    }
    Ok(false)
}

/// The disc along a path that [`turns_little`].
pub(super) fn tube(
    path: &Cubic,
    radius: f64,
    [ends, allowed]: [f64; 2],
    cx: &mut Cx<'_>,
    work: &mut Budget,
    node: u64,
    entity: u64,
) -> Result<(Brep, Vec<Note>), BuildError> {
    let wall = || BuildError::Directrix {
        entity,
        cause: DirectrixFault::Wall,
    };
    let zone = cx.doc.resolution().zone().mm();
    // Take the strongest of three crosses. On a planar cubic they
    // give a fixed binormal even when the middle is an inflection.
    let normal = [0., 0.5, 1.].map(|t| {
        let [_, v, a] = path.jet(t);
        v.cross(a)
    });
    let up = normal
        .into_iter()
        .max_by(|a, b| a.length_squared().total_cmp(&b.length_squared()))
        .and_then(Vec3::normalized)
        .unwrap_or_else(|| path.jet(0.5)[1].any_perp())
        .as_vec();
    let circle = Circle::new(Frame::WORLD, Length::from_mm(radius), Sense::Forward)
        .map_err(|why| super::super::solid_error(node, MakeError::from(why)))?;
    let profile = [PatchSide::new(
        Curve::Circle(circle),
        Extent1d::new(0., TAU).ok_or_else(wall)?,
    )];
    for count in [64_u32, 128, 256, 512] {
        super::charge(count as usize + 1, cx.stop, work)?;
        let mut stations = Vec::with_capacity(count as usize + 1);
        for i in 0..=count {
            let [centre, v, _] = path.jet(f64::from(i) / f64::from(count));
            let tangent = v.normalized().ok_or_else(wall)?.as_vec();
            let y = tangent.cross(up).normalized().ok_or_else(wall)?.as_vec();
            stations.push(Affine::from_axes(
                y.cross(tangent),
                y,
                tangent,
                centre.to_point(),
            ));
        }
        let made = cx
            .metered(work, |cx| {
                sweep_stations(&profile, &stations, StationEnds::Capped, cx)
            })
            .map_err(|cause| super::super::solid_error(node, cause))?;
        let StationFaces::Capped(faces) = made.faces else {
            return Err(wall());
        };
        let [side] = faces.walls.as_slice() else {
            return Err(wall());
        };
        if !matches!(faces.caps, [Some(_), Some(_)]) || made.body.faces().len() != 3 {
            return Err(wall());
        }
        let face = made
            .body
            .faces()
            .find(|f| f.id() == side.face)
            .ok_or_else(wall)?;
        let Surface::Nurbs(n) = face.surface() else {
            return Err(wall());
        };
        super::charge(n.points().nrows() * n.points().ncols(), cx.stop, work)?;
        // Clearance proves at least a zone before a pinch.
        let tolerance = (allowed - ends).min(0.25 * zone.min(radius));
        if let Some(error) = wall::bound(n, path, up, radius, tolerance) {
            let by = (ends + error).next_up();
            if by <= allowed {
                return Ok((made.body, vec![Note::DirectrixMoved { solid: node, by }]));
            }
        }
    }
    Err(wall())
}
