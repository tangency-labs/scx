// Written for solidcorex. Apache-2.0.
//! A round that moves with both its supports and has no closed form (row `PF742`): a stored
//! blend of a chord's width or of a conic section, whose supports both move by its own
//! distance. The moved round is the round's points moved along its normals. It is no blend of
//! the moved supports at a recorded size, so it is not made again; it stays tangent to them
//! along its moved rails, so the body keeps its topology.
//!
//! **The net.** The round's own net can hold a hundred thousand points (a pipe's branch), and a
//! certified offset of it does not finish. The moved round is fitted instead from its points
//! ([`approximate_sampled`]), a tenth of the zone from them: the face goes on that net. The fit
//! is judged at points of its own, [`PLACES`] of every span each way, which are none of the
//! fit's, and refused where one is farther than the aim ([`NetWhy::Apart`]). It is never given
//! a looser aim. What stands on it is recorded as sampled ([`Owed::MovedRound`]).
//!
//! **Too tight.** At the same points the round's larger principal curvature toward the move is
//! read within the face: a move past its radius folds the round, refused as a fold
//! ([`OffsetSurfaceError::Collapses`]), as the pin's `certified_offset` refuses it.
//!
//! **The rails.** The net touches the moved supports along its first and last rows, so there is
//! no section to trace there: those rows are the moved edges, given to the replacement, which
//! holds them to both faces.
//!
//! **The record.** Every edge of the moved round is recorded as sampled ([`recorded`]). A rail
//! stands at what the fit achieved there, measured: its largest distance from both its faces,
//! read at points of every piece of the rail (`rail_gap`), and never less than the fit's aim
//! (row PF2850); a gap past the aim is recorded as it is. The proof owed is that gap enclosed
//! (as `scx_surface::pcurve_edge_gap` encloses it), after the net's distance from the moved
//! round. Any other edge of the round stands within the zone.
//!
//! **Cost.** The fit's samples and four points of each of its spans, each one evaluation of the
//! round; then five points of each piece of each rail on each of its two faces. Nothing is read
//! of a body without such a round.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    ApproximateError, OffsetError as SurfaceOffsetError, ProceduralError, Surface, SurfaceAim,
    SurfaceFnF64, approximate_sampled,
};

use crate::error::{
    NetWhy, OffsetDefect, OffsetError, OffsetSurfaceError, OffsetUnsupported, Part,
};
use crate::margin::extension_margin;
use crate::surface::clamped;

/// The fit's aim in approximation tolerances: a tenth of the zone.
const AIM: f64 = 0.2;

/// Where each span of the net is judged, each way: Gauss's two places, between the evenly
/// spaced ones the fit measures itself at.
const PLACES: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];

/// The net's degree each way.
const DEGREE: usize = 3;

/// A round moved along its normals.
#[derive(Debug, Clone)]
pub(crate) struct MovedRound {
    /// The net the face goes on.
    pub net: Surface,
    /// The round's rails on it.
    pub rails: BTreeMap<EdgeId, Curve>,
}

/// The round `face` lies on, moved by `along` its natural normal (module docs), over the face's
/// box grown by its extension margin as far as the round goes; `Err` inside for a net not within
/// the aim.
///
/// # Errors
///
/// [`OffsetSurfaceError::Collapses`] for a fold, [`OffsetSurfaceError::NoBox`],
/// [`OffsetSurfaceError::Stopped`], and the fit's own refusals.
pub(crate) fn moved_round(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<MovedRound, NetWhy>, OffsetSurfaceError> {
    let round = face.surface();
    let d = along.mm();
    let over = face
        .uv_box()
        .and_then(|b| {
            let margin = extension_margin(face, distances).unwrap_or(0.0);
            clamped(scx_surface::grown_by(round, b, margin), &round.domain())
        })
        .ok_or(OffsetSurfaceError::NoBox)?;
    let moved = Moved { round, d, over };
    let aim = SurfaceAim {
        within: AIM * aim,
        degrees: (DEGREE, DEGREE),
    };
    let fit = approximate_sampled(&moved, &aim, budget, stop).map_err(|e| match e {
        ApproximateError::Stopped(_) => OffsetSurfaceError::Stopped,
        e => OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(ProceduralError::Fit(e))),
    })?;
    // the points that judge it, and the round's curvature there
    let face_box = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
    for cell in &fit.cells {
        stop.check().map_err(|_| OffsetSurfaceError::Stopped)?;
        let (u, v) = (cell.uv.x_interval(), cell.uv.y_interval());
        for (a, b) in PLACES.iter().flat_map(|&a| PLACES.map(|b| (a, b))) {
            let at = Point2::new(lerp(u, a), lerp(v, b));
            // the larger curvature toward the move: a move of one over it folds the round
            if face_box.contains_point(at, 0.0)
                && let Some([k1, k2]) = round.principal_curvatures(at, [Approach::Above; 2])
                && let k = if d > 0.0 { k1 } else { -k2 }
                && k * d.abs() >= 1.0
            {
                return Err(OffsetSurfaceError::Collapses {
                    part: Part::Fold { at },
                    radius: 1.0 / k - d.abs(),
                    at: d.signum() / k,
                });
            }
            let [x, y, z] = moved.eval(at.x, at.y);
            let off = fit
                .surface
                .point(at.to_array(), [Approach::Above; 2])
                .map_or(f64::INFINITY, |q| {
                    (Vec3::from(q) - Vec3::new(x, y, z)).length()
                });
            // a point that is not finite is not within the aim
            if off.is_nan() || off > aim.within {
                return Ok(Err(NetWhy::Apart));
            }
        }
    }
    // a round that closes on itself repeats where its net does too
    let net = fit.surface.with_periods();
    let rails = rails(face, &net);
    Ok(Ok(MovedRound {
        net: Surface::Nurbs(Arc::new(net)),
        rails,
    }))
}

/// The rails of `face` on its new net: each edge it meets another face along whose image runs
/// along the round (one `v` throughout) is the net's row there.
fn rails(face: Face<'_>, net: &NurbsSurface<3>) -> BTreeMap<EdgeId, Curve> {
    let mut out = BTreeMap::new();
    for u in face.uses() {
        let edge = u.edge();
        let (EdgeShape::Curve { .. }, UseGeom::Pcurve { curve, interval }) =
            (edge.shape(), u.geom())
        else {
            continue;
        };
        let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let slack = 1.0e-9 * (b.x - a.x).abs();
        if edge.fins().all(|f| f.face == face.id())
            || (a.y - m.y).abs() > slack
            || (b.y - m.y).abs() > slack
        {
            continue;
        }
        if let Ok(row) = net.iso(ParamAxis::V, m.y) {
            out.insert(edge.id(), Curve::Nurbs(Arc::new(row)));
        }
    }
    out
}

/// `body` with the edges of `rounds` recorded as sampled (module docs, "The record"). A rail
/// (`rails`: a row of the net given as the moved edge) is recorded at the larger of its
/// measured gap ([`rail_gap`]) and the fit's aim, `AIM * aim`: the fit's achieved distance,
/// never the aim alone, and the measured gap where it is past the aim. Any other edge of a
/// round stands within the zone, as an edge with no record does. Either keeps a larger
/// accuracy it has.
///
/// # Errors
///
/// [`NetWhy::Apart`] (inside [`OffsetError::Unsupported`]) for a rail whose gap is not
/// finite, and the finish's defects.
pub(crate) fn recorded(
    body: &Brep,
    rounds: &[FaceId],
    rails: &BTreeSet<EdgeId>,
    aim: f64,
    cx: &Cx<'_>,
) -> Result<Brep, OffsetError> {
    let Some(within) = Accuracy::new(body.resolution().zone()) else {
        return Ok(body.clone());
    };
    let mut draft = body.edit();
    for face in rounds.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            let edge = u.edge();
            let floor = if rails.contains(&edge.id()) {
                let gap = rail_gap(edge);
                if !gap.is_finite() {
                    return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                        face: face.id(),
                        why: NetWhy::Apart,
                    }));
                }
                Accuracy::new(Length::from_mm(gap.max(AIM * aim))).unwrap_or(within)
            } else {
                within
            };
            if let Some(g) = draft.edge_mut(edge.id()) {
                let acc = g
                    .accuracy
                    .as_deref()
                    .map_or(floor, |r| if r.acc > floor { r.acc } else { floor });
                g.accuracy = Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled {
                        owed: Owed::MovedRound,
                    },
                }));
            }
        }
    }
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// The largest distance, read at points, between `edge`'s curve and each of its faces through
/// its pcurve there, `|S(p(t)) - C(t)|` (a pcurve shares its edge's parameter): at the ends,
/// the middle and [`PLACES`] of every piece between the curve's and the pcurves' knots inside
/// the edge's interval. Infinite where a point is not finite or a use is not a pcurve.
fn rail_gap(edge: scx_brep::Edge<'_>) -> f64 {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return f64::INFINITY;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let inside = |k: &[f64]| {
        k.iter()
            .copied()
            .filter(|&t| t > lo && t < hi)
            .collect::<Vec<_>>()
    };
    let mut breaks = vec![lo, hi];
    if let Curve::Nurbs(n) = curve {
        breaks.extend(inside(n.knots()));
    }
    let mut pcurves = Vec::new();
    for u in edge.uses() {
        let UseGeom::Pcurve { curve: p, .. } = u.geom() else {
            return f64::INFINITY;
        };
        if let Curve2::Nurbs(n) = p {
            breaks.extend(inside(n.knots()));
        }
        pcurves.push((u.face().surface(), p));
    }
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut most = 0.0_f64;
    for (&a, &b) in breaks.iter().zip(breaks.iter().skip(1)) {
        let at = [0.0, 0.5, 1.0]
            .into_iter()
            .chain(PLACES)
            .map(|f| a + (b - a) * f);
        for t in at {
            let c = curve.point(t);
            for (s, p) in &pcurves {
                let off = (s.point(p.point(t)) - c).length();
                // a point that is not finite is not within any accuracy
                if off.is_nan() {
                    return f64::INFINITY;
                }
                most = most.max(off);
            }
        }
    }
    most
}

/// The round's points moved by `d` along its unit normals, over a box of its domain.
struct Moved<'a> {
    round: &'a Surface,
    d: f64,
    over: Extent2d,
}

impl SurfaceFnF64<3> for Moved<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn eval(&self, u: f64, v: f64) -> [f64; 3] {
        // the far sides are approached from inside
        let end = self.over.max();
        let side = |x: f64, end: f64| {
            if x >= end {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let uv = Point2::new(u, v);
        let sides = [side(u, end.x), side(v, end.y)];
        let Some(n) = self.round.normal(uv, sides) else {
            return [f64::NAN; 3];
        };
        let p = self.round.point(uv) + n.as_vec() * self.d;
        [p.x, p.y, p.z]
    }
}

/// `e` at the fraction `f` of it.
fn lerp(e: Extent1d, f: f64) -> f64 {
    e.min() + (e.max() - e.min()) * f
}
