// Written for solidcorex. Apache-2.0.
//! A blend kept on a far edge between end faces that curve (row `PF9129`: the bites cut into both
//! ends of a slab's side). The region is not cut by them: it is swept past each end into the air
//! beyond, and they cut the blend, as an open arc's end face cuts the region turned whole
//! ([`super::open_arc_clear`]).
//!
//! That takes what the blend of the edge takes and no more, where every line along the edge
//! leaves the part once at either end within the sweep. It does where, over the whole of each
//! face the sweep reaches, the outward normal points out along the edge at its end, so none lets a
//! line back in, and where those of the one end all lie before those of the other.
//!
//! That is proved on the face's own surface, whatever its kind ([`Strip::one_way`]): a net is not read
//! as the plane, cylinder or ball it may be, so the answer is one with nets promoted or not. Where a
//! face runs along the edge at its far end, as a bite tangent to the side beyond does, a line may come
//! back in behind it by what its slope past the tangent makes over its reach: that is bounded, and
//! must stay within the tolerance.

use core::f64::consts::FRAC_PI_2;

use scx_brep::{Brep, EdgeId, Face, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, SurfaceError};

use super::{DIR_TOL, Hull};
use crate::InsertError;
use crate::on_edge::{face_edges, faces_of, span_along, span_over};

/// How far past the last face in its way the region is swept, of the section's width: its caps
/// stand clear in the air.
const CLEAR: f64 = 0.125;

/// The most pieces a face is cut into to bound how far a line comes back in behind it.
const PIECES: usize = 256;

/// The section region's corners `P`, `F` and `Q` in space at the edge's start, the unit direction
/// of the edge from there, and its length. (A ball's arc from `F` to `Q` bends towards `P`, so
/// the region lies in the triangle.)
pub(super) struct Strip {
    pub(super) corners: [Point3; 3],
    pub(super) du: Vec3,
    pub(super) length: f64,
}

/// A face in the way of the strip: whether its outward normal points along the edge (else
/// against it), and its reach along the edge from the edge's start.
struct InWay {
    out: bool,
    /// Whether it bulges out of the part.
    bulges: bool,
    at: [f64; 2],
}

/// The rounding of an angle read from a cone's axis, added to its half angle.
const ROUNDING: f64 = 1e-14;

/// `r` cut in two across each of its axes, where it is wide enough to be.
fn halved(r: Extent2d) -> [Option<[Extent2d; 2]>; 2] {
    let (lo, hi) = (r.min(), r.max());
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let two = |a: Option<Extent2d>, b: Option<Extent2d>| Some([a?, b?]);
    [
        (lo.x < mid.x && mid.x < hi.x)
            .then(|| {
                two(
                    Extent2d::from_bounds(lo.x, lo.y, mid.x, hi.y),
                    Extent2d::from_bounds(mid.x, lo.y, hi.x, hi.y),
                )
            })
            .flatten(),
        (lo.y < mid.y && mid.y < hi.y)
            .then(|| {
                two(
                    Extent2d::from_bounds(lo.x, lo.y, hi.x, mid.y),
                    Extent2d::from_bounds(lo.x, mid.y, hi.x, hi.y),
                )
            })
            .flatten(),
    ]
}

/// Whether the end face `h` of the edge `e` faces out along it at the ends it stands at.
fn turns_to(body: &Brep, e: EdgeId, h: FaceId) -> Option<bool> {
    let mut met = false;
    for v in body.edge(e)?.ends() {
        if !super::faces_at(body, v).contains(&h) {
            continue;
        }
        met = true;
        let away = crate::free_cap::outward_at(body, h, v)
            .or_else(|| crate::cliff::outward_at(body, h, body.vertex(v)?.point()))?;
        let back = crate::runout::leaving(body, e, v)?;
        if !(away.dot(back) < -crate::crease::SMOOTH) {
            return Some(false);
        }
    }
    Some(met)
}

impl Strip {
    /// Whether `h` is not proved farther than `off` from the strip over `run`, along the edge or across
    /// it (below zero: how deep it may stand in it).
    fn reaches(&self, h: Face<'_>, run: [f64; 2], off: f64) -> bool {
        let boxed = h.bounding_box().map(|b| Hull::of_box(b.min(), b.max()));
        if boxed.is_some_and(|b| Hull::prism(&self.corners, self.du, &[run; 3]).apart(&b) >= off) {
            return false;
        }
        let [p, f, q] = self.corners;
        let apart = |n: Vec3, own: [f64; 2]| {
            span_along(h, n, p).is_some_and(|[lo, hi]| lo >= own[1] + off || hi <= own[0] - off)
        };
        let across = |d: Vec3| {
            self.du.cross(d).normalized().is_some_and(|n| {
                let n: Vec3 = *n;
                let at = [0.0, (f - p).dot(n), (q - p).dot(n)];
                let own = [
                    at.into_iter().fold(f64::INFINITY, f64::min),
                    at.into_iter().fold(f64::NEG_INFINITY, f64::max),
                ];
                apart(n, own)
            })
        };
        !(apart(self.du, run) || across(f - p) || across(q - p) || across(q - f))
    }

    /// How `h` stands in the strip's way; `None` where its outward normal is not proved to point one
    /// way along the edge over the whole of it ([`Strip::one_way`]).
    fn in_way(
        &self,
        body: &Brep,
        h: FaceId,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<InWay>, InsertError> {
        let Some(face) = body.face(h) else {
            return Ok(None);
        };
        if matches!(face.surface(), Surface::Plane(_)) {
            let on = face_edges(body, h).first().and_then(|x| body.edge(*x));
            let Some((on, n)) = on.and_then(|x| {
                let v = x.start();
                Some((v.point(), crate::free_cap::outward_at(body, h, v.id())?))
            }) else {
                return Ok(None);
            };
            let slope = n.dot(self.du);
            if !(slope.abs() > DIR_TOL) {
                return Ok(None);
            }
            let at = self.corners.map(|c| (on - c).dot(n) / slope);
            return Ok(Some(InWay {
                out: slope > 0.0,
                bulges: false,
                at: [
                    at.into_iter().fold(f64::INFINITY, f64::min),
                    at.into_iter().fold(f64::NEG_INFINITY, f64::max),
                ],
            }));
        }
        // (the lesser of two bounds: a uv box over a seam holds more than the face)
        let Some([mut lo, mut hi]) = span_along(face, self.du, self.corners[0]) else {
            return Ok(None);
        };
        if let Some(b) = face.bounding_box() {
            let [a, b] = b.span_along(self.corners[0], self.du);
            (lo, hi) = (lo.max(a), hi.min(b));
        }
        let Some((out, bulges)) = self.one_way(face, tol, budget, stop)? else {
            return Ok(None);
        };
        Ok(Some(InWay {
            out,
            bulges,
            at: [lo, hi],
        }))
    }

    /// Whether the curved `face` faces out along the edge (else against it), and whether it bulges out
    /// of the part; `None` where neither way is proved.
    ///
    /// On a piece of the face whose normals are all within a quarter turn of the way, no line along
    /// the edge comes back in. On one where they may be `e` past it, the face falls away across the
    /// edge by `tan e` for each unit along it at most, so what stands behind it on a line that left the
    /// part is no thicker than its reach along the edge times that. These, added up over the pieces, are to
    /// be within `tol`; the piece with the most is cut until they are, [`PIECES`] at most.
    fn one_way(
        &self,
        face: Face<'_>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(bool, bool)>, InsertError> {
        let s = face.surface();
        let (front, back) = (
            face.shell(FaceSide::Front).region().is_solid(),
            face.shell(FaceSide::Back).region().is_solid(),
        );
        let Some(uv) = face.uv_enclosure().or_else(|| face.uv_cover()) else {
            return Ok(None);
        };
        let mid = Point2::new(
            0.5 * (uv.min().x + uv.max().x),
            0.5 * (uv.min().y + uv.max().y),
        );
        let side = [Approach::Above; 2];
        let (Some(n), Some(bend), true) = (
            s.normal(mid, side),
            s.principal_curvatures(mid, side),
            front != back,
        ) else {
            return Ok(None);
        };
        // the outward normal's sense about the surface's, and the way read in the middle, to be proved
        let sense = if front { -1.0 } else { 1.0 };
        let out = sense * n.as_vec().dot(self.du) > 0.0;
        let way = if out { self.du } else { -self.du } * sense;
        // bent away from its outward normal by more than the zone over the strip's width
        let width = (self.corners[1] - self.corners[0]).length();
        let bulges = bend.iter().any(|k| sense * k * width * width < -8.0 * tol);

        let cut = |axis: ParamAxis, lo: f64, hi: f64| {
            let mut at = s.piece_breaks(axis, lo, hi)?;
            at.insert(0, lo);
            at.push(hi);
            Some(at)
        };
        let (lo, hi) = (uv.min(), uv.max());
        let (Some(us), Some(vs)) = (cut(ParamAxis::U, lo.x, hi.x), cut(ParamAxis::V, lo.y, hi.y))
        else {
            return Ok(None);
        };
        // how thick a stretch of the part may stand behind the piece `r` on a line (module docs)
        let behind = |r: Extent2d, budget: &mut Budget| -> Result<f64, InsertError> {
            if face.side_of_cell(r) == Some(UvSide::Outside) {
                return Ok(0.0);
            }
            let up = if matches!(s, Surface::Nurbs(_)) {
                budget.charge(1)?;
                s.normal_cone_over(r).map(|(a, half)| {
                    fmath::atan2(a.cross(way).length(), a.dot(way)) + half + ROUNDING
                })
            } else {
                match s.normal_angle_over(r, way, &mut |_| false, budget, stop) {
                    Ok(angles) => angles.map(|[_, up]| up),
                    Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                    Err(_) => None,
                }
            };
            let past = up.map_or(f64::INFINITY, |up| up - FRAC_PI_2);
            if past <= 0.0 {
                return Ok(0.0);
            }
            let reach = span_over(s, r, self.du, self.corners[0]).map(|[a, b]| b - a);
            Ok(match reach {
                Some(reach) if past < 1.0 => reach * fmath::tan(past),
                _ => f64::INFINITY,
            })
        };
        let mut pieces: Vec<(f64, Extent2d)> = Vec::new();
        for (a, b) in us.iter().zip(us.iter().skip(1)) {
            for (c, d) in vs.iter().zip(vs.iter().skip(1)) {
                if let Some(r) = Extent2d::from_bounds(*a, *c, *b, *d) {
                    pieces.push((behind(r, budget)?, r));
                }
            }
        }
        if pieces.is_empty() {
            return Ok(None);
        }
        while !(pieces.iter().map(|(t, _)| t).sum::<f64>() <= tol) {
            stop.check().map_err(|_| InsertError::Stopped)?;
            let by = |a: &(usize, f64), b: &(usize, f64)| a.1.total_cmp(&b.1);
            let most = pieces.iter().map(|p| p.0).enumerate().max_by(by);
            let (Some((most, _)), true) = (most, pieces.len() < PIECES) else {
                return Ok(None);
            };
            let (_, r) = pieces.swap_remove(most);
            // cut across the axis that leaves the less: along a ruling a cut gains nothing
            let mut best: Option<[(f64, Extent2d); 2]> = None;
            for halves in halved(r).into_iter().flatten() {
                let [a, b] = halves;
                let now = [(behind(a, budget)?, a), (behind(b, budget)?, b)];
                let sum = |x: &[(f64, Extent2d); 2]| (x[0].0 + x[1].0, x[0].0.min(x[1].0));
                if best.as_ref().is_none_or(|b| sum(&now) < sum(b)) {
                    best = Some(now);
                }
            }
            let Some(best) = best else {
                return Ok(None);
            };
            pieces.extend(best);
        }
        Ok(Some((out, bulges)))
    }

    /// The run along the edge, from its start, that the region is swept over (module docs): past
    /// the `ends`, its end faces, and every other face in its way, into clear air. `None` where
    /// that is not read. `sides` are the blend's two faces and the one across the far edge: they
    /// bound the strip and stand in no line's way.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: PF9129: on a blend that keeps its far edge between curved ends only: the reach of each
    // face of the part, twice or more; a structure test of each net in the way
    pub(super) fn run(
        &self,
        body: &Brep,
        (e, far): (EdgeId, EdgeId),
        ends: &[FaceId],
        sides: [FaceId; 3],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, InsertError> {
        let [p, f, q] = self.corners;
        let clear = CLEAR * (f - p).length().max((q - p).length()).max((q - f).length());
        let mut met: Vec<FaceId> = Vec::new();
        let mut now: Vec<FaceId> = ends.to_vec();
        now.sort_unstable();
        now.dedup();
        // the last face of the one end, and the first of the other: the edge's stretch between
        // them, where the section is the part's own
        let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
        let mut run = [0.0, self.length];
        while !now.is_empty() {
            for h in now.drain(..) {
                budget.charge(1)?;
                let Some(way) = self.in_way(body, h, tol, budget, stop)? else {
                    return Ok(None);
                };
                // a bulging end carried on past its corner runs through the part, and where one turns
                // out past the edge's end the part goes on there: where the blend stops at those is
                // the other routes' to say ([`crate::runout`], row PF9226)
                if ends.contains(&h) && (way.bulges || !turns_to(body, e, h).is_some_and(|to| to)) {
                    return Ok(None);
                }
                let [lo, hi] = way.at;
                if way.out {
                    to = to.min(lo);
                    run[1] = f64::max(run[1], hi);
                } else {
                    from = from.max(hi);
                    run[0] = f64::min(run[0], lo);
                }
                met.push(h);
            }
            if !(from + tol < to) {
                return Ok(None);
            }
            let swept = [run[0] - clear, run[1] + clear];
            budget.charge(body.faces().len() as u64 / 16)?;
            now.extend(
                body.faces()
                    .filter(|h| !sides.contains(&h.id()) && !met.contains(&h.id()))
                    .filter(|h| self.reaches(*h, swept, -tol))
                    .map(Face::id),
            );
        }
        let run = [run[0] - clear, run[1] + clear];
        // the blend's two faces are bounded in the strip by the faces met and no other: a wall that
        // stands up from one there would lose its foot
        let [kept, off, _] = sides;
        for x in [kept, off].into_iter().flat_map(|f| face_edges(body, f)) {
            if x == e || x == far {
                continue;
            }
            for h in faces_of(body, x) {
                if !sides.contains(&h)
                    && !met.contains(&h)
                    && body.face(h).is_none_or(|h| self.reaches(h, run, tol))
                {
                    return Ok(None);
                }
            }
        }
        Ok(Some(run))
    }
}
