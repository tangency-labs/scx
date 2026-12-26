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
//! That is proved on the face's own surface, whatever its kind: a net is not read
//! as the plane, cylinder or ball it may be, so the answer is one with nets promoted or not. Where a
//! face runs along the edge at its far end, as a bite tangent to the side beyond does, it may lean past
//! the tangent, and lines beside it come back into the part.
//!
//! **What of that is let by** ([`Past::within`]). Cut the part square to the edge, farther and farther out. Where
//! a face's outward normal is `e` past square to the edge, its line in that section moves out, square to
//! itself, by no more than `tan e` for each unit along the edge; where it is not past square, not at all. So
//! up to the end of the sweep the outline of the part moves out by no more than those, each times the
//! reach along the edge it holds over, added up over all the faces the sweep meets at that end. That
//! sum is to be within the approximation tolerance. It bounds how thick, across the edge, the
//! material is that the blend takes from a second stretch of a line; not how long that stretch is, which
//! may be as long as the face. The part's faces stand off what they should be by that thickness and
//! no more, however long it is.

use core::f64::consts::FRAC_PI_2;

use scx_brep::{Brep, EdgeId, Face, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, SurfaceError};

use super::{DIR_TOL, Hull};
use crate::InsertError;
use crate::on_edge::{face_edges, faces_of, span_along};

/// How far past the last face in its way the region is swept, of the section's width: its caps
/// stand clear in the air.
const CLEAR: f64 = 0.125;

/// The most pieces the faces of one end are cut into together to bound how far they lean out past it.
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
/// against it; of a curved face, in its middle), and its reach along the edge from the edge's start.
struct InWay<'a> {
    out: bool,
    /// Whether it bulges out of the part in its middle, which only chooses the route ([`Strip::run`]).
    bulges: bool,
    at: [f64; 2],
    /// A curved face, whose lean past the end is to be bounded.
    leans: Option<Leaning<'a>>,
}

/// A curved face at an end.
struct Leaning<'a> {
    s: &'a Surface,
    /// Its trim: a piece outside it is none of the face.
    trim: Option<Face<'a>>,
    uv: Extent2d,
    /// The direction out along the edge, in the sense of the surface's own normal.
    way: Vec3,
}

/// The rounding of an angle read from a cone's axis, added to its half angle; and that of the edge's
/// unit direction, which is far less.
const ROUNDING: f64 = 1e-14;

/// The rounding of a place along the edge read from the frames' and corners' coordinates, of their size.
const PLACED: f64 = 32.0 * f64::EPSILON;

/// Whether places read from coordinates of up to `size` are known along the edge to half of `tol`.
fn placed(size: f64, tol: f64) -> bool {
    size * PLACED <= 0.5 * tol
}

/// The largest magnitude of the three coordinates.
fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// How far `s` reaches along `du` over `r`, at most: its range there as it is written, rounded outward. Moved
/// into a frame of its own and back, as [`span_along`] reads a place, it could come out as nothing where a
/// coordinate's rounding is wider than the piece.
fn reach_over(s: &Surface, r: Extent2d, du: Vec3) -> Option<f64> {
    let range = s.range_along(du, r)?;
    Some((Ivl::from(range.hi) - Ivl::from(range.lo)).hi)
}

/// The curved faces the sweep meets at one end of an edge along `du`.
struct Past<'a> {
    du: Vec3,
    faces: Vec<Leaning<'a>>,
}

impl Past<'_> {
    /// How far, square to itself and to the edge, the outline of `face` moves out over the piece `r`
    /// (module docs), at most.
    fn moved(
        &self,
        face: &Leaning<'_>,
        r: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, InsertError> {
        let (s, way) = (face.s, face.way);
        if face
            .trim
            .is_some_and(|f| f.side_of_cell(r) == Some(UvSide::Outside))
        {
            return Ok(0.0);
        }
        let up = if matches!(s, Surface::Nurbs(_)) {
            budget.charge(1)?;
            s.normal_cone_over(r)
                .map(|(a, half)| fmath::atan2(a.cross(way).length(), a.dot(way)) + half)
        } else {
            match s.normal_angle_over(r, way, &mut |_| false, budget, stop) {
                Ok(angles) => angles.map(|[_, up]| up),
                Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => None,
            }
        };
        let past = up.map_or(f64::INFINITY, |up| up + ROUNDING - FRAC_PI_2);
        if past <= 0.0 {
            return Ok(0.0);
        }
        // (a quarter turn past it and more has no bound)
        let (true, Some(reach)) = (past < 1.0, reach_over(s, r, self.du)) else {
            return Ok(f64::INFINITY);
        };
        let (sin, cos) = Ivl::from(past).sin_cos();
        Ok((Ivl::from(reach) * (sin / cos)).hi)
    }

    /// Whether the outline is proved to move out by no more than `held` over all the faces together. The
    /// piece with the most is cut until it is, up to [`PIECES`] pieces in all.
    fn within(&self, held: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        let mut grids = Vec::new();
        let mut count = 0_usize;
        for face in &self.faces {
            let (lo, hi) = (face.uv.min(), face.uv.max());
            let cut = |axis: ParamAxis, lo: f64, hi: f64| {
                let mut at = face.s.piece_breaks(axis, lo, hi)?;
                at.insert(0, lo);
                at.push(hi);
                Some(at)
            };
            let (Some(us), Some(vs)) =
                (cut(ParamAxis::U, lo.x, hi.x), cut(ParamAxis::V, lo.y, hi.y))
            else {
                return Ok(false);
            };
            count = count.saturating_add((us.len() - 1).saturating_mul(vs.len() - 1));
            grids.push((face, us, vs));
        }
        if count > PIECES {
            return Ok(false);
        }
        let mut pieces: Vec<(f64, &Leaning<'_>, Extent2d)> = Vec::with_capacity(count);
        for (face, us, vs) in grids {
            for (a, b) in us.iter().zip(us.iter().skip(1)) {
                for (c, d) in vs.iter().zip(vs.iter().skip(1)) {
                    let Some(r) = Extent2d::from_bounds(*a, *c, *b, *d) else {
                        return Ok(false);
                    };
                    pieces.push((self.moved(face, r, budget, stop)?, face, r));
                }
            }
        }
        let plus = |a: f64, b: f64| round_up(a + b);
        while !(pieces.iter().fold(0.0, |sum, p| plus(sum, p.0)) <= held) {
            stop.check().map_err(|_| InsertError::Stopped)?;
            let by = |a: &(usize, f64), b: &(usize, f64)| a.1.total_cmp(&b.1);
            let most = pieces.iter().map(|p| p.0).enumerate().max_by(by);
            let (Some((most, _)), true) = (most, pieces.len() < PIECES) else {
                return Ok(false);
            };
            let (_, face, r) = pieces.swap_remove(most);
            // cut across the axis that leaves the less: along a ruling a cut gains nothing
            let mut best: Option<[(f64, Extent2d); 2]> = None;
            for [a, b] in halved(r).into_iter().flatten() {
                let now = [
                    (self.moved(face, a, budget, stop)?, a),
                    (self.moved(face, b, budget, stop)?, b),
                ];
                let sum = |x: &[(f64, Extent2d); 2]| (plus(x[0].0, x[1].0), x[0].0.min(x[1].0));
                if best.as_ref().is_none_or(|b| sum(&now) < sum(b)) {
                    best = Some(now);
                }
            }
            let Some(best) = best else {
                return Ok(false);
            };
            pieces.extend(best.map(|(t, r)| (t, face, r)));
        }
        Ok(true)
    }
}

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
        let away = super::outward_at(body, h, (v, body.vertex(v)?.point()))?;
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

    /// How `h` stands in the strip's way; `None` where it is not read to face one way along the edge: a
    /// plane by its normal, a curved face by the one in its middle, whose sense over the whole face is still
    /// to be proved ([`Past::within`]).
    fn in_way<'a>(&self, body: &'a Brep, h: FaceId, tol: f64) -> Option<InWay<'a>> {
        let face = body.face(h)?;
        let s = face.surface();
        if matches!(s, Surface::Plane(_)) {
            let x = face_edges(body, h).first().and_then(|x| body.edge(*x))?;
            let on = x.start().point();
            let n = super::outward_at(body, h, (x.start().id(), on))?;
            let slope = n.dot(self.du);
            if !(slope.abs() > DIR_TOL) {
                return None;
            }
            let at = self.corners.map(|c| (on - c).dot(n) / slope);
            return Some(InWay {
                out: slope > 0.0,
                bulges: false,
                at: [
                    at.into_iter().fold(f64::INFINITY, f64::min),
                    at.into_iter().fold(f64::NEG_INFINITY, f64::max),
                ],
                leans: None,
            });
        }
        let centre = match s {
            Surface::Cylinder(c) => Some(c.frame().origin()),
            Surface::Cone(c) => Some(c.frame().origin()),
            Surface::Sphere(c) => Some(c.frame().origin()),
            Surface::Torus(c) => Some(c.frame().origin()),
            _ => None,
        };
        if centre.is_some_and(|o| !placed(largest(o), tol)) {
            return None;
        }
        // (the lesser of two bounds: a uv box over a seam holds more than the face)
        let [mut lo, mut hi] = span_along(face, self.du, self.corners[0])?;
        if let Some(b) = face.bounding_box() {
            let [a, b] = b.span_along(self.corners[0], self.du);
            (lo, hi) = (lo.max(a), hi.min(b));
        }
        let (front, back) = (
            face.shell(FaceSide::Front).region().is_solid(),
            face.shell(FaceSide::Back).region().is_solid(),
        );
        if front == back {
            return None;
        }
        let uv = face.uv_enclosure().or_else(|| face.uv_cover())?;
        let mid = Point2::new(
            0.5 * (uv.min().x + uv.max().x),
            0.5 * (uv.min().y + uv.max().y),
        );
        let side = [Approach::Above; 2];
        let n = s.normal(mid, side)?;
        let bend = s.principal_curvatures(mid, side)?;
        // the outward normal's sense about the surface's, and the way read in the middle
        let sense = if front { -1.0 } else { 1.0 };
        let out = sense * n.as_vec().dot(self.du) > 0.0;
        let way = if out { self.du } else { -self.du } * sense;
        // bent away from its outward normal by more than the zone over the strip's width
        let width = (self.corners[1] - self.corners[0]).length();
        let bulges = bend.iter().any(|k| sense * k * width * width < -8.0 * tol);
        Some(InWay {
            out,
            bulges,
            at: [lo, hi],
            leans: Some(Leaning {
                s,
                trim: Some(face),
                uv,
                way,
            }),
        })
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
    // face of the part, twice or more; up to 256 pieces of the faces in the way at each end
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
        // so far from the origin that a place along the edge is lost in its rounding nothing is told
        let far_out = (body.faces().filter_map(Face::bounding_box))
            .flat_map(|b| [largest(b.min()), largest(b.max())])
            .chain(self.corners.map(largest))
            .fold(0.0, f64::max);
        if !placed(far_out, tol) {
            return Ok(None);
        }
        // the curved faces at the end the edge starts from, and at the other
        let [mut before, mut after] = [(); 2].map(|()| Past {
            du: self.du,
            faces: Vec::new(),
        });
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
                let Some(way) = self.in_way(body, h, tol) else {
                    return Ok(None);
                };
                // (whether an end bulges is read in its middle, which proves neither way: it is asked only
                // to leave an end to the other routes, never to take one)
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
                    after.faces.extend(way.leans);
                } else {
                    from = from.max(hi);
                    run[0] = f64::min(run[0], lo);
                    before.faces.extend(way.leans);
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
        // last, being the dearest: all the faces of an end together, those found on the way too
        let held = body.resolution().approx().mm();
        for end in [before, after] {
            if !end.within(held, budget, stop)? {
                return Ok(None);
            }
        }
        Ok(Some(run))
    }
}

#[cfg(test)]
mod tests;
