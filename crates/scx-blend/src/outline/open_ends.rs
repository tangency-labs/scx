// Written for solidcorex. Apache-2.0.
//! A blend kept on a far edge between end faces that curve (row `PF9129`: the bites cut into both
//! ends of a slab's side). The region is not cut by them: it is swept past each end into the air
//! beyond, and they cut the blend, as an open arc's end face cuts the region turned whole
//! ([`super::open_arc_clear`]).
//!
//! That takes what the blend of the edge takes and no more, where every line along the edge
//! leaves the part once at either end within the sweep. Read from the faces the sweep reaches:
//! each one's outward normal points out along the edge at its end, over the whole face, so none
//! lets a line back in, and those of the one end all lie before those of the other.

use scx_boolean::{BooleanError, analytic_reading};
use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{DIR_TOL, Hull};
use crate::InsertError;
use crate::on_edge::{face_edges, faces_of, span_along};

/// How far past the last face in its way the region is swept, of the section's width: its caps
/// stand clear in the air.
const CLEAR: f64 = 0.125;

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

    /// How `h` stands in the strip's way; `None` where its outward normal is not read to point one
    /// way along the edge over the whole of it.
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
        let read = match analytic_reading(face.surface(), body.resolution(), budget, stop) {
            Ok(read) => read.map(|r| r.surface),
            Err(BooleanError::Exhausted { limit }) => {
                return Err(Exhausted { limit }.into());
            }
            Err(BooleanError::Cancelled) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
        let surface = read.as_ref().unwrap_or_else(|| face.surface());
        let on = face_edges(body, h)
            .first()
            .and_then(|x| body.edge(*x))
            .map(|x| (x.start().point(), x.start().id()));
        let Some((on, n)) = on.and_then(|(p, v)| {
            // (the first reads planes and nets, the other the analytic faces)
            crate::free_cap::outward_at(body, h, v)
                .or_else(|| crate::cliff::outward_at(body, h, p))
                .map(|n| (p, n))
        }) else {
            return Ok(None);
        };
        let (o, across) = match surface {
            Surface::Plane(_) => {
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
            Surface::Cylinder(c) => {
                let a: Vec3 = c.frame().z().into();
                (c.frame().origin(), self.du - a * self.du.dot(a))
            }
            Surface::Sphere(s) => (s.frame().origin(), self.du),
            _ => return Ok(None),
        };
        // the normal is the radial, or its opposite where the face is hollow: it points one way
        // along the edge where the face stays on one side of its axis (or centre) that way
        let boxed = face.bounding_box();
        // (the lesser of two bounds: a uv box over a seam holds more than the face)
        let span = |d: Vec3, from: Point3| {
            let [lo, hi] = span_along(face, d, from)?;
            Some(boxed.map_or([lo, hi], |b| {
                let [a, b] = b.span_along(from, d);
                [lo.max(a), hi.min(b)]
            }))
        };
        let (Some(across), [Some(at), Some(side)]) = (
            across.normalized(),
            [
                span(self.du, self.corners[0]),
                across.normalized().and_then(|d| span(*d, o)),
            ],
        ) else {
            return Ok(None);
        };
        let across: Vec3 = *across;
        let radial = on - o;
        let radial = match surface {
            Surface::Cylinder(c) => {
                let a: Vec3 = c.frame().z().into();
                radial - a * radial.dot(a)
            }
            _ => radial,
        };
        // (the edge along the axis meets the face nowhere)
        if !(self.du.dot(across) > DIR_TOL) {
            return Ok(None);
        }
        let hollow = n.dot(radial) < 0.0;
        let out = match side {
            [lo, _] if lo >= -tol => !hollow,
            [_, hi] if hi <= tol => hollow,
            _ => return Ok(None),
        };
        Ok(Some(InWay {
            out,
            bulges: !hollow,
            at,
        }))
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
