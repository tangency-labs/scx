// Written for solidcorex. Apache-2.0.
//! A chamfer carried from a straight edge over a round, under a wall that leaves nothing of it
//! inside, or nothing of some of it (#3630).
//!
//! **The shape.** The edges of a wall N1 chamfered along a plane, over the round at that plane's end
//! and down the face behind it. Where N1 stands square to the round's axis every part of the chamfer
//! has one angle and is a plane or a cone. Where it leans, the angle between N1 and the round changes
//! along the round, the part there is a net between its two feet (a [`Section::Chord`]), and so may the
//! parts beside it be.
//!
//! **The event.** Moved in by the wall `d`, a part closes in the section where the insets of the two
//! walls beside it meet on its own inset or inside it, as a strip's do ([`crate::strip`]). With one
//! angle they all close at one wall. With the angle changing each section closes at its own: for a
//! chamfer of leg `c` between planes at the angle `θ` at `c cos(θ/2) / (1/sin(θ/2) - 1)`. So there are
//! walls that close the part at one end of the round and leave the other's open, and the part along
//! the round then ends in a tip between the insets of its walls.
//!
//! **What is built.** The run, every part of it, is deleted in one edit: one part alone leaves its
//! neighbour's end open, which no wall closes. What is left is offset, `W0`. Where every part is gone
//! `W0` is the offset. Otherwise what the parts left still take is cut from it: the offset is
//! `W0 ∩ K`, where `K` is the body with the run moved in by `d` and every other face by less, `e < d`.
//! A point of `W0` stands `d` off every face that is not the run's, so inside each of those of `K`, and
//! of the run's faces `K` holds the insets by `d` themselves. How the parts end on one another, and
//! where the tip is, is then the Boolean's to find, and no face of `K` closes: with `e` small enough the
//! run's insets are wide everywhere.
//!
//! `e` is read from the sections: one with the ridge at height `h0` over the run's face, the wedge's
//! normals adding up to it with the weights `a` and `b`, is open for `e < (h0 + d) / (a + b)`. The least
//! of those, less a part of it ([`ROOM`]), is taken. It is kept near `d`, since each part's inset has to
//! run on over its rails by what `d - e` uncovers.
//!
//! **Which parts are gone.** A plane strip or a cone's sector by its closed form ([`crate::strip`]). A
//! net by a certified lower bound of the distance of `W0` from it ([`crate::lens::keeps_clear`]), on a
//! limited search: a wall that just closes a net leaves so little room that the bound costs more than
//! the cut does, and the cut is right either way.
//!
//! The sections of a net choose the route and prove nothing: they are read at stations, with the
//! walls' tangent planes at its feet.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, Fact, Incidences, boolean_given, uncontacted};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, Entity, Face, FaceId, FaceSide, Origin, Use, UseGeom};
use scx_local::blend::{smooth_between, stored_supports};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

use crate::drop::Dropped;
use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};
use crate::extinct::{Halfspace, one_sided};
use crate::join::{Join, Offset};
use crate::strip::{neighbour, rail_from, ridge_outside};

/// How much of the way to where the run would close the other faces of `K` go (module docs).
const ROOM: f64 = 0.95;

/// How many equal steps along a net its sections are read at.
const STEPS: u32 = 16;

/// The most boxes the search for a net's distance from one face of the offset may take.
const SEARCH: u64 = 1 << 14;

/// The chamfer runs that an inward offset closes, in part or whole ([`closing`]).
#[derive(Clone, Debug, Default)]
pub(crate) struct Bevels {
    /// Every part of them.
    pub(crate) faces: BTreeSet<FaceId>,
    /// The faces beside them, along their rails.
    pub(crate) walls: BTreeSet<FaceId>,
    /// The parts not gone by their closed form.
    left: BTreeSet<FaceId>,
    /// How far in the other faces of `K` go, in millimetres.
    others: f64,
}

/// A part of a chamfer: a face of four edges, each shared with one other face.
#[derive(Clone, Copy, Debug)]
struct Part {
    face: FaceId,
    /// The faces across its rails.
    walls: [FaceId; 2],
    rails: [EdgeId; 2],
    ends: [EdgeId; 2],
}

/// A section across a part: how high the ridge of the walls beside it stands over it, and how fast
/// that falls as all three move in.
#[derive(Clone, Copy, Debug)]
struct Room {
    ridge: f64,
    /// `a + b` of the module docs.
    weights: f64,
    /// How wide the face is between its walls for each unit the ridge stands over it.
    spread: f64,
}

impl Room {
    /// The section of a face `p` between walls `n1` and `n2`; `None` where it is no chamfer's: a rail
    /// not convex, or the walls not on both sides of `p`'s normal.
    fn of(p: Halfspace, n1: Halfspace, n2: Halfspace, tol: f64) -> Option<Self> {
        if rail_from(p, n1, n2)? >= -tol || rail_from(p, n2, n1)? >= -tol {
            return None;
        }
        let ridge = ridge_outside(p, n1, n2, 0.0)?;
        let weights = 1.0 + ridge - ridge_outside(p, n1, n2, 1.0)?;
        let run = |n: Vec3| p.outward.dot(n) / p.outward.cross(n).length();
        let spread = run(n1.outward) + run(n2.outward);
        spread.is_finite().then_some(Self {
            ridge,
            weights,
            spread,
        })
    }

    /// Whether the section, all of it moved in by `d`, is no wider than `tol` between its walls. An
    /// offset face by face holds a face that is wider.
    fn closes(self, d: f64, tol: f64) -> bool {
        (self.ridge - d * (self.weights - 1.0)) * self.spread <= tol
    }

    /// How far in the walls may go with the face moved in by `d` before the section closes.
    fn walls_reach(self, d: f64) -> f64 {
        (self.ridge + d) / self.weights
    }
}

/// Whether `face` is a chamfer kept as the net between its feet.
fn is_chord(face: Face<'_>) -> bool {
    let Surface::Procedural(p) = face.surface() else {
        return false;
    };
    matches!(p.definition(), Definition::Blend(b) if b.base().blend().section() == Section::Chord)
}

/// The two pairs of opposite edges of face `f` with the faces across them, where it has one loop of
/// four edges, each shared with one other face, and is solid on one side.
fn sides(body: &Brep, f: FaceId) -> Option<[[(EdgeId, FaceId); 2]; 2]> {
    if !one_sided(body, f) {
        return None;
    }
    let mut loops = body.face(f)?.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let mut uses = lp.uses();
    let mut side = || {
        let e = uses.next()?.edge().id();
        Some((e, neighbour(body, f, e)?))
    };
    let (a, b, c, d) = (side()?, side()?, side()?, side()?);
    uses.next().is_none().then_some([[a, c], [b, d]])
}

impl Part {
    fn new(face: FaceId, rails: [(EdgeId, FaceId); 2], ends: [(EdgeId, FaceId); 2]) -> Self {
        Self {
            face,
            walls: rails.map(|r| r.1),
            rails: rails.map(|r| r.0),
            ends: ends.map(|r| r.0),
        }
    }

    /// The net `f` as a part, its rails the edges its definition's supports lie across.
    fn of_chord(body: &Brep, f: FaceId) -> Option<Self> {
        if !is_chord(body.face(f)?) {
            return None;
        }
        let supports = stored_supports(body, f)?;
        let [x, y] = sides(body, f)?;
        let on = |pair: [(EdgeId, FaceId); 2]| pair.iter().all(|s| supports.contains(&s.1));
        match (on(x), on(y)) {
            (true, false) => Some(Self::new(f, x, y)),
            (false, true) => Some(Self::new(f, y, x)),
            _ => None,
        }
    }

    /// The part beside this one across its end `e`, which it runs on into smoothly: a net, or a plane or
    /// cone reached by one of its own ends, between the same walls or walls these run on into smoothly.
    /// A face the chamfer ends on stands across it, so it is none.
    fn next(self, body: &Brep, e: EdgeId, cx: &mut Cx<'_>) -> Result<Option<Self>, OffsetError> {
        let Some(g) = neighbour(body, self.face, e) else {
            return Ok(None);
        };
        let flat = || {
            matches!(
                body.face(g)?.surface(),
                Surface::Plane(_) | Surface::Cone(_)
            )
            .then_some(())?;
            let [x, y] = sides(body, g)?;
            let by = |pair: [(EdgeId, FaceId); 2]| pair.iter().any(|s| s.0 == e);
            Some(if by(x) {
                Self::new(g, y, x)
            } else {
                Self::new(g, x, y)
            })
        };
        let Some(mut part) = Self::of_chord(body, g).or_else(flat) else {
            return Ok(None);
        };
        if !part.ends.contains(&e) {
            return Ok(None);
        }
        // the walls of the two in one order: a corner of `e` lies on one wall of each
        if part.walls[0] == self.walls[1] || part.walls[1] == self.walls[0] {
            part.walls.reverse();
            part.rails.reverse();
        }
        let mut same = 0;
        for (a, b) in self.walls.into_iter().zip(part.walls) {
            same += usize::from(a == b);
            if a != b && !runs_on(body, a, b, cx)? {
                return Ok(None);
            }
        }
        Ok((same > 0 && runs_on(body, self.face, g, cx)?).then_some(part))
    }

    /// The sections across it: a net's at stations along it, any other's one at the middles of its rails.
    fn rooms(
        self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Room>, OffsetError> {
        let (Some(face), [Some(a), Some(b)]) =
            (body.face(self.face), self.walls.map(|w| body.face(w)))
        else {
            return Ok(Vec::new());
        };
        let feet: Vec<[Point2; 2]> = match face.surface() {
            Surface::Procedural(p) => {
                let (Some(uv), v) = (face.uv_box(), p.net().domain().y_interval()) else {
                    return Ok(Vec::new());
                };
                let along = |i: u32| {
                    uv.x_min() + (uv.x_max() - uv.x_min()) * f64::from(i) / f64::from(STEPS)
                };
                let first = self.rail_use(face, 0).and_then(middle);
                let flip = first.is_some_and(|m| (m.y - v.max()).abs() < (m.y - v.min()).abs());
                let ends = if flip {
                    [v.max(), v.min()]
                } else {
                    [v.min(), v.max()]
                };
                (0..=STEPS)
                    .map(|i| ends.map(|y| Point2::new(along(i), y)))
                    .collect()
            }
            _ => [0, 1]
                .map(|k| self.rail_use(face, k).and_then(middle))
                .into_iter()
                .collect::<Option<Vec<_>>>()
                .and_then(|m| <[Point2; 2]>::try_from(m).ok())
                .into_iter()
                .collect(),
        };
        let mut rooms = Vec::new();
        for [f0, f1] in feet {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            let (p, q) = (face.surface().point(f0), face.surface().point(f1));
            let Some(own) = outward(face, f0.lerp(f1, 0.5)) else {
                continue;
            };
            let (Some(n1), Some(n2)) = (
                outward_near(a, p, budget, stop)?,
                outward_near(b, q, budget, stop)?,
            ) else {
                continue;
            };
            let at = |origin, outward| Halfspace { origin, outward };
            rooms.extend(Room::of(at(p, own), at(p, n1), at(q, n2), tol));
        }
        Ok(rooms)
    }

    fn rail_use(self, face: Face<'_>, k: usize) -> Option<Use<'_>> {
        let rail = *self.rails.get(k)?;
        face.uses().find(|u| u.edge().id() == rail)
    }
}

/// Whether face `a` is shown to run on smoothly into `b`; a proof that runs out of work shows nothing.
fn runs_on(body: &Brep, a: FaceId, b: FaceId, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
    match smooth_between(body, a, b, cx) {
        Err(e) if e.kind() == ErrorKind::Exhausted => Ok(false),
        smooth => smooth.map_err(OffsetError::Local),
    }
}

/// The parameters of the middle of `u` on its face.
fn middle(u: Use<'_>) -> Option<Point2> {
    match u.geom() {
        UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
        UseGeom::Point(_) => None,
    }
}

/// The normal of `face` at `uv`, out of the solid.
fn outward(face: Face<'_>, uv: Point2) -> Option<Vec3> {
    let n = face.surface().normal(uv, [Approach::Above; 2])?.as_vec();
    Some(if face.shell(FaceSide::Back).region().is_solid() {
        n
    } else {
        -n
    })
}

/// The normal of `face` at its surface's foot of `p`, out of the solid.
fn outward_near(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, OffsetError> {
    match face.surface().invert(p, None, None, budget, stop) {
        Ok(foot) => Ok(outward(face, foot.foot().at)),
        Err(e) => match e.kind() {
            ErrorKind::Cancelled => Err(OffsetError::Stopped),
            ErrorKind::Exhausted => Err(OffsetError::Exhausted),
            _ => Ok(None),
        },
    }
}

/// The runs of `body` with a net among their parts that its offset by `asks` closes anywhere along
/// them (module docs), every face of a run and of its walls moved in by one distance. `gone` are the
/// strips and sectors empty by their closed form ([`crate::strip::eliminated`]). `None` where there
/// is no such run.
///
/// perf: a face that is no chord net costs its surface's kind, and a net that does not close its
/// sections, where no strip closes either.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; [`OffsetError::Local`] from the reading of
/// how one face runs on into the next.
pub(crate) fn closing(
    body: &Brep,
    asks: &[(FaceId, Length)],
    gone: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Bevels>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let moved: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, -d.mm())).collect();
    let mut seen = BTreeSet::new();
    let mut out = Bevels {
        others: f64::INFINITY,
        ..Bevels::default()
    };
    let mut budget = cx.budget();
    for (&f, &d) in moved.iter().filter(|m| *m.1 > 0.0) {
        if seen.contains(&f) {
            continue;
        }
        let Some(first) = Part::of_chord(body, f) else {
            continue;
        };
        let mut rooms = first.rooms(body, tol, &mut budget, cx.stop)?;
        let mut closes = rooms.iter().any(|r| r.closes(d, tol));
        // perf: where nothing closes no part beside is looked for
        if !closes && gone.is_empty() {
            continue;
        }
        seen.insert(f);
        let (mut run, mut todo) = (vec![first], vec![first]);
        while let Some(part) = todo.pop() {
            for e in part.ends {
                cx.stop.check().map_err(|_| OffsetError::Stopped)?;
                if let Some(next) = part.next(body, e, cx)?
                    && seen.insert(next.face)
                {
                    let more = next.rooms(body, tol, &mut budget, cx.stop)?;
                    closes |= more.iter().any(|r| r.closes(d, tol));
                    rooms.extend(more);
                    run.push(next);
                    todo.push(next);
                }
            }
        }
        let with = |f: &FaceId| moved.get(f).is_some_and(|&x| x == d);
        if !run
            .iter()
            .all(|p| with(&p.face) && p.walls.iter().all(with))
            || !(closes || run.iter().any(|p| gone.contains(&p.face)))
        {
            continue;
        }
        out.others = (rooms.iter())
            .map(|r| r.walls_reach(d) * ROOM)
            .fold(out.others.min(d * ROOM), f64::min);
        out.faces.extend(run.iter().map(|p| p.face));
        out.walls.extend(run.iter().flat_map(|p| p.walls));
        out.left
            .extend(run.iter().map(|p| p.face).filter(|f| !gone.contains(f)));
    }
    Ok((!out.faces.is_empty()).then_some(out))
}

impl Bevels {
    /// The refusal of what does not build where these runs close: it names their parts, the ones that
    /// were not gone by themselves first.
    fn refused(&self) -> OffsetError {
        let rest = self.faces.difference(&self.left);
        let faces: Vec<FaceId> = self.left.iter().chain(rest).copied().collect();
        let cause = (faces.first())
            .map(|&face| TopologyCause::Gap(scx_local::GapCause::FaceCloses { face }));
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, cause })
    }

    /// `e` with a refusal of the geometry named for the runs ([`Bevels::refused`]); a stop, a spent
    /// budget and a defect keep their own names.
    pub(crate) fn named(&self, e: OffsetError) -> OffsetError {
        match e.kind() {
            ErrorKind::Refused | ErrorKind::Unsupported => self.refused(),
            _ => e,
        }
    }

    /// `made`, the offset of `body` without the faces `dropped` by `distance`, its changes from `body`,
    /// less what the parts of the runs that are not gone still take (module docs). `opened` are the
    /// faces left where they are.
    ///
    /// # Errors
    ///
    /// [`OffsetUnsupported::TopologyChanges`] naming the runs where `K` or the cut is refused;
    /// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`]; a step's defect.
    pub(crate) fn cut(
        &self,
        body: &Brep,
        opened: &BTreeSet<FaceId>,
        dropped: &Dropped,
        distance: Length,
        made: Done<Offset>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        let wall = -distance.mm();
        let mut gone = true;
        for &f in &self.left {
            gone = gone && crate::lens::keeps_clear(body, f, wall, &made.body, SEARCH, cx)?;
        }
        if gone {
            return Ok(made);
        }
        let rest = Dropped {
            faces: dropped.faces.difference(&self.faces).copied().collect(),
            first: dropped.first.difference(&self.faces).copied().collect(),
            run_on: dropped.run_on.clone(),
            strips: BTreeMap::new(),
            bevels: None,
        };
        let source = if rest.is_empty() {
            None
        } else {
            Some(crate::drop::delete(body, &rest, cx).map_err(|e| self.named(e))?)
        };
        let from = source.as_ref().map_or(body, |s| &s.body);
        let asks: Vec<(FaceId, Length)> = from
            .faces()
            .map(Face::id)
            .filter(|f| !opened.contains(f))
            .map(|f| {
                let by = if self.faces.contains(&f) {
                    wall
                } else {
                    self.others
                };
                (f, Length::from_mm(-by))
            })
            .collect();
        let wide = crate::join::offset_faces_opened(from, &asks, opened, Join::Extend, cx)
            .map_err(|e| self.named(e))?
            .done;
        let came = match source {
            Some(s) => s.changes.then(wide.changes, &wide.body, |o| o),
            None => wide.changes,
        };
        let facts: Incidences = opened
            .iter()
            .filter(|&&o| made.body.face(o).is_some() && wide.body.face(o).is_some())
            .map(|&o| Fact::FaceOnFace { a: o, b: o })
            .collect();
        let cut = boolean_given(&made.body, &wide.body, BooleanOp::Intersect, &facts, cx)
            .map_err(OffsetError::Boolean)
            .map_err(|e| self.named(e))?;
        uncontacted(&cut)
            .map_err(OffsetError::Boolean)
            .map_err(|e| self.named(e))?;
        let mut done = made.then(cut.kind());
        done.report.extend(wide.report);
        // What is taken from `K` is named for what it stands for in `body`: a part of the run moved.
        done.changes = crate::shell::operands_as(done.changes, |x| {
            let from = match x {
                Entity::Face(f) => came.faces.origins(f),
                Entity::Edge(e) => came.edges.origins(e),
                Entity::Vertex(v) => came.vertices.origins(v),
                Entity::Region(_) | Entity::Shell(_) => return vec![Origin::Free],
            };
            match from {
                Some(o) => o.iter().copied().collect(),
                None => vec![Origin::of(x).unwrap_or(Origin::Free)],
            }
        });
        Ok(done)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::fmath::{cos, sin};

    use super::*;

    /// The section of a chamfer of leg `c` between planes at the angle `angle` in the material: its
    /// walls' normals `angle` short of half a turn apart, its own halfway.
    fn bevel(angle: f64, c: f64) -> Option<Room> {
        let half = angle / 2.0;
        // the ridge at the origin, the material below it
        let wall = |side: f64| Vec3::new(side * cos(half), 0.0, sin(half));
        let foot = |side: f64| Point3::new(side * c * sin(half), 0.0, -c * cos(half));
        let at = |origin, outward| Halfspace { origin, outward };
        Room::of(
            at(foot(1.0), Vec3::new(0.0, 0.0, 1.0)),
            at(foot(1.0), wall(1.0)),
            at(foot(-1.0), wall(-1.0)),
            1e-5,
        )
    }

    /// The wall that closes a chamfer, against the formula of the module docs.
    #[test]
    fn a_section_closes_at_the_wall_of_the_formula() {
        for degrees in [60.0_f64, 85.0, 90.0, 95.0, 140.0] {
            let (half, c) = (degrees.to_radians() / 2.0, 0.6);
            let limit = c * cos(half) / (1.0 / sin(half) - 1.0);
            let room = bevel(degrees.to_radians(), c).unwrap();
            assert!(!room.closes(limit - 1e-4, 1e-5), "{degrees}");
            assert!(room.closes(limit, 1e-5), "{degrees}");
            assert!(room.closes(2.0 * limit, 1e-5), "{degrees}");
            // the walls go in with the face up to the limit, and less far than it from there on
            assert!((room.walls_reach(limit) - limit).abs() < 1e-12, "{degrees}");
            assert!(room.walls_reach(0.5 * limit) > 0.5 * limit, "{degrees}");
            assert!(room.walls_reach(2.0 * limit) < 2.0 * limit, "{degrees}");
        }
    }

    /// A face wider than the resolution is open, however little the ridge stands over it.
    #[test]
    fn a_section_is_open_while_its_face_is_wider_than_the_resolution() {
        let (half, c) = (45.0_f64.to_radians(), 0.6);
        let limit = c * cos(half) / (1.0 / sin(half) - 1.0);
        let room = bevel(2.0 * half, c).unwrap();
        // its width falls by 2 (√2 - 1) for each unit of the wall
        let width = |d: f64| 2.0 * (limit - d) * (core::f64::consts::SQRT_2 - 1.0);
        for d in [limit - 1.3e-5, limit - 1.2e-5, limit - 5e-6] {
            assert_eq!(room.closes(d, 1e-5), width(d) <= 1e-5, "{d}");
        }
        assert!(width(limit - 1.3e-5) > 1e-5 && width(limit - 1.2e-5) < 1e-5);
    }

    /// Walls that meet in a groove, or on one side of the face, are no chamfer's.
    #[test]
    fn a_section_of_another_shape_is_none() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let at = |x: f64, outward| Halfspace {
            origin: Point3::new(x, 0.0, 0.0),
            outward,
        };
        let (right, left) = (Vec3::new(0.8, 0.0, 0.6), Vec3::new(-0.8, 0.0, 0.6));
        assert!(Room::of(at(0.0, up), at(1.0, right), at(-1.0, left), 1e-5).is_some());
        assert!(Room::of(at(0.0, up), at(1.0, left), at(-1.0, right), 1e-5).is_none());
        assert!(Room::of(at(0.0, up), at(1.0, right), at(2.0, right), 1e-5).is_none());
    }
}
