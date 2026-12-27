// Written for solidcorex. Apache-2.0.
//! The faces, edges and vertices a search is over, and the least places of a pair of them.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::super::{Part, ROUND, scale, trim};
use super::Work;
use super::area::{Sheet, Strip, circle_about, feet_of, overlap, strips_of};
use super::cover::{Ground, Rim, Trimmed};
use super::knots::Over;
use super::least::{Ask, Field, Halt, Low, Param, Room, hunt};
use super::rate::{Cover, Track, Way};
use super::section::{Meet, Reach, Shared};
use super::shape::Shape;
use super::slide::{Slide, Stand, slide};
use super::tie::{self, Tie};
use super::{Run, RunSide, is_collapsed};
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::reads::outward_normal_near;

/// The roundings a place built from closed forms may be off by, on the size of the coordinates.
pub(super) const SLACK: f64 = 64.0 * ROUND;

/// A face, edge or vertex a search is over.
pub(super) struct Patch<'a> {
    pub(super) entity: Entity,
    ground: Ground<'a>,
    shape: Option<Shape>,
    pub(super) bx: Extent3d,
    /// How far the faces' own trims may stand off the edge, or the edges off the vertex.
    stray: f64,
    /// How far it stands off the faces beside it: an edge as it is stored, and a vertex off its edges
    /// and those off their faces. For a face the most of its own: a point of its rim is nearer than
    /// the next face by up to that. (A rim that closes and a seam hold their own ends, so what a
    /// vertex stands off those is no part of its `stray`.)
    stands: f64,
    /// The most an edge or a vertex of a face may stand off its faces or edges.
    rims: f64,
    /// Whether the faces are smooth there: a seam, or a vertex on one, at a pole or where a circle
    /// closes. It is no place of its own, but one stored off the face may be the nearest point.
    mark: bool,
    /// The smooth face a mark is on, whose normal it has where it touches. None for one on a sharp
    /// edge.
    on_face: Option<FaceId>,
    /// The shapes of an edge's faces, those not searched among them.
    beside: Vec<(FaceId, Shape)>,
    /// The parameter of a point inside an edge where it bends sharply.
    kink: Option<f64>,
    /// Whether an edge leaves the point that may turn away within a rounding of it (a spline), so
    /// that its direction there does not tell where it goes.
    turns: bool,
}

/// One side of a search.
pub(super) struct Side<'a> {
    pub(super) body: &'a Brep,
    /// The faces searched, in order.
    pub(super) faces: &'a [FaceId],
    pub(super) patches: Vec<Patch<'a>>,
    /// The patches of each face: itself, its edges and its vertices.
    of_face: BTreeMap<FaceId, Vec<usize>>,
    /// The most each edge read so far stands off its faces ([`Self::stands`]).
    stands: BTreeMap<EdgeId, f64>,
}

/// Whether the direction of `curve` at a point may hold for less than a rounding: a spline's poles
/// may lie as near each other as they like.
fn may_turn(curve: &Curve) -> bool {
    matches!(curve, Curve::Nurbs(_)) && curve.as_line().is_none()
}

/// The lengths a search reads by.
#[derive(Debug, Clone, Copy)]
pub(super) struct Sizes {
    /// The rounding of a coordinate, [`SLACK`] times their size.
    pub(super) slack: f64,
    /// The size of both sides together.
    pub(super) far: f64,
    /// The distance two boundaries count as touching at: the coincidence of the two bodies.
    pub(super) touch: f64,
    /// The greatest distance asked for.
    pub(super) most: f64,
    /// Whether the two boundaries may cross.
    pub(super) cross: bool,
}

/// What the pairs of points of a [`Find`] make up.
#[derive(Clone)]
pub(super) enum Form {
    Pair,
    Run(Vec<Run>),
    Area(Vec<Strip>),
}

/// A least place of two patches.
#[derive(Clone)]
pub(super) struct Find {
    pub(super) on: [Entity; 2],
    pub(super) gap: Ivl,
    pub(super) form: Form,
    pub(super) witness: [Point3; 2],
    pub(super) tracks: Vec<Track>,
    /// Whether its pairs are proved to be equally far apart.
    pub(super) tie: Tie,
    /// Whether its points are proved to slide nearer along the faces beside them. Such a one is no
    /// place, and is kept only where it may be the nearest of all. (From [`solve`] by the slope and
    /// the bend at the start; where the points are stored off those faces, or a spline ends at
    /// one, the search asks more: [`super::descent`].)
    pub(super) fallen: bool,
    /// The box of what it is found on in the first body.
    pub(super) bx: Extent3d,
}

impl Find {
    /// The pairs of points it is tried at.
    pub(super) fn tried(&self) -> Vec<[Point3; 2]> {
        match &self.form {
            Form::Pair | Form::Area(_) => vec![self.witness],
            Form::Run(runs) => {
                let of = |r: &Run| {
                    let (from, long) = (r.from, r.to - r.from);
                    let at = TRIED.map(|k| from + k * long);
                    at.map(|t| [r.a.point(t), r.b.point(t)])
                };
                runs.iter().flat_map(of).collect()
            }
        }
    }
}

impl Patch<'_> {
    /// Whether the least places of the two have a closed form.
    pub(super) fn is_closed(&self, other: &Patch<'_>, slack: f64) -> bool {
        let (Some(s), Some(t)) = (self.shape, other.shape) else {
            return false;
        };
        Shared::of(&s, &t, self.reach(other, slack)).is_some()
    }

    /// How far off a shared direction the two may lie: `slack` over the farthest either is read from
    /// where its shape starts. (Not over their coordinates: far out these are as large as the
    /// roundings, and the directions of two short edges are off by more than that share.)
    fn reach(&self, other: &Patch<'_>, slack: f64) -> Reach {
        let all = self.bx.union(other.bx);
        let half = 0.5 * (all.max() - all.min()).length();
        let starts = [self.shape, other.shape];
        let far = starts
            .iter()
            .flatten()
            .map(|s| s.origin().distance(all.mid()));
        Reach {
            slack,
            far: half + far.fold(0.0, f64::max),
        }
    }
}

/// The faces of `list` in order, each once.
pub(super) fn listed(body: &Brep, list: &[FaceId]) -> Result<Vec<FaceId>, BodyqError> {
    if list.is_empty() {
        return Err(BodyqError::Refused(BodyqRefusal::EmptyBody));
    }
    let mut ids = list.to_vec();
    ids.sort_unstable();
    ids.dedup();
    for &id in &ids {
        if body.face(id).is_none() {
            return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(id),
            }));
        }
    }
    Ok(ids)
}

/// How far the points of the collapsed use `u` are from its vertex's, `p`.
fn end_off(u: scx_brep::Use<'_>, p: Point3) -> f64 {
    let s = u.face().surface();
    match u.geom() {
        UseGeom::Point(uv) => s.point(*uv).distance(p),
        UseGeom::Pcurve { curve, interval } => [interval.min(), interval.max()]
            .map(|t| s.point(curve.point(t)).distance(p))
            .into_iter()
            .fold(0.0, f64::max),
    }
}

/// How far the ends of the curve of `edge` at `vertex` are from its point.
fn ends_off(edge: Edge<'_>, vertex: scx_brep::Vertex<'_>) -> f64 {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return 0.0;
    };
    [interval.min(), interval.max()]
        .into_iter()
        .zip(edge.ends())
        .filter(|(_, end)| *end == vertex.id())
        .map(|(t, _)| curve.point(t).distance(vertex.point()))
        .fold(0.0, f64::max)
}

/// The most a vertex of `faces` is stored off the ends of its edges there. A search of the faces
/// and the edges alone may miss a vertex by that much.
pub(super) fn vertices_off(body: &Brep, faces: &[FaceId]) -> f64 {
    let uses = faces.iter().filter_map(|&f| body.face(f));
    let off = uses.flat_map(|f| f.uses().collect::<Vec<_>>()).map(|u| {
        let e = u.edge();
        if is_collapsed(u) {
            end_off(u, e.start().point())
        } else {
            ends_off(e, e.start()).max(ends_off(e, e.end()))
        }
    });
    // (the distance itself is rounded)
    off.fold(0.0, f64::max) * (1.0 + ROUND)
}

impl<'a> Side<'a> {
    pub(super) fn of(
        body: &'a Brep,
        faces: &'a [FaceId],
        touch: f64,
        work: &mut Work<'_>,
    ) -> Result<Self, Halt> {
        let mut side = Self {
            body,
            faces,
            patches: Vec::new(),
            of_face: BTreeMap::new(),
            stands: BTreeMap::new(),
        };
        let mut edges: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        let mut vertices: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for face in faces.iter().filter_map(|&f| body.face(f)) {
            work.charge(1)?;
            let trimmed = Trimmed::of(face);
            let bx = face
                .bounding_box()
                .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
            let mut own = vec![side.patches.len()];
            side.patches.push(Patch {
                entity: Entity::Face(face.id()),
                shape: trimmed.shape,
                ground: Ground::Face(trimmed),
                bx,
                stray: 0.0,
                stands: 0.0,
                rims: 0.0,
                mark: false,
                on_face: None,
                beside: Vec::new(),
                kink: None,
                turns: false,
            });
            for u in face.uses() {
                work.charge(1)?;
                let edge = u.edge();
                if let Entry::Vacant(e) = edges.entry(edge.id()) {
                    let made = side.edge(edge, touch, work)?;
                    e.insert(made);
                }
                own.extend(edges.get(&edge.id()).into_iter().flatten());
                let vertex = u.start();
                if let Entry::Vacant(e) = vertices.entry(vertex.id()) {
                    let made = side.vertex(vertex, touch, work)?;
                    e.insert(made);
                }
                own.extend(vertices.get(&vertex.id()).into_iter().flatten());
            }
            // (the face itself stays first: its patch comes before any other of its own that is
            // new, and those that are not were made for an earlier face)
            let mut seen = BTreeSet::new();
            own.retain(|&i| seen.insert(i));
            let on = || own.iter().filter_map(|&i| side.patches.get(i));
            let rims = on().map(|p| p.stray).fold(0.0, f64::max);
            let stands = on().map(|p| p.stands).fold(0.0, f64::max);
            if let Some(p) = own.first().and_then(|&i| side.patches.get_mut(i)) {
                p.rims = rims;
                p.stands = stands;
            }
            side.of_face.insert(face.id(), own);
        }
        Ok(side)
    }

    /// The most `edge` stands off any of the faces searched beside it, infinite where that is not
    /// proved. (What [`trim::stray_of`] gives is the least: how far the nearest of them may be.)
    fn stands(&mut self, edge: Edge<'_>, touch: f64, work: &mut Work<'_>) -> Result<f64, Halt> {
        if let Some(&most) = self.stands.get(&edge.id()) {
            return Ok(most);
        }
        let most = match trim::rim(edge, Some(self.faces)) {
            Some(Part::Rim(r)) => r
                .measure(Length::from_mm(touch), work.budget, work.stop)?
                .unwrap_or(f64::INFINITY),
            _ => 0.0,
        };
        self.stands.insert(edge.id(), most);
        Ok(most)
    }

    /// Whether `edge` is a seam: both its uses in the faces searched are one smooth face's.
    fn is_seam(&self, edge: Edge<'_>) -> bool {
        let uses = || {
            edge.uses()
                .filter(|u| self.faces.binary_search(&u.face().id()).is_ok())
        };
        let mut on: Vec<FaceId> = uses().map(|u| u.face().id()).collect();
        let twice = on.len() == 2;
        on.dedup();
        twice && on.len() == 1 && uses().all(|u| Shape::of_surface(u.face().surface()).is_some())
    }

    /// A face searched beside `edge`.
    fn face_at(&self, edge: Edge<'_>) -> Option<FaceId> {
        edge.uses()
            .map(|u| u.face().id())
            .find(|f| self.faces.binary_search(f).is_ok())
    }

    /// Whether the stored numbers prove a seam to lie on its face, so that it is no nearer to
    /// anything than that. No bound on a rounding proves it.
    fn is_on_its_face(&self, edge: Edge<'_>) -> bool {
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return false;
        };
        trim::stray_of(edge, Some(self.faces)) == 0.0
            && edge
                .uses()
                .filter(|u| self.faces.binary_search(&u.face().id()).is_ok())
                .all(|u| {
                    Shape::of_surface(u.face().surface()).is_some_and(|s| tie::lies_on(curve, &s))
                })
    }

    /// The patches of an edge: the edge, or its pieces and the points between them where it bends
    /// sharply. None for a collapsed edge, and for a seam proved to lie on its face.
    fn edge(
        &mut self,
        edge: Edge<'a>,
        touch: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<usize>, Halt> {
        let mark = self.is_seam(edge);
        let on_face = mark.then(|| self.face_at(edge)).flatten();
        if mark && self.is_on_its_face(edge) {
            return Ok(Vec::new());
        }
        let Some(rim) = Rim::of(edge) else {
            return Ok(Vec::new());
        };
        let stands = self.stands(edge, touch, work)?;
        let mut stray = trim::stray_of(edge, Some(self.faces));
        if !stray.is_finite() {
            stray = stands;
            if !stray.is_finite() {
                return Err(Halt::Fine);
            }
        }
        let beside: Vec<(FaceId, Shape)> = edge
            .uses()
            .filter_map(|u| Some((u.face().id(), Shape::of_surface(u.face().surface())?)))
            .collect();
        let bends = match rim.curve {
            Curve::Nurbs(n) => n.c0_knots(),
            _ => Vec::new(),
        };
        let inner = bends.into_iter().filter(|t| rim.from < *t && *t < rim.to);
        let cuts: Vec<f64> = core::iter::once(rim.from)
            .chain(inner)
            .chain([rim.to])
            .collect();
        let mut made = Vec::new();
        for w in cuts.windows(2) {
            let &[from, to] = w else { continue };
            if from > rim.from {
                let at = rim.curve.point(from);
                made.push(self.patches.len());
                self.patches.push(Patch {
                    entity: Entity::Edge(edge.id()),
                    ground: Ground::Vertex(at),
                    shape: Some(Shape::Ball { o: at, r: 0.0 }),
                    bx: Extent3d::from_point(at).ok_or(Halt::Fine)?,
                    stray,
                    stands,
                    rims: 0.0,
                    mark,
                    on_face,
                    beside: Vec::new(),
                    kink: Some(from),
                    turns: true,
                });
            }
            made.push(self.patches.len());
            self.patches.push(Patch {
                entity: Entity::Edge(edge.id()),
                ground: Ground::Edge(Rim {
                    from,
                    to,
                    ..rim.clone()
                }),
                shape: rim.shape,
                bx: rim.bx,
                stray,
                stands,
                rims: 0.0,
                mark,
                on_face,
                beside: beside.clone(),
                kink: None,
                turns: false,
            });
        }
        Ok(made)
    }

    /// The patch of a vertex. Where the faces searched are smooth it is a mark ([`Patch::mark`]).
    fn vertex(
        &mut self,
        vertex: scx_brep::Vertex<'a>,
        touch: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<usize>, Halt> {
        let faces = self.faces;
        let near = |e: &Edge<'_>| {
            e.uses()
                .any(|u| faces.binary_search(&u.face().id()).is_ok())
        };
        let p = vertex.point();
        let mut kept = 0;
        let mut round = false;
        let mut apex = false;
        let mut face = None;
        // its own point is exact; what ends at it and is read by it alone may end beside it
        let mut stray = vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let mut stands = 0.0_f64;
        let mut turns = false;
        for e in vertex.edges().filter(near) {
            turns |= matches!(e.shape(), EdgeShape::Curve { curve, .. } if may_turn(curve));
            stands = stands.max(ends_off(e, vertex) + self.stands(e, touch, work)?);
            for u in e
                .uses()
                .filter(|u| self.faces.binary_search(&u.face().id()).is_ok())
            {
                let smooth = matches!(
                    Shape::of_surface(u.face().surface()),
                    Some(Shape::Ball { .. })
                );
                if is_collapsed(u) && !smooth {
                    apex = true;
                    stray = stray.max(end_off(u, p));
                }
            }
            face = face.or_else(|| self.face_at(e));
            let Some(rim) = Rim::of(e) else { continue };
            let seam = self.is_seam(e);
            // (a circle that closes holds its own ends, and a face those of a seam on it)
            if !(rim.round || seam && self.is_on_its_face(e)) {
                stray = stray.max(ends_off(e, vertex));
            }
            if !seam {
                kept += 1;
                round = rim.round;
            }
        }
        let Some(bx) = Extent3d::from_point(p) else {
            return Ok(Vec::new());
        };
        let at = self.patches.len();
        self.patches.push(Patch {
            entity: Entity::Vertex(vertex.id()),
            ground: Ground::Vertex(p),
            shape: Some(Shape::Ball { o: p, r: 0.0 }),
            bx,
            stray,
            stands: stands.max(stray),
            rims: 0.0,
            mark: !apex && (kept == 0 || (kept == 1 && round)),
            on_face: (!apex && kept == 0).then_some(face).flatten(),
            beside: Vec::new(),
            kink: None,
            turns,
        });
        Ok(vec![at])
    }

    /// Whether a slope at the patch `i` leads to a place that is found there: it is proved to lie on
    /// the faces beside it as they are stored, and no edge turns away within a rounding of it (a
    /// least point that near an end is taken for the end's own).
    pub(super) fn has_true_slopes(&self, i: usize) -> bool {
        self.patches
            .get(i)
            .is_some_and(|p| p.stands == 0.0 && !p.turns)
    }

    /// The trim of `face`, and the most its edges and vertices stand off.
    pub(super) fn ground_of(&mut self, face: FaceId) -> Option<(&mut Ground<'a>, f64)> {
        let &i = self.of_face.get(&face)?.first()?;
        self.patches.get_mut(i).map(|p| (&mut p.ground, p.stands))
    }

    /// The most an edge of the faces searched may stand off them.
    pub(super) fn stray(&self) -> f64 {
        self.patches.iter().map(|p| p.stray).fold(0.0, f64::max)
    }

    /// The box of it all.
    pub(super) fn bx(&self) -> Option<Extent3d> {
        self.patches.iter().map(|p| p.bx).reduce(Extent3d::union)
    }

    /// The entities of `face`: itself, its edges and its vertices.
    pub(super) fn closures(&self) -> BTreeMap<Entity, BTreeSet<Entity>> {
        self.of_face
            .iter()
            .map(|(&f, own)| {
                let on = own
                    .iter()
                    .filter_map(|&i| self.patches.get(i))
                    .map(|p| p.entity);
                (Entity::Face(f), on.collect())
            })
            .collect()
    }
}

/// Two patches, the first of the first body.
struct Pair<'s, 'a> {
    a: &'s mut Patch<'a>,
    b: &'s mut Patch<'a>,
    bodies: [&'a Brep; 2],
    faces: [&'a [FaceId]; 2],
    sizes: Sizes,
}

/// The least places of the patch `i` of `a` and the patch `j` of `b` that are no farther than
/// `sizes` asks for.
pub(super) fn solve<'a>(
    a: &mut Side<'a>,
    i: usize,
    b: &mut Side<'a>,
    j: usize,
    sizes: Sizes,
    work: &mut Work<'_>,
) -> Result<Vec<Find>, Halt> {
    let bodies = [a.body, b.body];
    let faces = [a.faces, b.faces];
    let (Some(a), Some(b)) = (a.patches.get_mut(i), b.patches.get_mut(j)) else {
        return Ok(Vec::new());
    };
    let mut pair = Pair {
        a,
        b,
        bodies,
        faces,
        sizes,
    };
    let stray = pair.a.stray + pair.b.stray;
    let mut finds = pair.places(work)?;
    let mut kept = Vec::new();
    for mut f in finds.drain(..) {
        let touches = f.gap.hi <= sizes.touch;
        f.fallen = pair.falls(&f, work)?;
        // a touch is read to a coincidence, and has the normal of those beside it that lead no
        // nearer; its gap stays
        if touches && f.fallen {
            f.tracks.clear();
        }
        f.gap = Ivl::new((f.gap.lo - stray).max(0.0), f.gap.hi + stray);
        for t in &mut f.tracks {
            t.off += stray;
        }
        // the crossing of two flat edges, which the hunt finds with a rounding
        if f.tie == Tie::Loose
            && matches!(f.form, Form::Pair)
            && let (Some(s), Some(t)) = (pair.a.shape, pair.b.shape)
        {
            f.tie = Tie::of_crossing(&s, &t, f.gap);
        }
        // an edge that stands off its faces is no exact line of theirs
        if stray > 0.0 || !pair.is_exact() {
            f.tie = Tie::Loose;
        }
        if f.tie != Tie::Loose && !matches!(f.form, Form::Area(_)) {
            let sure = pair.is_there(&f.form, f.witness, work)?;
            for t in &mut f.tracks {
                t.sure = sure;
                t.off += INSET * sizes.slack;
            }
        }
        kept.push(f);
    }
    Ok(kept)
}

impl<'a> Pair<'_, 'a> {
    /// Whether the pairs of a find lie on both trims, and not only within the rounding of them. An
    /// edge's and a vertex's do: the ends of an edge are told apart from its inside where the find
    /// is made.
    fn is_there(
        &mut self,
        form: &Form,
        witness: [Point3; 2],
        work: &mut Work<'_>,
    ) -> Result<bool, Halt> {
        let slack = self.sizes.slack;
        let mut at = Vec::new();
        match form {
            Form::Area(_) => return Ok(false),
            Form::Pair => at.push(witness),
            Form::Run(runs) => {
                for r in runs {
                    let Some(ts) = inset(r.from, r.to, r.length(), slack) else {
                        return Ok(false);
                    };
                    at.extend(ts.map(|t| [r.a.point(t), r.b.point(t)]));
                }
            }
        }
        for [p, q] in at {
            for (patch, x) in [(&mut *self.a, p), (&mut *self.b, q)] {
                if matches!(patch.ground, Ground::Face(_))
                    && !patch.ground.is_deep(x, DEEP * slack, work)?
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether a strip of an area lies on the trim of the face across from it, and not only within
    /// the rounding of it.
    fn is_over(&mut self, s: &Strip, work: &mut Work<'_>) -> Result<bool, Halt> {
        let slack = self.sizes.slack;
        let Some(feet) = &s.feet else {
            return Ok(false);
        };
        let [run] = feet.jet::<1>(0.5 * (s.from + s.to), Approach::Above).d;
        let long = run.length() * (s.to - s.from);
        let Some(ts) = inset(s.from, s.to, long, slack) else {
            return Ok(false);
        };
        let other = if s.side == 0 {
            &mut *self.b
        } else {
            &mut *self.a
        };
        if !matches!(other.ground, Ground::Face(_)) {
            return Ok(false);
        }
        let at = ts.map(|t| feet.point(t));
        let mut deep = true;
        for p in at {
            deep = deep && other.ground.is_deep(p, DEEP * slack, work)?;
        }
        if deep {
            return Ok(true);
        }
        // the border itself is on the trim, where the numbers prove the strip to run over it
        let (Some(Shape::Plane { n, .. }), Ground::Face(f)) = (other.shape, &other.ground) else {
            return Ok(false);
        };
        Ok(f.rims.iter().any(|r| {
            tie::runs_over(&s.curve, r.curve, n)
                && at.iter().all(|p| {
                    let on = r.foot(*p);
                    on.is_some_and(|(t, _)| r.from <= t && t <= r.to)
                })
        }))
    }

    /// Whether the shapes of the two are what is stored, with no rounding in the unit direction of a
    /// line or in the half-angles of two cones.
    fn is_exact(&self) -> bool {
        let line = |p: &Patch<'_>| match (&p.ground, p.shape) {
            (Ground::Edge(r), Some(Shape::Rod { a, .. })) => r
                .curve
                .as_line()
                .is_some_and(|l| tie::parallel(l.direction(), a)),
            _ => true,
        };
        let slope = |p: &Patch<'_>| match &p.ground {
            Ground::Face(f) => match f.face.surface() {
                Surface::Cone(c) => Some(c.slope().abs()),
                _ => None,
            },
            _ => None,
        };
        let same = match (slope(self.a), slope(self.b)) {
            (Some(k), Some(l)) => k == l,
            _ => true,
        };
        line(self.a) && line(self.b) && same
    }

    fn on(&self) -> [Entity; 2] {
        [self.a.entity, self.b.entity]
    }

    fn reach(&self) -> Reach {
        self.a.reach(self.b, self.sizes.slack)
    }

    fn places(&mut self, work: &mut Work<'_>) -> Result<Vec<Find>, Halt> {
        if let (Some(s), Some(t)) = (self.a.shape, self.b.shape) {
            if let Some(shared) = Shared::of(&s, &t, self.reach())
                && let Some(meets) = shared.meets(&s, &t, self.reach(), self.sizes.touch)
            {
                return self.shared(shared, &meets, s, t, work);
            }
            if let Some(finds) = self.rulings(s, t, work)? {
                return Ok(finds);
            }
        }
        if let Some(finds) = self.level_edge(work)? {
            return Ok(finds);
        }
        self.search(work)
    }

    /// The least places of two shapes that share a direction or an axis.
    fn shared(
        &mut self,
        shared: Shared,
        meets: &[Meet],
        s: Shape,
        t: Shape,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let mut out = Vec::new();
        for m in meets {
            match *m {
                Meet::Level => out.extend(self.area(s, t, work)?),
                Meet::Near { a, b, n, turn } => {
                    let (p, q) = (shared.lift(a), shared.lift(b));
                    let n3 = shared.lift_vec(n);
                    let over = (q - p).dot(n3);
                    let slack = self.sizes.slack;
                    let gap = Ivl::new((over - slack).max(0.0), over.abs() + slack);
                    if gap.lo > self.sizes.most {
                        continue;
                    }
                    let turn = slack * turn;
                    let whole_line = [f64::NEG_INFINITY, f64::INFINITY];
                    let found = match shared {
                        Shared::Direction { a: dir, .. } => {
                            self.lines([p, q], (n3, dir), whole_line, gap, turn, work)?
                        }
                        Shared::Axis { o, a: axis, x, y } => {
                            let on = [p, q].map(|p| (p - o).cross(axis).length() <= slack);
                            if on == [true, true] {
                                self.point([p, q], Some((n3, turn)), gap, 0.0, work)?
                            } else {
                                self.circles([p, q], n3, (o, [x, y, axis]), gap, turn, work)?
                            }
                        }
                    };
                    let tie = Tie::of_section(&shared, &s, &t, gap);
                    out.extend(found.into_iter().map(|f| Find { tie, ..f }));
                }
                Meet::Cross(p) if self.sizes.cross => {
                    let at = shared.lift(p);
                    let track = match shared {
                        Shared::Direction { a, .. } => self.line_through(at, a),
                        Shared::Axis { o, a, .. } => {
                            let h = (at - o).dot(a);
                            let r = (at - o - a * h).length();
                            if r <= self.sizes.slack {
                                if self.crosses_at(at, work)? {
                                    return Err(Halt::Cross);
                                }
                                continue;
                            }
                            let turn = [0.0, core::f64::consts::TAU];
                            circle_about(o + a * h, a, r).map(|c| (c, turn))
                        }
                    };
                    let Some((track, over)) = track else {
                        return Err(Halt::Fine);
                    };
                    if self.crosses_along(&track, over, work)? {
                        return Err(Halt::Cross);
                    }
                }
                Meet::Cross(_) => {}
            }
        }
        Ok(out)
    }

    /// The line through `p` along `a`, and the stretch of it both boxes reach.
    fn line_through(&self, p: Point3, a: Vec3) -> Option<(Curve, [f64; 2])> {
        let [s, e] = self.a.bx.span_along(p, a);
        let [t, f] = self.b.bx.span_along(p, a);
        // (the boxes may be a rounding short)
        let pad = self.sizes.touch;
        let over = [s.max(t) - pad, e.min(f) + pad];
        let line = Line::new(p, a).ok()?;
        (over.first() < over.last()).then_some((Curve::Line(line), over))
    }

    /// The runs along the lines through `p` and `q` along `dir`, no farther along than `from..to`.
    fn lines(
        &mut self,
        [p, q]: [Point3; 2],
        (n, dir): (Vec3, Vec3),
        [from, to]: [f64; 2],
        gap: Ivl,
        turn: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let Some((la, [s, e])) = self.line_through(p, dir) else {
            return Ok(Vec::new());
        };
        let over = [s.max(from), e.min(to)];
        if over.first() >= over.last() {
            return Ok(Vec::new());
        }
        // the same parameters on the second line
        let q = q - dir * (q - p).dot(dir);
        let Ok(lb) = Line::new(q, dir) else {
            return Err(Halt::Fine);
        };
        let paths = [RunSide::Curve(la), RunSide::Curve(Curve::Line(lb))];
        self.run(&paths, over, (n, None), gap, turn, work)
    }

    /// The runs round the axis through `o`, the points `at` of the section turned about it.
    fn circles(
        &mut self,
        at: [Point3; 2],
        n: Vec3,
        (o, axes): (Point3, [Vec3; 3]),
        gap: Ivl,
        turn: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let [x, _, a] = axes;
        let mut paths = Vec::new();
        for p in at {
            let centre = o + a * (p - o).dot(a);
            let r = (p - centre).length();
            if r <= self.sizes.slack {
                paths.push(RunSide::Point(centre));
                continue;
            }
            let circle = scx_num::frame::Frame::from_axes(centre, x, a)
                .ok()
                .and_then(|f| {
                    let r = Length::from_mm(r);
                    scx_curve::Circle::new(f, r, scx_num::frame::Sense::Forward).ok()
                });
            paths.push(RunSide::Curve(Curve::Circle(circle.ok_or(Halt::Fine)?)));
        }
        let [p, _] = at;
        let centre = o + a * (p - o).dot(a);
        let away = n - a * n.dot(a);
        // the normal points out from the axis or in, on the side `x`
        let round = Way::Round {
            centre,
            axes,
            radius: (p - centre).length(),
            n: [away.dot(x), n.dot(a)],
            from: 0.0,
            to: 0.0,
        };
        let Ok([pa, pb]) = <[RunSide; 2]>::try_from(paths) else {
            return Err(Halt::Fine);
        };
        let whole = [0.0, core::f64::consts::TAU];
        self.run(&[pa, pb], whole, (n, Some(round)), gap, turn, work)
    }

    /// The runs along two paths on one parameter, cut to the two patches. `round` is the way the
    /// normal turns, a line's does not.
    fn run(
        &mut self,
        paths: &[RunSide; 2],
        over: [f64; 2],
        (n, round): (Vec3, Option<Way>),
        gap: Ivl,
        turn: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let slack = self.sizes.slack;
        let [pa, pb] = paths;
        let on_a = stretches(&mut self.a.ground, pa, over, slack, work)?;
        let on_b = stretches(&mut self.b.ground, pb, over, slack, work)?;
        let both = common(&on_a, &on_b);
        let closed = matches!(round, Some(Way::Round { .. }));
        let both = if closed { joined(both, over) } else { both };
        let mut out = Vec::new();
        let long = pa.length(over).max(pb.length(over)) / (over[1] - over[0]);
        for [from, to] in both {
            // an end alone is an edge's or a vertex's
            if (to - from) * long <= 4.0 * slack {
                continue;
            }
            let mid = 0.5 * (from + to);
            let witness = [pa.point(mid), pb.point(mid)];
            let made = if let Some(Way::Round {
                centre,
                axes,
                radius,
                n,
                ..
            }) = &round
            {
                Way::Round {
                    centre: *centre,
                    axes: *axes,
                    radius: *radius,
                    n: *n,
                    from,
                    to,
                }
            } else {
                let curve = match (pa, pb) {
                    (RunSide::Curve(c), _) | (_, RunSide::Curve(c)) => c.clone(),
                    _ => return Err(Halt::Fine),
                };
                Way::Along { n, curve, from, to }
            };
            let (way, turn) = self.touched((made, turn), witness, gap, slack, work)?;
            out.push(Find {
                on: self.on(),
                gap,
                form: Form::Run(vec![Run {
                    a: pa.clone(),
                    b: pb.clone(),
                    from,
                    to,
                }]),
                witness,
                tracks: vec![self.track(way, turn)],
                tie: Tie::Loose,
                fallen: false,
                bx: self.a.bx,
            });
        }
        Ok(out)
    }

    /// A track whose points are off by the rounding, and whose normal is by `turn` more than the
    /// section's own turn.
    fn track(&self, way: Way, turn: f64) -> Track {
        Track {
            way,
            tie: None,
            sure: false,
            from: 0.0,
            off: self.sizes.slack,
            skew: SLACK + self.sizes.slack / self.reach().far.max(f64::MIN_POSITIVE) + turn,
        }
    }

    /// How far the normal of the patch on `side` turns over the length `by` at its point `p`.
    fn turn_of(&self, side: usize, p: Point3, by: f64) -> f64 {
        let patch = if side == 0 { &*self.a } else { &*self.b };
        if !matches!(patch.ground, Ground::Face(_)) {
            return 0.0;
        }
        let bend = patch.shape.map(|s| s.near(p.to_vec().map(Ivl::from)).bend);
        // a surface of no closed form bends no sharper than about a coincidence
        by * match bend {
            Some(b) => b.map_or(f64::INFINITY, |b| b.size()),
            None => 1.0 / self.sizes.touch,
        }
    }

    /// `way`, with the common normal of the faces for its own where the boundaries touch, and how
    /// far that may be turned. The points are off by `by` at most.
    fn touched(
        &mut self,
        (way, turn): (Way, f64),
        [p, q]: [Point3; 2],
        gap: Ivl,
        by: f64,
        work: &mut Work<'_>,
    ) -> Result<(Way, f64), Halt> {
        if gap.hi > self.sizes.touch {
            return Ok((way, turn));
        }
        let [a, b] = self.on();
        let Some(m) = self.common_normal(p, q, work)? else {
            return Ok((Way::Bare { a, b }, 0.0));
        };
        let turn = self.turn_of(0, p, by).max(self.turn_of(1, q, by));
        let way = match way {
            Way::Point { at, .. } => Way::Point { n: m, at },
            Way::Along {
                curve, from, to, ..
            } => Way::Along {
                n: m,
                curve,
                from,
                to,
            },
            Way::Round {
                centre,
                axes,
                radius,
                from,
                to,
                ..
            } => {
                let [_, _, a] = axes;
                let out = p - centre;
                let out = out - a * out.dot(a);
                let away = out.normalized().map_or(0.0, |e| e.as_vec().dot(m));
                Way::Round {
                    centre,
                    axes,
                    radius,
                    n: [away, m.dot(a)],
                    from,
                    to,
                }
            }
            Way::Bent {
                shape,
                sign,
                curve,
                from,
                to,
            } => {
                let mid = curve.point(0.5 * (from + to));
                let up = shape.foot(mid).and_then(|f| f.n).map_or(sign, |n| n.dot(m));
                Way::Bent {
                    shape,
                    sign: up.signum(),
                    curve,
                    from,
                    to,
                }
            }
            w => w,
        };
        Ok((way, turn))
    }

    /// The common normal of two boundaries that touch at `p` and `q`, from the first body to the
    /// second. `None` where they have none.
    fn common_normal(
        &mut self,
        p: Point3,
        q: Point3,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec3>, Halt> {
        // on its rim a face is one of the faces of an edge, and touched as that is
        for (patch, at) in [(&mut *self.a, p), (&mut *self.b, q)] {
            if matches!(patch.ground, Ground::Face(_))
                && !patch.ground.is_deep(at, self.sizes.touch, work)?
            {
                return Ok(None);
            }
        }
        let mut out = |side: usize, e: Entity, at: Point3| -> Result<Option<Vec3>, Halt> {
            let Entity::Face(f) = e else { return Ok(None) };
            let body = if side == 0 {
                self.bodies[0]
            } else {
                self.bodies[1]
            };
            match outward_normal_near(body, f, at, work.budget, work.stop) {
                Ok(n) => Ok(n),
                Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { .. })) => Ok(None),
                Err(e) => Err(e.into()),
            }
        };
        // a mark on a smooth face touches as that
        let [ea, eb] = [&*self.a, &*self.b].map(|p| p.on_face.map_or(p.entity, Entity::Face));
        let na = out(0, ea, p)?;
        let nb = out(1, eb, q)?;
        let (n, one) = match (na, nb) {
            (Some(n), Some(m)) if n.dot(m) < 0.0 => return Ok(Some(n)),
            (Some(n), None) if !matches!(eb, Entity::Face(_)) => (n, 1),
            (None, Some(m)) if !matches!(ea, Entity::Face(_)) => (-m, 0),
            _ => return Ok(None),
        };
        // the edge or the vertex has its faces on one side of the other's: the outer one, or the
        // inner one
        let stand = self.stand(one, if one == 0 { p } else { q });
        for n in [n, -n] {
            let (first, second) = if one == 0 {
                (Some(&stand), None)
            } else {
                (None, Some(&stand))
            };
            if slide(first, second, n, [0.0; 2], 0.0, work)? == Slide::Holds {
                return Ok(Some(n));
            }
        }
        // (a mark may lie beside the place where the face it is on is the nearest, where the two
        // need have no common normal; that they cross is told by the face)
        if self.sizes.cross && !self.a.mark && !self.b.mark {
            return Err(Halt::Cross);
        }
        Ok(None)
    }

    fn stand(&self, side: usize, point: Point3) -> Stand<'a> {
        let [ba, bb] = self.bodies;
        let [fa, fb] = self.faces;
        if side == 0 {
            Stand {
                body: ba,
                faces: fa,
                entity: self.a.entity,
                point,
                kink: self.a.kink,
            }
        } else {
            Stand {
                body: bb,
                faces: fb,
                entity: self.b.entity,
                point,
                kink: self.b.kink,
            }
        }
    }

    /// A place of one pair of points, where both lie in their patches. `n` is the normal and how
    /// far it may be turned, and `loose` how far the points may be from the true ones.
    fn point(
        &mut self,
        [p, q]: [Point3; 2],
        n: Option<(Vec3, f64)>,
        gap: Ivl,
        loose: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let slack = self.sizes.slack;
        for (side, at) in [(0, p), (1, q)] {
            let patch = if side == 0 {
                &mut *self.a
            } else {
                &mut *self.b
            };
            // the end of an edge is its vertex's
            if let Ground::Edge(r) = &patch.ground
                && !r.round
                && [r.from, r.to]
                    .iter()
                    .any(|&t| r.curve.point(t).distance(at) <= slack)
            {
                return Ok(Vec::new());
            }
            let stray = patch.stray;
            if patch.ground.is_inside(at, slack + stray, work)? {
                continue;
            }
            if loose > self.sizes.touch && patch.ground.is_inside(at, loose, work)? {
                // too loose a place to tell
                return Err(Halt::Fine);
            }
            return Ok(Vec::new());
        }
        let [a, b] = self.on();
        // without a normal of its own a pair has that of the faces, if they have one
        let (own, turn) = n.unwrap_or((Vec3::ZERO, 0.0));
        let gap_or_touch = if n.is_none() { Ivl::from(0.0) } else { gap };
        let way = Way::Point { n: own, at: p };
        let (way, turn) = self.touched((way, turn), [p, q], gap_or_touch, slack + loose, work)?;
        let track = self.track(way, turn);
        Ok(vec![Find {
            on: [a, b],
            gap,
            form: Form::Pair,
            witness: [p, q],
            tracks: vec![Track {
                off: track.off + loose,
                ..track
            }],
            tie: Tie::Loose,
            fallen: false,
            bx: self.a.bx,
        }])
    }

    /// The area two shapes at one distance keep over each other, or the run where neither is a
    /// surface.
    fn area(&mut self, s: Shape, t: Shape, work: &mut Work<'_>) -> Result<Vec<Find>, Halt> {
        let (slack, far) = (self.sizes.slack, self.sizes.far);
        let on = self.on();
        // one distance everywhere: read it at any point of the first
        let level = level_of(&s, &t).ok_or(Halt::Fine)?;
        let rims = self.a.rims + self.b.rims;
        let mut gap = Ivl::new((level - slack).max(0.0), level + slack);
        if gap.lo > self.sizes.most {
            return Ok(Vec::new());
        }
        let a = Sheet {
            entity: self.a.entity,
            ground: &mut self.a.ground,
            shape: s,
        };
        let b = Sheet {
            entity: self.b.entity,
            ground: &mut self.b.ground,
            shape: t,
        };
        let Some(area) = overlap(a, b, far, slack, work)? else {
            return Ok(Vec::new());
        };
        let [p, q] = area.witness;
        let n = if gap.hi > self.sizes.touch {
            (q - p).normalized().map(UnitVec3::as_vec)
        } else {
            self.common_normal(p, q, work)?
        };
        let mut tracks = Vec::new();
        if let Some(n) = n {
            for strip in &area.strips {
                let (shape, at) = if strip.side == 0 { (s, p) } else { (t, q) };
                let (way, turn) = strip_way(strip, &shape, at, n, slack).ok_or(Halt::Fine)?;
                let track = self.track(way, turn);
                tracks.push(Track {
                    off: track.off + rims + INSET * slack,
                    sure: self.is_over(strip, work)?,
                    ..track
                });
            }
            // the area is there, whatever its border is
            let at = Way::Point { n, at: p };
            tracks.push(Track {
                sure: true,
                ..self.track(at, 0.0)
            });
            let covers = || {
                let [ba, bb] = self.bodies;
                let on = [(ba, self.a.entity), (bb, self.b.entity)];
                on.map(|(body, entity)| Cover {
                    body: body.clone(),
                    entity,
                })
                .to_vec()
            };
            // a side with a surface: its normal at its point of the pair
            let (round, at) = if s.is_surface() { (s, p) } else { (t, q) };
            let up = round.foot(at).and_then(|f| f.n).map_or(1.0, |m| m.dot(n));
            let sign = up.signum();
            let way = match round {
                Shape::Ball { o, r } => Some(Way::Ball {
                    centre: o,
                    radius: r,
                    sign,
                    covers: covers(),
                }),
                Shape::Ring { o, a, big, r } => {
                    let x = a.any_perp().as_vec();
                    Some(Way::Tube {
                        centre: o,
                        axes: [x, a.cross(x), a],
                        major: big,
                        minor: r,
                        sign,
                        covers: covers(),
                    })
                }
                _ => None,
            };
            let turn = slack
                * round
                    .near(at.to_vec().map(Ivl::from))
                    .bend
                    .map_or(0.0, |b| b.size());
            tracks.extend(way.map(|w| Track {
                sure: true,
                ..self.track(w, turn)
            }));
        } else {
            let [a, b] = on;
            tracks.push(self.track(Way::Bare { a, b }, 0.0));
        }
        // an edge whose feet have no form here is no find of its own ([`Self::level_edge`]): it may
        // stand off its face, and be nearest alone
        let hidden = |x: &Strip| x.feet.is_none() && matches!(x.entity, Entity::Edge(_));
        let tie = if area.strips.iter().any(hidden) {
            gap = Ivl::new((gap.lo - rims).max(0.0), gap.hi);
            Tie::Loose
        } else {
            Tie::of_area(&s, &t, gap)
        };
        Ok(vec![Find {
            on,
            gap,
            form: Form::Area(area.strips),
            witness: [p, q],
            tracks,
            tie,
            fallen: false,
            bx: self.a.bx,
        }])
    }

    /// The runs along straight lines of a cone: over a plane that leans as the cone does, beside a
    /// cylinder or a straight edge that runs along it, and beside a cone of the same angle and a
    /// parallel axis. `None` for any other two shapes.
    fn rulings(
        &mut self,
        s: Shape,
        t: Shape,
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<Find>>, Halt> {
        let (cone, other, flip) = match (s, t) {
            (Shape::Cone { .. }, _) => (s, t, false),
            (_, Shape::Cone { .. }) => (t, s, true),
            _ => return Ok(None),
        };
        let Shape::Cone { o, a, r, cos, sin } = cone else {
            return Ok(None);
        };
        if sin == 0.0 {
            return Ok(None);
        }
        let reach = self.reach();
        let slack = self.sizes.slack;
        let touch = self.sizes.touch;
        // the lines of the cone in the plane of its axis and the other shape: `e` from the axis,
        // each with its normal, how far the other shape is along that, and where that shape's line
        // ends
        let line = |e: Vec3| (o + e * r, e * sin + a * cos, e * cos - a * sin);
        let whole = [f64::NEG_INFINITY, f64::INFINITY];
        // the stretches of a line where the cone's radius, `r` at 0, is above `w`, which ends at the
        // apex for 0, and where it is below
        let wider_than = |w: f64| {
            let end = (w - r) / sin;
            if sin < 0.0 {
                [f64::NEG_INFINITY, end]
            } else {
                [end, f64::INFINITY]
            }
        };
        let narrower_than = |w: f64| {
            let end = (w - r) / sin;
            if sin < 0.0 {
                [end, f64::INFINITY]
            } else {
                [f64::NEG_INFINITY, end]
            }
        };
        let mut found: Vec<(Vec3, f64, [f64; 2])> = Vec::new();
        match other {
            Shape::Plane { o: p, n } => {
                if (n.dot(a).abs() - sin.abs()).abs() * reach.far > slack {
                    return Ok(None);
                }
                // the cone's normal is the plane's, one way or the other
                let m = if n.dot(a) * sin > 0.0 { -n } else { n };
                let Some(e) = (m + a * sin).normalized() else {
                    return Ok(None);
                };
                let (foot, _, m) = line(e.as_vec());
                let d = (p - foot).dot(m);
                if d < -touch {
                    // the plane cuts the cone, which is nearest to it nowhere along a line
                    return Ok(None);
                }
                found.push((e.as_vec(), d, whole));
            }
            Shape::Rod { o: p, a: b, r: q } => {
                for e in self.beside_axis(o, a, p, b) {
                    let (foot, run, m) = line(e);
                    let d = (p - foot).dot(m);
                    let on = foot + run * (p - foot).dot(run) + m * d;
                    if run.cross(b).length() * reach.far > slack || on.distance(p) > slack {
                        continue;
                    }
                    if d >= 0.0 {
                        if d < q - touch {
                            // the line is in the cylinder and the cylinder's axis outside the
                            // cone: from no point of it is the wall nearest
                            return Ok(None);
                        }
                        found.push((e, d - q, whole));
                        continue;
                    }
                    // The cylinder's axis is on the cone's side of the line. Square to the line
                    // the cone bends as a circle of its radius by `cos`, whose centre lies on that
                    // side too: before the axis is passed the cone is about the cylinder, and
                    // the line is the near one there where the line is outside the cylinder. After
                    // it the cone lies in the cylinder, and the line is the near one where it is
                    // inside.
                    let even = -d * cos;
                    let over = if -d >= q + touch {
                        wider_than(even)
                    } else if -d <= q - touch {
                        narrower_than(even)
                    } else {
                        whole
                    };
                    found.push((e, d + q, over));
                }
                if found.is_empty() {
                    return Ok(None);
                }
            }
            Shape::Cone {
                o: p,
                a: b,
                r: q,
                sin: other,
                ..
            } => {
                if !reach.parallel(a, b) || (sin.abs() - other.abs()).abs() * reach.far > slack {
                    return Ok(None);
                }
                // the other's parallel line lies on the same side of its own axis, its normal the
                // same, or on the far one, the two normals opposite; its radius grows by `growth`
                // along the line
                let growth = a.dot(b).signum() * other;
                let same = if growth * sin > 0.0 { 1.0 } else { -1.0 };
                for e in self.beside_axis(o, a, p, b) {
                    let (foot, run, m) = line(e);
                    let at = p + e * (same * q);
                    let (d, start) = ((at - foot).dot(m), (at - foot).dot(run));
                    // in the plane square to the lines the two are circles, the second's centre
                    // `back` before the first's along the normal
                    let back = (q - (r + start * sin)) / cos - d;
                    let nearest = if same < 0.0 {
                        d >= -touch
                    } else {
                        d.abs() <= touch || back * d > 0.0
                    };
                    if nearest {
                        let end = start - q / growth;
                        let over = if growth > 0.0 {
                            [end, f64::INFINITY]
                        } else {
                            [f64::NEG_INFINITY, end]
                        };
                        found.push((e, d, over));
                    } else if same < 0.0 && e.dot(p - o) > 0.0 {
                        // the two cut each other between their axes
                        return Ok(None);
                    }
                }
            }
            _ => return Ok(None),
        }
        let faces = matches!(self.on(), [Entity::Face(_), Entity::Face(_)]);
        if self.sizes.cross && faces {
            self.crossing(s, t, work)?;
        }
        let mut out = Vec::new();
        let own = wider_than(0.0);
        for (e, d, over) in found {
            let (foot, run, m) = line(e);
            let gap = Ivl::new((d.abs() - slack).max(0.0), d.abs() + slack);
            if gap.lo > self.sizes.most {
                continue;
            }
            let to_other = if d >= 0.0 { m } else { -m };
            let on_other = foot + m * d;
            let (pair, n) = if flip {
                ([on_other, foot], -to_other)
            } else {
                ([foot, on_other], to_other)
            };
            let over = [own[0].max(over[0]), own[1].min(over[1])];
            out.extend(self.lines(pair, (n, run), over, gap, 0.0, work)?);
        }
        Ok(Some(out))
    }

    /// The two ways from the axis of a cone in its plane with a line: towards a point of the line,
    /// or along the line where it crosses the axis.
    fn beside_axis(&self, o: Point3, a: Vec3, p: Point3, b: Vec3) -> Vec<Vec3> {
        let w = p - o;
        let away = w - a * w.dot(a);
        let along = b - a * b.dot(a);
        let v = if away.length() > self.sizes.slack {
            away
        } else {
            along
        };
        let e = v.normalized().map(UnitVec3::as_vec);
        e.into_iter().flat_map(|e| [e, -e]).collect()
    }

    /// The runs along an edge that keeps one distance from a face, as one of its own faces does: an
    /// outline of a flat over a parallel flat. `None` where it does not.
    fn level_edge(&mut self, work: &mut Work<'_>) -> Result<Option<Vec<Find>>, Halt> {
        let (slack, touch) = (self.sizes.slack, self.sizes.touch);
        let reach = self.reach();
        let (side, rim, shape, beside) = match (&self.a.ground, &self.b.ground) {
            (Ground::Edge(r), Ground::Face(f)) => (0, r.clone(), f.shape, &self.a.beside),
            (Ground::Face(f), Ground::Edge(r)) => (1, r.clone(), f.shape, &self.b.beside),
            _ => return Ok(None),
        };
        let Some(shape) = shape else { return Ok(None) };
        let level = beside.iter().find(|(_, s)| {
            Shared::of(s, &shape, reach)
                .and_then(|h| h.meets(s, &shape, reach, touch))
                .is_some_and(|m| matches!(m.as_slice(), [Meet::Level]))
        });
        let Some(&(face, own)) = level else {
            return Ok(None);
        };
        let d = level_of(&own, &shape).ok_or(Halt::Fine)?;
        let gap = Ivl::new((d - slack).max(0.0), d + slack);
        if gap.lo > self.sizes.most {
            return Ok(Some(Vec::new()));
        }
        let listed = if side == 0 {
            self.faces[0]
        } else {
            self.faces[1]
        }
        .binary_search(&face)
        .is_ok();
        let known = feet_of(rim.curve, [rim.from, rim.to], &shape, slack).is_some();
        if !known {
            // the area of the edge's own face over the other holds it
            return if listed {
                Ok(Some(Vec::new()))
            } else {
                Err(Halt::Fine)
            };
        }
        let other = if side == 0 {
            &mut *self.b
        } else {
            &mut *self.a
        };
        let mut sheet = Sheet {
            entity: other.entity,
            ground: &mut other.ground,
            shape,
        };
        let strips = strips_of(side, &rim, &mut sheet, slack, work)?;
        let mut out = Vec::new();
        for strip in strips {
            let Some(feet) = strip.feet.clone() else {
                continue;
            };
            let mid = 0.5 * (strip.from + strip.to);
            let (p, q) = (strip.curve.point(mid), feet.point(mid));
            let (ends, paths) = if side == 0 {
                ([p, q], [strip.curve.clone(), feet])
            } else {
                ([q, p], [feet, strip.curve.clone()])
            };
            let [pa, pb] = ends;
            let n = if gap.hi > touch {
                (pb - pa).normalized().map(UnitVec3::as_vec)
            } else {
                self.common_normal(pa, pb, work)?
            };
            let [a, b] = self.on();
            let (way, turn) = match n {
                Some(n) => strip_way(&strip, &own, p, n, slack).ok_or(Halt::Fine)?,
                None => (Way::Bare { a, b }, 0.0),
            };
            let [ca, cb] = paths.map(RunSide::Curve);
            out.push(Find {
                on: [a, b],
                gap,
                form: Form::Run(vec![Run {
                    a: ca,
                    b: cb,
                    from: strip.from,
                    to: strip.to,
                }]),
                witness: ends,
                tracks: vec![self.track(way, turn)],
                // (the distance is that of the edge's face, not the edge's own)
                tie: Tie::Loose,
                fallen: false,
                bx: self.a.bx,
            });
        }
        Ok(Some(out))
    }

    /// The least places found by the search over parameters.
    fn search(&mut self, work: &mut Work<'_>) -> Result<Vec<Find>, Halt> {
        let faces = matches!(
            (&self.a.ground, &self.b.ground),
            (Ground::Face(_), Ground::Face(_))
        );
        match (self.a.shape, self.b.shape) {
            (Some(s), Some(t)) => {
                if self.sizes.cross && faces {
                    self.crossing(s, t, work)?;
                }
                let (cs, ct) = (s.core(), t.core());
                match (cs, ct) {
                    // two tubes: the middle of each from the other, and the parts no such middle
                    // has
                    (Some(_), Some(_)) if s.is_surface() && t.is_surface() => {
                        let mut out = self.off(false, t, false, work)?;
                        for f in self.off(true, s, false, work)? {
                            if !out.iter().any(|g| same_pair(&f, g)) {
                                out.push(f);
                            }
                        }
                        Ok(out)
                    }
                    (Some(_), Some(_)) if s.is_surface() => self.off(true, s, false, work),
                    (Some(_), Some(_)) if t.is_surface() => self.off(false, t, false, work),
                    (Some(_), Some(_)) => {
                        // the points of the one with fewer parameters
                        if s.rank() <= t.rank() {
                            self.off(false, t, false, work)
                        } else {
                            self.off(true, s, false, work)
                        }
                    }
                    (Some(_), None) => {
                        let mut out = self.off(false, t, false, work)?;
                        if matches!((s, t), (Shape::Ring { .. }, Shape::Cone { .. })) {
                            out.extend(self.off(true, s, true, work)?);
                        }
                        Ok(out)
                    }
                    (None, Some(_)) => {
                        let mut out = self.off(true, s, false, work)?;
                        if matches!((s, t), (Shape::Cone { .. }, Shape::Ring { .. })) {
                            out.extend(self.off(false, t, true, work)?);
                        }
                        Ok(out)
                    }
                    (None, None) => {
                        // two planes, or a plane and a cone, that do not share a direction are
                        // nearest on their edges
                        if matches!(s, Shape::Plane { .. }) || matches!(t, Shape::Plane { .. }) {
                            return Ok(Vec::new());
                        }
                        self.off(false, t, false, work)
                    }
                }
            }
            (Some(s), None) => self.off(true, s, false, work),
            (None, Some(t)) => self.off(false, t, false, work),
            (None, None) => self.apart(work),
        }
    }

    /// Whether two faces whose shapes share nothing cross: along a line where both are planes, by a
    /// search over one face otherwise.
    fn crossing(&mut self, s: Shape, t: Shape, work: &mut Work<'_>) -> Result<(), Halt> {
        if self.a.bx.min_distance(&self.b.bx) > self.sizes.touch {
            return Ok(());
        }
        if let (Shape::Plane { o, n }, Shape::Plane { o: p, n: m }) = (s, t) {
            let run = n.cross(m);
            let l = run.length_squared();
            // the point of the line nearest to the middle of both origins
            let mid = o.midpoint(p);
            let (x, y) = ((o - mid).dot(n), (p - mid).dot(m));
            let at = mid + (m.cross(run) * x + run.cross(n) * y) / l;
            let dir = run / l.sqrt();
            if let Some((track, over)) = self.line_through(at, dir)
                && self.crosses_along(&track, over, work)?
            {
                return Err(Halt::Cross);
            }
            return Ok(());
        }
        if let Some(crosses) = self.rulings_cross(s, t, work)? {
            return if crosses { Err(Halt::Cross) } else { Ok(()) };
        }
        // the parameters of the one whose own distance is the harder
        let flip = s.rank() <= t.rank();
        let ask = Ask {
            most: self.sizes.touch,
            least_at: 0.0,
            above: f64::INFINITY,
            touch: self.sizes.touch,
            size: scale(&self.a.bx).min(scale(&self.b.bx)),
            least: false,
            cross: true,
        };
        let (of, other, shape) = if flip {
            (&mut *self.b, &mut *self.a, s)
        } else {
            (&mut *self.a, &mut *self.b, t)
        };
        let Ground::Face(f) = &mut of.ground else {
            return Ok(());
        };
        let surface = f.face.surface();
        let over = Over::face(f).ok_or(Halt::Fine)?;
        let field = Field::Off {
            shape,
            of: Param::Surface(surface),
        };
        let mut room = Room {
            own: vec![(0, f)],
            foot: Some(&mut other.ground),
        };
        hunt(&field, &over, ask, &mut room, work).map(|_| ())
    }

    /// Whether a flat face crosses a cylinder or a cone; `None` for two other shapes. Where no edge
    /// of the one passes through the other, which the edges' own searches settle, the curve the two
    /// surfaces share lies in both faces all along or in one of them nowhere. One that lies in both
    /// is closed, so every straight line of the round one meets it there, and a few of them tell.
    fn rulings_cross(
        &mut self,
        s: Shape,
        t: Shape,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>, Halt> {
        let (flat, round) = match (s, t) {
            (Shape::Plane { o, n }, r) | (r, Shape::Plane { o, n }) => ((o, n), r),
            _ => return Ok(None),
        };
        let (o, a, r, cos, sin) = match round {
            Shape::Rod { o, a, r } => (o, a, r, 1.0, 0.0),
            Shape::Cone { o, a, r, cos, sin } => (o, a, r, cos, sin),
            _ => return Ok(None),
        };
        let (p, n) = flat;
        let x = a.any_perp().as_vec();
        let y = a.cross(x);
        for k in 0..LINES {
            work.charge(1)?;
            let (sk, ck) =
                fmath::sin_cos(core::f64::consts::TAU * (f64::from(k) + 0.3) / f64::from(LINES));
            let e = x * ck + y * sk;
            let (from, run) = (o + e * r, a * cos + e * sin);
            let h = (p - from).dot(n) / run.dot(n);
            // (past the apex the line is the other half of the cone)
            if h.is_finite() && r + h * sin > 0.0 && self.crosses_at(from + run * h, work)? {
                return Ok(Some(true));
            }
        }
        Ok(Some(false))
    }

    /// Whether the two faces cross at some point of `track`, a curve on both surfaces.
    fn crosses_along(
        &mut self,
        track: &Curve,
        over: [f64; 2],
        work: &mut Work<'_>,
    ) -> Result<bool, Halt> {
        let slack = self.sizes.slack;
        let on_a = self.a.ground.stretches(track, over, None, slack, work)?;
        let on_b = self.b.ground.stretches(track, over, None, slack, work)?;
        for [from, to] in common(&on_a, &on_b) {
            for k in TRIED {
                if self.crosses_at(track.point(from + k * (to - from)), work)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether the two boundaries pass through each other at `p`, a point of both surfaces: one of
    /// them has points on both sides of the other there, deeper than a touch.
    fn crosses_at(&mut self, p: Point3, work: &mut Work<'_>) -> Result<bool, Halt> {
        let (Some(s), Some(t)) = (self.a.shape, self.b.shape) else {
            return Ok(false);
        };
        let deep = 2.0 * self.sizes.touch;
        for flip in [false, true] {
            let (of, other, own, shape) = if flip {
                (&mut *self.b, &mut *self.a, t, s)
            } else {
                (&mut *self.a, &mut *self.b, s, t)
            };
            let Some(n) = shape.foot(p).and_then(|f| f.n) else {
                continue;
            };
            let up = match &of.ground {
                Ground::Face(_) => match own.foot(p).and_then(|f| f.n) {
                    Some(m) => n - m * n.dot(m),
                    None => continue,
                },
                Ground::Edge(r) => {
                    let Some(run) = r.curve.as_line().and_then(|l| l.direction().normalized())
                    else {
                        continue;
                    };
                    run.as_vec() * run.as_vec().dot(n)
                }
                Ground::Vertex(_) => continue,
            };
            let rise = up.length_squared();
            if rise <= 0.0 {
                continue;
            }
            let mut both = true;
            for way in [deep, -deep] {
                let Some(q) = own.foot(p + up * (way / rise)) else {
                    both = false;
                    break;
                };
                let past = shape
                    .foot(q.point)
                    .is_some_and(|f| f.s * way.signum() > 0.5 * deep);
                both = past
                    && of.ground.is_inside(q.point, 0.0, work)?
                    // (at its rim the other is only touched)
                    && other.ground.is_deep(q.point, 0.5 * deep, work)?;
                if !both {
                    break;
                }
            }
            if both {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The least places of the points of the one patch from the shape of the other: of `b` from
    /// `a`'s where `flip`. The points of a sphere, a cylinder or a torus are read by those of its
    /// middle.
    ///
    /// The search over a middle finds the other surface outside of the sphere, the cylinder or the
    /// torus. With `inside` only points inside `shape` are looked for: inside a sphere or a
    /// cylinder no straight line has one point nearest to the wall, so a plane and a cone have none
    /// there but where a line of the cone runs along the cylinder ([`Self::rulings`]). A cone in
    /// the groove of a ring does.
    fn off(
        &mut self,
        flip: bool,
        shape: Shape,
        inside: bool,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let sizes = self.sizes;
        let (of, other) = if flip {
            (&mut *self.b, &mut *self.a)
        } else {
            (&mut *self.a, &mut *self.b)
        };
        let far = sizes.far;
        let core = of.shape.filter(|_| matches!(of.ground, Ground::Face(_)));
        let own_radius = core.map_or(0.0, |c| c.radius());
        // the curve of a middle lives as long as the field that reads it
        let middle: Option<(Curve, [f64; 2])> = match core {
            Some(Shape::Rod { o, a, .. }) => {
                let line = Line::new(o, a).map_err(|_| Halt::Fine)?;
                Some((Curve::Line(line), of.bx.span_along(o, a)))
            }
            Some(Shape::Ring { o, a, big, .. }) => {
                let c = circle_about(o, a, big).ok_or(Halt::Fine)?;
                Some((c, [0.0, core::f64::consts::TAU]))
            }
            _ => None,
        };
        let mut own = Vec::new();
        let (param, over): (Param<'_>, Over) = match (&mut of.ground, core, &middle) {
            (Ground::Vertex(p), ..) => (Param::Point(*p), Over::point()),
            (Ground::Edge(r), ..) => (Param::Curve(r.curve), Over::along([r.from, r.to])),
            (Ground::Face(_), Some(Shape::Ball { o, .. }), _) => (Param::Point(o), Over::point()),
            (Ground::Face(_), _, Some((c, over))) => (Param::Curve(c), Over::along(*over)),
            (Ground::Face(f), ..) => {
                let surface = f.face.surface();
                let over = Over::face(f).ok_or(Halt::Fine)?;
                own.push((0, f));
                (Param::Surface(surface), over)
            }
        };
        let is_edge = matches!(param, Param::Curve(_)) && middle.is_none();
        let ask = Ask {
            most: sizes.most + own_radius,
            least_at: (own_radius - sizes.touch).max(0.0),
            above: if inside { sizes.touch } else { f64::INFINITY },
            touch: sizes.touch,
            size: far,
            least: true,
            // an edge may pass through the face
            cross: sizes.cross && own_radius == 0.0 && (is_edge || core.is_none()),
        };
        let field = Field::Off { shape, of: param };
        let mut room = Room {
            own,
            foot: Some(&mut other.ground),
        };
        let lows = hunt(&field, &over, ask, &mut room, work)?;
        let mut out = Vec::new();
        for low in lows {
            let Some(c) = param.point(&low.at) else {
                return Err(Halt::Fine);
            };
            out.extend(self.at_low(
                flip,
                &shape,
                own_radius,
                c,
                &low,
                field_is_signed(&shape),
                work,
            )?);
        }
        Ok(out)
    }

    /// The place of a least distance found at the point `c`, of the middle of the one patch at
    /// `radius` from it, from `shape`.
    #[allow(clippy::too_many_arguments)]
    fn at_low(
        &mut self,
        flip: bool,
        shape: &Shape,
        radius: f64,
        c: Point3,
        low: &Low,
        signed: bool,
        work: &mut Work<'_>,
    ) -> Result<Vec<Find>, Halt> {
        let slack = self.sizes.slack;
        let s = if signed {
            low.value
        } else {
            // half the square of the distance
            let double = low.value + low.value;
            Ivl::new(double.lo.max(0.0), double.hi.max(0.0)).sqrt()
        };
        let foot = shape.foot(c);
        if foot.is_none() && matches!(shape, Shape::Cone { .. }) {
            // past the apex, which is a vertex of its own
            return Ok(Vec::new());
        }
        let bend = shape.near(c.to_vec().map(Ivl::from)).bend;
        let turn = bend.map_or(0.0, |b| b.size() * (slack + low.loose));
        let side = if s.mid() < 0.0 { -1.0 } else { 1.0 };
        let over = s * Ivl::from(side) - Ivl::from(radius);
        if over.hi < -self.sizes.touch {
            return Ok(Vec::new());
        }
        let near_zero = over.lo <= self.sizes.touch && self.sizes.cross;
        let gap = Ivl::new(
            if near_zero {
                0.0
            } else {
                (over.lo - slack).max(0.0)
            },
            over.mag().max(over.hi) + slack,
        );
        if gap.lo > self.sizes.most {
            return Ok(Vec::new());
        }
        let n = foot.as_ref().and_then(|f| f.n);
        let on_shape = foot.map_or(c, |f| f.point);
        // from the middle to the shape
        let way = n.map(|n| n * -side);
        let on_own = way.map_or(c, |w| c + w * radius);
        let (at, n) = if flip {
            ([on_shape, on_own], way.map(|w| -w))
        } else {
            ([on_own, on_shape], way)
        };
        self.point(at, n.map(|n| (n, turn)), gap, low.loose, work)
    }

    /// The least places of two patches neither of which has a closed form.
    fn apart(&mut self, work: &mut Work<'_>) -> Result<Vec<Find>, Halt> {
        let sizes = self.sizes;
        let mut own = Vec::new();
        let param = |g: &'_ mut Ground<'a>| -> Option<(Param<'a>, Over)> {
            Some(match g {
                Ground::Vertex(p) => (Param::Point(*p), Over::point()),
                Ground::Edge(r) => (Param::Curve(r.curve), Over::along([r.from, r.to])),
                Ground::Face(f) => (Param::Surface(f.face.surface()), Over::face(f)?),
            })
        };
        let (pa, oa) = param(&mut self.a.ground).ok_or(Halt::Fine)?;
        let (pb, ob) = param(&mut self.b.ground).ok_or(Halt::Fine)?;
        let first = pa.dims();
        let over = oa.with(ob);
        if let Ground::Face(f) = &mut self.a.ground {
            own.push((0, f));
        }
        if let Ground::Face(f) = &mut self.b.ground {
            own.push((first, f));
        }
        let ask = Ask {
            most: sizes.most,
            least_at: 0.0,
            above: f64::INFINITY,
            touch: sizes.touch,
            size: sizes.far,
            least: true,
            cross: false,
        };
        let field = Field::Apart { a: pa, b: pb };
        let mut room = Room { own, foot: None };
        let lows = hunt(&field, &over, ask, &mut room, work)?;
        let mut out = Vec::new();
        for low in lows {
            let (x, y) = low.at.split_at(first.min(low.at.len()));
            let (Some(p), Some(q)) = (pa.point(x), pb.point(y)) else {
                return Err(Halt::Fine);
            };
            let double = low.value + low.value;
            let d = Ivl::new(double.lo.max(0.0), double.hi.max(0.0)).sqrt();
            let gap = Ivl::new((d.lo - sizes.slack).max(0.0), d.hi + sizes.slack);
            let n = (q - p).normalized().map(UnitVec3::as_vec);
            let n = n.map(|n| (n, 2.0 * (sizes.slack + low.loose) / d.lo.max(sizes.slack)));
            out.extend(self.point([p, q], n, gap, low.loose, work)?);
        }
        Ok(out)
    }

    /// The side a point of a find lies on for [`Self::falls`]: the edge or the vertex where it lies on
    /// the boundary of the patch's face, as the faces beside it go on from there.
    fn stand_at(&self, side: usize, point: Point3, work: &mut Work<'_>) -> Result<Stand<'a>, Halt> {
        let stand = self.stand(side, point);
        let patch = if side == 0 { &*self.a } else { &*self.b };
        let Ground::Face(face) = &patch.ground else {
            return Ok(stand);
        };
        let entity = face.boundary_at(point, self.sizes.slack, work)?;
        Ok(Stand {
            entity: entity.unwrap_or(stand.entity),
            ..stand
        })
    }

    /// Whether the points of a find slide nearer along the faces beside the edge or the vertex they
    /// lie on.
    fn falls(&mut self, f: &Find, work: &mut Work<'_>) -> Result<bool, Halt> {
        for [p, q] in f.tried() {
            let d = p.distance(q);
            let n = if d > self.sizes.touch {
                (q - p).normalized().map(UnitVec3::as_vec)
            } else {
                match f.tracks.first().map(|t| &t.way) {
                    Some(Way::Point { n, .. } | Way::Along { n, .. }) => Some(*n),
                    _ => None,
                }
            };
            let Some(n) = n else { continue };
            let (a, b) = (self.stand_at(0, p, work)?, self.stand_at(1, q, work)?);
            if matches!([a.entity, b.entity], [Entity::Face(_), Entity::Face(_)]) {
                continue;
            }
            let off = self.a.stray + self.b.stray + self.sizes.slack;
            let touch = self.sizes.touch;
            if slide(Some(&a), Some(&b), n, [d, off], touch, work)? == Slide::Falls {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The straight lines of a cylinder or a cone a flat face is held against
/// ([`Pair::rulings_cross`]).
const LINES: u32 = 8;

/// A point counts as on a trim where it is this many roundings inside.
const DEEP: f64 = 4.0;

/// The ends of a run or a strip are read this many roundings inside of it.
const INSET: f64 = 64.0;

/// The parameters just inside the ends and at the middle of the stretch `from..to`, `long` in
/// length; `None` where it is too short to have an inside.
fn inset(from: f64, to: f64, long: f64, slack: f64) -> Option<[f64; 3]> {
    let share = INSET * slack / long;
    let by = share * (to - from);
    (share < 0.25).then_some([from + by, 0.5 * (from + to), to - by])
}

/// The shares of a stretch a run is read at.
const TRIED: [f64; 3] = [0.5, 0.21, 0.83];

fn field_is_signed(shape: &Shape) -> bool {
    shape.is_surface()
}

/// Whether two finds are one pair of points, as far as both are read.
fn same_pair(f: &Find, g: &Find) -> bool {
    let off = |f: &Find| f.tracks.iter().map(|t| t.off).fold(0.0, f64::max);
    let by = off(f) + off(g);
    let [p, q] = f.witness;
    let [r, s] = g.witness;
    p.distance(r) <= by && q.distance(s) <= by
}

/// The distance two shapes keep that keep one.
fn level_of(s: &Shape, t: &Shape) -> Option<f64> {
    Some(match (*s, *t) {
        (Shape::Plane { o, .. }, Shape::Plane { o: p, n }) => (o - p).dot(n).abs(),
        (Shape::Cone { o, a, r, cos, sin }, Shape::Cone { o: p, r: q, .. }) => {
            // a point of the first where it is wide enough for the foot to be before the second's
            // apex
            let e = a.any_perp().as_vec();
            let wider = q + (p - o).length();
            let p = o + e * (r + wider) + a * (wider * cos / sin);
            t.foot(p)?.s.abs()
        }
        _ => (s.radius() - t.radius()).abs(),
    })
}

/// The way of a strip on `shape`, whose normal at the point `at` is `n` or its opposite, and how
/// far the normal may be turned where the shape is off by `slack`.
fn strip_way(strip: &Strip, shape: &Shape, at: Point3, n: Vec3, slack: f64) -> Option<(Way, f64)> {
    let (curve, from, to) = (strip.curve.clone(), strip.from, strip.to);
    if let Shape::Plane { .. } = shape {
        return Some((Way::Along { n, curve, from, to }, 0.0));
    }
    let sign = shape.foot(at)?.n?.dot(n).signum();
    let read = |t: f64| {
        let p = curve.point(t);
        let n = shape.foot(p)?.n? * sign;
        let bend = shape.near(p.to_vec().map(Ivl::from)).bend?;
        Some((p, n, slack * bend.size()))
    };
    let mid = 0.5 * (from + to);
    let (_, m, turn) = read(mid)?;
    let same = |f: &dyn Fn(Point3, Vec3) -> f64| {
        TRIED.iter().all(|k| {
            read(from + k * (to - from)).is_some_and(|(p, n, by)| f(p, n) <= SLACK + 2.0 * by)
        })
    };
    // along a straight line of the shape the normal stays, and round a circle about its axis it
    // goes round
    if curve.as_line().is_some() && same(&|_, n| (n - m).length()) {
        let way = Way::Along {
            n: m,
            curve,
            from,
            to,
        };
        return Some((way, turn));
    }
    if let Curve::Circle(c) = &curve {
        let f = c.frame();
        let (centre, z) = (f.origin(), f.z().as_vec());
        let out = |p: Point3| {
            (p - centre)
                .normalized()
                .map_or(Vec3::ZERO, UnitVec3::as_vec)
        };
        let e = out(curve.point(mid));
        let (away, up) = (e.dot(m), z.dot(m));
        if same(&|p, n| (n - out(p) * away - z * up).length()) {
            let way = Way::Round {
                centre,
                axes: [f.x().as_vec(), f.y().as_vec() * c.sense().sign(), z],
                radius: c.radius().mm(),
                n: [away, up],
                from,
                to,
            };
            return Some((way, turn));
        }
    }
    let way = Way::Bent {
        shape: *shape,
        sign,
        curve,
        from,
        to,
    };
    Some((way, turn))
}

/// The stretches of a path in a patch.
fn stretches(
    ground: &mut Ground<'_>,
    path: &RunSide,
    over: [f64; 2],
    slack: f64,
    work: &mut Work<'_>,
) -> Result<Vec<[f64; 2]>, Halt> {
    match path {
        RunSide::Curve(c) => ground.stretches(c, over, None, slack, work),
        RunSide::Point(p) => Ok(if ground.is_inside(*p, slack, work)? {
            vec![over]
        } else {
            Vec::new()
        }),
    }
}

/// What two lists of stretches, each in order, share.
fn common(a: &[[f64; 2]], b: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for &[s, e] in a {
        for &[t, f] in b {
            let (from, to) = (s.max(t), e.min(f));
            if from < to {
                out.push([from, to]);
            }
        }
    }
    out
}

/// The stretches of a whole turn with one that runs over its start made one.
fn joined(mut on: Vec<[f64; 2]>, [from, to]: [f64; 2]) -> Vec<[f64; 2]> {
    if on.len() < 2 {
        return on;
    }
    let (Some(&[s, e]), Some(&[t, f])) = (on.first(), on.last()) else {
        return on;
    };
    if s <= from && f >= to {
        on.pop();
        on.remove(0);
        on.push([t, f + (e - s)]);
    }
    on
}

impl Param<'_> {
    /// The point at the parameters `y`.
    fn point(&self, y: &[f64]) -> Option<Point3> {
        match (self, y) {
            (Self::Point(p), []) => Some(*p),
            (Self::Curve(c), [t]) => Some(c.point(*t)),
            (Self::Surface(s), [u, v]) => Some(s.point(scx_num::vector2d::Point2::new(*u, *v))),
            _ => None,
        }
    }
}
