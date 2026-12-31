// Written for solidcorex. Apache-2.0.
//! The tip of a web, cut off at the flat face it came out over (row PF9669).
//!
//! Two walls beside a moved face can meet in an edge that ends on it: the web between two bores
//! that open into one another, under a bevel. The replacement slides that corner along the edge
//! to the face's new place and looks at nothing on the way. Where the edge passes the plane of the
//! face that both walls end on (the top beside the bevel), the tip then stands over that face, or,
//! the other way about, a groove goes down through the floor it stood on. Every loop is sound and
//! no two faces cross, so neither the crossing search nor the full check sees it.
//!
//! The walls end on that face, and so does the moved one. So the crossing ends there: the tip is
//! cut off on the plane (a groove filled up to it), and a piece of the face appears between them,
//! as where the same shape is cut at once.
//!
//! **Which.** A corner of three faces, before and after, that goes from one side of the plane of a
//! fourth to the other, where one of the three lay wholly on the first side and has an edge with
//! the fourth, and each of the other two has one too, or lies on the first one's outline between
//! two such edges (the middle ones of several bores in a row). It does not matter which of the
//! faces moved. Not where one of the three lies in the fourth's plane: a piece of a split flat, moved off
//! the rest of it, leaves a step.
//!
//! Where a face lies is read from its whole outline, each edge's lowest and highest point enclosed
//! ([`Curve::heights_over`](scx_curve::Curve::heights_over)). That holds the inside too on a plane and
//! on a cylinder, whose rulings end on the outline, and wherever the surface is shown to have no level
//! point ([`Surface::along`]). On any other the range of the whole surface piece is taken, and where
//! that leaves the side open there is no tip as far as this goes: the edit stays as it is.
//!
//! **How.** By a block that stands on the plane over the tip and a little way round it. Refused by
//! name ([`MoveRefusal::WebOver`]) are a tip that runs on into another wall, a block that changes any
//! face but the walls of the tip and the face it stands on, and a tip whose piece of the face is not
//! shown to be more than two zones wide: the crossings on its two sides, each known to the zone, are
//! then not told apart. That width is judged by points of the tip near a plane beside it. Few enough
//! of them is no proof that a wider piece is wide everywhere.
//!
//! A tip shown to rise no more than the zone, every corner and edge of it, is left: the plane holds it
//! at the resolution. A later move that brings it out farther cuts it.
//!
//! **Not told.** Where the corner itself is within the zone, the edges say whether a tip rises, in the
//! body as it was and as it is. A height too near the zone to tell is read finer. Where one is
//! still open there is no tip as far as this goes: the edit stays as it is. Where the other body's
//! height leaves it to the open one whether there is a tip, the edit says so
//! ([`WarningKind::WebTipUnread`]), for an open height may hide a tip of any size. That says nothing
//! more than that it is not known, and never refuses the body: what is read for it alone has a small
//! grant of its own, polls the stop, and past the grant the warning is given.
//!
//! perf: every edit reads its corners that moved against the planes beside them, each face once for
//! each plane, charged and stopped, the bodies before and after on one budget; one Boolean of the whole
//! body for each tip.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Warning, WarningKind};
use scx_brep::{Brep, Changes, EdgeShape, Entity, Face, FaceId, Origin, Vertex, VertexId};
use scx_curve::{Curve, CurveError, HeightReach};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::draft::out_side;
use crate::error::LocalError;
use crate::motion::MoveRefusal;
use crate::plug::carried;
use crate::swept::both;
use crate::wedge::tool_faces_as;

/// Points read on an edge that rises over the plane, for the room its tip takes.
const STEPS: u8 = 8;

/// Zones the block goes round a tip at least. With 64 the Boolean lost its crossings with arcs of
/// radius 100; from 1000 on it did not.
const ROOM: f64 = 1024.0;

/// Points or uses looked at for one unit of the budget, which stands for the enclosure of a piece of a
/// curve ([`enclosure_units`](scx_curve::enclosure_units)): the reading of a body whose corners pass no
/// plane is then not what uses a small budget up.
const GLANCES: usize = 1024;

/// How finely the heights of an edge are read, in zones.
const FINE: f64 = 1.0 / 64.0;

/// Readings of an edge whose highest point is not told from the zone, each finer than the last by
/// [`FINE`]. The fourth is to 6e-8 zones, where rounding takes over.
const READINGS: u8 = 4;

/// Units that an edit may spend, once, on heights that decide nothing but whether a warning is given
/// ([`unread`]), beside its budget: an edge of low degree takes a few tens.
const DOUBTS: u64 = 1024;

/// A plane: a point of it and its natural normal.
type Flat = (Point3, UnitVec3);

/// A tip in the moved body.
struct Tip {
    /// The corner.
    at: VertexId,
    /// The face it came out over, in the body as it was.
    past: FaceId,
    /// The faces it may be of, in the body as it was.
    walls: BTreeSet<FaceId>,
    /// The way it stands off the plane.
    way: UnitVec3,
}

/// The plane `f` lies on: its own, or the one that holds a net's points to within the zone. The net
/// is only read here, never written as the plane.
fn flat(f: Face<'_>, zone: f64) -> Option<Flat> {
    match f.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z())),
        Surface::Nurbs(net) => {
            let n = net.domain();
            // The points hold the net between its ends only.
            let uv = f.uv_box()?;
            if !(n.contains_point(uv.min(), 0.0) && n.contains_point(uv.max(), 0.0)) {
                return None;
            }
            let mid = Point2::new(0.5 * (n.min().x + n.max().x), 0.5 * (n.min().y + n.max().y));
            let z = f.surface().normal(mid, [Approach::Below; 2])?;
            let on = (f.surface().point(mid), z);
            let held = |p: &[f64; 3]| height(Point3::new(p[0], p[1], p[2]), on).abs() <= zone;
            net.points().points().iter().all(held).then_some(on)
        }
        _ => None,
    }
}

fn height(p: Point3, (o, z): Flat) -> f64 {
    (p - o).dot(z.as_vec())
}

/// The faces round a vertex.
fn round(v: Vertex<'_>) -> BTreeSet<FaceId> {
    let edges = v.edges();
    edges.flat_map(|e| e.fins().map(|x| x.face)).collect()
}

/// The faces across the edges of `f`.
fn beside(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    let uses = body.face(f).into_iter().flat_map(Face::uses);
    uses.flat_map(|u| u.edge().fins().map(|x| x.face))
        .filter(|&g| g != f)
        .collect()
}

/// The faces across the outline of `f` between two edges it has with `past`.
fn between(f: Face<'_>, past: FaceId) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for lp in f.loops() {
        let across: Vec<Option<FaceId>> = lp
            .uses()
            .map(|u| u.edge().fins().map(|x| x.face).find(|&g| g != f.id()))
            .collect();
        if across.iter().filter(|&&g| g == Some(past)).count() >= 2 {
            out.extend(across.into_iter().flatten().filter(|&g| g != past));
        }
    }
    out
}

/// Where a face lies about a plane, the zone to either side of it none.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Side {
    /// All of it on the plane or on the normal's side, and some of it off the plane.
    Over,
    /// The same on the other side.
    Under,
    /// On both sides, or all of it in the plane.
    Neither,
    /// Not told.
    Open,
}

/// The side of a plane that heights from it say, and whether they are all within the zone of it.
fn told(h: HeightReach, zone: f64) -> (Side, bool) {
    let (under, over) = (h.least.hi < -zone, h.most.lo > zone);
    let (no_under, no_over) = (h.least.lo >= -zone, h.most.hi <= zone);
    let side = match (under, over) {
        (true, true) => Side::Neither,
        (true, false) if no_over => Side::Under,
        (false, true) if no_under => Side::Over,
        (false, false) if no_under && no_over => Side::Neither,
        _ => Side::Open,
    };
    (side, no_under && no_over)
}

/// Whether a tip rises by more than the zone over a plane.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Rise {
    /// Every point of its edges is shown to be within the zone.
    Within,
    /// Some point is shown to be over it.
    Over,
    /// Not told.
    Open,
}

/// What the enclosure of the highest point of an edge says.
fn rise(most: Ivl, zone: f64) -> Rise {
    if most.lo > zone {
        Rise::Over
    } else if most.hi <= zone {
        Rise::Within
    } else {
        Rise::Open
    }
}

/// What the heights of a corner's edges, before and after, say of a tip there.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Came {
    /// It came out over the face.
    Out,
    /// There is none, or it stood there before.
    Not,
    /// Not told.
    Open,
}

const fn came(was: Rise, now: Rise) -> Came {
    match (was, now) {
        (Rise::Within, Rise::Over) => Came::Out,
        (Rise::Over, _) | (_, Rise::Within) => Came::Not,
        (Rise::Open, _) | (_, Rise::Open) => Came::Open,
    }
}

/// A corner of which it is not told whether it has a tip.
struct Doubt {
    at: VertexId,
    past: FaceId,
    /// The plane of `past` after the edit, the normal the way the tip would stand.
    on: Flat,
    /// The height after the edit; `None` where only the one before is read, and open.
    now: Option<Rise>,
}

/// The faces and planes of one body, each read once, charged and stopped.
struct Reads<'a> {
    body: &'a Brep,
    zone: f64,
    stop: &'a Stop,
    /// Glances not charged yet.
    glances: usize,
    flats: BTreeMap<FaceId, Option<Flat>>,
    beside: BTreeMap<FaceId, BTreeSet<FaceId>>,
    /// By the face read and the face whose plane it is read against.
    sides: BTreeMap<(FaceId, FaceId), (Side, bool)>,
    ends: BTreeMap<(FaceId, FaceId), bool>,
    between: BTreeMap<(FaceId, FaceId), BTreeSet<FaceId>>,
}

impl<'a> Reads<'a> {
    const fn new(body: &'a Brep, zone: f64, stop: &'a Stop) -> Self {
        Self {
            body,
            zone,
            stop,
            glances: 0,
            flats: BTreeMap::new(),
            beside: BTreeMap::new(),
            sides: BTreeMap::new(),
            ends: BTreeMap::new(),
            between: BTreeMap::new(),
        }
    }

    /// Counts `n` points or uses looked at, a unit for every [`GLANCES`] of them.
    fn glance(&mut self, budget: &mut Budget, n: usize) -> Result<(), CurveError> {
        self.glances += n;
        let units = self.glances / GLANCES;
        self.glances %= GLANCES;
        self.spend(budget, units)
    }

    fn spend(&mut self, budget: &mut Budget, n: usize) -> Result<(), CurveError> {
        self.stop.check().map_err(|_| CurveError::Stopped)?;
        Ok(budget.charge(n as u64)?)
    }

    /// The heights of an edge over the plane `on`, to `fine`.
    fn edge(
        &mut self,
        budget: &mut Budget,
        (curve, over): (&Curve, Extent1d),
        on: Flat,
        fine: f64,
    ) -> Result<Option<HeightReach>, CurveError> {
        self.spend(budget, 1)?;
        curve.heights_over(over, on.0, on.1, fine, budget, self.stop)
    }

    /// The plane of `f` ([`flat`]).
    fn flat(&mut self, budget: &mut Budget, f: FaceId) -> Result<Option<Flat>, CurveError> {
        if let Some(on) = self.flats.get(&f) {
            return Ok(*on);
        }
        let face = self.body.face(f);
        self.glance(
            budget,
            match face.map(Face::surface) {
                Some(Surface::Nurbs(net)) => net.points().points().len(),
                _ => 1,
            },
        )?;
        let on = face.and_then(|f| flat(f, self.zone));
        self.flats.insert(f, on);
        Ok(on)
    }

    /// The faces across the edges of `f` ([`beside`]).
    fn beside(&mut self, budget: &mut Budget, f: FaceId) -> Result<&BTreeSet<FaceId>, CurveError> {
        if !self.beside.contains_key(&f) {
            self.glance(budget, self.body.face(f).map_or(1, |f| f.uses().count()))?;
        }
        let body = self.body;
        Ok(self.beside.entry(f).or_insert_with(|| beside(body, f)))
    }

    /// Whether `g` ends on `past`, or a wall that an opening cuts in two does with its other piece.
    fn ends(&mut self, budget: &mut Budget, g: FaceId, past: FaceId) -> Result<bool, CurveError> {
        if let Some(&is) = self.ends.get(&(g, past)) {
            return Ok(is);
        }
        let body = self.body;
        let across = self.beside(budget, past)?;
        let n = across.len();
        let on = body.face(g).map(Face::surface);
        let is = across.contains(&g)
            || across
                .iter()
                .any(|h| body.face(*h).map(Face::surface) == on);
        self.glance(budget, n)?;
        self.ends.insert((g, past), is);
        Ok(is)
    }

    /// [`between`].
    fn between(
        &mut self,
        budget: &mut Budget,
        f: FaceId,
        past: FaceId,
    ) -> Result<&BTreeSet<FaceId>, CurveError> {
        if !self.between.contains_key(&(f, past)) {
            self.glance(budget, self.body.face(f).map_or(1, |f| f.uses().count()))?;
        }
        let face = self.body.face(f);
        Ok(self
            .between
            .entry((f, past))
            .or_insert_with(|| face.map_or_else(BTreeSet::new, |f| between(f, past))))
    }

    /// The lowest and the highest height of `f` over the plane `on`, each enclosed (module docs,
    /// "Which"). `None` where the outline or the surface has no enclosure.
    fn heights(
        &mut self,
        budget: &mut Budget,
        f: Face<'_>,
        on: Flat,
    ) -> Result<Option<HeightReach>, CurveError> {
        let mut outline: Option<HeightReach> = None;
        for u in f.uses() {
            let e = u.edge();
            let part = match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    self.edge(budget, (curve, *interval), on, FINE * self.zone)?
                }
                EdgeShape::Collapsed => {
                    self.spend(budget, 1)?;
                    let h = Ivl::from(height(u.start().point(), on));
                    Some(HeightReach { least: h, most: h })
                }
            };
            let Some(part) = part else { return Ok(None) };
            outline = Some(outline.map_or(part, |o| o.hull(part)));
        }
        if matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)) && outline.is_some() {
            return Ok(outline);
        }
        if let Surface::Nurbs(net) = f.surface() {
            self.spend(budget, net.points().points().len())?;
        }
        let Some(all) = f
            .uv_box()
            .and_then(|uv| f.surface().along(on.1.as_vec(), uv))
        else {
            return Ok(None);
        };
        let level = |d: Ivl| d.lo <= 0.0 && d.hi >= 0.0;
        if outline.is_some() && !(level(all.du) && level(all.dv)) {
            return Ok(outline);
        }
        let from = Ivl::from(on.0.to_vec().dot(on.1.as_vec()));
        let all = all.range - from;
        let ends = outline.unwrap_or(HeightReach {
            least: all,
            most: all,
        });
        Ok(Some(HeightReach {
            least: Ivl::new(all.lo.min(ends.least.lo), ends.least.hi),
            most: Ivl::new(ends.most.lo, all.hi.max(ends.most.hi)),
        }))
    }

    /// Where `f` lies about the plane of `past`, and whether it is a flat face that lies in it, the
    /// whole of it.
    fn side(
        &mut self,
        budget: &mut Budget,
        f: FaceId,
        past: FaceId,
    ) -> Result<(Side, bool), CurveError> {
        if let Some(&s) = self.sides.get(&(f, past)) {
            return Ok(s);
        }
        let mut read = (Side::Open, false);
        if let (Some(face), Some(on)) = (self.body.face(f), self.flat(budget, past)?)
            && let Some(h) = self.heights(budget, face, on)?
        {
            let (side, level) = told(h, self.zone);
            read = (side, level && self.flat(budget, f)?.is_some());
        }
        self.sides.insert((f, past), read);
        Ok(read)
    }

    /// The tip that stands at the corner `at` over the plane `on`, whose normal is the way it stands:
    /// its corners over the plane by more than the zone, `at` with them.
    fn reach(&mut self, budget: &mut Budget, at: VertexId, on: Flat) -> Result<Reach, CurveError> {
        let mut out = Reach {
            corners: BTreeSet::from([at]),
            points: Vec::new(),
        };
        let mut next = vec![at];
        while let Some(v) = next.pop().and_then(|v| self.body.vertex(v)) {
            for e in v.edges() {
                self.spend(budget, 1)?;
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let first = e.start().id() == v.id();
                let far = if first { e.end() } else { e.start() };
                let (from, mut to) = if first {
                    (interval.min(), interval.max())
                } else {
                    (interval.max(), interval.min())
                };
                if height(far.point(), on) > self.zone {
                    if out.corners.insert(far.id()) {
                        next.push(far.id());
                    }
                } else {
                    // Only the room to cut in: what is left standing is read after.
                    let mut over = from;
                    for _ in 0..f64::MANTISSA_DIGITS {
                        let mid = 0.5 * (over + to);
                        if height(curve.point(mid), on) > 0.0 {
                            over = mid;
                        } else {
                            to = mid;
                        }
                    }
                }
                out.points.extend((0..=STEPS).map(|i| {
                    let s = f64::from(i) / f64::from(STEPS);
                    curve.point(from + (to - from) * s)
                }));
            }
        }
        Ok(out)
    }

    /// Whether an edge of the tip at `at` rises by more than the zone over `on`.
    fn rises(&mut self, budget: &mut Budget, at: VertexId, on: Flat) -> Result<Rise, CurveError> {
        let mut read = BTreeSet::new();
        let mut out = Rise::Within;
        for v in self.reach(budget, at, on)?.corners {
            for e in self.body.vertex(v).into_iter().flat_map(Vertex::edges) {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                if !read.insert(e.id()) {
                    continue;
                }
                match self.edge_rises(budget, (curve, *interval), on)? {
                    Rise::Over => return Ok(Rise::Over),
                    Rise::Open => out = Rise::Open,
                    Rise::Within => {}
                }
            }
        }
        Ok(out)
    }

    /// Whether an edge rises by more than the zone over `on`, read finer while that is open.
    fn edge_rises(
        &mut self,
        budget: &mut Budget,
        edge: (&Curve, Extent1d),
        on: Flat,
    ) -> Result<Rise, CurveError> {
        let mut fine = self.zone;
        let mut last = None;
        for _ in 0..READINGS {
            fine *= FINE;
            let Some(h) = self.edge(budget, edge, on, fine)? else {
                break;
            };
            let told = rise(h.most, self.zone);
            // A closed form says the same at every fineness.
            if told != Rise::Open || last == Some(h.most) {
                return Ok(told);
            }
            last = Some(h.most);
        }
        Ok(Rise::Open)
    }
}

/// A tip as [`Reads::reach`] finds it.
struct Reach {
    corners: BTreeSet<VertexId>,
    /// Points of its edges down to the plane.
    points: Vec<Point3>,
}

/// The corners of `now` that came out over a face beside them (module docs, "Which"), and those of
/// which that is not told ("Not told").
fn tips(
    was: &mut Reads<'_>,
    now: &mut Reads<'_>,
    budget: &mut Budget,
    changes: &Changes,
) -> Result<(Vec<Tip>, Vec<Doubt>), CurveError> {
    let (body, zone) = (was.body, was.zone);
    let (mut out, mut doubts) = (Vec::new(), Vec::new());
    // A corner that stays passes only a plane that moved.
    let moved = |f: &Face<'_>| {
        let to = now.body.face(f.id());
        to.is_none_or(|g| g.surface() != f.surface())
    };
    let by_moved: BTreeSet<FaceId> = body
        .faces()
        .filter(moved)
        .flat_map(|f| beside(body, f.id()))
        .collect();
    // The flat faces beside a face, with their planes before and after.
    let mut near: BTreeMap<FaceId, Vec<(FaceId, Flat, Flat)>> = BTreeMap::new();
    for v in body.vertices() {
        let Some(to) = now.body.vertex(v.id()) else {
            continue;
        };
        let faces = round(v);
        let stays = to.point() == v.point() && faces.is_disjoint(&by_moved);
        if stays || faces.len() != 3 || round(to).len() != 3 {
            continue;
        }
        let mut next = BTreeMap::new();
        for f in &faces {
            if !near.contains_key(f) {
                let mut flats = Vec::new();
                for g in was.beside(budget, *f)?.clone() {
                    let Some(old) = was.flat(budget, g)? else {
                        continue;
                    };
                    let Some(to) = carried(now.body, changes, g) else {
                        continue;
                    };
                    // One plane has one normal before and after, or the heights say nothing.
                    if let Some(new) = now.flat(budget, to)?
                        && old.1.dot(new.1.as_vec()) > 0.0
                    {
                        flats.push((g, old, new));
                    }
                }
                near.insert(*f, flats);
            }
            let flats = near.get(f).into_iter().flatten();
            next.extend(flats.map(|&(g, old, new)| (g, (old, new))));
        }
        for f in &faces {
            next.remove(f);
        }
        was.glance(budget, next.len())?;
        for (past, (old, new)) in next {
            let (h0, h1) = (height(v.point(), old), height(to.point(), new));
            // Not through the plane: it stays on its side of it.
            if h0.abs() > zone && h1.abs() > zone && h0 * h1 > 0.0 {
                continue;
            }
            // A piece of the same flat, moved off the rest of it, leaves a step and no tip.
            let mut level = false;
            for f in &faces {
                level = level || was.flat(budget, *f)?.is_some() && was.side(budget, *f, past)?.1;
            }
            if level {
                continue;
            }
            let mut walls = BTreeSet::new();
            let mut found = None;
            for f in &faces {
                if !was.ends(budget, *f, past)? {
                    continue;
                }
                let (side, _) = was.side(budget, *f, past)?;
                let way = match side {
                    Side::Under => new.1,
                    Side::Over => -new.1,
                    Side::Open | Side::Neither => continue,
                };
                let up = |h: f64, z: UnitVec3| h * z.dot(way.as_vec()).signum();
                if up(h1, new.1) < -zone {
                    continue;
                }
                let run = was.between(budget, *f, past)?.clone();
                let mut all = true;
                for g in &faces {
                    all = all && (g == f || run.contains(g) || was.ends(budget, *g, past)?);
                }
                if !all {
                    continue;
                }
                // The corner is in the plane: a tip where an edge or another corner is shown to rise,
                // and none did before.
                if up(h1, new.1) <= zone {
                    let from = if old.1.dot(way.as_vec()) > 0.0 {
                        old.1
                    } else {
                        -old.1
                    };
                    let on = (new.0, way);
                    let before = was.rises(budget, v.id(), (old.0, from))?;
                    // What stands after an open height decides nothing but what is said.
                    let after = match before {
                        Rise::Over => continue,
                        Rise::Open => None,
                        Rise::Within => Some(now.rises(budget, v.id(), on)?),
                    };
                    match after.map_or(Came::Open, |after| came(before, after)) {
                        Came::Out => {}
                        Came::Not => continue,
                        Came::Open => {
                            doubts.push(Doubt {
                                at: v.id(),
                                past,
                                on,
                                now: after,
                            });
                            continue;
                        }
                    }
                }
                walls.extend(run);
                walls.extend(&faces);
                found = Some(way);
            }
            if let Some(way) = found {
                out.push(Tip {
                    at: v.id(),
                    past,
                    walls,
                    way,
                });
            }
        }
    }
    Ok((out, doubts))
}

/// What the edit says of `doubts`, once for a corner and a face. Not of a corner that `met` holds: a
/// tip that stands there is taken. A corner beside such a one is said, for the edge that is open there
/// may be another than any that was cut. The heights not read yet are read on `grant` units for all of
/// them, and it is said of those the grant does not reach; a stop goes up. This is not in the edit's
/// report: a step after it could then be refused for a warning.
fn unread(
    now: &mut Reads<'_>,
    grant: u64,
    doubts: Vec<Doubt>,
    met: &BTreeSet<(VertexId, FaceId)>,
) -> Result<Vec<Warning>, CurveError> {
    let mut said: BTreeSet<(VertexId, FaceId)> = BTreeSet::new();
    let (mut left, mut spent) = (Budget::new(grant), false);
    for d in doubts {
        now.stop.check().map_err(|_| CurveError::Stopped)?;
        if met.contains(&(d.at, d.past)) || said.contains(&(d.at, d.past)) {
            continue;
        }
        let after = match d.now {
            Some(after) => after,
            None if spent => Rise::Open,
            None => {
                let read = now.rises(&mut left, d.at, d.on);
                match read {
                    Err(CurveError::Exhausted(_)) => {
                        spent = true;
                        Rise::Open
                    }
                    read => read?,
                }
            }
        };
        // An open height before the edit, or this one, is what is not told.
        if came(Rise::Open, after) == Came::Open {
            said.insert((d.at, d.past));
        }
    }
    let warning = |(at, face)| Warning {
        entity: Entity::Vertex(at),
        kind: WarningKind::WebTipUnread { face },
    };
    Ok(said.into_iter().map(warning).collect())
}

/// Whether `points`, a tip's, all lie within two zones of the plane of one of `own`, the faces at its
/// corners: the piece of the face that it would leave is then not shown to be wider (module docs, "How").
fn within(
    now: &mut Reads<'_>,
    budget: &mut Budget,
    own: &BTreeSet<FaceId>,
    points: &[Point3],
) -> Result<bool, CurveError> {
    for &f in own {
        now.glance(budget, points.len())?;
        if let Some(p) = now.flat(budget, f)?
            && points.iter().all(|&q| height(q, p).abs() <= 2.0 * now.zone)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether an edit by a block that made `now` of `was` changed a face that `mine` does not name:
/// removed, trimmed, split or merged it. A face with the edges it had, between the same corners, is
/// not changed: the Boolean may write a net anew as the plane it is.
fn strays(was: &Brep, now: &Brep, changes: &Changes, mine: impl Fn(&FaceId) -> bool) -> bool {
    let c = &changes.faces;
    let outline = |b: &Brep, f: FaceId| -> BTreeSet<_> {
        let uses = b.face(f).into_iter().flat_map(Face::uses);
        uses.map(|u| (u.edge().id(), u.edge().ends())).collect()
    };
    let of = |o: &Origin| matches!(o, Origin::Face(f) if !mine(f));
    c.removed.iter().any(|f| !mine(f))
        || c.replaced
            .iter()
            .any(|&(f, _)| !mine(&f) && outline(was, f) != outline(now, f))
        || c.split.iter().any(|x| !mine(&x.from))
        || c.created.iter().any(|x| x.1.iter().any(of))
        || c.merged.iter().any(|m| {
            !mine(&m.survivor) || m.absorbed.iter().any(|f| !mine(f)) || m.taken.iter().any(of)
        })
}

/// What one block takes off, or fills: a tip, or a row of them, each with a wall in common with
/// the next.
struct Cut {
    points: Vec<Point3>,
    /// How far round the points the block goes.
    room: f64,
    /// The faces at the tips' corners.
    own: BTreeSet<FaceId>,
    /// The faces the block may meet.
    walls: BTreeSet<FaceId>,
    /// The face it stands on, and its plane, the normal the way the tips stand.
    onto: FaceId,
    on: Flat,
    refusal: MoveRefusal,
}

/// The block that stands on the plane of `cut` over its points, an edge of it along `rail`, and its
/// face on the plane.
fn block(cut: &Cut, rail: Vec3, cx: &mut Cx<'_>) -> Result<Option<(Brep, FaceId)>, LocalError> {
    let (on, room) = (cut.on, cut.room);
    let Some(&at) = cut.points.first() else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(at - on.1 * height(at, on), on.1.as_vec(), rail) else {
        return Ok(None);
    };
    let range = |axis: Vec3| {
        let along = cut.points.iter().map(|&p| (p - frame.origin()).dot(axis));
        along.fold((0.0_f64, 0.0_f64), |(a, b), t| (a.min(t), b.max(t)))
    };
    let (x, y) = (range(frame.x().as_vec()), range(frame.y().as_vec()));
    let top = range(on.1.as_vec()).1;
    let corners = [
        Point2::new(x.0 - room, y.0 - room),
        Point2::new(x.1 + room, y.0 - room),
        Point2::new(x.1 + room, y.1 + room),
        Point2::new(x.0 - room, y.1 + room),
    ];
    let sides = corners.iter().zip(corners.iter().cycle().skip(1));
    let outline = sides.map(|(&a, &b)| Segment::line(a, b)).collect();
    let Ok(region) = Region::new(outline, Vec::new(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(top + room));
    let since = cx.scratch.unreported();
    let made = crate::plug::made(cx, |cx| scx_make::extrude(&region, &frame, span, cx))?;
    // The caller meters what its block charges, this look with it.
    cx.scratch.take_unreported(since);
    Ok(made.map(|m| (m.body, m.faces.start)))
}

/// `done`, a local edit of `body`, with every web's tip that it brought out over the face its walls
/// end on cut off there, and every groove so brought through one filled (module docs). Where it is not
/// told whether there is one, a [`WarningKind::WebTipUnread`]. The edit and this are one operation, on
/// one budget: `done`'s own work is counted in it.
///
/// # Errors
///
/// [`MoveRefusal::WebOver`] where the tip is not made to end on that face, or its piece of the face
/// is not shown to be wide enough;
/// [`LocalError::Stopped`] when the stop flag was set, a [`CurveError::Exhausted`] where the budget ran
/// out, [`LocalError::Boolean`] with the Boolean's
/// refusal, and the defects of the bodies read.
pub fn without_web_tips<K>(
    body: &Brep,
    done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let mut budget = cx.budget();
    budget.record(done.report.work);
    on_budget(body, done, &mut budget, cx)
        .inspect_err(|_| cx.scratch.note_unreported(budget.used()))
}

/// [`without_web_tips`] on `budget`, which holds what the edit's own work left of it.
fn on_budget<K>(
    body: &Brep,
    mut done: Done<K>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut met: BTreeSet<(VertexId, FaceId)> = BTreeSet::new();
    let mut cuts: Vec<Cut> = Vec::new();
    let mut was = Reads::new(body, zone, cx.stop);
    let mut now = Reads::new(&done.body, zone, cx.stop);
    let (found, doubts) = tips(&mut was, &mut now, budget, &done.changes)?;
    for tip in found {
        if met.contains(&(tip.at, tip.past)) {
            continue;
        }
        let refusal = MoveRefusal::WebOver {
            walls: tip.walls.iter().copied().collect(),
            face: tip.past,
        };
        let onto = carried(&done.body, &done.changes, tip.past);
        let Some(onto) = onto else {
            return Err(refusal.into());
        };
        let Some((o, _)) = now.flat(budget, onto)? else {
            return Err(refusal.into());
        };
        let on = (o, tip.way);
        let Reach { corners, points } = now.reach(budget, tip.at, on)?;
        let kept = tip.walls.iter().flat_map(|&f| done.changes.faces.kept(f));
        let walls: BTreeSet<FaceId> = kept.collect();
        let vertices = corners.iter().filter_map(|&v| done.body.vertex(v));
        let own: BTreeSet<FaceId> = vertices.flat_map(round).collect();
        met.extend(corners.into_iter().map(|v| (v, tip.past)));
        if within(&mut now, budget, &own, &points)? || !own.is_subset(&walls) {
            return Err(refusal.into());
        }
        // An arc between two of the points bulges by less than half their distance.
        let far = points
            .iter()
            .map(|&p| points.first().map_or(0.0, |&q| p.distance(q)));
        let room = far.fold(ROOM * zone, f64::max);
        let row = cuts.iter_mut().find(|c| {
            c.onto == onto
                && c.on.1.dot(on.1.as_vec()) > 0.0
                && c.own.intersection(&own).count() >= 2
        });
        if let Some(c) = row {
            c.points.extend(points);
            c.room = c.room.max(room);
            c.own.extend(own);
            c.walls.extend(walls);
        } else {
            cuts.push(Cut {
                points,
                room,
                own,
                walls,
                onto,
                on,
                refusal,
            });
        }
    }
    let mut tools = Vec::with_capacity(cuts.len());
    let mut own = Budget::new(budget.remaining());
    for cut in cuts {
        let mut rail = cut.on.1.any_perp().as_vec();
        for &f in &cut.own {
            let along = now
                .flat(budget, f)?
                .map(|(_, n)| cut.on.1.cross(n.as_vec()));
            if let Some(r) = along.filter(|r| r.length() > 0.1) {
                rail = r;
                break;
            }
        }
        let face = now.flat(budget, cut.onto)?;
        let (Some(out), Some((_, z)), Some(tool)) = (
            out_side(&done.body, cut.onto)?,
            face,
            cx.metered(&mut own, |cx| block(&cut, rail, cx))?,
        ) else {
            return Err(cut.refusal.into());
        };
        let op = if z.dot(cut.on.1.as_vec()) * out > 0.0 {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };
        tools.push((tool, op, cut));
    }
    budget.charge(own.used()).map_err(CurveError::from)?;
    let said = unread(&mut now, DOUBTS, doubts, &met)?;
    for ((tool, foot), op, cut) in tools {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        // A Boolean's work is in its report.
        let mut own = Budget::new(budget.remaining());
        let step = cx.metered(&mut own, |cx| both(&done.body, &tool, op, cx))?;
        let work = step.report.work;
        budget.charge(work).map_err(CurveError::from)?;
        let mut changes = step.changes;
        // A side of the block that leaves a trace met something else, or fell short of the tip.
        let strange = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(g)) if *g != foot);
        let mine = |f: &FaceId| *f == cut.onto || cut.walls.contains(f);
        let faces = &changes.faces;
        if strays(&done.body, &step.body, &changes, mine)
            || faces.created.iter().any(|c| c.1.iter().any(strange))
            || faces.merged.iter().any(|m| m.taken.iter().any(strange))
        {
            return Err(cut.refusal.into());
        }
        tool_faces_as(&mut changes, |g| (g == foot).then_some(cut.onto));
        done = done.then(Done::new(step.body, changes, step.report.kind()));
    }
    done.report.work = budget.used();
    done.report.warnings.extend(said);
    done.report.warnings.sort_unstable();
    done.report.warnings.dedup();
    Ok(done)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::{FRAC_PI_2, PI};

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeId};
    use scx_num::fmath;
    use scx_num::frame::Sense;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    use super::*;
    use crate::LocalDefect;

    const ZONE: f64 = 1e-5;

    /// The prism of height 1 over `outline`, drawn in the plane of `x` and `y`.
    fn prism(outline: Vec<Segment>, x: Vec3, y: Vec3) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, x.cross(y), x).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let made = scx_make::extrude(&region, &frame, span, cx).unwrap();
        (made.body, made.faces.start)
    }

    /// `body` with the edges `turn` stored the other way.
    fn stored(body: &Brep, turn: &[EdgeId]) -> Brep {
        let mut d = body.edit();
        for &e in turn {
            d.turn_edge(e);
        }
        d.finish(&Document::default()).unwrap().0
    }

    /// Where the face `f` lies about the plane through the origin across `z`, with its edges stored
    /// in every way.
    fn read(body: &Brep, f: FaceId, z: UnitVec3) -> (Side, bool) {
        let ids: Vec<EdgeId> = body
            .face(f)
            .unwrap()
            .uses()
            .map(|u| u.edge().id())
            .collect();
        let mut all = BTreeSet::new();
        let mut one = None;
        for bits in 0..1_u32 << ids.len() {
            let turn: Vec<EdgeId> = (0..ids.len())
                .filter(|i| bits >> i & 1 == 1)
                .map(|i| ids[i])
                .collect();
            let b = stored(body, &turn);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut reads = Reads::new(&b, ZONE, &stop);
            let on = (Point3::ORIGIN, z);
            let h = reads
                .heights(&mut budget, b.face(f).unwrap(), on)
                .unwrap()
                .unwrap();
            let got = told(h, ZONE);
            all.insert(format!("{got:?}"));
            one = Some(got);
        }
        assert_eq!(all.len(), 1, "{all:?}");
        one.unwrap()
    }

    /// The triangle (0, 0, 0), (1, 0, 1), (2, 0, z) over z = 0: a corner is read once, whichever way
    /// its edges are stored.
    #[test]
    fn a_triangles_side_does_not_go_by_how_its_edges_are_stored() {
        for (z, want) in [(0.0, Side::Over), (-1.0, Side::Neither)] {
            let p = [
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 1.0),
                Point2::new(2.0, z),
            ];
            let outline = (0..3).map(|i| Segment::line(p[i], p[(i + 1) % 3]));
            let (b, f) = prism(outline.collect(), Vec3::X, Vec3::Z);
            assert_eq!(read(&b, f, UnitVec3::Z), (want, false), "{z}");
        }
    }

    /// The arc of radius `r` about (0, `y`) from the angle `a` to `b`.
    fn arc(y: f64, r: f64, a: f64, b: f64) -> Segment {
        let at = |t: f64| Point2::new(r * fmath::cos(t), y + r * fmath::sin(t));
        Segment::arc(Point2::new(0.0, y), at(a), at(b), Sense::Forward)
    }

    /// Half a disc over its diameter's line: its corners are both on it, and the arc is not, in one
    /// piece or in two.
    #[test]
    fn a_half_disc_stands_off_the_line_of_its_diameter() {
        let base = Segment::line(Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0));
        let whole = vec![arc(0.0, 1.0, 0.0, PI), base];
        let split = vec![
            arc(0.0, 1.0, 0.0, FRAC_PI_2),
            arc(0.0, 1.0, FRAC_PI_2, PI),
            base,
        ];
        for outline in [whole, split] {
            let (b, f) = prism(outline, Vec3::X, Vec3::Y);
            assert_eq!(read(&b, f, UnitVec3::Y), (Side::Over, false));
        }
    }

    /// Corners in the plane do not make a tip one that is within the zone: its arc rises 0.5 zones
    /// or 3 over them. An arc as high as the zone, to the last bits, is not told.
    #[test]
    fn a_tip_is_within_the_zone_by_its_edges_too() {
        for (rise, want) in [
            (0.5 * ZONE, Rise::Within),
            (3.0 * ZONE, Rise::Over),
            (ZONE, Rise::Open),
        ] {
            // the circle through (-1, 0), (0, rise) and (1, 0)
            let below = Point2::new(0.0, 0.5 * (rise - 1.0 / rise));
            let ends = [Point2::new(1.0, 0.0), Point2::new(-1.0, 0.0)];
            let outline = vec![
                Segment::arc(below, ends[0], ends[1], Sense::Forward),
                Segment::line(ends[1], Point2::new(0.0, -1.0)),
                Segment::line(Point2::new(0.0, -1.0), ends[0]),
            ];
            let (b, f) = prism(outline, Vec3::X, Vec3::Y);
            let mut corners = b.face(f).unwrap().uses().map(scx_brep::Use::start);
            let corner = corners.find(|v| v.point().x > 0.5).unwrap().id();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut reads = Reads::new(&b, ZONE, &stop);
            let on = (Point3::ORIGIN, UnitVec3::Y);
            assert_eq!(
                reads.rises(&mut budget, corner, on).unwrap(),
                want,
                "{rise}"
            );
        }
    }

    /// A spent budget and a stop come out of the reading.
    #[test]
    fn the_reading_is_charged_and_stopped() {
        let base = Segment::line(Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0));
        let (b, f) = prism(vec![arc(0.0, 1.0, 0.0, PI), base], Vec3::X, Vec3::Y);
        let on = (Point3::ORIGIN, UnitVec3::Y);
        let (mut none, mut all) = (Budget::new(1), Budget::unlimited());
        let (go, stop) = (Stop::new(), Stop::new());
        let face = b.face(f).unwrap();
        let spent = Reads::new(&b, ZONE, &go).heights(&mut none, face, on);
        assert!(matches!(spent, Err(CurveError::Exhausted(_))), "{spent:?}");
        stop.set();
        let stopped = Reads::new(&b, ZONE, &stop).heights(&mut all, face, on);
        assert!(matches!(stopped, Err(CurveError::Stopped)), "{stopped:?}");
    }

    /// The highest point of a quadratic, at a third of it, is told from the zone at a thousandth of a
    /// zone to either side, which one reading to [`FINE`] leaves open: with the edge stored either way,
    /// from both its ends, and cut in two there.
    #[test]
    fn a_curved_edge_a_hair_over_the_zone_rises_and_one_a_hair_under_does_not() {
        for (peak, want) in [(1.001, Rise::Over), (0.999, Rise::Within)] {
            // the height is peak - (x - 1/3)^2 zones
            let (a, c) = (peak - 1.0 / 9.0, peak - 4.0 / 9.0);
            let at = |x: f64, z: f64| Point2::new(x, z * ZONE);
            let bent = |[a, b, c]: [Point2; 3]| Segment::parabola(a, b, c);
            let third = 1.0 / 3.0;
            let top = at(third, peak);
            let whole = vec![bent([at(0.0, a), at(0.5, a + third), at(1.0, c)])];
            let split = vec![
                bent([at(0.0, a), at(0.5 * third, peak), top]),
                bent([top, at(2.0 * third, peak), at(1.0, c)]),
            ];
            for mut outline in [whole, split] {
                let low = Point2::new(0.5, -1.0);
                outline.push(Segment::line(at(1.0, c), low));
                outline.push(Segment::line(low, at(0.0, a)));
                let (b, f) = prism(outline, Vec3::X, Vec3::Z);
                let uses = b.face(f).unwrap().uses();
                let ids: Vec<EdgeId> = uses.map(|u| u.edge().id()).collect();
                let bent = ids.iter().filter(|&&e| {
                    let shape = b.edge(e).unwrap().shape();
                    matches!(shape, EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
                });
                assert_eq!(bent.count(), ids.len() - 2);
                for b in [stored(&b, &[]), stored(&b, &ids)] {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut reads = Reads::new(&b, ZONE, &stop);
                    let on = (Point3::ORIGIN, UnitVec3::Z);
                    let corners = b.face(f).unwrap().uses().map(scx_brep::Use::start);
                    for v in corners.filter(|v| v.point().z > -0.5) {
                        assert_eq!(
                            reads.rises(&mut budget, v.id(), on).unwrap(),
                            want,
                            "{peak}"
                        );
                    }
                }
            }
        }
    }

    /// A plate with a pocket, two notches of it with a ridge between them, under a bevel over all three;
    /// the bevel; and the ridge's lower corner, on the bevel.
    fn ridged(cx: &mut Cx<'_>) -> (Brep, FaceId, VertexId) {
        let ring = |p: &[(f64, f64)]| -> Vec<Segment> {
            let p: Vec<Point2> = p.iter().map(|&(x, y)| Point2::new(x, y)).collect();
            let next = p.iter().cycle().skip(1);
            p.iter()
                .zip(next)
                .map(|(&a, &b)| Segment::line(a, b))
                .collect()
        };
        let plate = ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let pocket = ring(&[(8.0, 4.0), (8.0, 6.0), (9.9, 5.5), (9.86, 5.0), (9.9, 4.5)]);
        let region = Region::new(plate, vec![pocket], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        let made = scx_make::extrude(&region, &frame, span, cx).unwrap().body;
        // the bevel x + z = 13.75
        let wedge = ring(&[
            (9.75, 4.0),
            (10.0, 3.75),
            (11.0, 3.75),
            (11.0, 5.0),
            (9.75, 5.0),
        ]);
        let region = Region::new(wedge, Vec::new(), cx.doc.resolution()).unwrap();
        let origin = Point3::new(0.0, 11.0, 0.0);
        let frame = Frame::new(origin, -Vec3::Y, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(12.0));
        let tool = scx_make::extrude(&region, &frame, span, cx).unwrap().body;
        let body = both(&made, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let slope = |f: &Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().dot(Vec3::X).abs() > 0.1 && p.frame().z().dot(Vec3::Z).abs() > 0.1
            }
            _ => false,
        };
        let bevel = body.faces().find(slope).unwrap();
        let bevel = bevel.id();
        let on = |v: &Vertex<'_>| (v.point() - Point3::new(9.86, 5.0, 3.89)).length() < ZONE;
        let at = body.vertices().find(on).unwrap().id();
        (body, bevel, at)
    }

    /// `body` of [`ridged`] with the corner `at` of the bevel brought to the height `z`.
    fn raised(
        body: &Brep,
        (bevel, at): (FaceId, VertexId),
        z: f64,
        cx: &mut Cx<'_>,
    ) -> Done<crate::Replaced> {
        let face = body.face(bevel).unwrap();
        let Surface::Plane(p) = face.surface() else {
            unreachable!()
        };
        let by = Vec3::new(0.0, 0.0, z - body.vertex(at).unwrap().point().z);
        let f = p.frame();
        let to = Frame::new(f.origin() + by, f.z().as_vec(), f.x().as_vec()).unwrap();
        crate::replace_faces(body, &[(bevel, Surface::Plane(Plane::new(to)))], cx).unwrap()
    }

    /// Whether the edges at a corner of [`ridged`] rise over the plane of the top.
    fn ridge(body: &Brep, at: VertexId) -> Rise {
        let stop = Stop::new();
        let on = (Point3::new(0.0, 0.0, 4.0), UnitVec3::Z);
        let mut reads = Reads::new(body, ZONE, &stop);
        reads.rises(&mut Budget::unlimited(), at, on).unwrap()
    }

    /// A height of the ridge's corner of [`ridged`], a few last bits from a zone over the top, that leaves
    /// it open whether its edges rise over the zone, the corner itself being no higher.
    fn open_height(body: &Brep, ids: (FaceId, VertexId), cx: &mut Cx<'_>) -> f64 {
        let mut heights = (-32..32).map(|i| 4.0 + ZONE + f64::from(i) * f64::EPSILON);
        let open = heights.find(|&z| {
            let made = raised(body, ids, z, cx).body;
            let h = made.vertex(ids.1).unwrap().point().z - 4.0;
            h <= ZONE && ridge(&made, ids.1) == Rise::Open
        });
        open.unwrap()
    }

    /// The readings of the two bodies are one step on one budget.
    #[test]
    fn the_two_bodies_are_read_on_one_budget() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        // The corner is brought up into the plane of the top, and no farther: both bodies are read and
        // nothing is cut.
        let (body, bevel, at) = ridged(cx);
        let done = raised(&body, (bevel, at), 4.0, cx);
        let (stop, mut all) = (Stop::new(), Budget::unlimited());
        let mut was = Reads::new(&body, ZONE, &stop);
        let mut now = Reads::new(&done.body, ZONE, &stop);
        let (found, doubts) = tips(&mut was, &mut now, &mut all, &done.changes).unwrap();
        assert!(found.is_empty() && doubts.is_empty());
        let both = all.used();

        // Each body has a part in it.
        let on = (Point3::new(0.0, 0.0, 4.0), UnitVec3::Z);
        let mut one = Budget::unlimited();
        assert_eq!(now.rises(&mut one, at, on).unwrap(), Rise::Within);
        assert!((1..both).contains(&one.used()), "{} of {both}", one.used());

        let run = |limit: u64| {
            let done = Done::new(done.body.clone(), done.changes.clone(), done.report.clone());
            without_web_tips(&body, done, &mut PlainCx::with_budget(limit).cx(&doc))
        };
        let before = done.report.work;
        let all = before + both;
        assert_eq!(run(all).unwrap().report.work, all);
        let short = run(all - 1);
        assert!(
            matches!(
                &short,
                Err(LocalError::Defect(LocalDefect::Curve(
                    CurveError::Exhausted(_)
                )))
            ),
            "{short:?}"
        );
    }

    /// A tip is taken only where the old height is known low and the new one high. Known low after, or
    /// high before, there is none to take, whatever the other is; else it is not told.
    #[test]
    fn a_tip_is_not_told_where_the_open_height_decides() {
        use Rise::{Open, Over, Within};
        for (was, now, want) in [
            (Within, Over, Came::Out),
            (Within, Within, Came::Not),
            (Over, Within, Came::Not),
            (Over, Over, Came::Not),
            (Over, Open, Came::Not),
            (Open, Within, Came::Not),
            (Within, Open, Came::Open),
            (Open, Over, Came::Open),
            (Open, Open, Came::Open),
        ] {
            assert_eq!(came(was, now), want, "{was:?} {now:?}");
        }
    }

    /// The quadratic with its top 10 zones up, over [0, 1] and over the least span above 1. That holds
    /// no number between its ends, so nothing shows the top is reached: open, not low.
    #[test]
    fn a_span_with_nothing_between_its_ends_leaves_a_high_edge_open() {
        for (hi, lo, want) in [(1.0, 0.0, Rise::Over), (1.0_f64.next_up(), 1.0, Rise::Open)] {
            let knots = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
            let points = [[0.0, 0.0, 0.0], [0.5, 0.0, 20.0 * ZONE], [1.0, 0.0, 0.0]];
            let curve = Curve::Nurbs(
                NurbsCurve::new(knots, points.to_vec(), None)
                    .unwrap()
                    .into(),
            );
            let (b, _) = prism(
                vec![
                    arc(0.0, 1.0, 0.0, PI),
                    Segment::line(Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0)),
                ],
                Vec3::X,
                Vec3::Y,
            );
            let stop = Stop::new();
            let on = (Point3::ORIGIN, UnitVec3::Z);
            let over = Extent1d::new(lo, hi).unwrap();
            let read = Reads::new(&b, ZONE, &stop)
                .edge_rises(&mut Budget::unlimited(), (&curve, over), on)
                .unwrap();
            assert_eq!(read, want, "{lo} {hi}");
        }
    }

    /// The top of [`ridged`].
    fn top(body: &Brep) -> FaceId {
        let on = |f: &Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().dot(Vec3::Z).abs() > 0.9 && p.frame().origin().z > 3.9
            }
            _ => false,
        };
        body.faces().find(on).unwrap().id()
    }

    fn said(at: VertexId, face: FaceId) -> Warning {
        Warning {
            entity: Entity::Vertex(at),
            kind: WarningKind::WebTipUnread { face },
        }
    }

    /// The ridge's corner as high as the zone to the last bits: the edit stands as it is, and says once
    /// that the tip is not told. In the plane of the top, and known low, it says nothing.
    #[test]
    fn a_tip_that_is_not_told_is_said_and_the_edit_stands() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let (body, bevel, at) = ridged(cx);
        let ids = (bevel, at);
        let open = open_height(&body, ids, cx);
        let one = [said(at, top(&body))];
        for (z, want) in [(4.0, &[][..]), (open, &one[..])] {
            let done = raised(&body, ids, z, cx);
            let faces = done.body.faces().len();
            let done = without_web_tips(&body, done, cx).unwrap();
            assert_eq!(done.report.warnings, want, "{z}");
            assert_eq!(done.body.faces().len(), faces);
        }
    }

    /// Open before: said where the ridge is high or open after, and where the grant ends before that
    /// is read, and not where it is low; once for a corner, and not where a tip there is taken.
    #[test]
    fn an_open_height_before_is_said_unless_it_is_low_after() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let (body, bevel, at) = ridged(cx);
        let ids = (bevel, at);
        let past = top(&body);
        let open = open_height(&body, ids, cx);
        let (none, stop) = (BTreeSet::new(), Stop::new());
        let on = (Point3::new(0.0, 0.0, 4.0), UnitVec3::Z);
        for (z, rise, want) in [
            (4.0 + 3.0 * ZONE, Rise::Over, true),
            (open, Rise::Open, true),
            (4.0, Rise::Within, false),
        ] {
            let made = raised(&body, ids, z, cx).body;
            assert_eq!(ridge(&made, at), rise);
            let read = |grant: u64, met: &BTreeSet<_>| {
                let doubt = || Doubt {
                    at,
                    past,
                    on,
                    now: None,
                };
                let mut now = Reads::new(&made, ZONE, &stop);
                unread(&mut now, grant, vec![doubt(), doubt()], met).unwrap()
            };
            let one = [said(at, past)];
            let want = if want { &one[..] } else { &[] };
            assert_eq!(read(DOUBTS, &none), want, "{z}");
            assert_eq!(read(1, &none), one, "{z}");
            let met = BTreeSet::from([(at, past)]);
            assert_eq!(read(DOUBTS, &met), [], "{z}");
        }
    }

    /// Two corners joined by an edge in the plane, each with an edge of its own that goes up from it:
    /// three zones at the one, as high as the zone at the other. That the tip at the first is taken
    /// says nothing of the other.
    #[test]
    fn a_corner_beside_a_tip_that_is_taken_is_still_said() {
        let p = [
            (0.0, 0.0),
            (2.0, 0.0),
            (3.0, ZONE),
            (1.0, -1.0),
            (-1.0, 3.0 * ZONE),
        ];
        let p = p.map(|(x, z)| Point2::new(x, z));
        let outline = (0..5).map(|i| Segment::line(p[i], p[(i + 1) % 5]));
        let (b, f) = prism(outline.collect(), Vec3::X, Vec3::Z);
        let corner = |x: f64| {
            let mut corners = b.face(f).unwrap().uses().map(scx_brep::Use::start);
            let at = corners.find(|v| (v.point() - Point3::new(x, 0.0, 0.0)).length() < ZONE);
            at.unwrap().id()
        };
        let (taken, other) = (corner(0.0), corner(2.0));
        let on = (Point3::ORIGIN, UnitVec3::Z);
        let stop = Stop::new();
        let mut now = Reads::new(&b, ZONE, &stop);
        let mut height = |v| now.rises(&mut Budget::unlimited(), v, on).unwrap();
        assert_eq!((height(taken), height(other)), (Rise::Over, Rise::Open));
        for now in [None, Some(Rise::Open)] {
            let doubts = [taken, other].map(|at| Doubt {
                at,
                past: f,
                on,
                now,
            });
            let met = BTreeSet::from([(taken, f)]);
            let mut reads = Reads::new(&b, ZONE, &stop);
            let got = unread(&mut reads, DOUBTS, doubts.into(), &met).unwrap();
            assert_eq!(got, [said(other, f)]);
        }
    }

    /// A stop set at entry is answered for a corner read already, for one not read, and with no grant.
    #[test]
    fn a_set_stop_ends_the_warnings() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (body, _, at) = ridged(&mut plain.cx(&doc));
        let past = top(&body);
        let on = (Point3::new(0.0, 0.0, 4.0), UnitVec3::Z);
        let stop = Stop::new();
        stop.set();
        for (now, grant) in [(Some(Rise::Open), DOUBTS), (None, DOUBTS), (None, 0)] {
            let doubt = Doubt { at, past, on, now };
            let mut reads = Reads::new(&body, ZONE, &stop);
            let got = unread(&mut reads, grant, vec![doubt], &BTreeSet::new());
            assert!(matches!(got, Err(CurveError::Stopped)), "{got:?}");
        }
    }
}
