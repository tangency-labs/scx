// Written for solidcorex. Apache-2.0.
//! Open the vanishing ends of a wall between two cuts. The supporting
//! surfaces and the stroke stay fixed. Trim the two fans back to
//! their own vertices.
//!
//! The contact is read over the whole coincidence (row PF8475): a plane up to
//! the zone off it meets the rim twice, or not at all, and the build has
//! made one vertex of that. Past it the ends are taken back to where they
//! meet and on until the most curved one has turned by half the zone; short of it by
//! that turn alone. A new vertex stands midway between its ends and
//! records how far they are where that is past the zone. Every trimmed span is enclosed:
//! it only goes away from the contact, ends within the zone of s along the tangent
//! ([`Tangent::taken`]), and stays within `width` of the straight end. Two strips of the
//! enclosed length `reach` and that width, both sides counted, bound the area.
//!
//! A contact that is the only link between two parts is no wall and stays
//! one vertex (row PF8475). An edge shared by two contacts is trimmed at
//! each of its own ends; where the two would meet on it both contacts stay as they are.

mod rail;
mod tip;

use super::{Kept, Side};
use crate::error::{BooleanDefect, BooleanError};
use crate::imprint::EndsRaised;
use scx_brep::{
    Draft, Drafting, EdgeId, EdgeShape, EdgeUse, Entity, Face, FaceId, Origin, RegionId, ShellId,
    UseGeom, VertexId, VertexRecord,
    op::{Removal, Removed, Warning, WarningKind},
};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    cert::{Basis, Recorded},
    certified::gamma,
    extent1d::Extent1d,
    frame::Sense,
    interval::Ivl,
    units::{Accuracy, Length},
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_surface::Surface;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

type End = (EdgeId, usize);

#[derive(Clone, Copy)]
struct Tip {
    end: End,
    t: f64,
    rate: f64,
    direction: Vec3,
    bend: f64,
    turn: Vec3,
}

impl Tip {
    fn read(d: &Draft, end: End) -> Option<Self> {
        let e = d.edge(end.0)?;
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        Self::of(curve, *interval, end)
    }

    fn of(curve: &Curve, interval: Extent1d, end: End) -> Option<Self> {
        let (t, sign, side) = if end.1 == 0 {
            (interval.min(), 1., Approach::Above)
        } else {
            (interval.max(), -1., Approach::Below)
        };
        let [a, b] = curve.jet::<2>(t, side).d;
        let rate = sign / a.length();
        let direction = a * rate;
        let turn = b * (rate * rate);
        let bend = turn.length();
        (bend.is_finite() && direction.length() > 0.).then_some(Self {
            end,
            t,
            rate,
            direction,
            bend,
            turn,
        })
    }
}

/// The common tangent at the contact: the point it is read at and its unit direction.
#[derive(Clone, Copy)]
struct Tangent {
    p: Point3,
    axis: Vec3,
}

struct Corner {
    v: VertexId,
    line: Tangent,
    tips: Vec<Tip>,
}

impl Corner {
    fn read(d: &Draft, v: VertexId, ends: &[End]) -> Option<Self> {
        let tips = ends
            .iter()
            .map(|&end| Tip::read(d, end))
            .collect::<Option<Vec<_>>>()?;
        let axis = tips.iter().find(|t| t.bend == 0.).map(|t| t.direction)?;
        Some(Self {
            v,
            line: Tangent {
                p: d.vertex(v)?.point(),
                axis,
            },
            tips,
        })
    }
}

struct Cut {
    end: End,
    t: f64,
    side: usize,
}

struct Opening {
    v: VertexId,
    /// Each new vertex, with the farthest its ends or their lifts stand from it.
    points: [(Point3, f64); 2],
    cuts: Vec<Cut>,
    /// The farthest a trimmed span stands from the straight edge beside it.
    width: f64,
    /// The farthest one goes along the tangent, either way.
    reach: f64,
}

/// An end as the opening reads it: its side of the contact, how far along the tangent it
/// already starts, and its place, slope and bend across the tangent there.
struct Reach {
    side: usize,
    along: f64,
    across: Vec3,
    slope: Vec3,
    bend: Vec3,
}

/// A trimmed span: the parameter it ends at, its curve's point there, how far it goes along
/// the tangent and how far across it from the straight end, both bounded over the whole of it.
struct Span {
    t: f64,
    last: Point3,
    reach: f64,
    width: f64,
}

impl Tangent {
    fn across(&self, x: Vec3) -> Vec3 {
        x - self.axis * x.dot(self.axis)
    }

    fn reach(&self, curve: &Curve, tip: &Tip) -> Reach {
        let cosine = tip.direction.dot(self.axis);
        let from = curve.point(tip.t) - self.p;
        Reach {
            side: usize::from(cosine < 0.),
            along: from.dot(self.axis) * cosine.signum(),
            across: self.across(from),
            slope: self.across(tip.direction) * (1. / cosine.abs()),
            bend: self.across(tip.turn),
        }
    }

    /// The end `tip` taken back to `s` along the tangent. The step is the first derivative's, so
    /// what it reaches is enclosed at the parameter as stored: the span must go away from the
    /// contact all along (a curve that turns inside it is no thin end of this contact), start no more
    /// than the zone behind it and end within the zone of `s`. Across, it is held to the straight end
    /// `straight` by its quadratic's control points and the third derivative's remainder.
    fn taken(
        &self,
        curve: &Curve,
        interval: Extent1d,
        (tip, r): (&Tip, &Reach),
        straight: Vec3,
        s: f64,
        zone: f64,
    ) -> Option<Span> {
        let outward = if r.side == 0 { self.axis } else { -self.axis };
        let run = (s - r.along) / tip.direction.dot(outward);
        if run.is_nan() || run <= 0. {
            return None;
        }
        let t = tip.t + tip.rate * run;
        if !(t > interval.min() && t < interval.max()) {
            return None;
        }
        let dt = t - tip.t;
        let whole = Ivl::new(t.min(tip.t), t.max(tip.t));
        let [first, _, third] = curve.enclose_derivs_over::<3>(whole).d;
        let speed = along(first, outward) * Ivl::from(dt.signum());
        let place = |t: f64| {
            let q = curve.point_over(Ivl::from(t));
            along(offset(q, self.p), outward)
        };
        let (begins, ends) = (place(tip.t), place(t));
        let goes = speed.lo > 0.;
        let near = begins.lo >= -zone && ends.lo >= s - zone && ends.hi <= s + zone;
        if !(goes && near) {
            return None;
        }
        let last = curve.point(t);
        let hull = [
            r.across,
            r.across + self.across(tip.direction) * (0.5 * dt / tip.rate),
            self.across(last - self.p),
        ];
        let far = hull
            .iter()
            .map(|&x| (x - straight).length())
            .fold(0., f64::max);
        let left = third.norm().hi * (dt * dt * dt).abs() / 3.;
        let width = far + left + rounding(self.p);
        width.is_finite().then_some(Span {
            t,
            last,
            reach: ends.hi + (-begins.lo).max(0.),
            width,
        })
    }
}

/// `x` along `axis`, enclosed.
fn along(x: Vec3<Ivl>, axis: Vec3) -> Ivl {
    x.x * Ivl::from(axis.x) + x.y * Ivl::from(axis.y) + x.z * Ivl::from(axis.z)
}

/// `q - p`, enclosed.
fn offset(q: Point3<Ivl>, p: Point3) -> Vec3<Ivl> {
    Vec3::new(
        q.x - Ivl::from(p.x),
        q.y - Ivl::from(p.y),
        q.z - Ivl::from(p.z),
    )
}

/// What a distance read at `p` may be off by its coordinates' rounding, as the imprint allows it.
fn rounding(p: Point3) -> f64 {
    gamma(64) * p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// Whether an edge over `interval`, cut at its start and its end where `cuts` says, keeps a piece
/// longer than the zone.
fn remains(curve: &Curve, interval: Extent1d, cuts: [Option<f64>; 2], zone: f64) -> bool {
    let [lo, hi] = [
        cuts[0].unwrap_or_else(|| interval.min()),
        cuts[1].unwrap_or_else(|| interval.max()),
    ];
    lo < hi && curve.point(lo).distance(curve.point(hi)) > zone
}

impl Corner {
    /// How far along the common tangent the ends are taken back. The curved ends leave the straight
    /// one as `w + b s^2 / 2`; where the plane is past the rim they come back to it at one `s`,
    /// the crossing itself, and there the opening takes nothing away. From there (from the
    /// contact where they do not come back) it goes on until the most curved one has turned
    /// by half the zone. `None` for straight ends alone, or a bend the zone does not resolve.
    fn extent(&self, ends: &[Reach], zone: f64) -> Option<f64> {
        let (mut crossing, mut k) = (0.0_f64, 0.0_f64);
        for (tip, r) in self.tips.iter().zip(ends) {
            if tip.bend == 0. {
                continue;
            }
            let straight = self
                .tips
                .iter()
                .zip(ends)
                .find(|(t, x)| t.bend == 0. && x.side == r.side)?
                .1;
            let b = r.bend.length();
            // where it would stand at the contact, read back along its own bend
            let w =
                r.across - straight.across - r.slope * r.along + r.bend * (0.5 * r.along * r.along);
            crossing = crossing.max(-2. * w.dot(r.bend) / (b * b));
            k = k.max(b);
        }
        let s = scx_num::vector3d::sqrt(crossing + zone / k);
        (s.is_finite() && s > zone).then_some(s)
    }

    /// The ends taken back to `s` along the common tangent, the same distance on both sides even when
    /// the curvatures there differ.
    fn trim(&self, d: &Draft, ends: &[Reach], s: f64, zone: f64) -> Option<Opening> {
        let mut cuts = Vec::new();
        let mut at: [Vec<Point3>; 2] = [Vec::new(), Vec::new()];
        let (mut width, mut reach) = (0.0_f64, 0.0_f64);
        for (tip, r) in self.tips.iter().zip(ends) {
            let EdgeShape::Curve { curve, interval } = d.edge(tip.end.0)?.shape()? else {
                return None;
            };
            let straight = self
                .tips
                .iter()
                .zip(ends)
                .find(|(x, y)| x.bend == 0. && y.side == r.side)?
                .1
                .across;
            let span = self
                .line
                .taken(curve, *interval, (tip, r), straight, s, zone)?;
            width = width.max(span.width);
            reach = reach.max(span.reach);
            at.get_mut(r.side)?.push(span.last);
            cuts.push(Cut {
                end: tip.end,
                t: span.t,
                side: r.side,
            });
        }
        // Two places of one coincidence stand up to two zones apart, and the turn adds half
        // of one: anything wider is no contact of this kind.
        if width >= 3. * zone {
            return None;
        }
        let [one, two] = at.map(|at| middle(&at));
        let mut points = [(one?, 0.), (two?, 0.)];
        for c in &cuts {
            let (p, miss) = points.get_mut(c.side)?;
            *miss = f64::max(*miss, stands(d, c, *p)?);
        }
        Some(Opening {
            v: self.v,
            points,
            cuts,
            width,
            reach,
        })
    }
}

/// Midway between the two of `at` that are farthest apart.
fn middle(at: &[Point3]) -> Option<Point3> {
    let mut best: Option<(f64, Point3)> = None;
    for (i, &a) in at.iter().enumerate() {
        for &b in at.iter().skip(i + 1) {
            let l = a.distance(b);
            if best.is_none_or(|(m, _)| l > m) {
                best = Some((l, a + (b - a) * 0.5));
            }
        }
    }
    best.map(|(_, p)| p)
}

/// The farthest the end `c` stands from `p`, on its curve and lifted from each of its charts.
fn stands(d: &Draft, c: &Cut, p: Point3) -> Option<f64> {
    let e = d.edge(c.end.0)?;
    let EdgeShape::Curve { curve, .. } = e.shape()? else {
        return None;
    };
    let mut far = scx_surface::vertex_curve_gap(p, curve, c.t).ok()?.upper();
    for fin in e.fins() {
        let face = d.face(fin.face)?;
        let u = face
            .uses()
            .find(|u| u.record().edge == c.end.0 && u.sense() == fin.sense)?;
        let lifted = face.surface().point(profile(u.record(), c.t)?);
        far = far.max((lifted - p).length());
    }
    far.is_finite().then_some(far)
}

/// How far something stands from its vertex at `p`, `off` as computed and its rounding there.
fn apart(off: f64, p: Point3) -> Option<Accuracy> {
    Accuracy::new(Length::from_mm(off + rounding(p)))
}

/// The record of what stands `off` from its place: `had` within the zone, or where that holds more.
fn holding(had: Option<Arc<Recorded>>, off: Accuracy, zone: f64) -> Option<Arc<Recorded>> {
    if off.length().mm() <= zone || had.as_ref().is_some_and(|r| r.acc >= off) {
        return had;
    }
    let basis = had.map_or(Basis::Measured, |r| Basis::Measured.join(r.basis));
    Some(Arc::new(Recorded { acc: off, basis }))
}

fn end(u: &EdgeUse, after: bool) -> End {
    (u.edge, usize::from(after == (u.sense == Sense::Forward)))
}

fn around(d: &Draft, f: FaceId, e: EdgeId, sense: Sense) -> Option<[&EdgeUse; 2]> {
    for l in &d.face(f)?.record().loops {
        let us = &l.uses;
        if let Some(i) = us.iter().position(|u| u.edge == e && u.sense == sense) {
            let prev = us.get((i + us.len() - 1) % us.len())?;
            let next = us.get((i + 1) % us.len())?;
            return Some([prev, next]);
        }
    }
    None
}

impl Opening {
    fn cut(&self, end: End) -> Option<&Cut> {
        self.cuts.iter().find(|c| c.end == end)
    }
    // Each surviving corner has its own closed fan, read from consecutive
    // uses, including both ends of a single circular edge.
    // Along a straight contact (`rail`, its edge) the end next to it round a face
    // is the edge's own, which goes with the end beside it.
    fn connected(&self, d: &Draft, rail: Option<EdgeId>) -> Option<()> {
        for c in &self.cuts {
            let edge = d.edge(c.end.0)?;
            if edge.fins().len() != 2 {
                return None;
            }
            for fin in edge.fins() {
                let [before, after] = around(d, fin.face, c.end.0, fin.sense)?;
                let neighbor = if (c.end.1 == 0) == (fin.sense == Sense::Forward) {
                    end(before, true)
                } else {
                    end(after, false)
                };
                if Some(neighbor.0) == rail {
                    continue;
                }
                if self.cut(neighbor)?.side != c.side {
                    return None;
                }
            }
        }
        Some(())
    }
    fn apply(&self, d: &mut Draft, raised: &EndsRaised, zone: f64) -> Option<[VertexId; 2]> {
        // Both points are new, so neither keeps what the one vertex held.
        let made = |(point, miss): (Point3, f64)| {
            let mut r = VertexRecord::new(point);
            r.accuracy = holding(None, apart(miss, point)?, zone);
            Some(r)
        };
        let [p, q] = self.points.map(made);
        *d.vertex_mut(self.v)? = p?;
        let next = d.add_vertex(q?).ok()?;
        d.derive(next, Origin::Vertex(self.v)).ok()?;
        let ids = [self.v, next];
        for c in &self.cuts {
            let (id, i) = c.end;
            let e = d.edge_mut(id)?;
            let EdgeShape::Curve { interval, .. } = &mut e.shape else {
                return None;
            };
            *interval = if i == 0 {
                Extent1d::new(c.t, interval.max())
            } else {
                Extent1d::new(interval.min(), c.t)
            }?;
            *e.ends.get_mut(i)? = *ids.get(c.side)?;
            let range = *interval;
            self.rerecord(d, c, raised, zone)?;
            let fs = d
                .edge(id)?
                .fins()
                .map(|fin| fin.face)
                .collect::<BTreeSet<_>>();
            for f in fs {
                for u in d.face_mut(f)?.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == id
                        && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                    {
                        *interval = range;
                    }
                }
            }
        }
        Some(ids)
    }
}

impl Opening {
    /// The edge's record at its new end. Where the build raised it only to reach the one vertex
    /// it is again what it was before, unless its other end still needs it.
    fn rerecord(&self, d: &mut Draft, c: &Cut, raised: &EndsRaised, zone: f64) -> Option<()> {
        let (id, i) = c.end;
        let e = d.edge(id)?;
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        let (other, far) = if i == 0 {
            (interval.max(), e.ends()[1])
        } else {
            (interval.min(), e.ends()[0])
        };
        // the far end needs nothing past the zone, as `imprint::reaching` asks it, rounding and all
        let far = d.vertex(far)?.point();
        let far = apart(far.distance(curve.point(other)), far)?;
        let mut had = e.geometry().accuracy.clone();
        if let (Some(now), Some((before, by))) = (&had, raised.get(&id))
            && Arc::ptr_eq(now, by)
            && far.length().mm() <= zone
        {
            had.clone_from(before);
        }
        let (p, _) = *self.points.get(c.side)?;
        let off = apart(p.distance(curve.point(c.t)), p)?;
        d.edge_mut(id)?.accuracy = holding(had, off, zone);
        Some(())
    }
}

fn record(d: &mut Draft, w: &mut Vec<Warning>, entity: Entity, area: f64, bound: f64) {
    let how = Removal::Opened;
    d.note_removed(Removed {
        how,
        area,
        bound,
        // Both are enclosed ([`point`], [`tip::read`]).
        owed: None,
    });
    w.push(Warning {
        entity,
        kind: WarningKind::FeatureRemoved { how },
    });
}

/// The line `e`, left as one edge of four fins.
const fn left(e: EdgeId) -> Warning {
    Warning {
        entity: Entity::Edge(e),
        kind: WarningKind::LineContactKept,
    }
}

fn point(d: &Draft, v: VertexId, ends: &[End], zone: f64) -> Option<(Opening, f64)> {
    if ends.len() != 6 {
        return None;
    }
    let c = Corner::read(d, v, ends)?;
    let mut straight = 0;
    for &(id, _) in ends {
        match d.edge(id)?.shape()? {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => straight += 1,
            EdgeShape::Curve {
                curve:
                    Curve::Circle(_) | Curve::Hyperbola(_) | Curve::Ellipse(_) | Curve::Parabola(_),
                ..
            } => {}
            _ => return None,
        }
    }
    if straight != 2 {
        return None;
    }
    let ends = (c.tips.iter())
        .map(|t| match d.edge(t.end.0)?.shape()? {
            EdgeShape::Curve { curve, .. } => Some(c.line.reach(curve, t)),
            EdgeShape::Collapsed => None,
        })
        .collect::<Option<Vec<_>>>()?;
    let s = c.extent(&ends, zone)?;
    let o = c.trim(d, &ends, s, zone)?;
    if o.cuts.iter().filter(|x| x.side == 0).count() != 3 {
        return None;
    }
    o.connected(d, None)?;
    // Three spans a side, each within `width` of the straight end: no more than `4 width` round the
    // film, over `2 reach`. Its section is at most `width^2 / 2`, so the volume is under area x zone.
    let area = 8. * o.reach * o.width;
    Some((o, area))
}

fn profile(u: &EdgeUse, t: f64) -> Option<Point2> {
    let UseGeom::Pcurve { curve, .. } = &u.geom else {
        return None;
    };
    Some(curve.point(t))
}

/// Whether the two fans of `o` are the two thin ends of one body's material, which taking each
/// back thins no further than the resolution: at each straight edge two planes meet, and the
/// end's third edge leaves each of them to its material side. Two hollows that meet at a point
/// inside material are the same edges with the sides the other way round, and stay. The distance
/// is enclosed: a side the coordinates do not settle is no thin end.
fn narrows(d: &Draft, o: &Opening) -> Option<bool> {
    for side in 0..2 {
        let own: Vec<&Cut> = o.cuts.iter().filter(|c| c.side == side).collect();
        let ridge = own.iter().find(|c| {
            d.edge(c.end.0).is_some_and(|e| {
                matches!(
                    e.shape(),
                    Some(EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    })
                )
            })
        })?;
        for fin in d.edge(ridge.end.0)?.fins() {
            let face = d.face(fin.face)?;
            let Surface::Plane(plane) = face.surface() else {
                return Some(false);
            };
            let out = match solids(d, face)? {
                [None, Some(_)] => plane.frame().z().as_vec(),
                [Some(_), None] => -plane.frame().z().as_vec(),
                _ => return Some(false),
            };
            let third = own.iter().find(|c| {
                d.edge(c.end.0)
                    .is_some_and(|e| e.fins().all(|f| f.face != fin.face))
            })?;
            let EdgeShape::Curve { curve, .. } = d.edge(third.end.0)?.shape()? else {
                return None;
            };
            let at = curve.point_over(Ivl::from(third.t));
            let off = along(offset(at, plane.frame().origin()), out);
            let inside = off.hi < 0.;
            if !inside {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The solid region on each side of `face`, its front and its back; a void side has none.
fn solids(d: &Draft, face: Face<'_, Drafting<'_>>) -> Option<[Option<RegionId>; 2]> {
    let [front, back] = face
        .record()
        .sides
        .map(|s| d.region(d.shell(s)?.record().region));
    Some([front?, back?].map(|r| r.is_solid().then(|| r.id())))
}

/// Whether the two thin ends of `o` belong to one piece of material without the contact ([`joined`]).
/// A contact that alone holds two parts together is their link, and stays as it is (ruling B of
/// `PF3057`, which [`crate::mouth::sole_links`] reads for a line).
fn linked(d: &Draft, o: &Opening) -> Option<bool> {
    let mut ends = [Vec::new(), Vec::new()];
    for c in &o.cuts {
        let faces = d.edge(c.end.0)?.fins().map(|f| f.face);
        ends.get_mut(c.side)?.extend(faces);
    }
    joined(d, &ends)
}

/// Whether two thin ends, each given by the faces round it (which bound the one end's material),
/// are one piece of material elsewhere: joined across edges of two fins, or bounding one solid
/// region as shells apart (a cavity's wall and the outside). Two parts of one shell that only
/// edges of more fins join are not: the draft keeps them in one region, as their operand had
/// them, where only the contact is left between them. The walk leaves out every contact at a
/// point, and every edge of four fins, at once, so two that only together hold the parts both
/// stay.
// perf: one pass over the edges, only for a contact that is otherwise opened.
fn joined(d: &Draft, ends: &[Vec<FaceId>; 2]) -> Option<bool> {
    let mut parts = crate::classify::Joins::new(d.faces().map(Face::id));
    for e in d.edges() {
        if let [f, g] = e.fins().map(|x| x.face).collect::<Vec<_>>()[..] {
            parts.join(f, g);
        }
    }
    for end in ends {
        for pair in end.windows(2) {
            parts.join(*pair.first()?, *pair.last()?);
        }
    }
    let [one, two] = ends.each_ref().map(|x| x.first().copied());
    let (one, two) = (one?, two?);
    if parts.root(one) == parts.root(two) {
        return Some(true);
    }
    let of = |f: FaceId| {
        let f = d.face(f)?;
        let solid = solids(d, f)?;
        let both = f.record().sides.into_iter().zip(solid);
        Some(both.filter_map(|(s, r)| Some((s, r?))).collect::<Vec<_>>())
    };
    let (one, two) = (of(one)?, of(two)?);
    let apart = |x: &(ShellId, RegionId)| two.iter().any(|y| x.1 == y.1 && x.0 != y.0);
    Some(one.iter().any(apart))
}

/// Opens each vertex where the cut left two thin ends of one body meeting at a point: six edge
/// ends, on pieces of both operands, whichever of them has the plane, or four where each end is two
/// faces alone ([`tip`], row PF9018); and each straight edge of
/// four fins where they meet along a line ([`rail`], row PF8542). `opened`: the pieces left of the two
/// faces of each pair stage 4 opened ([`crate::mouth`]).
pub(super) fn open(
    d: &mut Draft,
    kept: &BTreeMap<FaceId, Kept>,
    opened: &[[BTreeSet<FaceId>; 2]],
    raised: &EndsRaised,
    zone: f64,
    w: &mut Vec<Warning>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    // perf: one pass over the edges and one sort, on every cut that leaves a plain solid.
    let mut ends: Vec<(VertexId, End)> = Vec::new();
    for e in d.edges() {
        let [a, b] = e.ends();
        ends.extend([(a, (e.id(), 0)), (b, (e.id(), 1))]);
    }
    ends.sort_unstable();
    let mouths = tip::Mouth::all(d, opened);
    let mut found = Vec::new();
    for at in ends.chunk_by(|a, b| a.0 == b.0) {
        let [(v, _), _, _, _, rest @ ..] = at else {
            continue;
        };
        if !matches!(rest.len(), 0 | 2) {
            continue;
        }
        stop.check()?;
        let es: Vec<End> = at.iter().map(|&(_, e)| e).collect();
        let on = |side: Side| {
            es.iter()
                .filter_map(|&(e, _)| d.edge(e))
                .flat_map(|e| e.fins().map(|f| f.face))
                .any(|f| kept.get(&f).is_some_and(|k| k.side == side))
        };
        if !(on(Side::A) && on(Side::B)) {
            continue;
        }
        let read = if rest.is_empty() {
            tip::read(d, *v, &es, &mouths, zone)
        } else {
            point(d, *v, &es, zone)
                .filter(|(o, _)| narrows(d, o) == Some(true))
                .map(|(o, area)| (o, area, area * zone))
        };
        if let Some((o, area, bound)) = read
            && linked(d, &o) == Some(true)
        {
            found.push((o, area, bound));
        }
    }
    let rails: Vec<EdgeId> = d
        .edges()
        .filter(|e| e.fins().len() == 4)
        .map(scx_brep::Edge::id)
        .collect();
    let mut strips = Vec::new();
    for e in rails {
        stop.check()?;
        let at = |v: VertexId| -> Vec<End> {
            let from = ends.partition_point(|x| x.0 < v);
            let here = ends.iter().skip(from).take_while(|x| x.0 == v);
            here.map(|x| x.1).filter(|x| x.0 != e).collect()
        };
        match rail::Strip::read(d, e, at, kept, zone, budget, stop)? {
            rail::Found::Strip(strip) => strips.push(*strip),
            rail::Found::Kept => w.push(left(e)),
            rail::Found::None => {}
        }
    }
    let lines: Vec<EdgeId> = strips.iter().map(rail::Strip::edge).collect();
    // Both cuts of an edge between two contacts together: where nothing of it is left, neither
    // contact is opened.
    let mut cuts: BTreeMap<EdgeId, [Option<f64>; 2]> = BTreeMap::new();
    let of_strips = strips.iter().flat_map(rail::Strip::cuts);
    for c in found.iter().flat_map(|(o, ..)| &o.cuts).chain(of_strips) {
        if let Some(at) = cuts.entry(c.end.0).or_default().get_mut(c.end.1) {
            *at = Some(c.t);
        }
    }
    cuts.retain(
        |&e, &mut at| match d.edge(e).and_then(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { curve, interval }) => !remains(curve, *interval, at, zone),
            _ => true,
        },
    );
    found.retain(|(o, ..)| o.cuts.iter().all(|c| !cuts.contains_key(&c.end.0)));
    strips.retain(|s| s.cuts().all(|c| !cuts.contains_key(&c.end.0)));
    let opens = |e: &EdgeId| strips.iter().any(|s| s.edge() == *e);
    w.extend(lines.into_iter().filter(|e| !opens(e)).map(left));
    for s in strips {
        // named at the edge: [`crate::uncontacted`] reads an opened line by it
        let (at, area) = (Entity::Edge(s.edge()), s.area());
        s.apply(d, raised, zone)
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        record(d, w, at, area, area * zone);
    }
    for (o, area, bound) in found {
        o.apply(d, raised, zone)
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        record(d, w, Entity::Vertex(o.v), area, bound);
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_curve::{Circle, Line, Parabola};
    use scx_num::frame::Frame;

    const ZONE: f64 = 1e-5;

    fn end() -> End {
        (EdgeId::from_raw(1), 0)
    }

    /// The two ends of `curve` at `t`, taken back from there along its tangent.
    fn both(curve: &Curve, t: f64, far: f64) -> [Option<Span>; 2] {
        let over = [Extent1d::new(t, t + far), Extent1d::new(t - far, t)];
        let ends = [(over[0].unwrap(), 0), (over[1].unwrap(), 1)]
            .map(|(x, i)| (Tip::of(curve, x, (end().0, i)).unwrap(), x));
        let line = Tangent {
            p: curve.point(t),
            axis: ends[0].0.direction,
        };
        ends.map(|(tip, x)| {
            let r = line.reach(curve, &tip);
            let s = scx_num::vector3d::sqrt(ZONE / r.bend.length());
            line.taken(curve, x, (&tip, &r), Vec3::ZERO, s, ZONE)
        })
    }

    #[test]
    fn a_circles_two_ends_go_as_far_as_asked() {
        let c = Circle::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward).unwrap();
        for span in both(&Curve::Circle(c), 1., 1.) {
            let span = span.unwrap();
            let s = scx_num::vector3d::sqrt(ZONE);
            assert!((span.reach - s).abs() < 1e-7, "{}", span.reach);
            // half the zone, and no more over it than the third derivative's share of the step
            let over = span.width - 0.5 * ZONE;
            assert!((-1e-9..s * s * s / 3. + 1e-9).contains(&over), "{over}");
        }
    }

    /// A parabola so thin that the step its bend asks for runs 5000 in the parameter from 100: half the
    /// zone across the tangent, yet both ends lie forward of the contact, about 26 and 24 times as far as
    /// asked, the one behind having gone round the vertex.
    #[test]
    fn a_thin_parabola_that_runs_on_or_turns_is_left() {
        let f = ZONE * scx_num::vector3d::sqrt(10001.) / (2. * 5000. * 5000.);
        let p = Parabola::new(Frame::WORLD, Length::from_mm(f), Sense::Forward).unwrap();
        let c = Curve::Parabola(p);
        let bend = c.jet::<2>(100., Approach::Above).d;
        let k = {
            let a = bend[0] * (1. / bend[0].length());
            (bend[1] - a * bend[1].dot(a)).length() / bend[0].length_squared()
        };
        let s = scx_num::vector3d::sqrt(ZONE / k);
        assert!((s - 2e-5).abs() < 1e-7, "{s}");
        assert!(both(&c, 100., 1e4).iter().all(Option::is_none));
    }

    #[test]
    fn an_edge_cut_at_both_ends_keeps_a_piece_or_is_left() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let over = Extent1d::new(0., 1.).unwrap();
        let ask = |a, b| remains(&line, over, [a, b], ZONE);
        assert!(ask(Some(0.4), Some(0.6)));
        assert!(ask(Some(0.6), None) && ask(None, Some(0.4)));
        assert!(!ask(Some(0.6), Some(0.4)));
        assert!(!ask(Some(0.5), Some(0.5 + 0.5 * ZONE)));
    }
}
