// Written for solidcorex. Apache-2.0.
//! A seam stored off its wall, laid on it (PF13126).
//!
//! A writer that rounds its rims and its wall apart draws the wall's seam between the rims'
//! vertices: a rod of radius 5.02 whose rims are circles of radius 5 has a seam 0.02 inside its
//! wall. A seam bounds no material: it is where the wall's own parameters end, and the wall goes on
//! across it. Kept where the file draws it, it carried the gap as its record from rim to rim, so an
//! operation halfway up met a line beside the wall: a ball about a point of the seam had its pole
//! on that line, 0.02 inside the wall, and was refused.
//!
//! So the seam's line is the wall's own at the same place round it, between the feet of its ends.
//! It is not turned. Its vertices stay on the rims, where the gap is, and the gaps step measures how
//! far the line ends from them. A corner that only laid edges end at is on no rim, and goes with them. The gap as the file has it is reported as a raise, as before.
//!
//! A line that moves could come to lie past a neighbour of it, or turn about at a pole. It is laid only
//! where it has the room ([`room`]) beside every other edge of the body, and beside the new lines of those
//! at its corners: all are found first, and only then is any moved. A corner that anything but a laid edge names, a point bound among
//! them, stays.
//!
//! Left as it is, with its gap recorded along it as before: an edge whose faces are not all on one
//! surface, one within the zone of it, one that runs along neither parameter of its surface, one a
//! search decides nothing of, and one that runs on past the end of its surface: a spline patch shorter
//! than its face is continued to the rims by the gaps step, and its seam is right as drawn.
//!
//! The pin keeps such an edge where it is and lets the tolerance of a seam add nothing to a contact
//! (its `docs/booleans.md`, "Seams and poles"). Laid at the import, every operation reads it so.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{Aim, Surface, curve_curve_gap};

use super::reach::Reach;
use super::seam::{Work, seam_curve};
use super::{Assembler, Result, one_surface};
use crate::ProvedTo;
use crate::import::BuildError;
use crate::report::{GapKind, Raise};

mod room;

use room::Room;

/// The places along a seam its feet are read at: near enough that each lies less than half a turn
/// from the last, for a seam once round.
const FEET: u32 = 4;

/// The share of the zone to which the seam's line as drawn is told to be no farther from the laid one
/// than from the wall.
const WITHIN_SHARE: f64 = 1.0 / 16.0;

/// The line a seam is laid on.
struct Laid {
    curve: Curve,
    over: Extent1d,
    /// Where it starts and ends on the surface.
    ends: [Point2; 2],
    /// Whether `u` is fixed along it, so that the surface goes on in `u` to either side.
    across_u: bool,
}

/// A seam that has the room to be laid, by all that is drawn.
struct Proposal {
    id: EdgeId,
    entity: u64,
    ends: [VertexId; 2],
    surface: Surface,
    laid: Laid,
    /// How far off its surface it is drawn.
    gap: f64,
}

/// What is read of the body before the first seam is moved, once and only where one is to be.
#[derive(Default)]
struct Before {
    reach: Option<Reach>,
    /// The edges as drawn.
    room: Option<Room>,
}

impl Assembler<'_> {
    /// Lays each seam that is off its one surface on it (module docs).
    ///
    /// perf: a count of the faces' uses, and five feet for each edge between uses on one surface; past
    /// the zone, its gap from the surface and two searches between two curves.
    pub(super) fn lay_seams(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        self.lay_all(&mut Work::new(budget, stop))
    }

    fn lay_all(&mut self, work: &mut Work<'_>) -> Result<()> {
        if self.edges.is_empty() {
            return Ok(());
        }
        let on = self.uses_of_edges(work)?;
        if !on.values().any(|faces| faces.len() == 2) {
            return Ok(());
        }
        // a pass over the edges, before any of them is moved
        work.charge(self.edges.len())?;
        self.drawn = self.size();
        let mut proposed = Vec::new();
        let mut before = Before::default();
        for (&id, faces) in on.iter().filter(|(_, faces)| faces.len() == 2) {
            proposed.extend(self.propose(id, faces, (&on, &mut before), work)?);
        }
        let held = self.held_at_corners(&proposed, work)?;
        let mut laid: BTreeMap<EdgeId, Surface> = BTreeMap::new();
        for (k, p) in proposed.into_iter().enumerate() {
            work.charge(1)?;
            if !held.contains(&k) {
                laid.insert(p.id, p.surface.clone());
                self.install(p);
            }
        }
        self.lay_corners(&laid, work)
    }

    /// The places in `proposed` of those that stay as drawn for another that is to be laid from a corner of
    /// theirs: both of two whose new lines are not proved to go apart ([`room::both_compatible`]). Each was
    /// compared with the other as drawn before ([`Room::takes`]). So each that is laid is clear of both
    /// places its neighbours at a corner may end up in, whatever is decided of those, and the order of the
    /// lists does not matter.
    ///
    /// perf: each proposed one at a corner of another is paid for before it is looked at.
    fn held_at_corners(
        &self,
        proposed: &[Proposal],
        work: &mut Work<'_>,
    ) -> Result<BTreeSet<usize>> {
        let mut held = BTreeSet::new();
        let zone = self.doc.resolution().zone().mm();
        work.charge(proposed.len())?;
        // those that end at each corner, each once
        let mut at: BTreeMap<VertexId, BTreeSet<usize>> = BTreeMap::new();
        for (k, p) in proposed.iter().enumerate() {
            for v in p.ends {
                at.entry(v).or_default().insert(k);
            }
        }
        for (k, p) in proposed.iter().enumerate() {
            let mut beside: BTreeSet<usize> = BTreeSet::new();
            for there in p.ends.iter().filter_map(|v| at.get(v)) {
                work.charge(there.len())?;
                // each two once
                beside.extend(there.range(k + 1..));
            }
            for l in beside {
                if let Some(q) = proposed.get(l)
                    && !room::both_compatible(p, q, zone, work)?
                {
                    held.extend([k, l]);
                }
            }
        }
        Ok(held)
    }

    /// Puts a seam on its line, and reports the gap it had.
    fn install(&mut self, p: Proposal) {
        let (id, entity, gap) = (p.id, p.entity, p.gap);
        let allowance = self.allowance();
        if gap > allowance {
            self.raised.push(Raise {
                entity,
                gap: GapKind::EdgeToFace,
                before: allowance,
                after: gap,
            });
            if let Some(size) = self.size().filter(|&size| gap * MAX_ACCURACY_RATIO > size) {
                self.kept_on_one.push(BuildError::GapPastBody {
                    entity,
                    gap,
                    size,
                    blocked: None,
                });
            }
        }
        if let Some(edge) = self.edges.by_id_mut(id) {
            edge.curve = p.laid.curve.clone();
            edge.interval = p.laid.over;
        }
        if let Some(g) = self.draft.edge_mut(id) {
            g.shape = EdgeShape::Curve {
                curve: p.laid.curve,
                interval: p.laid.over,
            };
        }
    }

    /// Puts each corner that only edges `laid` on one surface end at on that surface with them, where
    /// it is its foot and each of them ends there. Such a corner bounds no more than they do: left where
    /// it was, it would be all that is off the surface, with an accuracy as wide as the gap. A face
    /// that names the vertex as a point of its own holds it where it is.
    ///
    /// perf: a pass over the edges and one over the faces, a foot for each corner of a laid one, and
    /// one over the vertices where any moves.
    fn lay_corners(&mut self, laid: &BTreeMap<EdgeId, Surface>, work: &mut Work<'_>) -> Result<()> {
        if laid.is_empty() {
            return Ok(());
        }
        work.charge(self.edges.len())?;
        // the surface at each corner and the ends there; no surface where another edge ends there too
        let mut at: BTreeMap<VertexId, (Option<&Surface>, Vec<Point3>)> = BTreeMap::new();
        for e in &self.edges {
            let on = laid.get(&e.id);
            for (v, t) in e.ends.into_iter().zip([e.interval.min(), e.interval.max()]) {
                let (surface, ends) = at.entry(v).or_insert_with(|| (on, Vec::new()));
                if surface.zip(on).is_none_or(|(a, b)| !one_surface(a, b)) {
                    *surface = None;
                }
                ends.push(e.curve.point(t));
            }
        }
        for f in &self.faces {
            work.charge(1 + f.points.len())?;
            for v in &f.points {
                at.remove(v);
            }
        }
        let zone = self.doc.resolution().zone().mm();
        let mut moved: BTreeMap<VertexId, Point3> = BTreeMap::new();
        for (v, (surface, ends)) in at {
            let Some((surface, p)) = surface.zip(self.vertex_point(v)) else {
                continue;
            };
            let found = surface.invert(p, None, None, work.budget, work.stop);
            work.charge(ends.len())?;
            let Ok(found) = found else {
                continue;
            };
            let foot = surface.point(found.into_foot().at);
            if foot.distance(p) > zone && ends.iter().all(|q| q.distance(foot) <= zone) {
                moved.insert(v, foot);
            }
        }
        if moved.is_empty() {
            return Ok(());
        }
        work.charge(self.vertices.iter().len())?;
        for (&v, &foot) in &moved {
            if let Some(vx) = self.draft.vertex_mut(v) {
                vx.point = foot;
            }
        }
        self.vertices.move_to(&moved);
        Ok(())
    }

    /// Each edge with the faces that use it, one for each use.
    fn uses_of_edges(&self, work: &mut Work<'_>) -> Result<BTreeMap<EdgeId, Vec<usize>>> {
        let mut on: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            work.charge(1)?;
            for l in &f.loops {
                work.charge(1 + l.len())?;
                for &(e, _) in l {
                    on.entry(e).or_default().push(fi);
                }
            }
        }
        Ok(on)
    }

    /// What the gaps are proved to, read of the body as drawn: under [`ProvedTo::Source`] its smallest
    /// feature, a pass over its edges and one over the faces' uses, paid for first.
    fn reach_as_drawn(
        &self,
        on: &BTreeMap<EdgeId, Vec<usize>>,
        work: &mut Work<'_>,
    ) -> Result<Reach> {
        if self.proved_to == ProvedTo::Source {
            work.charge(on.len())?;
            let uses: usize = on.values().map(Vec::len).sum();
            work.charge(self.edges.len() + uses)?;
        }
        Ok(self.reach().0)
    }

    /// The line of their one surface that edge `id` of `faces` is to be laid on; `None` where it stays.
    /// `on` has the uses of every edge. Nothing is moved yet.
    fn propose(
        &self,
        id: EdgeId,
        faces: &[usize],
        (on, before): (&BTreeMap<EdgeId, Vec<usize>>, &mut Before),
        work: &mut Work<'_>,
    ) -> Result<Option<Proposal>> {
        let Some(edge) = self.edges.by_id(id) else {
            return Ok(None);
        };
        let (entity, ends) = (edge.entity, edge.ends);
        let (curve, interval) = (edge.curve.clone(), edge.interval);
        // two faces of one spline are compared pole by pole
        if let Some(Surface::Nurbs(n)) = faces
            .first()
            .and_then(|&fi| self.faces.get(fi))
            .map(|f| &f.surface)
        {
            work.charge(n.points().points().len())?;
        }
        // no gap yet: whether the faces are on one surface, before anything is measured
        if !self.meet_on_one_surface(faces, (&curve, interval), 0.0) {
            return Ok(None);
        }
        let Some(surface) = faces.first().and_then(|&fi| self.faces.get(fi)) else {
            return Ok(None);
        };
        let surface = surface.surface.clone();
        let zone = self.doc.resolution().zone().mm();
        let Some(laid) = laid_on(&surface, &curve, interval, zone, work)? else {
            return Ok(None);
        };
        let reach = match before.reach {
            Some(reach) => reach,
            None => *before.reach.insert(self.reach_as_drawn(on, work)?),
        };
        let measured = Self::edge_gap(
            reach,
            entity,
            (id, &curve, interval),
            &surface,
            work.budget,
            work.stop,
        );
        // a stop or a spent budget ends the build; a gap not decided is the gaps step's to tell
        work.charge(1)?;
        let Ok((Some(gap), _)) = measured else {
            return Ok(None);
        };
        if !self.meet_on_one_surface(faces, (&curve, interval), gap) {
            return Ok(None);
        }
        // The same place round the wall: no point of the line as drawn is farther from the new one
        // than from the wall, but for the zone, and none of the new one from the line as drawn. The first
        // alone leaves the new one free to run off between two feet and back.
        let within = gap + zone;
        let aim = Aim::Decide {
            allowance: within,
            // the zone parts the two, so to a share of it and not of the gap ([`Aim::near`])
            width: zone * WITHIN_SHARE,
        };
        let lines = [(&curve, &interval), (&laid.curve, &laid.over)];
        for [(a, a_over), (b, b_over)] in [lines, [lines[1], lines[0]]] {
            let moved = curve_curve_gap(a, a_over, b, b_over, aim, work.budget, work.stop);
            work.charge(1)?;
            if !moved.is_ok_and(|m| m.upper() <= within) {
                return Ok(None);
            }
        }
        let room = match &mut before.room {
            Some(room) => room,
            none => none.insert(Room::new(self, on, work)?),
        };
        if !room.takes(id, &surface, &laid, [within, zone], work)? {
            return Ok(None);
        }
        Ok(Some(Proposal {
            id,
            entity,
            ends,
            surface,
            laid,
            gap,
        }))
    }
}

/// The line of `surface` at one of its parameters that `curve` runs beside: at the parameter of the
/// foot of its middle, between the feet of its ends. A straight one keeps `curve`'s parameters. `None`
/// where every place read is within `zone` of it: the line is on it as far as it is worth asking, and
/// what it is off is the gaps step's to prove.
fn laid_on(
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    work: &mut Work<'_>,
) -> Result<Option<Laid>> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let (lo, hi) = (interval.min(), interval.max());
    let mut feet: Vec<Point2> = Vec::new();
    let mut off = 0.0_f64;
    for k in 0..=FEET {
        let t = lo + (hi - lo) * f64::from(k) / f64::from(FEET);
        // each from the last, as [`Surface::invert`] takes a guess
        let guess = feet.last().copied();
        let found = surface.invert(curve.point(t), guess, None, work.budget, work.stop);
        // a stop or a spent budget ends the build; any other miss leaves the seam as it is
        work.charge(1)?;
        let Ok(found) = found else {
            return Ok(None);
        };
        let foot = found.into_foot();
        off = off.max(foot.distance);
        // beside its foot along the surface: the surface ends there, and the line goes on
        let from = curve.point(t) - surface.point(foot.at);
        if let Some(n) = surface.normal(foot.at, [Approach::Above; 2])
            && (from - *n * from.dot(*n)).length() > zone
        {
            return Ok(None);
        }
        let (at, last) = (foot.at, guess.unwrap_or(foot.at));
        let near = |x: f64, g: f64, per: Option<f64>| {
            per.map_or(x, |per| x + ((g - x) / per).round() * per)
        };
        feet.push(Point2 {
            x: near(at.x, last.x, periods[0]),
            y: near(at.y, last.y, periods[1]),
        });
    }
    if off <= zone {
        return Ok(None);
    }
    let [a, _, middle, _, b] = feet[..] else {
        return Ok(None);
    };
    // Along the parameter that changes the more in space from the middle to the ends.
    let far = |p: Point2, q: Point2| surface.point(p).distance(surface.point(q));
    let along_v = far(
        middle,
        Point2 {
            x: middle.x,
            y: a.y,
        },
    ) + far(
        middle,
        Point2 {
            x: middle.x,
            y: b.y,
        },
    );
    let along_u = far(
        middle,
        Point2 {
            x: a.x,
            y: middle.y,
        },
    ) + far(
        middle,
        Point2 {
            x: b.x,
            y: middle.y,
        },
    );
    let across_u = along_v >= along_u;
    // The feet go one way along it: a line that turns back, as one past a pole does, is no seam.
    let step = |w: &[Point2]| match w {
        [p, q] if across_u => q.y - p.y,
        [p, q] => q.x - p.x,
        _ => 0.0,
    };
    let mut steps = feet.windows(2).map(step);
    let first = steps.next().unwrap_or(0.0);
    if first == 0.0 || !steps.all(|s| s * first > 0.0) {
        return Ok(None);
    }
    let ends = if across_u {
        [a, b].map(|p| Point2 {
            x: middle.x,
            y: p.y,
        })
    } else {
        [a, b].map(|p| Point2 {
            x: p.x,
            y: middle.y,
        })
    };
    // Once round: its first half gives the circle, for the two ends are one point.
    let whole = far(ends[0], ends[1]) <= zone;
    let to = if whole { middle } else { ends[1] };
    let found = match seam_curve(surface, ends[0], to) {
        Some((Curve::Circle(c), _)) if whole => {
            Extent1d::new(0.0, TAU).map(|over| (Curve::Circle(c), over))
        }
        // any other closed line is found from end to end
        Some(_) if whole => seam_curve(surface, ends[0], ends[1]),
        found => found,
    };
    let Some((laid, over)) = found else {
        return Ok(None);
    };
    if let (Curve::Line(_), Curve::Line(_)) = (curve, &laid) {
        let [p, q] = [over.min(), over.max()].map(|t| laid.point(t));
        let along = (q - p) / (hi - lo);
        let kept = Line::new(p - along * lo, along).ok();
        return Ok(kept.map(|l| Laid {
            curve: Curve::Line(l),
            over: interval,
            ends,
            across_u,
        }));
    }
    Ok(Some(Laid {
        curve: laid,
        over,
        ends,
        across_u,
    }))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, PI};
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_curve::Circle;
    use scx_num::error::ErrorKind;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    use super::super::{BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
    use super::*;

    const GAP: f64 = 0.02;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// An assembly of `edges`, each used twice by one face on `surface` and run either way, their ends
    /// one vertex where they meet.
    fn seamed<'a>(
        doc: &'a Document,
        surface: &Surface,
        edges: &[(&Curve, [f64; 2])],
        same_sense: bool,
    ) -> Assembler<'a> {
        seamed_at(doc, surface, edges, same_sense, None)
    }

    /// [`seamed`], with every end within 0.1 of `corner` at a vertex there, which may lie off them all.
    fn seamed_at<'a>(
        doc: &'a Document,
        surface: &Surface,
        edges: &[(&Curve, [f64; 2])],
        same_sense: bool,
        corner: Option<Point3>,
    ) -> Assembler<'a> {
        let shell = ShellSpec {
            entity: 1,
            role: crate::ShellRole::Outer,
            reversed: false,
        };
        let mut asm = Assembler::new(
            doc,
            crate::SolidOrSheet::Solid,
            crate::Uncertainty::Stated(1e-5),
            ProvedTo::Document,
            vec![shell],
            None,
        );
        let mut uses = Vec::new();
        for (&(curve, over), entity) in edges.iter().zip(12..) {
            let ends = over.map(|t| {
                let p = curve.point(t);
                let p = corner.filter(|c| c.distance(p) < 0.1).unwrap_or(p);
                let had = asm.vertices.iter().find(|v| v.2.distance(p) < 1e-9);
                let key = had.map_or(100 + asm.vertices.len() as u64, |v| v.0);
                asm.add_vertex(key, p).unwrap()
            });
            let [start, end] = if same_sense { ends } else { [ends[1], ends[0]] };
            let spec = EdgeSpec {
                entity,
                curve_entity: 50 + entity,
                curve: curve.clone(),
                start,
                end,
                same_sense,
            };
            let made = asm.add_edge(spec, &mut Budget::new(1 << 20), &Stop::new());
            let (e, _) = made.unwrap();
            uses.extend([(e, Sense::Forward), (e, Sense::Reversed)]);
        }
        asm.add_face(FaceSpec {
            entity: 90,
            shell: 0,
            surface: surface.clone(),
            natural: true,
            bounds: vec![BoundSpec {
                uses,
                outer: true,
                pcurves: Vec::new(),
            }],
            points: Vec::new(),
        });
        asm
    }

    fn line(a: Point3, d: Vec3) -> Curve {
        Curve::Line(Line::new(a, d).unwrap())
    }

    /// The arc from `a` over `m` to `b`, less than a half turn.
    fn arc(a: Point3, m: Point3, b: Point3) -> (Curve, [f64; 2]) {
        let (p, q) = (a - m, b - m);
        let n = p.cross(q);
        let to = (q * p.dot(p) - p * q.dot(q)).cross(n) * (0.5 / n.dot(n));
        let (o, r) = (m + to, to.length());
        let f = Frame::new(o, q.cross(p), a - o).unwrap();
        let turn = 2.0 * fmath::asin(0.5 * a.distance(b) / r);
        (
            Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap()),
            [0.0, turn],
        )
    }

    /// Lays the seams and gives the farthest the edge moved, the farthest it is off `surface` now,
    /// and the raises.
    fn moved(asm: &mut Assembler<'_>, surface: &Surface) -> (f64, f64, Vec<Raise>) {
        let read = |asm: &Assembler<'_>| {
            let e = asm.edges.first().unwrap();
            let (lo, hi) = (e.interval.min(), e.interval.max());
            [0.0, 0.3, 0.5, 0.8, 1.0].map(|k| e.curve.point(lo + (hi - lo) * k))
        };
        let was = read(asm);
        asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
            .unwrap();
        let now = read(asm);
        let off = |p: Point3| {
            let found = surface.invert(p, None, None, &mut Budget::new(1 << 20), &Stop::new());
            found.unwrap().into_foot().distance
        };
        (
            was.iter()
                .zip(now)
                .map(|(p, q)| p.distance(q))
                .fold(0.0, f64::max),
            now.into_iter().map(off).fold(0.0, f64::max),
            asm.raised.clone(),
        )
    }

    /// The wall `GAP` outside its seam, at five angles, the edge run either way.
    #[test]
    fn a_seam_off_its_wall_is_laid_on_it_where_it_is() {
        let doc = Document::default();
        for turn in [0.0, 0.6131, FRAC_PI_2, PI, 4.0_f64] {
            let (s, c) = fmath::sin_cos(turn);
            let out = Vec3::new(c, s, 0.0);
            let at = |r: f64, z: f64| Point3::ORIGIN + out * r + Vec3::Z * z;
            // the walls' own parameters start elsewhere than the seam
            let world = Frame::WORLD;
            let round = |o: Point3, r: f64| {
                let f = Frame::new(o, out.cross(Vec3::Z), -Vec3::Z).unwrap();
                Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap())
            };
            let cylinder = Cylinder::new(world, mm(5.0 + GAP), Sense::Forward).unwrap();
            let cone = Cone::new(world, mm(5.0 + GAP), fmath::atan(0.1), Sense::Forward).unwrap();
            let sphere = Sphere::new(world, mm(5.0 + GAP), Sense::Forward).unwrap();
            let torus = Torus::new(world, mm(9.0), mm(2.0 + GAP), Sense::Forward).unwrap();
            let cases = [
                (
                    Surface::Cylinder(cylinder),
                    line(at(5.0, 0.0), Vec3::Z),
                    [0.0, 10.0],
                ),
                (
                    Surface::Cone(cone),
                    line(at(5.0, 0.0), out * 0.1 + Vec3::Z),
                    [0.0, 10.0],
                ),
                (
                    Surface::Sphere(sphere),
                    round(Point3::ORIGIN, 5.0),
                    [0.3, 2.8],
                ),
                (Surface::Torus(torus), round(at(9.0, 0.0), 2.0), [0.0, TAU]),
            ];
            for (surface, curve, over) in cases {
                for same_sense in [true, false] {
                    if over[1] == TAU && !same_sense {
                        continue;
                    }
                    let mut asm = seamed(&doc, &surface, &[(&curve, over)], same_sense);
                    let (by, off, raised) = moved(&mut asm, &surface);
                    let name = format!("{turn} {surface:?} {same_sense}");
                    assert!((by - GAP).abs() < 2e-4, "{name}: moved {by}");
                    assert!(off < 1e-9, "{name}: off {off}");
                    let [r] = &raised[..] else {
                        panic!("{name}: {raised:?}");
                    };
                    assert!(r.entity == 12 && r.gap == GapKind::EdgeToFace, "{name}");
                    assert!((r.after - GAP).abs() < 2e-4, "{name}: {r:?}");
                }
            }
        }
    }

    /// Left as drawn: a line on its wall already, one that leans round it, and one as far off it as
    /// it is long.
    #[test]
    fn a_line_that_is_no_seam_off_its_wall_stays() {
        let doc = Document::default();
        let wall =
            |r: f64| Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let from = Point3::new(5.0, 0.0, 0.0);
        for (r, along, over) in [
            (5.0, Vec3::Z, [0.0, 10.0]),
            (5.0 + 5e-6, Vec3::Z, [0.0, 10.0]),
            (5.0, Vec3::new(0.0, 0.1, 1.0), [0.0, 10.0]),
            (5.5, Vec3::Z, [0.0, 0.4]),
        ] {
            let mut asm = seamed(&doc, &wall(r), &[(&line(from, along), over)], true);
            let (by, _, raised) = moved(&mut asm, &wall(r));
            assert_eq!((by, raised), (0.0, Vec::new()), "{r} {along:?}");
        }
    }

    /// The edges and corners round a patch of a ring, the edges bowed off it between the corners or all
    /// of it beside the ring: everything is laid on it, at gaps the search has to split the edges for.
    #[test]
    fn a_patch_drawn_beside_its_ring_is_laid_on_it_with_its_corners() {
        let doc = Document::default();
        let ring = |minor: f64| Torus::new(Frame::WORLD, mm(1.0), mm(minor), Sense::Forward);
        let on = |minor: f64, u: f64, v: f64| {
            let ((su, cu), (sv, cv)) = (fmath::sin_cos(u), fmath::sin_cos(v));
            let rho = 1.0 + minor * cv;
            Point3::new(rho * cu, rho * su, minor * sv)
        };
        let wall = Surface::Torus(ring(0.2).unwrap());
        for (corner, middle) in [
            (0.2, 0.205),
            (0.2, 0.25),
            (0.2, 0.15),
            (0.195, 0.195),
            (0.23, 0.23),
        ] {
            let [u0, u1, v0, v1] = [20.0_f64, 80.0, 20.0, 80.0].map(f64::to_radians);
            let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)].map(|(u, v)| on(corner, u, v));
            let middles = [(u, v0), (u1, v), (u, v1), (u0, v)].map(|(u, v)| on(middle, u, v));
            let edges = [0, 1, 2, 3].map(|k| arc(corners[k], middles[k], corners[(k + 1) % 4]));
            let edges: Vec<(&Curve, [f64; 2])> = edges.iter().map(|(c, over)| (c, *over)).collect();
            let mut asm = seamed(&doc, &wall, &edges, true);
            asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                .unwrap();
            let off = |p: Point3| {
                let found = wall.invert(p, None, None, &mut Budget::new(1 << 20), &Stop::new());
                found.unwrap().into_foot().distance
            };
            for e in &asm.edges {
                let (lo, hi) = (e.interval.min(), e.interval.max());
                let far = [0.0, 0.3, 0.6, 1.0].map(|k| off(e.curve.point(lo + (hi - lo) * k)));
                assert!(far.iter().all(|&d| d < 1e-9), "{corner} {middle}: {far:?}");
            }
            for &(_, v, p) in asm.vertices.iter() {
                assert!(off(p) < 1e-9, "{corner} {middle}: {}", off(p));
                assert_eq!(asm.draft.vertex(v).unwrap().point(), p);
            }
            assert_eq!(asm.raised.len(), 4, "{corner} {middle}");
        }
    }

    /// A face that names a corner of the patch as a point of its own holds it where it is, whichever face
    /// that is; the other corners go with the edges.
    #[test]
    fn a_corner_that_a_face_names_as_a_point_stays() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let seam = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        for elsewhere in [None, Some(true), Some(false)] {
            let mut asm = seamed(&doc, &wall, &[(&seam, [0.0, 10.0])], true);
            let [held, free] = asm.edges.first().unwrap().ends;
            match elsewhere {
                None => {}
                Some(false) => asm.faces[0].points.push(held),
                Some(true) => {
                    let level = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
                    asm.add_face(FaceSpec {
                        entity: 91,
                        shell: 0,
                        surface: Surface::Plane(Plane::new(level)),
                        natural: true,
                        bounds: Vec::new(),
                        points: Vec::new(),
                    });
                    asm.faces[1].points.push(held);
                }
            }
            let was = asm.vertices.point_of(held).unwrap();
            asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                .unwrap();
            let by = |v: VertexId, p: Point3| asm.vertices.point_of(v).unwrap().distance(p);
            let stays = elsewhere.is_some();
            assert!((by(held, was) - if stays { 0.0 } else { GAP }).abs() < 1e-9);
            assert!((by(free, Point3::new(5.0, 0.0, 10.0)) - GAP).abs() < 1e-9);
            for v in [held, free] {
                let there = asm.vertices.point_of(v).unwrap();
                assert_eq!(asm.draft.vertex(v).unwrap().point(), there);
            }
            assert_eq!(asm.raised.len(), 1);
        }
    }

    /// Two seams beside each other on a rod, or a seam with a neighbour that leaves its corner at a
    /// narrow angle, are laid where they have the room, and stay where the move could take one past the
    /// other; whichever comes first and whichever way it runs, and the two seams on one face or on two.
    #[test]
    fn a_seam_too_near_a_neighbour_stays() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let at = |a: f64| Point3::new(5.0 * fmath::cos(a), 5.0 * fmath::sin(a), 0.0);
        let up = |a: f64| line(at(a), Vec3::Z);
        // the angle between the two, as far apart as that times 5
        for (apart, laid) in [(0.039 / 5.0, 0), (0.041 / 5.0, 2), (0.1, 2), (FRAC_PI_2, 2)] {
            for same_sense in [true, false] {
                let [a, b] = [up(0.0), up(apart)];
                for two in [[&a, &b], [&b, &a]] {
                    let both = two.map(|c| (c, [0.0, 10.0]));
                    for split in [false, true] {
                        let mut asm = seamed(&doc, &wall, &both, same_sense);
                        if split {
                            on_two_faces(&mut asm, &wall);
                        }
                        asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                            .unwrap();
                        assert_eq!(asm.raised.len(), laid, "{apart} {same_sense} {split}");
                    }
                }
            }
        }
        // a spoke from the seam's foot, leaning from it by an angle round the wall
        for (lean, laid) in [(0.2_f64, 0), (0.7, 0), (0.9, 1), (1.5, 1), (2.9, 1)] {
            let tilt = Vec3::Y * fmath::sin(lean) + Vec3::Z * fmath::cos(lean);
            let (seam, spoke) = (up(0.0), line(at(0.0), tilt));
            let (seam, spoke) = ((&seam, [0.0, 10.0]), (&spoke, [0.0, 1.0]));
            for both in [[seam, spoke], [spoke, seam]] {
                let mut asm = seamed(&doc, &wall, &both, true);
                asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                    .unwrap();
                assert_eq!(asm.raised.len(), laid, "{lean}");
            }
        }
    }

    /// An edge that leaves the seam's corner square to it, and inside twice the move turns back over
    /// the strip the seam would sweep, holds it; the same edge without the turn does not.
    #[test]
    fn a_neighbour_that_turns_back_near_the_corner_holds_the_seam() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        // round the wall and up it, from the corner
        let back = [
            [0.0, 0.0],
            [0.03, 0.0],
            [0.03, 0.02],
            [-0.01, 0.02],
            [-1.0, 0.03],
        ];
        let on = [
            [0.0, 0.0],
            [0.03, 0.0],
            [0.06, 0.02],
            [0.1, 0.02],
            [1.0, 0.03],
        ];
        for (way, laid) in [(back, 0), (on, 1)] {
            let points = way.map(|[y, z]| [5.0 + 0.5 * z, y, z]).to_vec();
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
            let way = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            let (seam, way) = ((&up, [0.0, 10.0]), (&way, [0.0, 3.0]));
            for both in [[seam, way], [way, seam]] {
                let mut asm = seamed(&doc, &wall, &both, true);
                asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                    .unwrap();
                let raised = asm.raised.iter().filter(|r| r.after < 1.5 * GAP);
                assert_eq!(raised.count(), laid);
            }
        }
    }

    /// A flat wall whose chart is skew, its point at (u, v) at x = u + `shear` v: laid at the v of its
    /// middle, the seam's line starts up to 0.015 beside its corner along itself. A neighbour that goes on
    /// the other way from there then runs beside the line for that stretch and could cross it twice,
    /// however narrow the cone it stays in: the seam stays as drawn. Without the shear the line starts at
    /// its corner and is laid. At either end, either way round, with a neighbour that comes back to the
    /// corner and with one that is a seam to be laid too.
    #[test]
    fn a_seam_that_would_start_beside_its_corner_and_pass_a_neighbour_stays() {
        let doc = Document::default();
        let wall = |shear: f64| {
            let knots = || KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
            let at = |u: f64, v: f64| [u + shear * v, v, 0.0];
            let net = vec![at(-2.0, -2.0), at(-2.0, 2.0), at(2.0, -2.0), at(2.0, 2.0)];
            let net = Net::new(2, 2, net).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots(), knots(), net, None).unwrap(),
            ))
        };
        let through = |points: &[[f64; 3]], turned: bool| {
            let mut points = points.to_vec();
            if turned {
                points.reverse();
            }
            let n = points.len();
            let mut knots: Vec<f64> = (0_u32..).take(n).map(f64::from).collect();
            knots.insert(0, 0.0);
            knots.push(knots[n]);
            let end = knots[n];
            let knots = KnotVector::new(1, knots).unwrap();
            let way = NurbsCurve::new(knots, points, None).unwrap();
            (Curve::Nurbs(Arc::new(way)), [0.0, end])
        };
        let corner = [0.015, 0.0006, 0.0];
        let weaving = |dip: f64| {
            [
                corner,
                [0.007, dip, 0.0],
                [0.001, 0.0005, 0.0],
                [-1.0, 0.0005, 0.0],
            ]
        };
        let back = [[-1.0, 1.0, 0.0], [0.015, 1.0, 0.0], corner];
        let neighbours = [
            ("crosses twice", weaving(-0.0005).to_vec()),
            // it crosses nowhere, which the cones cannot tell
            ("beside", weaving(0.0005).to_vec()),
            ("closed", [&weaving(-0.0005)[..], &back[..]].concat()),
            ("a seam too", vec![corner, [-0.955, 0.0018, 0.04]]),
        ];
        for (shear, laid) in [(25.0, false), (0.0, true)] {
            for (name, points) in &neighbours {
                for turned in [[false, false], [true, false], [false, true], [true, true]] {
                    let ends = [corner, [0.985, -0.0006, 0.04]];
                    let (seam, over) = through(&ends, turned[0]);
                    let (way, along) = through(points, turned[1]);
                    for seam_first in [true, false] {
                        let mut both = [(&seam, over), (&way, along)];
                        if !seam_first {
                            both.reverse();
                        }
                        let mut asm = seamed(&doc, &wall(shear), &both, true);
                        asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                            .unwrap();
                        let entity = if seam_first { 12 } else { 13 };
                        let was = asm.raised.iter().any(|r| r.entity == entity);
                        assert_eq!(was, laid, "{shear} {name} {turned:?} {seam_first}");
                    }
                }
            }
        }
    }

    /// Two lines over [`flat`] that go opposite ways from a corner at the origin, which is off both. The feet
    /// of their starts are `2 x` apart, past each other. `turned`: drawn to the corner.
    fn opposite(x: f64, turned: [bool; 2]) -> [Curve; 2] {
        [(1.0, turned[0]), (-1.0, turned[1])].map(|(s, turned)| {
            let mut ends = vec![
                [-s * x, s * 0.0005, 0.02],
                [s * (1.0 - x), -s * 0.0005, 0.02 + (x + 5e-7) / 0.02],
            ];
            if turned {
                ends.reverse();
            }
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap()))
        })
    }

    /// The square from -2 to 2 at height 0, as a spline with its last pole at `last`.
    fn patch(last: [f64; 3]) -> Surface {
        let knots = || KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
        let net = vec![[-2.0, -2.0, 0.0], [-2.0, 2.0, 0.0], [2.0, -2.0, 0.0], last];
        let net = Net::new(2, 2, net).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    fn flat() -> Surface {
        patch([2.0, 2.0, 0.0])
    }

    /// [`flat`], and its plane written in other ways: its last pole moved by a rounding along it, and off
    /// it as well, and the plane's own record.
    fn written() -> [Surface; 4] {
        [
            flat(),
            patch([2.0_f64.next_up(), 2.0, 0.0]),
            patch([2.0_f64.next_up(), 2.0, 1e-15]),
            Surface::Plane(Plane::new(Frame::WORLD)),
        ]
    }

    /// Gives the second of two edges made by [`seamed_at`] a face of its own on `surface`.
    fn on_two_faces(asm: &mut Assembler<'_>, surface: &Surface) {
        let second = asm.edges[1].id;
        let all = core::mem::take(&mut asm.faces[0].loops[0]);
        let (uses, left) = all.into_iter().partition(|u| u.0 == second);
        asm.faces[0].loops[0] = left;
        asm.add_face(FaceSpec {
            entity: 91,
            shell: 0,
            surface: surface.clone(),
            natural: true,
            bounds: vec![BoundSpec {
                uses,
                outer: true,
                pcurves: Vec::new(),
            }],
            points: Vec::new(),
        });
    }

    /// The other line from the corner lies on the wall already, so nothing is proposed for it and it stays.
    /// The new line would run on it for ten resolutions, or two: it stays too, also where the two are on
    /// two faces of the surface, however the second is written. From the corner's own foot it is laid, and it alone. Where the two share
    /// no vertex it stays there too: it would end on the other. Whichever is listed first, each drawn to
    /// the corner or from it.
    #[test]
    fn a_seam_that_would_be_laid_on_one_that_stays_stays() {
        let doc = Document::default();
        let corner = Some(Point3::ORIGIN);
        for (x, corner, laid) in [
            (1e-4, corner, 0),
            (2e-5, corner, 0),
            (0.0, corner, 1),
            (1e-4, None, 0),
            (2e-5, None, 0),
            (0.0, None, 0),
        ] {
            for turned in [[false, false], [true, false], [false, true], [true, true]] {
                let [a, _] = opposite(x, turned);
                let b = if turned[1] {
                    line(Point3::ORIGIN - Vec3::X, Vec3::X)
                } else {
                    line(Point3::ORIGIN, -Vec3::X)
                };
                for two in [[&a, &b], [&b, &a]] {
                    for split in [None].into_iter().chain(written().map(Some)) {
                        // a plane's own seam is never laid, so only the one that stays is on it
                        if matches!(split, Some(Surface::Plane(_))) && *two[1] != b {
                            continue;
                        }
                        let both = two.map(|c| (c, [0.0, 1.0]));
                        let mut asm = seamed_at(&doc, &flat(), &both, true, corner);
                        let [e, f] = [0, 1].map(|k| asm.edges[k].ends);
                        assert_eq!(e.iter().any(|v| f.contains(v)), corner.is_some());
                        if let Some(other) = &split {
                            on_two_faces(&mut asm, other);
                        }
                        asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                            .unwrap();
                        let name = format!("{x} {corner:?} {turned:?} {split:?}");
                        assert_eq!(asm.raised.len(), laid, "{name}");
                        for (e, was) in asm.edges.iter().zip(two) {
                            let stays = laid == 0 || *was == b;
                            assert_eq!(e.curve == *was, stays, "{name}");
                        }
                    }
                }
            }
        }
    }

    /// Lays two seams that share no vertex, each on a face of its own on one of `walls`, and says which of
    /// the two are laid: the same whichever is listed first, with its face.
    fn end_to_end(a: &Curve, b: &Curve, long: f64, walls: [&Surface; 2]) -> [bool; 2] {
        let doc = Document::default();
        let told = [[0, 1], [1, 0]].map(|order| {
            let two = order.map(|k| ([a, b][k], [0.0, long]));
            let mut asm = seamed(&doc, walls[order[0]], &two, true);
            let [e, f] = [0, 1].map(|k| asm.edges[k].ends);
            assert!(!e.iter().any(|v| f.contains(v)));
            on_two_faces(&mut asm, walls[order[1]]);
            asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                .unwrap();
            [0, 1].map(|k| asm.edges[order[k]].curve != *[a, b][k])
        });
        assert_eq!(told[0], told[1]);
        told[0]
    }

    /// The same wall written in another way holds a seam as the same record does: with its frame moved
    /// along the axis, or the next radius. The second seam runs on from where the first would end, `d` past it.
    #[test]
    fn an_edge_on_the_same_wall_written_another_way_holds_the_seam() {
        let wall = |z: f64, r: f64| {
            let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap())
        };
        let r = 5.0 + GAP;
        let a = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        for (d, laid) in [(-1e-4, false), (0.0, false), (0.02, false), (0.041, true)] {
            let b = line(Point3::new(r, 0.0, 10.0 + d), Vec3::Z);
            for other in [wall(0.0, r), wall(10.0, r), wall(0.0, r.next_up())] {
                let told = end_to_end(&a, &b, 10.0, [&wall(0.0, r), &other]);
                assert_eq!(told, [laid, false], "{d} {other:?}");
            }
        }
    }

    /// The same on a plane: as one spline twice, with a pole moved by a rounding along it or off it, and
    /// beside a plane's own record.
    #[test]
    fn an_edge_on_the_same_plane_written_another_way_holds_the_seam() {
        for (x, laid) in [
            (1e-4, false),
            (2e-5, false),
            (0.0, false),
            (-0.02, false),
            (-0.041, true),
        ] {
            for turned in [false, true] {
                let a = if x >= 0.0 {
                    let [a, _] = opposite(x, [turned, false]);
                    a
                } else {
                    // as far from the other as `-x`, `GAP` above the plane
                    let from = Point3::new(-x, 0.0, GAP);
                    if turned {
                        line(from + Vec3::X, -Vec3::X)
                    } else {
                        line(from, Vec3::X)
                    }
                };
                let b = line(Point3::ORIGIN, -Vec3::X);
                for other in &written() {
                    let told = end_to_end(&a, &b, 1.0, [&flat(), other]);
                    assert_eq!(told, [laid, false], "{x} {turned} {other:?}");
                }
            }
        }
    }

    /// Each line is drawn straight, but its surface's own line at the same place runs off by `h` and back
    /// within 0.0002, toward the other's: each old point has a new one near it, and the new ones at the
    /// peak have no old one. At 0.3 the two would cross twice, each farther than twice its move from the
    /// other as drawn. Both stay, and both are laid where the lines are straight.
    #[test]
    fn a_line_that_runs_off_between_its_feet_is_not_laid() {
        let chart = |h: f64| {
            let (c, d) = (-0.75, 1e-4);
            let u = [-2.0, c - d, c, c + d, 2.0];
            let knots = KnotVector::new(1, vec![-2.0, -2.0, c - d, c, c + d, 2.0, 2.0]).unwrap();
            let across = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
            let net = (u.iter())
                .flat_map(|&u| [-2.0, 2.0].map(|v| [u, if u == c { v + h } else { v }, 0.0]))
                .collect();
            let net = Net::new(5, 2, net).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots, across, net, None).unwrap(),
            ))
        };
        for gap in [0.001, GAP] {
            let [a, b] = [0.0, 0.5].map(|y| line(Point3::new(-1.0, y, gap), Vec3::X));
            for (h, laid) in [(0.0, true), (0.2, false), (0.3, false)] {
                let told = end_to_end(&a, &b, 2.0, [&chart(h), &chart(-h)]);
                assert_eq!(told, [laid; 2], "{gap} {h}");
            }
        }
        // each way is paid for and hears the stop
        let doc = Document::default();
        let a = line(Point3::new(-1.0, 0.0, GAP), Vec3::X);
        for (h, laid) in [(0.0, 1), (0.3, 0)] {
            let lay = |units: u64, look: Option<usize>| {
                let mut asm = seamed(&doc, &chart(h), &[(&a, [0.0, 2.0])], true);
                let (mut budget, stop) = (Budget::new(units), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.looks.1 = look;
                let done = asm.lay_all(&mut work).map_err(|e| e.kind());
                let looks = work.looks.0;
                (done, budget.used(), looks, asm.raised.len())
            };
            let (done, needs, looks, raised) = lay(1 << 24, None);
            assert_eq!((done, raised), (Ok(()), laid));
            assert_eq!(lay(needs, None).0, Ok(()));
            for less in 1..=needs.min(60) {
                let short = lay(needs - less, None);
                assert_eq!(short.0, Err(ErrorKind::Exhausted), "{h} {less}");
            }
            for k in 1..=looks {
                assert_eq!(
                    lay(1 << 24, Some(k)).0,
                    Err(ErrorKind::Cancelled),
                    "{h} {k}"
                );
            }
        }
    }

    /// An edge of another face on no surface of the seam's: one that crosses the wall at the seam's middle,
    /// or beside it there, holds it; one farther off than twice the move does not. One that ends at its
    /// corner and goes straight in from the wall, or out, does not hold it; one that runs along it does.
    #[test]
    fn an_edge_off_the_wall_holds_the_seam_where_it_is_near() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let corner = Point3::new(5.0, 0.0, 0.0);
        for (from, way, laid) in [
            (Point3::new(4.0, 0.0, 5.0), Vec3::X, false),
            (Point3::new(4.0, 0.039, 5.0), Vec3::X, false),
            (Point3::new(4.0, 0.041, 5.0), Vec3::X, true),
            (Point3::new(5.0 + 2.9 * GAP, 0.0, 5.0), Vec3::X, false),
            (Point3::new(5.0 + 3.1 * GAP, 0.0, 5.0), Vec3::X, true),
            (corner, Vec3::X, true),
            (corner, -Vec3::X, true),
            (corner, Vec3::new(-1.0, 0.0, -1.0), true),
            (corner, Vec3::new(-0.3, 0.0, 1.0), false),
            (corner, Vec3::new(0.0, 0.1, 1.0), false),
        ] {
            let other = line(from, way);
            for first in [true, false] {
                let two = [(&up, [0.0, 10.0]), (&other, [0.0, 2.0])];
                let two = if first { two } else { [two[1], two[0]] };
                let mut asm = seamed(&doc, &wall, &two, true);
                let flat = Surface::Plane(Plane::new(Frame::WORLD));
                on_two_faces(&mut asm, if first { &flat } else { &wall });
                if !first {
                    asm.faces[0].surface = flat;
                }
                asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                    .unwrap();
                assert_eq!(asm.raised.len(), usize::from(laid), "{from:?} {way:?}");
            }
        }
    }

    /// A point that bounds a face holds a seam that would come to lie on it or near it.
    #[test]
    fn a_point_near_the_new_line_holds_the_seam() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        for (y, laid) in [(0.0, 0), (0.039, 0), (0.041, 1)] {
            let mut asm = seamed(&doc, &wall, &[(&up, [0.0, 10.0])], true);
            let v = asm.add_vertex(900, Point3::new(5.0 + GAP, y, 5.0)).unwrap();
            asm.faces[0].points.push(v.id());
            asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                .unwrap();
            assert_eq!(asm.raised.len(), laid, "{y}");
        }
    }

    /// A rod with a bevel, or a round, above it: both seams end at one vertex, drawn off both walls. Each
    /// is laid on its own.
    #[test]
    fn the_seams_of_two_walls_that_meet_at_a_rim_are_both_laid() {
        let doc = Document::default();
        let r = 5.0 + GAP;
        let rod = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let top = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        for degrees in [15.0_f64, 30.0, 45.0, 60.0] {
            let lean = degrees.to_radians();
            let way = Vec3::new(-fmath::sin(lean), 0.0, fmath::cos(lean));
            let cone = Cone::new(top, mm(r), lean, Sense::Reversed).unwrap();
            let bevel = line(Point3::new(5.0, 0.0, 10.0), way);
            let mut asm = seamed(
                &doc,
                &rod,
                &[(&up, [0.0, 10.0]), (&bevel, [0.0, 2.0])],
                true,
            );
            on_two_faces(&mut asm, &Surface::Cone(cone));
            asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                .unwrap();
            assert_eq!(asm.raised.len(), 2, "{degrees}");
        }
    }

    /// Each of the two new lines clears the other as drawn, and the two would run on each other for 20
    /// resolutions, or four: both stay as drawn. From one foot both are laid. Whichever is listed first,
    /// drawn to the corner or from it, on one face or on two of one surface, however the second is written.
    #[test]
    fn two_seams_that_would_be_laid_on_each_other_both_stay() {
        let doc = Document::default();
        for (x, laid) in [(1e-4, 0), (2e-5, 0), (0.0, 2)] {
            for turned in [[false, false], [true, false], [false, true], [true, true]] {
                let [a, b] = opposite(x, turned);
                for two in [[&a, &b], [&b, &a]] {
                    let [one, moved, off, _plane] = written();
                    for split in [None, Some(one), Some(moved), Some(off)] {
                        let both = two.map(|c| (c, [0.0, 1.0]));
                        let mut asm = seamed_at(&doc, &flat(), &both, true, Some(Point3::ORIGIN));
                        let shared = |v| asm.edges.iter().all(|e| e.ends.contains(&v));
                        assert!(asm.edges.first().unwrap().ends.into_iter().any(shared));
                        if let Some(other) = &split {
                            on_two_faces(&mut asm, other);
                        }
                        let was: Vec<Curve> = asm.edges.iter().map(|e| e.curve.clone()).collect();
                        asm.lay_seams(&mut Budget::new(1 << 24), &Stop::new())
                            .unwrap();
                        let name = format!("{x} {turned:?} {split:?}");
                        assert_eq!(asm.raised.len(), laid, "{name}");
                        let moved = asm.edges.iter().zip(&was).filter(|(e, c)| e.curve != **c);
                        assert_eq!(moved.count(), laid, "{name}");
                    }
                }
            }
        }
    }

    /// The comparison of two proposed lines is paid for and hears the stop, like the rest.
    #[test]
    fn comparing_two_proposed_seams_is_paid_for_and_hears_the_stop() {
        let doc = Document::default();
        let on_it = line(Point3::ORIGIN, -Vec3::X);
        for (x, stays, laid) in [
            (1e-4, false, 0),
            (0.0, false, 2),
            (1e-4, true, 0),
            (0.0, true, 1),
        ] {
            let [a, b] = opposite(x, [false, false]);
            let b = if stays { on_it.clone() } else { b };
            let lay = |units: u64, look: Option<usize>| {
                let both = [(&a, [0.0, 1.0]), (&b, [0.0, 1.0])];
                let mut asm = seamed_at(&doc, &flat(), &both, true, Some(Point3::ORIGIN));
                on_two_faces(&mut asm, &flat());
                let (mut budget, stop) = (Budget::new(units), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.looks.1 = look;
                let done = asm.lay_all(&mut work).map_err(|e| e.kind());
                let looks = work.looks.0;
                (done, budget.used(), looks, asm.raised.len())
            };
            let (done, needs, looks, raised) = lay(1 << 24, None);
            assert_eq!((done, raised), (Ok(()), laid));
            assert_eq!(lay(needs, None).0, Ok(()));
            // the comparison and what follows it are the last of the work
            for less in 1..=needs.min(40) {
                let short = lay(needs - less, None);
                assert_eq!(short.0, Err(ErrorKind::Exhausted), "{less}");
            }
            for k in 1..=looks {
                assert_eq!(lay(1 << 24, Some(k)).0, Err(ErrorKind::Cancelled), "{k}");
            }
        }
    }

    /// Edges of another face, all beside the seam with their boxes near its own: each one met is paid for before the next is
    /// looked at, and a short grant and a stop among them come out as themselves.
    #[test]
    fn the_edges_near_a_seam_are_paid_for_one_by_one() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let made = |n: u64| {
            let mut asm = seamed(&doc, &wall, &[(&up, [0.0, 10.0])], true);
            let mut uses = Vec::new();
            // 0.0389 off along x and along y: nearer than twice the move along each, farther in all
            let up = line(Point3::new(5.0 - 0.0389, 0.0389, 0.0), Vec3::Z);
            for k in 0..n {
                let ends = [0.0, 10.0].map(|t| (up.point(t), t));
                let [start, end] = ends.map(|(p, t)| {
                    asm.add_vertex(1000 + 2 * k + u64::from(t > 0.0), p)
                        .unwrap()
                });
                let spec = EdgeSpec {
                    entity: 9000 + k,
                    curve_entity: 5000,
                    curve: up.clone(),
                    start,
                    end,
                    same_sense: true,
                };
                let made = asm.add_edge(spec, &mut Budget::new(1 << 20), &Stop::new());
                uses.push((made.unwrap().0, Sense::Forward));
            }
            asm.add_face(FaceSpec {
                entity: 91,
                shell: 0,
                surface: Surface::Plane(Plane::new(Frame::WORLD)),
                natural: true,
                bounds: vec![BoundSpec {
                    uses,
                    outer: true,
                    pcurves: Vec::new(),
                }],
                points: Vec::new(),
            });
            asm
        };
        let lay = |n: u64, units: u64, look: Option<usize>| {
            let mut asm = made(n);
            let (mut budget, stop) = (Budget::new(units), Stop::new());
            let mut work = Work::new(&mut budget, &stop);
            work.looks.1 = look;
            let done = asm.lay_all(&mut work).map_err(|e| e.kind());
            let looks = work.looks.0;
            (done, budget.used(), looks, asm.raised.len())
        };
        let all = 1 << 30;
        let (done, few, looks, laid) = lay(100, all, None);
        assert_eq!((done, laid), (Ok(()), 1));
        let (_, many, more, _) = lay(400, all, None);
        // the walk alone looks at each of the 300 more, after the four passes before it
        assert!(more - looks >= 600, "{looks} {more}");
        assert!(many - few >= 300 && many < 5 * few, "{few} {many}");
        assert_eq!(lay(100, few, None).0, Ok(()));
        for less in [1, 20, 60, 100] {
            assert_eq!(
                lay(100, few - less, None).0,
                Err(ErrorKind::Exhausted),
                "{less}"
            );
            let k = looks - usize::try_from(less).unwrap();
            assert_eq!(
                lay(100, all, Some(k)).0,
                Err(ErrorKind::Cancelled),
                "{less}"
            );
        }
    }

    /// Near a ball's pole a meridian that ends beside it, or runs past it, stays; one that ends at it, or
    /// farther from it than the move could reach, is laid.
    #[test]
    fn a_seam_that_ends_beside_a_pole_stays() {
        let doc = Document::default();
        let ball = Sphere::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap();
        let wall = Surface::Sphere(ball);
        let round = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let round = Curve::Circle(Circle::new(round, mm(5.0), Sense::Forward).unwrap());
        // the end's angle past the pole, 5 from the middle
        for (past, laid) in [
            (-0.1, true),
            (-0.03, true),
            (-0.004, false),
            (-0.001, false),
            (0.0, true),
            (0.001, false),
            (0.004, false),
            (0.3, false),
        ] {
            let mut asm = seamed(&doc, &wall, &[(&round, [0.3, FRAC_PI_2 + past])], true);
            let (by, _, raised) = moved(&mut asm, &wall);
            assert_eq!(raised.len(), usize::from(laid), "{past}");
            assert!(by <= GAP + 1e-5, "{past}: {by}");
        }
    }

    /// A rod's seam in `n` pieces, proved to the source's own claim: the body is read once for that,
    /// before the first piece moves, and paid for. Four times the pieces take four times the units, not
    /// sixteen; the exact grant does, one less does not, and a stop at any look comes out as itself.
    #[test]
    fn many_pieces_of_a_seam_read_the_source_once() {
        let doc = Document::default();
        let wall =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap());
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let made = |n: u32| {
            let pieces: Vec<(&Curve, [f64; 2])> = (0..n)
                .map(|k| (&up, [f64::from(k), f64::from(k + 1)]))
                .collect();
            let mut asm = seamed(&doc, &wall, &pieces, true);
            asm.proved_to = ProvedTo::Source;
            asm
        };
        let lay = |n: u32, units: u64| {
            let mut asm = made(n);
            let mut budget = Budget::new(units);
            let done = asm
                .lay_seams(&mut budget, &Stop::new())
                .map_err(|e| e.kind());
            (done, budget.used(), asm.raised.len())
        };
        let (done, few, laid) = lay(40, 1 << 30);
        assert_eq!((done, laid), (Ok(()), 40));
        let (done, many, laid) = lay(160, 1 << 30);
        assert_eq!((done, laid), (Ok(()), 160));
        assert!(many < 5 * few, "{few} {many}");
        assert_eq!(lay(40, few).0, Ok(()));
        for units in [0, 1, few / 4, few / 2, few - 1] {
            assert_eq!(lay(40, units).0, Err(ErrorKind::Exhausted), "{units}");
        }
        let at_look = |k: usize| {
            let mut asm = made(40);
            let (mut budget, stop) = (Budget::new(1 << 30), Stop::new());
            let mut work = Work::new(&mut budget, &stop);
            work.looks.1 = Some(k);
            let done = asm.lay_all(&mut work).map_err(|e| e.kind());
            (done, work.looks.0)
        };
        let (done, looks) = at_look(0);
        assert_eq!(done, Ok(()));
        for k in (1..=looks).step_by(7) {
            assert_eq!(at_look(k).0, Err(ErrorKind::Cancelled), "{k}");
        }
    }

    /// On a spline patch of the wall from 0 to 10: laid where the seam ends with the patch, left where
    /// it runs 0.005 past it, for the patch is continued there.
    #[test]
    fn a_seam_past_the_end_of_its_patch_stays() {
        let doc = Document::default();
        let wall = Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap();
        let span = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let over = Extent2d::from_intervals(span(0.0, 1.0), span(0.0, 10.0));
        let patch = Surface::Nurbs(Arc::new(wall.to_nurbs(&over).unwrap()));
        let up = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        for (ends, laid) in [([0.0, 10.0], true), ([-0.005, 10.005], false)] {
            let mut asm = seamed(&doc, &patch, &[(&up, ends)], true);
            let (by, _, raised) = moved(&mut asm, &patch);
            assert_eq!(raised.len(), usize::from(laid), "{ends:?}");
            assert!(
                (by - if laid { GAP } else { 0.0 }).abs() < 2e-4,
                "{ends:?}: {by}"
            );
        }
    }

    /// The work is paid for, and a stop and a spent budget come out as themselves.
    #[test]
    fn laying_a_seam_is_paid_for_and_hears_the_stop() {
        let doc = Document::default();
        let wall = Cylinder::new(Frame::WORLD, mm(5.0 + GAP), Sense::Forward).unwrap();
        let drawn = line(Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let lay = |units: u64, stop: &Stop| {
            let mut asm = seamed(
                &doc,
                &Surface::Cylinder(wall),
                &[(&drawn, [0.0, 10.0])],
                true,
            );
            let mut budget = Budget::new(units);
            let done = asm.lay_seams(&mut budget, stop).map_err(|e| e.kind());
            (done, budget.used())
        };
        let (done, needs) = lay(1 << 24, &Stop::new());
        assert_eq!(done, Ok(()));
        assert_eq!(lay(needs, &Stop::new()).0, Ok(()));
        for units in 0..needs {
            assert_eq!(
                lay(units, &Stop::new()).0,
                Err(ErrorKind::Exhausted),
                "{units}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(lay(1 << 24, &stop).0, Err(ErrorKind::Cancelled));
        // set before each of its looks in turn
        let at_look = |k: usize| {
            let mut asm = seamed(
                &doc,
                &Surface::Cylinder(wall),
                &[(&drawn, [0.0, 10.0])],
                true,
            );
            let (mut budget, stop) = (Budget::new(1 << 24), Stop::new());
            let mut work = Work::new(&mut budget, &stop);
            work.looks.1 = Some(k);
            let done = asm.lay_all(&mut work).map_err(|e| e.kind());
            (done, work.looks.0)
        };
        let (done, looks) = at_look(0);
        assert_eq!(done, Ok(()));
        for k in 1..=looks {
            assert_eq!(at_look(k).0, Err(ErrorKind::Cancelled), "{k}");
        }
    }
}
