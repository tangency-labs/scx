// Written for solidcorex. Apache-2.0.
//! A straight edge that goes up a step, its pieces blended each on its own (row `PF11986`).
//!
//! Two asked edges in one line meet at a vertex where a third face, the ledge, starts: a block with a
//! smaller block on part of its top, the upright edge at the corner they share picked below and above.
//! The two pieces lie between different faces (they may share one), so at the step the two sections
//! differ: the wider stands over or behind the narrower, and what lies between them is ledge, or its
//! underside. Each piece's blend ends on the ledge as it does when that piece is asked alone, and
//! neither reaches past the ledge. A convex edge's blend only takes material off, so what both leave of
//! the part is the joint blend. One after the other would meet the step again: the wider section blended
//! first leaves the narrower overhanging its own ledge. The pin builds the same body by its cliff
//! overflow, the round run on past the vertex and cut there.
//!
//! **Where it applies** is read from the part before any blend ([`passes`]): every asked edge convex,
//! two of them lines in one line, a face at the vertex that is neither's, and a sharp edge there not asked. Without a
//! sharp one the two are one chain on smooth sides; without a face between, their side faces bend and the
//! two meet on a mitre ([`crate::turn::crossed`]).
//!
//! **Which pass an edge goes in** depends on neither the order of the picks nor the numbers the part's
//! edges have. Asked edges that meet in any other way go in one pass, and so do two whose bands are not
//! shown apart on a face they share: they are blended as they are without the step. Each run that holds
//! a piece of a step has a pass of its own, and the picks left over one between them, so that nothing is
//! to be chosen. Bands on a plane are apart where the strips they take of it are, all over the face
//! ([`Band::clear_of`]), read along either edge, or where one that a step ends stops short of the other's
//! strip ([`Band::stops_short_of`]): a wall's upright corner stands square to a line up a step on that
//! wall, and comes nowhere near its upper piece. Any other two on one face are not shown so. Where a run
//! holds both pieces of a step the blend is left as it was.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_brep::op::{Done, Raise, Report, Warning, WarningKind};
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, Operand, Origin, RegionId, Tracked,
    UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::insert::{InsertError, NoItems};
use crate::kept_first::Walk;
use crate::plan::{BlendAsk, Character, character, convex};
use crate::{Chamfer, PlanError, Size};

/// An asked edge and its ask.
struct Pick<'a> {
    edge: EdgeId,
    ask: &'a BlendAsk,
}

/// The asks parted into passes, no two pieces of a step in one; `None` where no two asked edges meet at
/// a step, a size varies along its edges, or an ask names no edge (the plan's to refuse).
///
/// # Errors
///
/// A convexity that cannot be read, a spent budget or a stop.
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<BlendAsk>>>, InsertError> {
    let mut walk = Walk::new(budget, stop);
    let mut by_id: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    for ask in asks {
        walk.step()?;
        if ask.edges.is_empty() || matches!(ask.size, Size::Law(_)) {
            return Ok(None);
        }
        for &e in &ask.edges {
            walk.step()?;
            if by_id.insert(e, ask).is_some() {
                return Ok(None);
            }
        }
    }
    // from here on an edge is its place among the asked ones by id, whatever order they were picked in
    let picks: Vec<Pick<'_>> = by_id
        .into_iter()
        .map(|(edge, ask)| Pick { edge, ask })
        .collect();
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, p) in picks.iter().enumerate() {
        walk.step()?;
        for v in body.edge(p.edge).into_iter().flat_map(scx_brep::Edge::ends) {
            at.entry(v).or_default().push(i);
        }
    }
    let mut steps: Vec<[usize; 2]> = Vec::new();
    let mut ledges: BTreeSet<VertexId> = BTreeSet::new();
    let mut run: Vec<usize> = (0..picks.len()).collect();
    for (&v, here) in &at {
        walk.step()?;
        if let [i, j] = here[..]
            && i != j
            && let (Some(a), Some(b)) = (picks.get(i), picks.get(j))
            && steps_at(body, v, [a, b], tol, &mut walk)?
        {
            steps.push([i, j]);
            if square_ledge(body, v, [a, b], tol, &mut walk)? {
                ledges.insert(v);
            }
            continue;
        }
        for w in here.windows(2) {
            walk.step()?;
            if let [i, j] = *w {
                join(&mut run, i, j);
            }
        }
    }
    if steps.is_empty() {
        return Ok(None);
    }
    // a concave edge's blend adds material, which an intersection would take off again; all are read, so
    // that one that does not read is the answer only where none is concave, whichever has the lower number
    let (mut concave, mut unread) = (false, None);
    for p in &picks {
        let (budget, stop) = walk.parts();
        let size = p.ask.size.scale().mm();
        match convex(body, p.edge, size, budget, stop) {
            Ok(yes) => concave |= !yes,
            Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
                return Err(InsertError::Plan(e));
            }
            Err(e) => unread = unread.or(Some(e)),
        }
    }
    if concave {
        return Ok(None);
    }
    if let Some(e) = unread {
        return Err(InsertError::Plan(e));
    }
    join_near(body, &picks, (&steps, &ledges), &mut run, tol, &mut walk)?;
    // the runs that hold a piece of a step
    let mut stepped: BTreeSet<usize> = BTreeSet::new();
    for pair in &steps {
        walk.step()?;
        let [a, b] = pair.map(|i| root(&mut run, i));
        if a == b {
            return Ok(None);
        }
        stepped.extend([a, b]);
    }
    // perf: PF11986: a pass, and so a blend and a Boolean, for each such run, where two would hold the
    // pieces of any line: which would go with which is a choice no geometry makes
    let mut pass_of: BTreeMap<Option<usize>, usize> = BTreeMap::new();
    let mut in_pass: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, p) in picks.iter().enumerate() {
        walk.step()?;
        let own = root(&mut run, i);
        let next = pass_of.len();
        let pass = *pass_of
            .entry(stepped.contains(&own).then_some(own))
            .or_insert(next);
        in_pass.insert(p.edge, pass);
    }
    let mut turns: Vec<Vec<BlendAsk>> = Vec::new();
    turns.resize_with(pass_of.len(), Vec::new);
    for ask in asks {
        let mut parts: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
        for e in &ask.edges {
            walk.step()?;
            if let Some(&k) = in_pass.get(e) {
                parts.entry(k).or_default().push(*e);
            }
        }
        for (k, edges) in parts {
            if let Some(turn) = turns.get_mut(k) {
                turn.push(BlendAsk {
                    edges,
                    size: ask.size.clone(),
                    section: ask.section,
                });
            }
        }
    }
    Ok(Some(turns))
}

/// Whether the asked edges `a` and `b` are the two pieces of a line at a step at the vertex `v`
/// ([module docs](self)).
fn steps_at(
    body: &Brep,
    v: VertexId,
    [a, b]: [&Pick<'_>; 2],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let mut own = faces(body, a.edge, walk)?;
    own.extend(faces(body, b.edge, walk)?);
    // the other edges there, and whether a face there is neither asked edge's
    let (mut others, mut ledge) = (Vec::new(), false);
    for e in vertex.edges() {
        walk.step()?;
        if e.id() != a.edge && e.id() != b.edge {
            others.push(e.id());
            ledge |= faces(body, e.id(), walk)?.iter().any(|f| !own.contains(f));
        }
    }
    if others.len() < 2 || !ledge || !in_line(body, v, [a.edge, b.edge], tol, walk)? {
        return Ok(false);
    }
    let size = a.ask.size.scale().mm().max(b.ask.size.scale().mm());
    for o in others {
        let (budget, stop) = walk.parts();
        let bend = character(body, o, size, budget, stop).map_err(InsertError::Plan)?;
        if bend != Character::Smooth {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether every ledge at the step `v` of the asked edges `a` and `b` is a plane square to their line,
/// within `tol` as far off it as a blend of their sizes reaches. Only there does neither blend pass the
/// vertex: on a leaning ledge one of them goes on past it, the farther the deeper it is.
fn square_ledge(
    body: &Brep,
    v: VertexId,
    [a, b]: [&Pick<'_>; 2],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    let (Some(vertex), Some([(_, from), (_, to)])) =
        (body.vertex(v), chord(body, a.edge, tol, walk)?)
    else {
        return Ok(false);
    };
    let along = (to - from) / (to - from).length();
    let mut outward: Outward = BTreeMap::new();
    let mut reach = 0.0_f64;
    for p in [a, b] {
        let Some(wide) = setback(body, p, tol, &mut outward, walk)? else {
            return Ok(false);
        };
        reach = reach.max(wide);
    }
    let mut own = faces(body, a.edge, walk)?;
    own.extend(faces(body, b.edge, walk)?);
    for e in vertex.edges() {
        for f in faces(body, e.id(), walk)?.difference(&own) {
            let square = normal_of(body, *f, tol, &mut outward, walk)?
                .is_some_and(|n| n.cross(along).length() * reach <= tol * n.dot(along).abs());
            if !square {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The faces of edge `e`, each use of it paid for.
fn faces(body: &Brep, e: EdgeId, walk: &mut Walk<'_>) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for f in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
        walk.step()?;
        out.insert(f.face);
    }
    Ok(out)
}

/// The ends of the edge `e`, start first, where it is a line within `tol`.
fn chord(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<Option<[(VertexId, Point3); 2]>, InsertError> {
    walk.step()?;
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || walk.step())?;
    Ok(line.map(|_| [edge.start(), edge.end()].map(|v| (v.id(), v.point()))))
}

/// Whether the edges `a` and `b` lie on one line within `tol`, each on its own side of the vertex `v`.
fn in_line(
    body: &Brep,
    v: VertexId,
    [a, b]: [EdgeId; 2],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    // the way from the vertex to an edge's other end
    let way = |[p, q]: [(VertexId, Point3); 2]| {
        if p.0 == v { q.1 - p.1 } else { p.1 - q.1 }
    };
    let Some(a) = chord(body, a, tol, walk)?.map(way) else {
        return Ok(false);
    };
    let Some(b) = chord(body, b, tol, walk)?.map(way) else {
        return Ok(false);
    };
    // the shorter's end off the longer's line
    let (long, short) = if a.length() >= b.length() {
        (a, b)
    } else {
        (b, a)
    };
    Ok(a.dot(b) < 0.0 && long.cross(short).length() <= tol * long.length())
}

/// Joins in `run` the picks whose bands are not shown apart on a face they share, but for the pieces of
/// one line that `steps` part; `ledges` are the steps' vertices whose ledge is square to the line.
// perf: PF11986: read at a step only; on a face with picks of more than one line, each two of them,
// each paid for
fn join_near(
    body: &Brep,
    picks: &[Pick<'_>],
    (steps, ledges): (&[[usize; 2]], &BTreeSet<VertexId>),
    run: &mut [usize],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<(), InsertError> {
    let mut joined: Vec<usize> = (0..picks.len()).collect();
    for &[i, j] in steps {
        walk.step()?;
        join(&mut joined, i, j);
    }
    let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    let mut line: Vec<usize> = Vec::new();
    for (i, p) in picks.iter().enumerate() {
        line.push(root(&mut joined, i));
        for f in faces(body, p.edge, walk)? {
            on.entry(f).or_default().push(i);
        }
    }
    let mut outward: Outward = BTreeMap::new();
    let mut bands: BTreeMap<usize, Option<Band>> = BTreeMap::new();
    for (&face, here) in &on {
        let mut one_line = true;
        for w in here.windows(2) {
            walk.step()?;
            one_line &= matches!(*w, [i, j] if line.get(i) == line.get(j));
        }
        if one_line {
            continue;
        }
        for &i in here {
            walk.step()?;
            if let (None, Some(p)) = (bands.get(&i), picks.get(i)) {
                bands.insert(i, band(body, p, ledges, tol, &mut outward, walk)?);
            }
        }
        let plane = match normal_of(body, face, tol, &mut outward, walk)? {
            Some(normal) => corners(body, face, walk)?.map(|c| (normal, c)),
            None => None,
        };
        for (k, &i) in here.iter().enumerate() {
            for &j in here.iter().skip(k + 1) {
                walk.step()?;
                if line.get(i) == line.get(j) {
                    continue;
                }
                let clear = match (&plane, bands.get(&i), bands.get(&j)) {
                    (Some((normal, over)), Some(Some(a)), Some(Some(b))) => {
                        a.clear_of(b, *normal, over, tol)
                            || b.clear_of(a, *normal, over, tol)
                            || a.stops_short_of(b, *normal, over, tol)
                            || b.stops_short_of(a, *normal, over, tol)
                    }
                    _ => false,
                };
                if !clear {
                    join(run, i, j);
                }
            }
        }
    }
    Ok(())
}

/// The outward normals of the faces read, `None` for one that is not proved a plane.
type Outward = BTreeMap<FaceId, Option<Vec3>>;

/// What the blend of a straight edge between two planes takes of either: as far as `wide` from the
/// line through `ends`, which stand in the order of their coordinates, whichever way the edge runs.
struct Band {
    ends: [Point3; 2],
    /// Which of the ends are at a step whose ledge is square to the edge: the blend does not pass it.
    stepped: [bool; 2],
    wide: f64,
}

impl Band {
    /// Whether the strips this band and `other` take of the plane with the unit `normal` leave a gap
    /// between them wherever the plane's face is, all of it between `over`: across this edge,
    /// `other`'s line stands off by more than both reach at both ends of that stretch, on one side. Each
    /// edge lies within `tol` of its line. The two need not be parallel.
    fn clear_of(&self, other: &Self, normal: Vec3, over: &[Point3; 8], tol: f64) -> bool {
        let [from, to] = self.ends;
        let along = (to - from) / (to - from).length();
        let across = normal.cross(along);
        let way = other.ends[1] - other.ends[0];
        let slope = way.dot(across) / way.dot(along);
        let start = other.ends[0] - from;
        let off = |t: f64| start.dot(across) + slope * (t - start.dot(along));
        let stretch = over
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &c| {
                let t = (c - from).dot(along);
                [lo.min(t), hi.max(t)]
            });
        // the other's half width, read across this edge
        let reach = self.wide + other.wide * (1.0 + slope * slope).sqrt() + 2.0 * tol;
        let [a, b] = stretch.map(off);
        // (an edge square to this one has no slope, and none of these holds)
        reach.is_finite() && (a.min(b) > reach || a.max(b) < -reach)
    }

    /// Whether the strip this band takes of the plane with the unit `normal`, ended where its edge goes up
    /// a step and else run on as far as the plane's face, all of it between `over`, lies on one side of the
    /// strip `other` takes along the whole of its line, off it. Each edge lies within `tol` of its line. The
    /// two may stand square to each other.
    fn stops_short_of(&self, other: &Self, normal: Vec3, over: &[Point3; 8], tol: f64) -> bool {
        if self.stepped == [false; 2] {
            return false;
        }
        let [from, to] = self.ends;
        let long = (to - from).length();
        let along = (to - from) / long;
        let side = normal.cross(along) * (self.wide + tol);
        let [mut lo, mut hi] =
            over.iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &c| {
                    let t = (c - from).dot(along);
                    [lo.min(t), hi.max(t)]
                });
        // the vertex within `tol`, and as much for a ledge hardly out of square
        if self.stepped[0] {
            lo = -2.0 * tol;
        }
        if self.stepped[1] {
            hi = long + 2.0 * tol;
        }
        let way = other.ends[1] - other.ends[0];
        let across = normal.cross(way / way.length());
        let reach = other.wide + tol;
        let off = [lo, hi].map(|t| {
            let at = (from + along * t - other.ends[0]).dot(across);
            [at - side.dot(across).abs(), at + side.dot(across).abs()]
        });
        let least = off[0][0].min(off[1][0]);
        let most = off[0][1].max(off[1][1]);
        reach.is_finite() && (least > reach || most < -reach)
    }
}

/// The band of the pick `p`; `None` where the edge is no line within `tol`, a face of it is not proved a
/// plane, or its size does not tell how far it reaches.
fn band(
    body: &Brep,
    p: &Pick<'_>,
    ledges: &BTreeSet<VertexId>,
    tol: f64,
    outward: &mut Outward,
    walk: &mut Walk<'_>,
) -> Result<Option<Band>, InsertError> {
    let Some([(v, a), (w, b)]) = chord(body, p.edge, tol, walk)? else {
        return Ok(None);
    };
    let order = (a.x.total_cmp(&b.x))
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z));
    let stepped = [v, w].map(|v| ledges.contains(&v));
    let (ends, stepped) = if order.is_le() {
        ([a, b], stepped)
    } else {
        ([b, a], [stepped[1], stepped[0]])
    };
    let wide = setback(body, p, tol, outward, walk)?;
    Ok(wide.map(|wide| Band {
        ends,
        stepped,
        wide,
    }))
}

/// The corners of a box that holds `face`, its uses and the poles of their curves paid for.
fn corners(
    body: &Brep,
    face: FaceId,
    walk: &mut Walk<'_>,
) -> Result<Option<[Point3; 8]>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    for u in f.uses() {
        walk.step()?;
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = u.edge().shape()
        {
            walk.steps(n.points().len())?;
        }
        if let UseGeom::Pcurve {
            curve: Curve2::Nurbs(n),
            ..
        } = u.geom()
        {
            walk.steps(n.points().len())?;
        }
    }
    Ok(f.bounding_box().map(|b| b.corners()))
}

/// How far from the edge the blend of `p` ends on either face, where both are proved planes.
fn setback(
    body: &Brep,
    p: &Pick<'_>,
    tol: f64,
    outward: &mut Outward,
    walk: &mut Walk<'_>,
) -> Result<Option<f64>, InsertError> {
    let mut normals = Vec::new();
    for f in faces(body, p.edge, walk)? {
        let Some(n) = normal_of(body, f, tol, outward, walk)? else {
            return Ok(None);
        };
        normals.push(n);
    }
    let [m, n] = normals[..] else {
        return Ok(None);
    };
    // the sine and cosine of the turn from one face to the other, pi less the wedge between them
    let (sin, cos) = (m.cross(n).length(), m.dot(n));
    let size = p.ask.size.scale().mm();
    let wide = match (&p.ask.size, p.ask.section) {
        (Size::Chamfer(Chamfer::Equal(_) | Chamfer::Distances { .. }), Section::Chord) => size,
        // the feet of the ball that touches both faces
        (Size::Radius(_), Section::Chord | Section::Circle | Section::Conic(_)) => {
            size * sin / (1.0 + cos)
        }
        (Size::ChordWidth(_), Section::Chord | Section::Circle | Section::Conic(_)) => {
            size / (2.0 * (0.5 * (1.0 + cos)).max(0.0).sqrt())
        }
        _ => return Ok(None),
    };
    Ok(wide.is_finite().then_some(wide))
}

/// The outward normal of `face` where it is proved a plane, read once.
fn normal_of(
    body: &Brep,
    face: FaceId,
    tol: f64,
    outward: &mut Outward,
    walk: &mut Walk<'_>,
) -> Result<Option<Vec3>, InsertError> {
    walk.step()?;
    if let Some(&known) = outward.get(&face) {
        return Ok(known);
    }
    let (budget, stop) = walk.parts();
    let plane = match Accuracy::new(Length::from_mm(tol)) {
        Some(acc) => crate::flat::proved_plane(body, face, acc, budget, stop)?,
        None => None,
    };
    let normal = plane.and_then(|p| crate::runout::outward_of(body, face, &p));
    outward.insert(face, normal);
    Ok(normal)
}

/// What the reports of `passes`, two blends of `asked` with the operand each is of `cut`, their
/// intersection (`None`, the first), and `cut`'s own still say of the result, each entity standing for
/// what it became. A warning that names an entity of the body asked which its pass used up, a pick,
/// stands as it is; what is said of an entity that is gone goes with it. Of an entity whose accuracy
/// grew there is one raise, from the least it had before any step to what the result records; where that
/// is no more than it had there is none, nor its warning. Sampled warnings are left out: they are read off
/// the result's own records ([`crate::insert::reported`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn still_said<C>(
    asked: &Brep,
    passes: [(&Done<NoItems>, Option<Operand>); 2],
    cut: &Done<C>,
    walk: &mut Walk<'_>,
) -> Result<Report<NoItems>, InsertError> {
    let mut out = Report::empty(0);
    // the least accuracy each entity raised had
    let mut before: BTreeMap<Entity, Accuracy> = BTreeMap::new();
    let mut raise = |entity: Entity, was: Accuracy| {
        let least = before.entry(entity).or_insert(was);
        if was < *least {
            *least = was;
        }
    };
    for (pass, from) in passes {
        let report = &pass.report;
        walk.steps(report.warnings.len() + report.raised.len() + report.closed.len())?;
        out.closed.extend(report.closed.iter().cloned());
        let raised: BTreeSet<Entity> = report.raised.iter().map(|r| r.entity).collect();
        // (the warning beside a raise is made again with it)
        let said: Vec<Warning> = (report.warnings.iter().copied())
            .filter(|w| {
                let paired = w.kind == WarningKind::AccuracyRaised && raised.contains(&w.entity);
                !paired && !matches!(w.kind, WarningKind::Sampled { .. })
            })
            .collect();
        if said.is_empty() && report.raised.is_empty() {
            continue;
        }
        let became = Became::of(cut, from, walk)?;
        for w in said {
            if holds(asked, w.entity) && !holds(&pass.body, w.entity) {
                walk.step()?;
                out.warnings.push(w);
                continue;
            }
            for entity in became.what(w.entity, &cut.body) {
                walk.step()?;
                out.warnings.push(Warning { entity, ..w });
            }
        }
        for r in &report.raised {
            for entity in became.what(r.entity, &cut.body) {
                walk.step()?;
                raise(entity, r.before);
            }
        }
    }
    let own = &cut.report;
    walk.steps(own.warnings.len() + own.raised.len() + own.closed.len())?;
    out.closed.extend(own.closed.iter().cloned());
    let raised: BTreeSet<Entity> = cut.report.raised.iter().map(|r| r.entity).collect();
    for r in &cut.report.raised {
        raise(r.entity, r.before);
    }
    out.warnings
        .extend(cut.report.warnings.iter().copied().filter(|w| {
            let paired = w.kind == WarningKind::AccuracyRaised && raised.contains(&w.entity);
            !paired && !matches!(w.kind, WarningKind::Sampled { .. })
        }));
    for (entity, before) in before {
        let Some(after) = accuracy(&cut.body, entity, walk)?.filter(|a| *a > before) else {
            continue;
        };
        out.raised.push(Raise {
            entity,
            before,
            after,
        });
        out.warnings.push(Warning {
            entity,
            kind: WarningKind::AccuracyRaised,
        });
    }
    walk.steps(out.warnings.len())?;
    out.warnings.sort();
    out.warnings.dedup();
    Ok(out)
}

/// The accuracy `body` records of `x`, none being zero, a face's uses paid for; `None` for an entity it
/// does not have, or one that has no accuracy.
fn accuracy(body: &Brep, x: Entity, walk: &mut Walk<'_>) -> Result<Option<Accuracy>, InsertError> {
    walk.step()?;
    let or_none = |r: Option<Accuracy>| r.unwrap_or(Accuracy::ZERO);
    Ok(match x {
        Entity::Edge(e) => body.edge(e).map(|e| or_none(e.accuracy().map(|r| r.acc))),
        Entity::Vertex(v) => body.vertex(v).map(|v| or_none(v.accuracy().map(|r| r.acc))),
        Entity::Face(f) => match body.face(f) {
            Some(f) => {
                walk.steps(f.uses().count())?;
                Some(or_none(f.accuracy()))
            }
            None => None,
        },
        Entity::Region(_) | Entity::Shell(_) => None,
    })
}

/// What the entities of one operand of a Boolean became: [`scx_brep::op::carried`]'s answer for many,
/// the records read once.
struct Became {
    /// The first operand, whose ids the result carries on.
    first: bool,
    /// Its entities that are gone.
    gone: BTreeSet<Entity>,
    to: BTreeMap<Entity, BTreeSet<Entity>>,
}

impl Became {
    /// Of operand `from` of `cut`, `None` the first.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, before the entry it falls on is read.
    fn of<C>(
        cut: &Done<C>,
        from: Option<Operand>,
        walk: &mut Walk<'_>,
    ) -> Result<Self, InsertError> {
        let mut out = Self {
            first: from.is_none(),
            gone: BTreeSet::new(),
            to: BTreeMap::new(),
        };
        out.read(&cut.changes.faces, from, walk)?;
        out.read(&cut.changes.edges, from, walk)?;
        out.read(&cut.changes.vertices, from, walk)?;
        Ok(out)
    }

    fn read<I: Tracked>(
        &mut self,
        k: &EntityChanges<I>,
        from: Option<Operand>,
        walk: &mut Walk<'_>,
    ) -> Result<(), InsertError> {
        // the operand's own entity an origin names
        let own = |o: Origin| match (o, from) {
            (Origin::Operand(op, x), Some(from)) if op == from => Some(x),
            (Origin::Face(f), None) => Some(Entity::Face(f)),
            (Origin::Edge(e), None) => Some(Entity::Edge(e)),
            (Origin::Vertex(v), None) => Some(Entity::Vertex(v)),
            _ => None,
        };
        // (one that went to an entity of another kind is not that entity: a face an edge gave rise to)
        let alike =
            |x: Entity, y: Entity| core::mem::discriminant(&x) == core::mem::discriminant(&y);
        let mut goes = |x: Option<Entity>, y: I| {
            if let Some(x) = x.filter(|&x| alike(x, y.into())) {
                self.to.entry(x).or_default().insert(y.into());
            }
        };
        for (y, origins) in &k.created {
            for &o in origins {
                walk.step()?;
                goes(own(o), *y);
            }
        }
        for m in &k.merged {
            walk.step()?;
            for &o in &m.taken {
                walk.step()?;
                goes(own(o), m.survivor);
            }
            for &x in &m.absorbed {
                walk.step()?;
                if from.is_none() {
                    goes(Some(x.into()), m.survivor);
                    self.gone.insert(x.into());
                }
            }
        }
        for s in &k.split {
            for &y in &s.pieces {
                walk.step()?;
                if from.is_none() {
                    goes(Some(s.from.into()), y);
                }
            }
        }
        for &x in &k.removed {
            walk.step()?;
            if from.is_none() {
                self.gone.insert(x.into());
            }
        }
        for c in &k.coincident {
            walk.step()?;
            if Some(c.operand) == from {
                goes(Some(c.entity.into()), c.onto);
            }
        }
        Ok(())
    }

    /// What `x` became in `out`, the result: nothing for one that is gone; the outside region for a
    /// region or shell the result does not have under that id.
    fn what(&self, x: Entity, out: &Brep) -> BTreeSet<Entity> {
        let mut on = self.to.get(&x).cloned().unwrap_or_default();
        match x {
            Entity::Region(_) | Entity::Shell(_) => {
                let kept = self.first && holds(out, x);
                on.insert(if kept {
                    x
                } else {
                    Entity::Region(RegionId::OUTSIDE)
                });
            }
            _ if self.first && !self.gone.contains(&x) => {
                on.insert(x);
            }
            _ => {}
        }
        on.retain(|&y| holds(out, y));
        on
    }
}

/// Whether `body` has the entity `x`.
fn holds(body: &Brep, x: Entity) -> bool {
    match x {
        Entity::Face(f) => body.face(f).is_some(),
        Entity::Edge(e) => body.edge(e).is_some(),
        Entity::Vertex(v) => body.vertex(v).is_some(),
        Entity::Region(r) => body.region(r).is_some(),
        Entity::Shell(s) => body.shell(s).is_some(),
    }
}

#[cfg(test)]
mod tests;
