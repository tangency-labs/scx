// Written for solidcorex. Apache-2.0.
//! A face's poles that a closed chain's band takes with it (issue 1087): the rail of a chain that
//! runs all the way round its support passes a pole of it, so the pole lies between the edge and
//! the rail, in the strip the blend takes off. What is left of the support then has another shape
//! in its parameters than it had, which no re-ending of its seam makes.
//!
//! [`crate::short_seam`] reads the same for a round on a ball, before the trace and in closed form.
//! Here it is read off the traced rails, so for any size, section and surface, a net as the net it is.
//!
//! **Decided from the way the rail runs round the parameters.** On a surface that closes one way
//! (a ball's `u`) the parameters are a band, once round in `u`, its poles the band's two borders.
//! The rail, its links end to end, each moved by whole periods to start where the one before ends,
//! is one closed curve on it without crossings, and what is kept lies on its left (the way its edge's
//! uses run in the face's loop). Where it comes back to its own start in `u` it does not run round the
//! band, and it bounds a disc there. With the disc on its left, no pole is kept: they were all in the
//! strip, whether the edge itself ran round one of them, or they stood in the face with the edge a
//! hole beside them. The face is then that disc, the rail its whole border: it needs no seam and has no
//! pole. (A border that crosses the seam's meridian goes on over it in the next period, as a face a
//! Boolean leaves there does.)
//!
//! **Which side the disc is on is proved**, not read at points: the rails, moved by whole periods to
//! run on end to end, are given as the one loop of a face on the support's surface, and
//! [`scx_brep::PaidRegion`] says whether that loop bounds what lies on its left. It encloses the area the
//! curves bound, halving them until its sign shows. Where it does not show, nothing is taken out and
//! the blend is refused as before.
//!
//! **The premise**: the rail does not cross itself. The sign tells the side only of a simple curve, and
//! nothing here shows that the rail is one: neither the area nor [`scx_brep::PaidRegion`] tells a curve
//! that crosses itself from one that does not. It is the trace's to keep. Full checks for this,
//! a border that crosses itself.
//!
//! **Only where nothing else is on the face**: the chain's edges, the face's own seams and its
//! poles. With another edge on it (a hole) the face is left as it is, and the blend refused as before.
//! So is a rail that runs round the band past one of two poles: what is kept has the other pole still,
//! and a seam to it that starts on the rail.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Brep, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::frame::Sense;
use scx_num::vector2d::Vec2;
use scx_surface::Surface;

use crate::geom::BlendFace;
use crate::insert::InsertError;
use crate::plan::Plan;
use crate::room::Meter;

/// What goes with the strip a closed chain's band takes off a face with all of its poles.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PolesGone {
    /// The face.
    pub(crate) face: FaceId,
    /// Its own seams, and its poles' collapsed edges, sorted.
    pub(crate) edges: Vec<EdgeId>,
    /// The vertices only those edges have.
    pub(crate) vertices: Vec<VertexId>,
}

/// The entities of a walk paid for at once, before they are read.
const BLOCK: usize = 1024;

/// The faces whose poles all lie in the band of one of the chains `all` (module docs). Every entity
/// walked over is paid for by `walk`, whatever comes of it.
///
/// # Errors
///
/// [`InsertError`] for a spent allowance or a stop.
// perf: the rails of each chain, and once the uses of each support that is no plane and no cylinder;
// where one has a pole, the plan's corners once and the chain's links, and the area its rails bound,
// enclosed until its sign shows
pub(crate) fn gone(
    body: &Brep,
    plan: &Plan,
    all: &[Vec<BlendFace>],
    walk: &mut Meter<'_>,
) -> Result<Vec<PolesGone>, InsertError> {
    // whether each support read so far has a pole
    let mut poled: BTreeMap<FaceId, bool> = BTreeMap::new();
    // the faces settled: those the plan reads, then those in `out`
    let mut settled: Option<BTreeSet<FaceId>> = None;
    let mut out: Vec<PolesGone> = Vec::new();
    for got in all {
        let mut faces = BTreeSet::new();
        for block in got.chunks(BLOCK) {
            walk.walk(2 * block.len())?;
            for rail in block.iter().flat_map(BlendFace::rails) {
                if rail.is_pole() {
                    continue;
                }
                let face = rail.face();
                let has = if let Some(&has) = poled.get(&face) {
                    has
                } else {
                    let has = has_pole(body, face, walk)?;
                    poled.insert(face, has);
                    has
                };
                if has {
                    faces.insert(face);
                }
            }
        }
        if faces.is_empty() {
            continue;
        }
        let settled = match &mut settled {
            Some(settled) => settled,
            none => none.insert(read_by_plan(plan, walk)?),
        };
        let links = links(got, walk)?;
        for face in faces {
            if settled.contains(&face) {
                continue;
            }
            if let Some(g) = gone_on(body, &links, face, walk)? {
                settled.insert(face);
                out.push(g);
            }
        }
    }
    Ok(out)
}

/// The faces with a seam the plan took out already ([`crate::short_seam`], [`crate::ball_seam`]).
fn read_by_plan(plan: &Plan, walk: &mut Meter<'_>) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut read = BTreeSet::new();
    for c in plan.corners() {
        walk.walk(1 + c.short_seams().len() + c.own_seams().len())?;
        read.extend(c.short_seams().iter().map(|s| s.face));
        read.extend(c.own_seams().iter().map(|s| s.face));
    }
    Ok(read)
}

/// The links of a chain by their edge, the first of an edge's.
fn links<'a>(
    got: &'a [BlendFace],
    walk: &mut Meter<'_>,
) -> Result<BTreeMap<EdgeId, &'a BlendFace>, InsertError> {
    let mut links = BTreeMap::new();
    for block in got.chunks(BLOCK) {
        walk.walk(block.len())?;
        for link in block {
            if let Some(e) = link.edges().single() {
                links.entry(e).or_insert(link);
            }
        }
    }
    Ok(links)
}

fn at_pole(body: &Brep, u: &EdgeUse) -> bool {
    body.edge(u.edge)
        .is_some_and(|e| matches!(e.shape(), EdgeShape::Collapsed))
}

/// Whether `face` has a pole on it. None on a plane or a cylinder.
fn has_pole(body: &Brep, face: FaceId, walk: &mut Meter<'_>) -> Result<bool, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(false);
    };
    if matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
        return Ok(false);
    }
    for l in &f.record().loops {
        for block in l.uses.chunks(BLOCK) {
            walk.walk(block.len())?;
            if block.iter().any(|u| at_pole(body, u)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// [`gone`] of the chain of `links` on `face`, one that [`has_pole`].
fn gone_on(
    body: &Brep,
    links: &BTreeMap<EdgeId, &BlendFace>,
    face: FaceId,
    walk: &mut Meter<'_>,
) -> Result<Option<PolesGone>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let (mut own, mut rims) = (Vec::new(), Vec::new());
    for u in f.record().loops.iter().flat_map(|l| &l.uses) {
        let Some(e) = body.edge(u.edge) else {
            return Ok(None);
        };
        walk.walk(1 + e.fins().len())?;
        if at_pole(body, u) || e.fins().all(|x| x.face == face) {
            own.push(u.edge);
        } else {
            // an edge of no link of the chain: something else is on the face
            let Some(&link) = links.get(&u.edge) else {
                return Ok(None);
            };
            rims.push((u, link));
        }
    }
    let Some(rail) = one_loop(body, face, &rims, walk)? else {
        return Ok(None);
    };
    let alone = FaceRecord::new(f.surface().clone(), f.record().sides, vec![rail]);
    if walk.region(alone)?.is_bounded() != Some(true) {
        return Ok(None);
    }
    walk.walk(2 * own.len())?;
    own.sort_unstable();
    own.dedup();
    let ends = own.iter().filter_map(|&e| body.edge(e));
    let ends: BTreeSet<VertexId> = ends.flat_map(scx_brep::Edge::ends).collect();
    let mut vertices = Vec::with_capacity(ends.len());
    for v in ends {
        if only_on(body, v, &own, walk)? {
            vertices.push(v);
        }
    }
    Ok(Some(PolesGone {
        face,
        edges: own,
        vertices,
    }))
}

/// Whether every edge at `v` is one of `own`, which is sorted.
fn only_on(
    body: &Brep,
    v: VertexId,
    own: &[EdgeId],
    walk: &mut Meter<'_>,
) -> Result<bool, InsertError> {
    let Some(v) = body.vertex(v) else {
        return Ok(false);
    };
    for e in v.edges() {
        walk.walk(1)?;
        if own.binary_search(&e.id()).is_err() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The rails of `rims` on `face` as one loop of it, each moved by whole periods to start where the one
/// before ends. `None` where the edges are no closed run, where two ends are a quarter of a period or
/// more apart (which way they join is not told, as beside a pole), and where the loop comes back a
/// period on: it runs round, and bounds no disc.
///
/// # Errors
///
/// `walk`'s.
fn one_loop(
    body: &Brep,
    face: FaceId,
    rims: &[(&EdgeUse, &BlendFace)],
    walk: &mut Meter<'_>,
) -> Result<Option<LoopRecord>, InsertError> {
    // each rim's ends and rail, and the points of the rail's curve, which moving it copies
    for (_, link) in rims {
        let on = link.rails().iter().filter(|r| r.face() == face);
        walk.walk(2 + on.map(|r| stored(r.on_support())).sum::<usize>())?;
    }
    Ok(joined_loop(body, face, rims))
}

/// [`one_loop`], paid for.
fn joined_loop(body: &Brep, face: FaceId, rims: &[(&EdgeUse, &BlendFace)]) -> Option<LoopRecord> {
    let domain = body.face(face)?.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    // one closed run: each edge starts at the vertex the one before ends at
    let ends = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = body.edge(u.edge)?.ends();
        Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let spans: Vec<[VertexId; 2]> = rims.iter().map(|(u, _)| ends(u)).collect::<Option<_>>()?;
    let next = spans.iter().cycle().skip(1);
    if !spans.iter().zip(next).all(|(a, b)| a[1] == b[0]) {
        return None;
    }
    let turns = |d: Vec2| {
        let [u, v] = periods;
        [(d.x, u), (d.y, v)].map(|(d, p)| p.map_or(0.0, |p| d / p))
    };
    let joined = |d: Vec2| turns(d).into_iter().all(|t| t.abs() < 0.25);
    let mut uses = Vec::with_capacity(rims.len());
    let mut run = None;
    for (u, link) in rims {
        let mut rails = link.rails().iter().filter(|r| r.face() == face);
        let (Some(rail), None) = (rails.next(), rails.next()) else {
            return None;
        };
        if rail.is_pole() {
            return None;
        }
        let over = rail.over();
        let back = (u.sense == Sense::Reversed) != link.against;
        let (from, to, sense) = if back {
            (over.max(), over.min(), Sense::Reversed)
        } else {
            (over.min(), over.max(), Sense::Forward)
        };
        let drawn = rail.on_support().point(from);
        let by = run.map_or([0.0; 2], |(_, last)| turns(last - drawn).map(f64::round));
        let curve = scx_brep::pcurve::shifted(rail.on_support(), by, periods)?;
        let (start, end) = (curve.point(from), curve.point(to));
        if run.is_some_and(|(_, last)| !joined(start - last)) {
            return None;
        }
        run = Some((run.map_or(start, |(first, _)| first), end));
        let geom = UseGeom::Pcurve {
            curve,
            interval: over,
        };
        uses.push(EdgeUse::new(u.edge, sense, geom));
    }
    let (first, last) = run?;
    joined(first - last).then(|| LoopRecord::new(uses))
}

/// The points a curve stores.
fn stored(c: &Curve2) -> usize {
    match c {
        Curve2::Nurbs(n) => n.points().len(),
        Curve2::OnChart(on) => match on.curve() {
            Curve::Nurbs(n) => n.points().len(),
            _ => 0,
        },
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::{BlendAsk, Chamfer, Size};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{block, cylinder, sphere};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;

    /// The ball of radius 10 with its poles along `z` and its seam towards `x`, less what is under
    /// `z = 10 cos(rim)`, as a net where `net`; its rim chamfered by 1: the traced faces of the one
    /// chain, and the ball's face.
    fn chamfered(z: Vec3, x: Vec3, net: bool, rim: f64) -> (Brep, Vec<BlendFace>, FaceId) {
        let (body, ask, face) = capped(z, x, net, rim);
        let (_, mut all) = traced(&body, ask);
        assert_eq!(all.len(), 1);
        let got = all.remove(0);
        (body, got, face)
    }

    /// The body of [`chamfered`], what is asked of it, and the ball's face.
    fn capped(z: Vec3, x: Vec3, net: bool, rim: f64) -> (Brep, BlendAsk, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let ball = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let ball = sphere(&ball, mm(10.0), &mut cx).unwrap().body;
        let h = 10.0 * scx_num::fmath::cos(rim);
        let under = Frame::new(Point3::new(-15.0, -15.0, h - 30.0), Vec3::Z, Vec3::X).unwrap();
        let under = block(&under, [mm(30.0); 3], &mut cx).unwrap().body;
        let mut body = boolean(&ball, &under, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
        let face = body.faces().find(round).unwrap().id();
        let rim = |e: &scx_brep::Edge<'_>| {
            let on = e.fins().filter(|f| f.face == face).count();
            on == 1 && e.fins().count() == 2
        };
        let edges = body.edges().filter(rim).map(scx_brep::Edge::id).collect();
        if net {
            body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        }
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        };
        (body, ask, face)
    }

    /// The plan of `ask` on `body` and the traced faces of its chains.
    fn traced(body: &Brep, ask: BlendAsk) -> (Plan, Vec<Vec<BlendFace>>) {
        let doc = Document::default();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let tol = doc.resolution().approx();
        let plan = crate::plan::plan(body, &[ask], tol, &mut budget, &stop).unwrap();
        let fit = crate::BlendOptions::default().fit;
        let nets = crate::geom::NetPlan::PROVED;
        let chain =
            |i| crate::geom::chain_faces(body, &plan, i, tol, fit, nets, &mut budget, &stop);
        let all = (0..plan.chains().len()).map(chain);
        let all = all.map(|got| got.unwrap().0).collect();
        (plan, all)
    }

    /// What is left is a cap whose rim is `rim` round the ball from its top, and the chamfer's foot 0.1
    /// nearer: at `rim = 1.05`, 0.95. A pole 1 off the top is in the strip between the two and goes, with
    /// its seam, whichever way the seam runs; one 0.9 off stays, and one 1.1 off was cut off before.
    /// With the rim past the middle, at 1.65, two poles 1.58 and `pi - 1.58 = 1.562` off are both in the
    /// strip and go; two 1.5 and 1.642 off do not both. On the ball and on its net.
    #[test]
    fn only_a_pole_in_the_strip_goes() {
        for net in [false, true] {
            for (rim, lean, goes) in [
                (1.05, 1.0, true),
                (1.05, 0.9, false),
                (1.05, 1.1, false),
                (1.65, 1.58, true),
                (1.65, 1.5, false),
            ] {
                for turn in [0.0, 0.7, 2.0, 4.1] {
                    let (sn, c) = scx_num::fmath::sin_cos(lean);
                    let z = Vec3::new(sn, 0.0, c);
                    let (st, ct) = scx_num::fmath::sin_cos(turn);
                    let x = Vec3::new(c, 0.0, -sn) * ct + Vec3::Y * st;
                    let at = format!("net {net}, rim {rim}, lean {lean}, turn {turn}");
                    let (body, got, face) = chamfered(z, x, net, rim);
                    let gone = read(&body, &got, face, u64::MAX, u64::MAX).0.unwrap();
                    assert_eq!(gone.is_some(), goes, "{at}");
                    let Some(gone) = gone else {
                        continue;
                    };
                    // the two poles' collapsed edges and the seam, in one piece or in two
                    let own = body.face(face).unwrap().uses().filter(|u| {
                        let e = u.edge();
                        e.fins().all(|f| f.face == face)
                    });
                    let mut own: Vec<EdgeId> = own.map(|u| u.edge().id()).collect();
                    own.sort_unstable();
                    own.dedup();
                    assert_eq!(gone.edges, own, "{at}");
                }
            }
        }
    }

    type Read<T> = (Result<T, InsertError>, u64);

    /// `f` with an allowance of `limit` units and a stop set once `halt` are spent; and those spent.
    fn metered<T>(
        limit: u64,
        halt: u64,
        f: impl FnOnce(&mut Meter<'_>) -> Result<T, InsertError>,
    ) -> Read<T> {
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let mut walk = Meter::new(&mut budget, &stop);
        walk.halt = halt;
        let got = f(&mut walk);
        (got, budget.used())
    }

    fn read(
        body: &Brep,
        got: &[BlendFace],
        face: FaceId,
        limit: u64,
        halt: u64,
    ) -> Read<Option<PolesGone>> {
        metered(limit, halt, |walk| {
            if !has_pole(body, face, walk)? {
                return Ok(None);
            }
            let links = links(got, walk)?;
            gone_on(body, &links, face, walk)
        })
    }

    /// The reading ends at the allowance and at a stop, wherever on the way they come.
    #[test]
    fn the_reading_is_paid_for() {
        let (sn, c) = scx_num::fmath::sin_cos(1.0);
        let z = Vec3::new(sn, 0.0, c);
        let (body, got, face) = chamfered(z, Vec3::Y, true, 1.05);
        let (whole, work) = read(&body, &got, face, u64::MAX, u64::MAX);
        assert!(whole.unwrap().is_some());
        assert!(read(&body, &got, face, work, u64::MAX).0.is_ok());
        for part in 0..work {
            let short = read(&body, &got, face, part, u64::MAX).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{part}");
            let stopped = read(&body, &got, face, u64::MAX, part).0;
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{part}");
        }
    }

    /// The plan without the poles is made of the plan's own traces, not of a copy: one corner is copied,
    /// too little for a unit, however many spans the rail has.
    #[test]
    fn the_plan_without_the_poles_copies_no_trace() {
        let (sn, c) = scx_num::fmath::sin_cos(1.0);
        let (body, ask, face) = capped(Vec3::new(sn, 0.0, c), Vec3::Y, true, 1.05);
        let (plan, all) = traced(&body, ask);
        let runs = plan.chains().iter().filter_map(|c| c.trace());
        let runs = runs.flat_map(crate::trace::Trace::runs);
        let spans: usize = runs.map(|r| r.spans().len()).sum();
        assert!(spans > 100, "{spans}");
        let gone = metered(u64::MAX, u64::MAX, |walk| gone(&body, &plan, &all, walk)).0;
        let gone = gone.unwrap();
        assert_eq!(gone.len(), 1);
        assert_eq!(gone.first().unwrap().face, face);
        let (without, work) = metered(0, u64::MAX, |walk| plan.with_poles_gone(gone, walk));
        let without = without.unwrap();
        assert_eq!(work, 0);
        assert!(without.shares(&plan));
        assert_eq!(without.poles_gone().len(), 1);
        let seams = |plan: &Plan| {
            plan.corners()
                .iter()
                .map(|c| c.others().len())
                .sum::<usize>()
        };
        assert!(seams(&without) < seams(&plan) || seams(&plan) == 0);
    }

    /// A plate of nets with 40 bores, their upper rims chamfered: no support has a pole. The walk over
    /// them is paid for whole, though each bore has too few uses to make a unit: two rails a link, and
    /// the uses of each support once, at 16 a unit.
    #[test]
    fn many_supports_without_a_pole_are_paid_for() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let plate = [mm(80.0), mm(50.0), mm(5.0)];
        let mut body = block(&Frame::WORLD, plate, &mut cx).unwrap().body;
        for i in 0..40 {
            let at = Point3::new(
                5.0 + 10.0 * f64::from(i % 8),
                5.0 + 10.0 * f64::from(i / 8),
                -1.0,
            );
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let bore = cylinder(&at, mm(2.0), mm(7.0), &mut cx).unwrap().body;
            let cut = boolean(&body, &bore, BooleanOp::Subtract, &mut cx).unwrap();
            body = cut.body;
        }
        let top = body.faces().find(|f| {
            let up = |v: scx_brep::Vertex<'_>| v.point().z == 5.0;
            f.uses().all(|u| {
                u.edge()
                    .ends()
                    .into_iter()
                    .all(|v| body.vertex(v).is_some_and(up))
            })
        });
        let top = top.unwrap().id();
        let rim = |e: &scx_brep::Edge<'_>| {
            let round = |f: FaceId| matches!(body.face(f).unwrap().surface(), Surface::Cylinder(_));
            e.fins().any(|f| f.face == top) && e.fins().any(|f| round(f.face))
        };
        let edges: Vec<EdgeId> = body.edges().filter(rim).map(scx_brep::Edge::id).collect();
        let body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        };
        let (plan, all) = traced(&body, ask);
        assert_eq!(all.len(), 40);
        let rails: usize = all.iter().map(|got| 2 * got.len()).sum();
        let supports = all.iter().flatten().flat_map(BlendFace::rails);
        let supports: BTreeSet<FaceId> = supports.map(crate::geom::FaceRail::face).collect();
        let uses = |f: &FaceId| body.face(*f).unwrap().uses().count();
        let uses: usize = supports.iter().map(uses).sum();
        assert_eq!(supports.len(), 41);
        let run = |limit, halt| metered(limit, halt, |walk| gone(&body, &plan, &all, walk));
        let (out, work) = run(u64::MAX, u64::MAX);
        assert_eq!(out.unwrap(), Vec::new());
        assert_eq!(work, ((rails + uses) / 16) as u64);
        assert!(work > 10, "{work}");
        assert!(run(work, u64::MAX).0.is_ok());
        for part in 0..work {
            let short = run(part, u64::MAX).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{part}");
            let stopped = run(u64::MAX, part).0;
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{part}");
        }
        // and the plan's own walk, where poles go: at least each corner and its edge
        let run = |limit, halt| metered(limit, halt, |walk| plan.with_poles_gone(Vec::new(), walk));
        let (_, work) = run(u64::MAX, u64::MAX);
        assert!(work >= 2 * 40 / 16, "{work}");
        assert!(run(work, u64::MAX).0.is_ok());
        let short = run(work - 1, u64::MAX).0;
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        let stopped = run(u64::MAX, work - 1).0;
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }
}
