// Written for solidcorex. Apache-2.0.
//! Option F on a torus and on a rod (rows `PF6268`, `PF6270`, `PF7999`; ruling
//! D95, reviews 1220zzME, 1221zzNS): the closing groove's two rims chamfered where the host
//! is not a sphere, so no cone section turned about a wall's normal is its rim's chamfer.
//!
//! The law is the sphere's ([`super`]): each rim's chamfer is its D59 section run on along the
//! whole rim its wall cuts in the host, and the two bevels trim each other where they meet.
//! Here the whole-rim chamfer is the blend's own: with `H_w` the half-space wall `w` faces (the
//! groove's air and the other wall's side), `T_w = P \ H_w` is the host cut by wall `w` alone,
//! whose rim on the wall is one closed loop, and `C_w` the equal chamfer of that loop (held at
//! every station, row `PF6269`). The groove is `H_a ∩ H_b`, so the part is `T_a ∪ T_b`, and
//! chamfered it is
//!
//! `F = C_a ∪ C_b`:
//!
//! material goes only where neither wall's chamfered part holds it, and the two bevels trim
//! each other on their own intersection, computed once (row `PF7095`).
//!
//! Where the walls' bisector takes the host onto itself ([`mirrors`]) each bevel is the other's
//! image and they meet on it: there the same body is had by trimming each on that plane
//! ([`Slit::halved`]). On a torus's slit turned off its symmetry they meet beside it, a trim on
//! the plane would leave a step (t2 zzQK), and the parts are united ([`Slit::united`]). The slit's
//! shape says which, before anything is cut; neither is tried after the other. The plane is
//! kept where it holds because the union asks the torus against the bevel all along, which the
//! intersector refuses on some untilted slits that the plane trims (6 of 36 measured, row
//! `PF7435`).
//!
//! `H_w` is cut as a slab ([`Wall::cut`]), not whole: a half-space also cuts the torus's far
//! side, and where both walls' do the union would not bring that back. The slab is as wide as
//! the wall's whole rim ([`Wall::read`]) and by the groove deep enough to hold all the other
//! wall's chamfer takes off, so that what one part gives back is never what the other took
//! ([`Wall::slab`]). The part leaves it only through the wall and its back, never its sides,
//! which is asked of the cut.
//!
//! A rod often has more on it than the slit: its ends, a hole, a step. A wall's whole rim would run
//! through them, though the bevels stay clear, so the bevels are made on the plain rod
//! ([`plain_rod`]) and what they take is then taken off the part ([`Slit::less`], row `PF7999`).
//! Where that would cut in under something standing on the rod, it is refused by name.
//!
//! A rod's slit the bisector does not mirror, turned or of two leans, stays with the blend while its
//! bevels stop at each other ([`mitre_stops_them`]): its mitre is right there, and the union
//! refuses single sizes.
//!
//! A part of several solids is cut in the picked one alone: the construction runs on that solid by
//! itself ([`isolated`]), and what it takes there is taken off the part.
//!
//! What changed is one edit of the part: each wall's cut and chamfer in turn, the two joined
//! through the union ([`scx_brep::Changes::reunite`]).
//!
//! Only the loop through the groove's rim is chamfered, so where a wall's plane also cuts the
//! host elsewhere (a torus's far side) that cut is no part of the removal. Past `s*` each
//! chamfer runs on round the host and closes on itself (row `PF6109`), as the sphere's does;
//! below it the two meet. Which happened is read from the part as cut: a
//! bevel's rail on the host that closes on itself is warned there
//! ([`scx_brep::op::WarningKind::ChamferRanRound`], [`closure`]), as the sphere's is.
//!
//! Where it applies: the groove's topology ([`super::groove`]), its host face an analytic
//! torus or cylinder, or a net that closes both ways ([`rings`]), runs straight ([`Straight`]) or has
//! two poles ([`poled`]), its walls flat and meeting in a concave root. Every other face of the part
//! is the blend's business inside `C_w`.
//!
//! A rim whose chamfer keeps one offset where its faces' angle changes along it is refused
//! ([`GrooveTipError::NotHeld`]), never built short (row `PF1992`).
//!
//! The union asks no pair of its result, and on many turned slits the full check leaves the torus
//! against a bevel undecided, most of all where the bevels run round: a body made by it owes the
//! pair ([`scx_num::cert::Owed::EditPairs`], row `PF7435`).
//!
//! Faces on nets (row `PF6337`) are not read as the plane or torus they may be images of, so geometry
//! promotion has no part in it. What the plan needs of them is decided from their control points
//! before anything is cut, and where it is not shown the chamfer is the blend's, as before:
//! - a wall is flat, no point of it off its tangent plane at its middle by more than the zone
//!   ([`wall_plane`]). The bisector and which side is which come from the two planes;
//! - the bisector mirrors the host's net, by a bound over the whole net
//!   ([`scx_nurbs_surface::NurbsSurface::image_gap`]), its parameters' start included: a ring whose
//!   start is off the bisector is united, as a turned slit is (row `PF7393`). The bound is of the
//!   reflection as its map is stored, not of the map's own rounding from the ideal bisector;
//! - a net that runs straight ([`Straight`]), as a rod's image does, is always united (row `PF6375`):
//!   the union builds every size tried, mirrored or not, where the trim on the bisector is refused
//!   on some under Prove and the blend's mitre on most turned ones. It is taken only where the
//!   root's line, seen along the rod, meets the section at the two tips alone ([`Straight::once`]:
//!   else a wall's plane cuts more of the rod than its side of the groove) and the picked solid is
//!   the grooved rod alone, its ends clear of both whole rims. Beside anything else the chamfer is
//!   the blend's;
//! - a net with two poles ([`poled`]), as a ball's image has, is always united too (issue 1087): its
//!   poles and its seam stand anywhere to the bisector. It is taken only where the bevels run round
//!   ([`run_round`]), which the blend's mitre at the tips does not make, and in a part of the ball
//!   and the two walls alone. A rail that passes too near a pole is refused ([`near_pole`]);
//! - the wall's cut is made by its own net carried on ([`wall_on_net`]): the working copy's wall and
//!   the tool's face are put on that one net, so what the tool cuts and the wall are one face, and
//!   the rim is a loop of the host's and the wall's edges alone. Trimmed on the bisector, the part
//!   keeps its own wall. United, it has the net carried on: the two bevels of a turned slit meet
//!   beside the root, so the wall runs on past its own net's side there, where that net has no
//!   surface. Over the part's own net the two are one surface.
//!
//! Cost: a block and an extruded slab a wall, two equal chamfers of a closed rim, five
//! Booleans by the union; two blocks a wall and the bisector, two chamfers, eight Booleans on the
//! bisector; on one allowance.

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, Warning, carried, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Operand, Origin, RegionId, UseGeom,
    VertexId,
};
use scx_curve::Curve2;
use scx_make::{MakeError, Span, block, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::closure::closed_exactly;
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{ContinueAs, Cylinder, ExtendedSides, Plane, Surface, extend_sides};

use super::{
    Groove, GrooveTipError, SAME_AXIS, booled, closes_at, faces_of, least, middle, refused,
};
use crate::carry_on::own;
use crate::chain::accuracy;
use crate::insert::{Blended, InsertError, MadeFace};
use crate::{BlendAsk, BlendOptions};

/// The equal chamfer of `asks` (one distance) on the groove `g` of `body` whose host is a
/// cylinder or a torus, as option F (module docs); `None`, nothing done, where it does not
/// apply.
///
/// # Errors
///
/// Once it applies: a wall's whole-rim chamfer's refusal as the blend gives it, and
/// [`InsertError::GrooveTip`] for a Boolean, a block, or a result not sound.
pub(super) fn option_f(
    body: &Brep,
    asks: &[BlendAsk],
    g: &Groove,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(host) = body.face(g.ball).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let tips = g.tips.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    let [Some(t0), Some(t1)] = tips else {
        return Ok(None);
    };
    let Some(planes) = wall_planes(body, g, zone) else {
        return Ok(None);
    };
    let [(w0, _), (w1, _)] = &g.walls;
    let [(_, a0), (_, a1)] = planes;
    // the bisector through the root, its normal towards wall 0's side
    let Some(n) = (a0 - a1)
        .normalized()
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let straight = Straight::read(&host, zone);
    let alone = isolated(body, g.ball, cx);
    let mut budget = cx.budget();
    let ends = match &host {
        Surface::Cylinder(c) => {
            // the plain rod's walls are planes
            let flat = |f: FaceId| {
                body.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
            };
            if !(flat(*w0) && flat(*w1)) {
                return Ok(None);
            }
            // (the root is a chord inside the cylinder, in the material: the host is a rod, no bore)
            let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
                return Ok(None);
            };
            let Some(far) = body.bounding_box().map(|b| b.max_distance_to_point(t0)) else {
                return Ok(None);
            };
            if !mirrors(&host, n, t0, far, zone) && mitre_stops_them(c, t0, [a0, a1], s, zone) {
                return Ok(None);
            }
            let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
            let Some(long) = rod_ends((o, z, c.radius().mm()), t0, [a0, a1], s) else {
                return Ok(None);
            };
            Some((c, long))
        }
        Surface::Nurbs(_) if straight.is_some() => {
            let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
                return Ok(None);
            };
            let picked = match &alone {
                Ok(alone) => alone.as_ref().unwrap_or(body),
                Err(_) => return Ok(None),
            };
            let clear = |rod: &Straight| {
                let long = rod_ends((rod.at, rod.z, rod.r), t0, [a0, a1], s)?;
                (rod.once([t0, t1], zone) && rod.alone(picked, [g.ball, *w0, *w1], long))
                    .then_some(())
            };
            if straight.as_ref().and_then(clear).is_none() {
                return Ok(None);
            }
            None
        }
        Surface::Nurbs(_) if poled(&host) => {
            let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
                return Ok(None);
            };
            let mut pay = |units: usize| -> Result<(), InsertError> {
                cx.stop.check().map_err(|_| InsertError::Stopped)?;
                Ok(budget.charge(units as u64)?)
            };
            let round = run_round(&host, t0, [a0, a1], n, s, &mut pay);
            // no report of this step carries the reading then: the blend's own does
            match round {
                Ok(true) => None,
                Ok(false) => {
                    cx.scratch.note_charged(budget.uncounted());
                    return Ok(None);
                }
                Err(e) => {
                    cx.scratch.note_unreported(budget.uncounted());
                    return Err(e);
                }
            }
        }
        _ => None,
    };
    // from here the plan applies: where it does not build, that is the answer (but for a wall's
    // net that is not carried on, told before anything is cut)
    let tip = g.tips[0];
    let mark = cx.scratch.owed_mark();
    let plain = match ends {
        Some((c, long)) => {
            Some(plain_rod(c, long, a0 + a1, &mut budget, cx).map_err(|e| refused(e, tip, cx))?)
        }
        None => None,
    };
    let alone = alone.map_err(|e| refused(e, tip, cx))?;
    let (whole, whole_host) = match (&plain, &alone) {
        (Some((rod, wall)), _) => (rod, wall),
        (None, Some(alone)) => (alone, &host),
        (None, None) => (body, &host),
    };
    let Some(reach) = whole.bounding_box().map(|b| b.max_distance_to_point(t0)) else {
        return Ok(None);
    };
    let united = straight.is_some() || poled(&host);
    let mirrored = !united && mirrors(whole_host, n, t0, reach, zone);
    let slit = Slit {
        body,
        whole,
        alone: alone.as_ref(),
        rod: plain.is_some(),
        host: whole_host,
        tips: [t0, t1],
        axes: [a0, a1],
        n,
        reach,
        zone,
        walls: &g.walls,
    };
    // two trims of one law, chosen by the slit's shape: on the bisector where it mirrors the
    // host, by the union where it does not, and on a straight net or a ball's always
    let trim = if mirrored { Slit::halved } else { Slit::united };
    let Some(Trimmed {
        done,
        said,
        made_by,
    }) = trim(&slit, asks, opts, tip, &mut budget, cx)?
    else {
        return Ok(None);
    };
    if done.body.faces().len() == 0 {
        return Err(refused(GrooveTipError::LeavesNone, tip, cx));
    }
    if let Some(p) = scx_check::pinched(&done.body).first() {
        let at = done.body.vertex(p.vertex).map(scx_brep::Vertex::point);
        return Err(refused(
            GrooveTipError::Broken {
                at: at.unwrap_or(t0),
            },
            tip,
            cx,
        ));
    }
    if poled(&host)
        && let Some(at) = near_pole(&done.body, &mut budget, cx)?
    {
        return Err(refused(GrooveTipError::NearPole { at }, tip, cx));
    }
    // the made faces: the result's faces on a wall's whole-rim chamfer's made surfaces, each
    // named by the wall's first asked rim edge
    let mut made = Vec::new();
    let mut closures = Vec::new();
    for (side, rim, surfaces) in &made_by {
        let Some(edge) = *rim else {
            continue;
        };
        let ask = asks
            .iter()
            .position(|a| a.edges.contains(&edge))
            .unwrap_or(0);
        let before = made.len();
        for f in done.body.faces() {
            if let Some((_, blend)) = surfaces.iter().find(|(s, _)| s == f.surface()) {
                made.push(MadeFace {
                    wedge: None,
                    face: f.id(),
                    edge,
                    chain: 0,
                    ask,
                    blend: blend.clone(),
                });
            }
        }
        if made.len() == before {
            return Err(refused(GrooveTipError::NoConeFace, tip, cx));
        }
        let bevel: Vec<FaceId> = made.iter().skip(before).map(|m| m.face).collect();
        closures.extend(closure(&done.body, &bevel, &host, *side, t0));
    }
    // the union asks no pair of its result, and the full check leaves the host against a bevel
    // undecided on many turned slits (row PF7435): the body says that nothing has ruled a
    // crossing out
    if !mirrored {
        for m in &made {
            cx.scratch.owe(Owed::EditPairs, Some(Entity::Face(m.face)));
        }
    }
    let changes = own(done.changes, &made);
    let mut out = done.body;
    let mut warnings = settle(&mut out, cx.scratch, mark);
    warnings.extend(said);
    warnings.extend(closures);
    warnings.sort();
    warnings.dedup();
    let report = Report::new(warnings, Vec::new(), Vec::new(), budget.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// The groove's two walls as planes, each by a point and its normal into its material; `None` where
/// one is not flat, or the root is not concave: the other wall's rim is then on its outer side.
pub(super) fn wall_planes(body: &Brep, g: &Groove, zone: f64) -> Option<[(Point3, Vec3); 2]> {
    let [(w0, rim0), (w1, rim1)] = &g.walls;
    let (Some(&e0), Some(&e1)) = (rim0.first(), rim1.first()) else {
        return None;
    };
    let (Some(m0), Some(m1)) = (middle(body, e0), middle(body, e1)) else {
        return None;
    };
    // each wall a plane, its normal into its material, the other wall's rim on its outer
    // side (the root is concave)
    let mut planes = [(Point3::ORIGIN, Vec3::ZERO); 2];
    for (k, (w, other)) in [(*w0, m1), (*w1, m0)].into_iter().enumerate() {
        let p = (body.face(w)).and_then(|f| wall_plane(f.surface(), f.net_reach(), zone))?;
        let out = crate::chain::outward(body, w, Vec3::from(p.frame().z()))?;
        if (other - p.frame().origin()).dot(-out) >= -zone {
            return None;
        }
        if let Some(a) = planes.get_mut(k) {
            *a = (p.frame().origin(), -out);
        }
    }
    Some(planes)
}

/// The slit option F is cut on.
struct Slit<'a> {
    body: &'a Brep,
    /// What each wall cuts alone: for a rod the plain rod ([`plain_rod`]), else the picked solid,
    /// which is the part where it is the only one.
    whole: &'a Brep,
    /// The picked solid by itself, where the part has others ([`isolated`]).
    alone: Option<&'a Brep>,
    /// Whether `whole` is the plain rod.
    rod: bool,
    /// The host's surface as `whole` has it.
    host: &'a Surface,
    /// The root's two ends.
    tips: [Point3; 2],
    /// Each wall's normal into its material.
    axes: [Vec3; 2],
    /// The walls' bisector's normal, towards wall 0's side.
    n: Vec3,
    /// How far the part runs from the root's first end.
    reach: f64,
    zone: f64,
    walls: &'a [(FaceId, Vec<EdgeId>); 2],
}

/// The part with both rims chamfered, before what was made is named.
struct Trimmed {
    done: Done<scx_boolean::NoItems>,
    /// What the walls' chamfers said, on what its entities became.
    said: Vec<Warning>,
    /// The two walls' bevels.
    made_by: Vec<Bevel>,
}

/// A wall's side of the bisector, its first asked rim edge, and the surfaces its whole-rim chamfer
/// made.
type Bevel = (Vec3, Option<EdgeId>, Vec<(Surface, crate::MadeBlend)>);

impl Slit<'_> {
    /// The two bevels trimmed on the bisector, which mirrors the host: each is the other's image,
    /// so they meet on it. With `K_w` wall `w`'s side of it,
    ///
    /// `F = P \ ((T_a \ C_a) ∩ K_a) \ ((T_b \ C_b) ∩ K_b)`.
    ///
    /// # Errors
    ///
    /// [`option_f`]'s.
    fn halved(
        &self,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        tip: VertexId,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Trimmed>, InsertError> {
        let &Self {
            body,
            whole,
            host,
            tips: [t0, _],
            axes: [a0, a1],
            n,
            reach,
            zone,
            alone: _,
            rod: _,
            walls: _,
        } = self;
        let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
            return Ok(None);
        };
        // each wall's tool, and the part it cuts
        let mut cuts = Vec::with_capacity(2);
        let mut owing = Vec::new();
        for (axis, (w, _)) in [a0, a1].into_iter().zip(self.walls) {
            let away = half_space(t0, -axis, reach, budget, cx).map_err(|e| refused(e, tip, cx))?;
            let face = self.wall_face(*w);
            let cut = WallCut::new(whole, face, away, (t0, axis), reach, budget, cx);
            let Some((cut, owed)) = cut.map_err(|e| refused(e, tip, cx))? else {
                return Ok(None);
            };
            cuts.push(cut);
            owing.extend(owed.into_iter().map(|o| (o, *w)));
        }
        for (o, w) in owing {
            cx.scratch.owe(o, Some(Entity::Face(w)));
        }
        let mut removals = Vec::with_capacity(2);
        let mut made_by = Vec::with_capacity(2);
        let sides = [(a0, n), (a1, -n)].into_iter();
        for (((axis, side), (_, rim)), cut) in sides.zip(self.walls).zip(&cuts) {
            let Some(&first) = rim.first() else {
                return Ok(None);
            };
            let (Some(at), Some(rim_edge)) = (middle(body, first), body.edge(first)) else {
                return Ok(None);
            };
            let within = accuracy(body, rim_edge);
            let alone = booled(&cut.part, &cut.away, BooleanOp::Subtract, budget, cx)
                .map_err(|e| refused(e, tip, cx))?
                .body;
            let loops = wall_loops(&alone, cut.net.as_ref(), (t0, axis), zone);
            let found = rim_loop(&alone, &loops, host, (at, within), budget, cx.stop);
            let loop_edges = found.map_err(|e| refused(e, tip, cx))?;
            let Some(ask) = asks.first() else {
                return Ok(None);
            };
            let whole = BlendAsk {
                edges: loop_edges,
                size: ask.size.clone(),
                section: ask.section,
            };
            // the blend's own chamfer of the wall's whole rim (row PF6269 holds its setbacks)
            let chamfered = cx.metered(budget, |cx| {
                crate::insert::step_within(&alone, &[whole], &keeping_creases(opts, host), cx)
                    .map_err(|e| e.end_on_part_of(rim))
            })?;
            if !holds(host, (t0, axis), &chamfered.made, s, zone) {
                return Err(refused(GrooveTipError::NotHeld, tip, cx));
            }
            let ring = booled(
                &alone,
                &chamfered.done.body,
                BooleanOp::Subtract,
                budget,
                cx,
            )
            .map_err(|e| refused(e, tip, cx))?
            .body;
            let keep = half_space(t0, side, reach, budget, cx).map_err(|e| refused(e, tip, cx))?;
            let kept = booled(&ring, &keep, BooleanOp::Intersect, budget, cx)
                .map_err(|e| refused(e, tip, cx))?
                .body;
            let own = self
                .of_the_picked(&kept, budget, cx)
                .map_err(|e| refused(e, tip, cx))?;
            removals.push(own.map_or(kept, |d| d.body));
            let surfaces: Vec<(Surface, crate::MadeBlend)> = chamfered
                .made
                .iter()
                .filter_map(|m| {
                    let f = chamfered.done.body.face(m.face)?;
                    Some((f.surface().clone(), m.blend.clone()))
                })
                .collect();
            made_by.push((side, rim.first().copied(), surfaces));
        }
        let [r0, r1] = removals.as_slice() else {
            return Ok(None);
        };
        let first = self
            .less(body, r0, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        let second = self
            .less(&first.body, r1, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        let done = first.then(second);
        Ok(Some(Trimmed {
            done,
            said: Vec::new(),
            made_by,
        }))
    }

    /// The two bevels trimmed on each other by the union of the walls' chamfered parts.
    ///
    /// # Errors
    ///
    /// [`option_f`]'s.
    fn united(
        &self,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        tip: VertexId,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Trimmed>, InsertError> {
        let &Self {
            body,
            whole,
            host,
            tips: [t0, t1],
            axes: [a0, a1],
            n,
            reach,
            zone,
            alone: _,
            rod,
            walls: _,
        } = self;
        // each wall cut whole, before anything is: a wall's net that is not carried on over it is
        // the blend's
        let mut alone = Vec::with_capacity(2);
        for (axis, (w, _)) in [a0, a1].into_iter().zip(self.walls) {
            let away = half_space(t0, -axis, reach, budget, cx).map_err(|e| refused(e, tip, cx))?;
            let face = self.wall_face(*w);
            let cut = WallCut::new(whole, face, away, (t0, axis), reach, budget, cx);
            let Some((cut, _)) = cut.map_err(|e| refused(e, tip, cx))? else {
                return Ok(None);
            };
            alone.push(cut);
        }
        let mut walls = Vec::with_capacity(2);
        for (((axis, side), (w, rim)), alone) in
            [(a0, n), (a1, -n)].into_iter().zip(self.walls).zip(&alone)
        {
            let Some(&first) = rim.first() else {
                return Ok(None);
            };
            let (Some(at), Some(rim_edge)) = (middle(body, first), body.edge(first)) else {
                return Ok(None);
            };
            let found = Wall::read(
                (self.wall_face(*w), alone),
                host,
                (t0, axis),
                (t1 - t0, if side == n { a1 } else { a0 }),
                (at, accuracy(body, rim_edge)),
                budget,
                cx,
            );
            walls.push((found.map_err(|e| refused(e, tip, cx))?, side, rim));
        }
        let [(w0, ..), (w1, ..)] = walls.as_slice() else {
            return Ok(None);
        };
        let Some(ask) = asks.first() else {
            return Ok(None);
        };
        let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
            return Ok(None);
        };
        let [Some(d0), Some(d1)] = [w0.slab(w1, s), w1.slab(w0, s)] else {
            return Err(refused(GrooveTipError::SlabSide, tip, cx));
        };
        let mut cuts = Vec::with_capacity(2);
        let mut nets = Vec::with_capacity(2);
        let mut bare = Vec::with_capacity(2);
        let mut made_by = Vec::with_capacity(2);
        for ((wall, side, rim), slab) in walls.iter().zip([d0, d1]) {
            let cut = wall
                .cut(whole, host, &slab, budget, cx)
                .map_err(|e| refused(e, tip, cx))?;
            nets.push(cut.net);
            let whole = BlendAsk {
                edges: cut.rim,
                size: ask.size.clone(),
                section: ask.section,
            };
            // the blend's own chamfer of the wall's whole rim
            let chamfered = cx.metered(budget, |cx| {
                crate::insert::step_within(
                    &cut.done.body,
                    &[whole],
                    &keeping_creases(opts, host),
                    cx,
                )
                .map_err(|e| e.end_on_part_of(rim))
            })?;
            if !holds(host, wall.plane(), &chamfered.made, s, zone) {
                return Err(refused(GrooveTipError::NotHeld, tip, cx));
            }
            let surfaces: Vec<(Surface, crate::MadeBlend)> = chamfered
                .made
                .iter()
                .filter_map(|m| {
                    let f = chamfered.done.body.face(m.face)?;
                    Some((f.surface().clone(), m.blend.clone()))
                })
                .collect();
            if poled(host)
                && let Some(f) = creased(&chamfered, budget, cx.stop)?
            {
                return Err(refused(GrooveTipError::Creased { face: f }, tip, cx));
            }
            made_by.push((*side, rim.first().copied(), surfaces));
            if rod {
                bare.push(cut.done.body.clone());
            }
            let mut chamfered = chamfered.done;
            from_rims(&cut.done.changes, &mut chamfered.changes);
            cuts.push(cut.done.kind().then(chamfered));
        }
        let [one, other]: [Done<_>; 2] = match cuts.try_into() {
            Ok(two) => two,
            Err(_) => return Ok(None),
        };
        let mut united = booled(&one.body, &other.body, BooleanOp::Union, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        if !core::ptr::eq(body, whole) {
            // what was cut, with the groove alone: what it holds and `united` does not is the
            // bevels' own
            let slit = match bare.as_slice() {
                [b0, b1] => Some(
                    booled(b0, b1, BooleanOp::Union, budget, cx)
                        .map_err(|e| refused(e, tip, cx))?
                        .body,
                ),
                _ => None,
            };
            let grooved = slit.as_ref().unwrap_or(whole);
            let cuts = [&one.report.warnings, &other.report.warnings];
            let cuts = cuts.map(Vec::as_slice);
            let off = self.off_the_part(cuts, grooved, united, made_by, tip, budget, cx)?;
            if let Some(off) = &off {
                owe_nets(&off.done.body, &nets, cx);
            }
            return Ok(off);
        }
        self.name_root(&united.body, &nets, &mut united.changes);
        // what each wall's chamfer said besides, on what its entities became
        let mut said = carried(&one.report.warnings, None, &united.changes, &united.body);
        said.extend(carried(
            &other.report.warnings,
            Some(Operand::from_raw(1)),
            &united.changes,
            &united.body,
        ));
        // and the union itself
        said.append(&mut united.report.warnings);
        let changes = one
            .changes
            .reunite(&other.changes, united.changes, &united.body);
        let mut done = Done::new(united.body, changes, united.report);
        let seamed = super::host_seam::put_back(body, &done.body, host, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        if let Some(seamed) = seamed {
            said = carried(&said, None, &seamed.changes, &seamed.body);
            said.extend(seamed.report.warnings.iter().copied());
            done = done.then(seamed);
            super::host_seam::name(body, host, &mut done).map_err(|e| refused(e, tip, cx))?;
        }
        owe_nets(&done.body, &nets, cx);
        Ok(Some(Trimmed {
            done,
            said,
            made_by,
        }))
    }

    /// Wall `w` as `whole` has it: a plain rod has none.
    fn wall_face(&self, w: FaceId) -> Option<FaceId> {
        (!self.rod).then_some(w)
    }

    /// What `tool`, cut from the plain rod, takes of the picked solid, where the part has others:
    /// one that stands in a hole the bevels cross is not theirs. `None` where `tool` is that as it
    /// is.
    ///
    /// # Errors
    ///
    /// The Boolean's.
    fn of_the_picked(
        &self,
        tool: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<scx_boolean::NoItems>>, GrooveTipError> {
        match self.alone {
            Some(alone) if self.rod => {
                booled(tool, alone, BooleanOp::Intersect, budget, cx).map(Some)
            }
            _ => Ok(None),
        }
    }

    /// `part` less `tool`, some of what the bevels take.
    ///
    /// # Errors
    ///
    /// The Boolean's, and [`GrooveTipError::RunsUnder`] where the tool, cut from the plain rod,
    /// leaves its round side inside the part: other material stands on the rod over the bevel.
    fn less(
        &self,
        part: &Brep,
        tool: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<scx_boolean::NoItems>, GrooveTipError> {
        let done = booled(part, tool, BooleanOp::Subtract, budget, cx)?;
        let round = |o: &Origin| match o {
            Origin::Operand(_, Entity::Face(f)) => {
                tool.face(*f).is_some_and(|f| f.surface() == self.host)
            }
            _ => false,
        };
        let created = &done.changes.faces.created;
        if self.rod && created.iter().any(|(_, o)| o.iter().any(round)) {
            return Err(GrooveTipError::RunsUnder);
        }
        Ok(done)
    }

    /// The part less what the bevels take: what `grooved`, the plain rod with the groove alone or the
    /// picked solid by itself, holds and `united`, the two chamfered parts of it, does not. The groove's own opening is no
    /// part of it, so another solid standing there stays. `cuts` is what the two parts' chamfers
    /// said.
    ///
    /// # Errors
    ///
    /// [`Self::less`]'s.
    fn off_the_part(
        &self,
        cuts: [&[Warning]; 2],
        grooved: &Brep,
        united: Done<scx_boolean::NoItems>,
        made_by: Vec<Bevel>,
        tip: VertexId,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Trimmed>, InsertError> {
        let tool = Some(Operand::from_raw(1));
        let lost = booled(grooved, &united.body, BooleanOp::Subtract, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        let own = self
            .of_the_picked(&lost.body, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        let bevels = own.as_ref().map_or(&lost.body, |d| &d.body);
        let done = self
            .less(self.body, bevels, budget, cx)
            .map_err(|e| refused(e, tip, cx))?;
        let mut said = united.report.warnings;
        for (cut, from) in cuts.into_iter().zip([None, tool]) {
            said.extend(carried(cut, from, &united.changes, &united.body));
        }
        said = carried(&said, tool, &lost.changes, &lost.body);
        said.extend(lost.report.warnings);
        if let Some(own) = own {
            said = carried(&said, None, &own.changes, &own.body);
            said.extend(own.report.warnings);
        }
        said = carried(&said, tool, &done.changes, &done.body);
        Ok(Some(Trimmed {
            done,
            said,
            made_by,
        }))
    }

    /// Names the groove's root as an origin of what is left of it in the union `body`, before
    /// `changes`, the union's own, are joined with the walls' histories. Each wall's cut takes the
    /// root away with the other wall's side, so neither part holds it and the union makes it again
    /// where the walls meet; two planes meet in one line, so an edge between them is a piece of it.
    /// A wall on a net is there on that net carried on, its one of `nets`.
    fn name_root(&self, body: &Brep, nets: &[CarriedNet], changes: &mut Changes) {
        let [t0, t1] = self.tips;
        let plane = |f: FaceId| self.body.face(f).map(|f| f.surface().clone());
        let [(w0, _), (w1, _)] = self.walls;
        let (Some(p0), Some(p1)) = (plane(*w0), plane(*w1)) else {
            return;
        };
        let between = |b: &Brep, e: EdgeId| {
            let on = faces_of(b, e);
            let has = |k: usize, p: &Surface| {
                let net = nets.get(k).and_then(|n| n.as_ref()).map(|n| &n.0);
                on.iter().any(|&f| {
                    b.face(f)
                        .is_some_and(|f| f.surface() == p || Some(f.surface()) == net)
                })
            };
            has(0, &p0) && has(1, &p1)
        };
        let root = self.body.edges().find(|e| {
            let ends = [e.start().point(), e.end().point()];
            between(self.body, e.id()) && (ends == [t0, t1] || ends == [t1, t0])
        });
        let Some(root) = root.map(|e| Origin::Edge(e.id())) else {
            return;
        };
        for (e, from) in &mut changes.edges.created {
            if between(body, *e) {
                *from = scx_brep::Origins::new(from.iter().copied().chain([root]).collect());
            }
        }
    }
}

/// Owes on the faces of `body` what carrying their nets on owes. A wall cut on its net carried on
/// stays on it: a tilted slit's bevels meet beside the root, not on it, so the wall runs on past
/// its own net's side there, where that net has no surface. Over the part's own net the carried
/// one is that net, on the same parameters.
fn owe_nets(body: &Brep, nets: &[CarriedNet], cx: &mut Cx<'_>) {
    for (net, owed) in nets.iter().flatten() {
        for f in body.faces().filter(|f| f.surface() == net) {
            for &o in owed {
                cx.scratch.owe(o, Some(Entity::Face(f.id())));
            }
        }
    }
}

/// Whether the bevels `s` wide of the slit of the planes through `at` square to `axes` in the rod
/// `c` stop at each other, and at a corner the blend solves: on a slit the bisector does not mirror
/// its own mitre at the tips is then option F (row `PF7999`), and the union of the two parts
/// refuses single sizes. No mitre at the tips makes bevels that run round, and the blend does not
/// solve the corner of a wall square to the rod: those are the union's.
///
/// Along the axis the walls stand `|w . (p - at)|` apart at a point `p` of the section, `w` the
/// difference of their normals each over its part along the axis: widest across the rod from the
/// groove, past the tips, at the end of the radius along `w`. There both rims cross the axis at one
/// angle, and the setbacks go square to them: the bevels run round where the widest gap, times the
/// cosine of the rims' slope, is not over `2 s`. A setback's foot lies `s sin` of that slope round
/// the rod from its rim's, so the gap is read that far round, where it is the smaller: a size at
/// the very limit goes to the union, which takes both.
fn mitre_stops_them(c: &Cylinder, at: Point3, axes: [Vec3; 2], s: f64, zone: f64) -> bool {
    let (z, r) = (Vec3::from(c.frame().z()), c.radius().mm());
    let from = c.frame().origin() - at;
    let to_axis = from - z * from.dot(z);
    let [a0, a1] = axes;
    let [up0, up1] = axes.map(|n| n.dot(z));
    if axes.iter().any(|n| n.cross(z).length() * r <= zone) {
        return false;
    }
    let mut w = a0 * (1.0 / up0) - a1 * (1.0 / up1);
    // away from the groove, into both walls' material
    if w.dot(a0 + a1) < 0.0 {
        w = -w;
    }
    let Some(out) = w.normalized().map(scx_num::vector3d::UnitVec3::as_vec) else {
        return false;
    };
    let slope = a0.dot(z.cross(out)) / up0;
    let cos = 1.0 / fmath::hypot(1.0, slope);
    let round = s * (slope * cos).abs() / r;
    (to_axis.dot(w) + r * w.length() * fmath::cos(round)) * cos > 2.0 * s
}

/// How far along its axis `z` from its point `on_axis` a rod of radius `r` runs to hold every wall's
/// whole rim, a chamfer `s` past it and its own radius more: the walls are the planes through `at` square
/// to `axes`, each of which leaves the rod within `r h / up` of where it meets the axis, `up` and
/// `h` its normal's parts along the axis and across it. `None` for a wall along the rod.
fn rod_ends(
    (on_axis, z, r): (Point3, Vec3, f64),
    at: Point3,
    axes: [Vec3; 2],
    s: f64,
) -> Option<[f64; 2]> {
    let from = at - on_axis;
    let [mut lo, mut hi] = [from.dot(z); 2];
    for n in axes {
        let up = n.dot(z);
        let (mid, half) = (from.dot(n) / up, r * n.cross(z).length() / up.abs());
        if !(mid.is_finite() && half.is_finite()) {
            return None;
        }
        lo = lo.min(mid - half);
        hi = hi.max(mid + half);
    }
    Some([lo - s - r, hi + s + r])
}

/// The rod on `c` from `lo` to `hi` along its axis with nothing else on it, its seam on the side
/// `far` points to, and its round side's
/// surface. The bevels are made on it and then taken off the part ([`Slit::less`]), so a wall's
/// plane that runs on through the rod's end, a hole or a step beside the slit meets none of them.
/// The seam goes across the rod from the groove, where bevels that meet leave nothing of either:
/// elsewhere it would cut each in two.
///
/// # Errors
///
/// The maker's.
fn plain_rod(
    c: &Cylinder,
    [lo, hi]: [f64; 2],
    far: Vec3,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Surface), GrooveTipError> {
    let defect = || GrooveTipError::Tool(MakeError::Defect(scx_make::Defect::PlaneFrame));
    let z = Vec3::from(c.frame().z());
    let foot = Frame::new(c.frame().origin() + z * lo, z, far).ok_or_else(defect)?;
    let long = Length::from_mm(hi - lo);
    let rod = cx
        .metered(budget, |cx| scx_make::cylinder(&foot, c.radius(), long, cx))
        .map_err(GrooveTipError::Tool)?
        .body;
    let round = rod
        .faces()
        .map(|f| f.surface().clone())
        .find(|s| matches!(s, Surface::Cylinder(_)))
        .ok_or_else(defect)?;
    Ok((rod, round))
}

/// One wall of the groove: its plane, and its whole rim on the host cut by it alone.
struct Wall {
    /// The plane's frame: its origin at the groove's tip, x along the root, y into the other
    /// wall's material (the way the rim runs on below the root), z into the groove's air.
    frame: Frame,
    /// The whole rim's edges' curves in pieces.
    pieces: Vec<Piece>,
    /// A point of the groove's rim and how near it is good to.
    on_rim: (Point3, f64),
    /// The wall's face on what it cuts; `None` on a plain rod.
    face: Option<FaceId>,
}

/// A piece of a rim: a box holding it, by its centre and half sizes, and how far the host runs
/// out across the wall's plane there for each length it goes into the air.
struct Piece {
    at: Point3,
    half: Vec3,
    lean: Vec3,
}

impl Piece {
    /// The piece's range along `dir` from `from`.
    fn along(&self, from: Point3, dir: Vec3) -> [f64; 2] {
        let at = (self.at - from).dot(dir);
        let h = &self.half;
        let r = h.x * dir.x.abs() + h.y * dir.y.abs() + h.z * dir.z.abs();
        [at - r, at + r]
    }
}

/// A slab on one wall's air side ([`Wall::slab`]), in the wall's frame: over `x`, from `lo` to
/// `hi` in y, `deep` up to `k` and from there down to nothing at `hi`.
struct Slab {
    x: [f64; 2],
    lo: f64,
    k: f64,
    hi: f64,
    deep: f64,
}

/// The part cut by one wall's slab, and the wall's whole rim on it.
struct Cut {
    done: Done<scx_boolean::NoItems>,
    rim: Vec<EdgeId>,
    net: CarriedNet,
}

/// The pieces each rim edge is enclosed in: enough that a box is a small share of the rim
/// (the slab is sized by them, and its sides are asked clear of the part whatever they are).
const PIECES: u32 = 64;

impl Wall {
    /// The plane: a point of it and its normal into the wall's material.
    fn plane(&self) -> (Point3, Vec3) {
        (self.frame.origin(), -Vec3::from(self.frame.z()))
    }

    /// The wall through `at` with its normal `axis` into its material, the root along `root` and
    /// the other wall's material on the side of `other`; its whole rim read on the part cut by the
    /// wall's half-space alone, `cut`.
    ///
    /// # Errors
    ///
    /// The Boolean's, and [`rim_loop`]'s.
    fn read(
        (face, cut): (Option<FaceId>, &WallCut),
        host: &Surface,
        (at, axis): (Point3, Vec3),
        (root, other): (Vec3, Vec3),
        on_rim: (Point3, f64),
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Self, GrooveTipError> {
        let alone = booled(&cut.part, &cut.away, BooleanOp::Subtract, budget, cx)?.body;
        let zone = alone.resolution().zone().mm();
        let loops = wall_loops(&alone, cut.net.as_ref(), (at, axis), zone);
        let rim = rim_loop(&alone, &loops, host, on_rim, budget, cx.stop)?;
        // y is z cross x: the root taken the way that sends it into the other wall's material
        let x = if (-axis).cross(root).dot(other) > 0.0 {
            root
        } else {
            -root
        };
        let frame = Frame::new(at, -axis, x).ok_or(GrooveTipError::RimLoop(None))?;
        let mut pieces = Vec::new();
        for e in rim {
            let edge = alone.edge(e).ok_or(GrooveTipError::RimLoop(None))?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let within = accuracy(&alone, edge);
            let step = interval.length() / f64::from(PIECES);
            for i in 0..PIECES {
                let lo = interval.min() + step * f64::from(i);
                let hi = if i + 1 == PIECES {
                    interval.max()
                } else {
                    interval.min() + step * f64::from(i + 1)
                };
                let b = curve.enclose_over(lo, hi);
                let mid = |v: scx_num::interval::Ivl| 0.5 * (v.lo + v.hi);
                let half = |v: scx_num::interval::Ivl| 0.5 * (v.hi - v.lo) + within;
                let at = Point3::new(mid(b.x), mid(b.y), mid(b.z));
                let g =
                    off_host(host, at, budget, cx.stop)?.ok_or(GrooveTipError::RimLoop(None))?;
                let up = g.dot(-axis);
                let level = g + axis * up;
                pieces.push(Piece {
                    at,
                    half: Vec3::new(half(b.x), half(b.y), half(b.z)),
                    lean: level * (-up / level.dot(level)),
                });
            }
        }
        Ok(Self {
            frame,
            pieces,
            on_rim,
            face,
        })
    }

    /// This wall's slab for a chamfer `s`. It holds all that the chamfer of `other`'s whole rim
    /// takes off on this wall's air side (nothing of it lies further than `s` from that rim), so
    /// that what this wall's part gives back is never what the other's took; and all of this
    /// wall's whole rim, by [`super::MARGIN`] of its size and as far as the host leans out over
    /// the slab's depth there.
    ///
    /// The depth is needed by the groove alone. Below it the host may run on nearly along the
    /// wall and never leave a slab of one depth (a torus's slit at 45 degrees turned 15), so the
    /// slab thins from the groove down to nothing past the rim's end. `None` where no such slab
    /// is finite.
    fn slab(&self, other: &Self, s: f64) -> Option<Slab> {
        let f = &self.frame;
        let [x, y, z] = [f.x(), f.y(), f.z()].map(Vec3::from);
        let hull = |a: [f64; 2], b: [f64; 2]| [a[0].min(b[0]), a[1].max(b[1])];
        let none = [f64::INFINITY, f64::NEG_INFINITY];
        let (mut over, mut down) = (none, none);
        for p in &self.pieces {
            over = hull(over, p.along(f.origin(), x));
            down = hull(down, p.along(f.origin(), y));
        }
        let margin = [over, down].map(|[a, b]| super::MARGIN * (b - a));
        // where the slab holds the other chamfer: y's far end and the depth there
        let mut needs: Vec<[f64; 2]> = Vec::new();
        for p in &other.pieces {
            let [_, top] = p.along(f.origin(), z);
            if top + s > 0.0 {
                let grown = |d: Vec3| {
                    let [a, b] = p.along(f.origin(), d);
                    [a - s, b + s]
                };
                over = hull(over, grown(x));
                let at = grown(y);
                down = hull(down, at);
                needs.push([at[1], (top + s) * (1.0 + super::MARGIN)]);
            }
        }
        let hi = down[1] + margin[1];
        let deep = needs.iter().fold(0.0, |d: f64, n| d.max(n[1]));
        // the slope from `hi` passes over every need: it reaches `deep` at the furthest
        let k = needs
            .iter()
            .map(|[w, h]| hi - (hi - w) * deep / h)
            .fold(f64::NEG_INFINITY, f64::max);
        let depth = |y: f64| deep * ((hi - y) / (hi - k)).min(1.0);
        for p in &self.pieces {
            let ([x0, x1], [y0, y1]) = (p.along(f.origin(), x), p.along(f.origin(), y));
            let out = p.lean * (depth(y0) * (1.0 + super::MARGIN));
            over = hull(over, [x0 + out.dot(x), x1 + out.dot(x)]);
            down = hull(down, [y0 + out.dot(y), y1]);
        }
        let slab = Slab {
            x: [over[0] - margin[0], over[1] + margin[0]],
            lo: down[0] - margin[1],
            k,
            hi,
            deep,
        };
        let finite = [slab.x[0], slab.x[1], slab.lo, k, hi, deep]
            .iter()
            .all(|v| v.is_finite());
        (finite && slab.lo < k && k < hi && deep > 0.0).then_some(slab)
    }

    /// `body` less this wall's `slab`, and the wall's whole rim on it.
    ///
    /// # Errors
    ///
    /// The extrusion's, the Boolean's, [`rim_loop`]'s, and [`GrooveTipError::SlabSide`] where the
    /// part runs out through the slab's sides, or the slab cuts the host a second time (its far
    /// side, which the other wall's slab could take too).
    fn cut(
        &self,
        body: &Brep,
        host: &Surface,
        slab: &Slab,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Cut, GrooveTipError> {
        let defect = || GrooveTipError::Tool(MakeError::Defect(scx_make::Defect::PlaneFrame));
        let f = &self.frame;
        let [x, y, z] = [f.x(), f.y(), f.z()].map(Vec3::from);
        // the section in (y, z), run along x
        let across = Frame::new(f.origin(), x, y).ok_or_else(defect)?;
        let [a, b, c, d] = [
            (slab.lo, 0.0),
            (slab.hi, 0.0),
            (slab.k, slab.deep),
            (slab.lo, slab.deep),
        ]
        .map(|(y, z)| Point2::new(y, z));
        let section = vec![
            Segment::line(a, b),
            Segment::line(b, c),
            Segment::line(c, d),
            Segment::line(d, a),
        ];
        let span = Span::new(Length::from_mm(slab.x[0]), Length::from_mm(slab.x[1]));
        let resolution = cx.doc.resolution();
        let tool = cx
            .metered(budget, |cx| {
                let region = Region::new(section, Vec::new(), resolution)?;
                extrude(&region, &across, span, cx)
            })
            .map_err(GrooveTipError::Tool)?
            .body;
        // the ends along the root and the side above it stand square to the wall; the thinning
        // back does not
        let sides: Vec<Origin> = tool
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => Vec3::from(p.frame().z()).dot(z).abs() <= SAME_AXIS,
                _ => true,
            })
            .map(|f| Origin::Operand(Operand::from_raw(1), Entity::Face(f.id())))
            .collect();
        // no corner of the slab's face on the wall is farther from the root than this
        let far = fmath::hypot(
            slab.x[0].abs().max(slab.x[1].abs()),
            slab.lo.abs().max(slab.hi.abs()),
        );
        let (cut, owed) = WallCut::new(body, self.face, tool, self.plane(), far, budget, cx)?
            .ok_or(GrooveTipError::WallNet)?;
        let WallCut { part, away, net } = cut;
        let mut done = booled(&part, &away, BooleanOp::Subtract, budget, cx)?;
        let ran_out = |o: &scx_brep::Origins| sides.iter().any(|&s| o.contains(s));
        if done.changes.faces.created.iter().any(|(_, o)| ran_out(o)) {
            return Err(GrooveTipError::SlabSide);
        }
        let zone = body.resolution().zone().mm();
        let loops = wall_loops(&done.body, net.as_ref(), (f.origin(), z), zone);
        let rim = rim_loop(&done.body, &loops, host, self.on_rim, budget, cx.stop)?;
        let on_host = |e: &EdgeId| {
            faces_of(&done.body, *e)
                .iter()
                .any(|&f| done.body.face(f).is_some_and(|f| f.surface() == host))
        };
        if loops.iter().filter(|l| l.iter().any(on_host)).count() != 1 {
            return Err(GrooveTipError::SlabSide);
        }
        // the slab is no operand of the blend's: what came of it is new
        done.changes = own(done.changes, &[]);
        let net = net.map(|net| (net, owed));
        Ok(Cut { done, rim, net })
    }
}

/// `opts` for a wall's own chamfer, a part to be united with the other wall's: it keeps every
/// crease of its rim. The two bevels cross nearly along the groove's middle plane, and such a
/// crossing is certified between the faces the creases part, where over one face of the whole
/// turn it is refused (row `PF6109`; a slit turned by 0.01 degrees). Always, whatever the size, the
/// tilt or the mode.
///
/// On a ball's net ([`poled`]) the bevels' nets are fitted ten times as near as a face needs
/// ([`crate::NetGoal::Tenth`], issue 1087). Past the tips both bevels, both walls and the root meet
/// in one point, and the bevels cross at twice the walls' lean: fitted to the approximation
/// tolerance alone the crossing missed the root by more than the zone, and the union left three
/// vertices there.
fn keeping_creases(opts: &BlendOptions, host: &Surface) -> BlendOptions {
    BlendOptions {
        small_turns: crate::SmallTurns::Crease,
        net_goal: if poled(host) {
            crate::NetGoal::Tenth
        } else {
            opts.net_goal
        },
        ..opts.clone()
    }
}

/// Whether `made`, the chamfer `s` of the whole rim of `wall` (a point of its plane and the
/// normal into its material) on `host`, holds its distance all along: at every station by itself,
/// or by one pair of offsets that sets both feet back by `s` to within half the `zone`
/// ([`setback_error`]).
fn holds(host: &Surface, wall: (Point3, Vec3), made: &[MadeFace], s: f64, zone: f64) -> bool {
    use scx_surface::blend::Size;
    made.iter().all(|m| {
        held(m)
            || m.blend.rolled().is_some_and(|b| {
                // (a ball's centre is off both faces by its radius: a wall square to the rod)
                let r = match b.size() {
                    Size::Offsets(r) => *r,
                    Size::Constant(r) => [*r; 2],
                    _ => return false,
                };
                let [mut on_wall, mut on_host] = r.map(Length::mm);
                if b.supports()[0].surface() == host {
                    core::mem::swap(&mut on_wall, &mut on_host);
                }
                // written so that an error that is not finite does not hold
                setback_error(host, wall, [on_wall, on_host], s).is_some_and(|d| d <= 0.5 * zone)
            })
    })
}

/// How far either foot's distance from the rim can be from `s`, anywhere along the whole rim of
/// `wall` on a torus `host`, where the point the feet hang from keeps the offsets `on_wall` and
/// `on_host` into the material: the wall's foot straight along the wall, the torus's along the
/// torus in the rim's own section, as the blend measures them. A rod is
/// [`rod_setback_error`]'s. `None` for another host, a torus
/// that meets itself, or where the rim or that point's path can reach a point at which the torus
/// is square to its axis (the wall may be tangent there, and nothing bounds the setback).
///
/// Every curve here is a graph over the ring's angle, set beside a circle. With the ring's centre
/// for origin, its axis `A`, and the wall `n . x = d`, `n = a A + h`: a point of the wall at most
/// `R + r` from the axis stands within `e = |h| (R + r) / |a|` of the height `d / a`, and a point
/// `w` into the material within `e` of `(d + w) / a`. On a tube of radius `m` about the ring the
/// height `z` is at the angle `asin(z / m)`, so a point within `e` of that height is within
/// `e m / sqrt(m^2 - t^2)`, `t = |z| + e`, of the circle there, along the tube and so straight
/// too: the rim on the tube `r`, the path on the tube `r - on_host`. The foot on the torus is the
/// path scaled from the tube's middle by `r / (r - on_host)`, and the foot on the wall is the
/// path less `w n`, whose part off the axis is `w |h|`.
///
/// On the wall, the distance from the foot's circle to the rim's is one number, and the distance
/// from a point to a curve changes by no more than the point and the curve move; the rim's nearest
/// point to a foot is the station whose section holds it, so that is the setback there.
///
/// On the torus, the two circles are one arc of the tube apart, and the true rim and foot are
/// apart by that arc to within their two moves. The section runs from one to the other nearly
/// along the tube: it is square to the rim, which leaves the parallel by at most `|h| / (|a| c - |h|)`,
/// `c` the least cosine of the rim's angle, and turns about the axis by no more than its length
/// so far over `R - r`. With `k` the sine of the most it leaves the tube's own circle by, it is
/// that arc over at most `sqrt(1 - k^2)`.
fn setback_error(
    host: &Surface,
    (at, n): (Point3, Vec3),
    [on_wall, on_host]: [f64; 2],
    s: f64,
) -> Option<f64> {
    let t = match host {
        Surface::Torus(t) => t,
        Surface::Cylinder(c) => {
            let up = n.dot(Vec3::from(c.frame().z()));
            let h = n.cross(Vec3::from(c.frame().z())).length();
            return rod_setback_error(c.radius().mm(), (up.abs(), h), [on_wall, on_host], s);
        }
        _ => return None,
    };
    let (major, minor) = (t.major().mm(), t.minor().mm());
    let path = minor - on_host;
    if minor >= major || path <= 0.0 || on_wall < 0.0 || on_host < 0.0 {
        return None;
    }
    let axis = Vec3::from(t.frame().z());
    let (up, h) = (n.dot(axis), n.cross(axis).length());
    let d = (at - t.frame().origin()).dot(n);
    let lean = h * (major + minor) / up.abs();
    // the circle on the tube `m` at height `z`: its angle on the tube, the least cosine the curve
    // beside it comes to, and how far that curve can be
    let ring = |m: f64, z: f64| {
        let far = (z.abs() + lean) / m;
        // (an infinite or undefined lean, a wall along the axis, is no less than the tube)
        (far < 1.0).then(|| {
            let cos = (1.0 - far * far).sqrt();
            (fmath::asin(z / m), cos, lean / cos)
        })
    };
    let (z_rim, z_path) = (d / up, (d + on_wall) / up);
    let (rim, cos, rim_moved) = ring(minor, z_rim)?;
    let (foot, _, path_moved) = ring(path, z_path)?;
    let out = path * fmath::cos(foot) - minor * fmath::cos(rim);
    let along_wall = fmath::hypot(out, z_path - on_wall * up - z_rim);
    let wall_off = (along_wall - s).abs() + rim_moved + path_moved + on_wall * h;

    let arc = minor * (foot - rim).abs();
    let moved = rim_moved + path_moved * minor / path;
    let leaves = h / (up.abs() * cos - h);
    // the section is no longer than 1.2 of its arc while `k` is at most a half
    let turns = 1.2 * (arc + moved) / (major - minor);
    let k = leaves / (1.0 - turns);
    if !(leaves >= 0.0 && turns < 1.0 && k <= 0.5) {
        return None;
    }
    let longer = (arc + moved) * (1.0 / (1.0 - k * k).sqrt() - 1.0);
    Some(wall_off.max((arc - s).abs() + moved + longer))
}

/// [`setback_error`] on a rod of radius `r`, a wall's normal having the parts `up` along the rod's
/// axis and `h` across it. `None` where the wall leans too far for the bound to hold.
///
/// The rim at every angle stands within `h r / up` of one height, and the path, on the rod of
/// radius `r - on_host`, within as much of the height `on_wall / up` further on. The foot on the
/// rod is the path carried straight out, the foot on the wall is the path less `on_wall` along the
/// normal. The rim leaves the circle there by a slope of at most `h / up`, so the section square to
/// it leaves the rod's straight line by as much, and by that over the cosine of the angle it has
/// turned about the axis further on.
fn rod_setback_error(
    r: f64,
    (up, h): (f64, f64),
    [on_wall, on_host]: [f64; 2],
    s: f64,
) -> Option<f64> {
    let path = r - on_host;
    // written so that a bound that is not finite is none
    if !(path > 0.0 && on_wall >= 0.0 && on_host >= 0.0 && up > 0.0) {
        return None;
    }
    let (lean, arc) = (h * r / up, on_wall / up);
    let moved = 2.0 * lean;
    let along_wall = fmath::hypot(on_host, arc - on_wall * up);
    let wall_off = (along_wall - s).abs() + moved + on_wall * h;
    // the section is no longer than 1.2 of its run along the rod while `k` is at most a half
    let turns = 1.2 * (arc + moved) / r;
    let k = h / up / (1.0 - turns);
    if !(turns < 1.0 && k <= 0.5) {
        return None;
    }
    let longer = (arc + moved) * (1.0 / (1.0 - k * k).sqrt() - 1.0);
    Some(wall_off.max((arc - s).abs() + moved + longer))
}

/// Whether the plane through `at` square to `n` takes `host` onto itself to within `zone`, over
/// a torus's whole surface or the part of a cylinder within `reach` of `at`.
///
/// The image has its centre `o` moved by `2 |(o - at) . n|`, and its axis `z` turned to
/// `z - 2 (z . n) n`: from `z` by a chord of `2 |z . n|`, from `-z` (the same axis) by
/// `2 |z x n|`. The turn that takes the one axis to the other moves a point `l` from the centre
/// by at most the chord times `l`, and the surface has no other freedom, so the sum is how far
/// any point of the image can stand from the host. A cylinder's centre is any point of its
/// axis: the foot of `at` is taken.
fn mirrors(host: &Surface, n: Vec3, at: Point3, reach: f64, zone: f64) -> bool {
    let (centre, z, far) = match host {
        Surface::Cylinder(c) => {
            let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
            let foot = o + z * (at - o).dot(z);
            (foot, z, reach + (foot - at).length())
        }
        Surface::Torus(t) => (
            t.frame().origin(),
            Vec3::from(t.frame().z()),
            t.major().mm() + t.minor().mm(),
        ),
        // no reading of what shape it is: its control points against their own image
        Surface::Nurbs(net) => {
            return Affine::reflection(at, n)
                .ok()
                .and_then(|map| net.image_gap(&map))
                .is_some_and(|gap| gap <= zone);
        }
        _ => return false,
    };
    let turn = z.dot(n).abs().min(z.cross(n).length());
    2.0 * ((centre - at).dot(n).abs() + turn * far) <= zone
}

/// Whether option F takes a groove's host on `s`: a rod, a net that runs straight ([`Straight`]), or
/// a ring ([`rings`]).
pub(super) fn takes(s: &Surface, zone: f64) -> bool {
    matches!(s, Surface::Cylinder(_)) || rings(s) || Straight::read(s, zone).is_some()
}

/// A net that is one closed curve moved along a line, as a rod's image is, whatever the curve (row
/// `PF6375`).
struct Straight {
    /// A point its rows of control points stand round.
    at: Point3,
    /// The way it runs.
    z: Vec3,
    /// How far from the line through `at` along `z` it can be: its control points' farthest.
    r: f64,
    /// Its first row of control points, once round.
    ring: Vec<Point3>,
}

impl Straight {
    /// `s` as one: it closes one way round and not the other ([`closes`]), and its rows of control points across are the first moved along one line, each
    /// point to within the `zone` and with the weight it has there, all weights positive. The surface is then within the
    /// zone of its end curve moved along that line. `None` for anything else.
    fn read(s: &Surface, zone: f64) -> Option<Self> {
        let Surface::Nurbs(net) = s else {
            return None;
        };
        let axes = [ParamAxis::U, ParamAxis::V];
        let poles = net.points();
        // the index of the `i`th point round the `j`th row across
        let (round, rows, round_u) = match axes.map(|a| closes(net, a)) {
            [true, false] => (poles.nrows(), poles.ncols(), true),
            [false, true] => (poles.ncols(), poles.nrows(), false),
            _ => return None,
        };
        let index = |i: usize, j: usize| if round_u { (i, j) } else { (j, i) };
        let pole = |i: usize, j: usize| {
            let (i, j) = index(i, j);
            poles.get(i, j).map(|&p| Point3::from(p))
        };
        let weight = |i: usize, j: usize| {
            let (i, j) = index(i, j);
            net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())
        };
        let from = pole(0, 0)?;
        let z = (pole(0, rows.checked_sub(1)?)? - from)
            .normalized()?
            .as_vec();
        for j in 1..rows {
            let step = z * (pole(0, j)? - from).dot(z);
            for i in 0..round {
                // (written so that a distance that is not a number is refused)
                let near = (pole(i, j)? - pole(i, 0)? - step).length() <= zone;
                let w = weight(i, 0)?;
                if !near || w <= 0.0 || weight(i, j)?.to_bits() != w.to_bits() {
                    return None;
                }
            }
        }
        // the last point round is the first again
        let ring: Vec<Vec3> = (1..round)
            .map(|i| pole(i, 0).map(|p| p - from))
            .collect::<Option<_>>()?;
        let middle = ring.iter().fold(Vec3::ZERO, |a, &b| a + b) * (1.0 / ring.len() as f64);
        let r = ring
            .iter()
            .map(|&p| (p - middle).cross(z).length())
            .fold(0.0_f64, f64::max);
        Some(Self {
            at: from + middle,
            z,
            r: r + zone,
            ring: ring.iter().map(|&p| from + p).collect(),
        })
    }

    /// Whether the line through a groove's `tips`, seen along the rod, meets the section at the tips
    /// alone, so that the section is one piece on either side of it and the groove is all that its
    /// two walls cut of the rod. A section of two lobes, the groove in one, is not that: each wall's
    /// plane would cut the other too (review 1292P). Asked of the control points: a curve of positive
    /// weights crosses a line no more often than its control polygon does (the variation diminishing
    /// property), and a point too near the line to tell is taken on the side that crosses most.
    fn once(&self, tips: [Point3; 2], zone: f64) -> bool {
        let root = tips[1] - tips[0];
        let Some(m) = self
            .z
            .cross(root)
            .normalized()
            .map(scx_num::vector3d::UnitVec3::as_vec)
        else {
            return false;
        };
        // the rows are each other's to the zone and the tips are the root's to it, which turns the
        // line by up to two zones over its length
        let wide = self.z.cross(root).length();
        let side = |p: &Point3| {
            let off = *p - tips[0];
            let near = 2.0 * zone * (1.0 + off.length() / wide);
            let h = off.dot(m);
            if h > near {
                Some(true)
            } else if h < -near {
                Some(false)
            } else {
                None
            }
        };
        let sides: Vec<_> = self.ring.iter().map(side).collect();
        most_crossings(&sides).is_some_and(|n| n <= 2)
    }

    /// Whether the whole of an end face on `s` is past `lo` or `hi` along the rod from `self.at`: a
    /// flat one where its plane is within the rod's reach of the axis, a net's by its control points,
    /// which hold it. No other kind is asked.
    fn past(&self, s: &Surface, [lo, hi]: [f64; 2]) -> bool {
        let up = |p: Point3| (p - self.at).dot(self.z);
        match s {
            Surface::Plane(p) => {
                let n = Vec3::from(p.frame().z());
                let along = n.dot(self.z);
                let mid = (p.frame().origin() - self.at).dot(n) / along;
                let half = self.r * n.cross(self.z).length() / along.abs();
                mid - half >= hi || mid + half <= lo
            }
            Surface::Nurbs(net) => {
                let ups = || net.points().points().iter().map(|&p| up(Point3::from(p)));
                ups().all(|x| x >= hi) || ups().all(|x| x <= lo)
            }
            _ => false,
        }
    }

    /// Whether `body` is this rod and the slit in it and nothing else: the faces `slit`, its side
    /// first and then the two walls, and two ends of one loop each, whose edges are all the side's
    /// and which stand clear of `lo` to `hi` along the rod from `self.at`, all of each ([`Self::past`]).
    fn alone(&self, body: &Brep, slit: [FaceId; 3], ends: [f64; 2]) -> bool {
        let [side, ..] = slit;
        let mut others = body.faces().filter(|f| !slit.contains(&f.id()));
        let end = |f: scx_brep::Face<'_>| {
            f.loops().count() == 1
                && f.uses()
                    .all(|u| faces_of(body, u.edge().id()).contains(&side))
                && self.past(f.surface(), ends)
        };
        others.next().is_some_and(end) && others.next().is_some_and(end) && others.next().is_none()
    }
}

/// How often at most a closed run of points crosses a line, each on the side given or, with `None`,
/// on either; `None` where no point's side is known.
fn most_crossings(sides: &[Option<bool>]) -> Option<usize> {
    let start = sides.iter().position(Option::is_some)?;
    let first = usize::from(sides.get(start).copied()??);
    // the most crossings so far that end on each side
    let mut most = [None; 2];
    *most.get_mut(first)? = Some(0_usize);
    let rest = sides.iter().cycle().skip(start + 1).take(sides.len());
    for side in rest {
        let [no, yes] = most;
        let over = |stay: Option<usize>, cross: Option<usize>| stay.max(cross.map(|n| n + 1));
        most = match side {
            Some(true) => [None, over(yes, no)],
            Some(false) => [over(no, yes), None],
            None => [over(no, yes), over(yes, no)],
        };
    }
    most.get(first).copied().flatten()
}

/// Whether `n` closes along `axis`: exactly, or by the period it records, which was proved when it
/// was recorded. The solid is the same whether or not its net says that it repeats (row `PF5973`).
fn closes(n: &scx_nurbs_surface::NurbsSurface<3>, axis: ParamAxis) -> bool {
    n.period(axis).is_some() || closed_exactly(n, axis).is_some()
}

/// Whether a groove's host on `s` is a ring that option F takes: an analytic torus, or a net that
/// closes both ways ([`closes`]), as a torus's image does and a rod's or a ball's does not.
pub(super) fn rings(s: &Surface) -> bool {
    match s {
        Surface::Torus(_) => true,
        Surface::Nurbs(n) => [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .all(|axis| closes(n, axis)),
        _ => false,
    }
}

/// Whether `s` is a net that closes one way ([`closes`]) and comes to a point at both its sides
/// across, as a ball's image does (issue 1087). Nothing says that it is a ball.
pub(super) fn poled(s: &Surface) -> bool {
    let Surface::Nurbs(net) = s else {
        return false;
    };
    let ends = match [ParamAxis::U, ParamAxis::V].map(|axis| closes(net, axis)) {
        [true, false] => [Boundary::VMin, Boundary::VMax],
        [false, true] => [Boundary::UMin, Boundary::UMax],
        _ => return false,
    };
    ends.into_iter().all(|side| s.collapsed_side(side))
}

/// The first face that `chamfered` made on a surface the full check finds a crease in
/// ([`scx_surface::Flaw::Crease`]): on a ball of a tenth of a millimetre the sampled fit of a bevel can
/// turn at a joint of its pieces.
///
/// # Errors
///
/// [`InsertError`] for a spent allowance or a stop: a unit for each point of the nets, as the check's.
fn creased(
    chamfered: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    for m in &chamfered.made {
        let Some(f) = chamfered.done.body.face(m.face) else {
            continue;
        };
        let net = match f.surface() {
            Surface::Nurbs(n) => n,
            Surface::Procedural(p) => p.net(),
            _ => continue,
        };
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(net.points().points().len() as u64)?;
        let health = match f.surface() {
            Surface::Procedural(p) => scx_surface::procedural_health(p),
            _ => scx_surface::nurbs_health(net),
        };
        let crease = |f: &scx_surface::Flaw| matches!(f, scx_surface::Flaw::Crease { .. });
        if health.flaws.iter().any(crease) {
            return Ok(Some(m.face));
        }
    }
    Ok(None)
}

/// Where a rail on a net with two poles ([`poled`]) of `body` fails the full check's shape tests of its
/// trace in the net's parameters ([`scx_check::trim_shape`]): `None` where every one passes. Within
/// some 1e-4 mm of a pole the trace turns half round the net in less than the tolerance.
///
/// Every such net of the body is asked, none looked up by its surface: the Booleans may have stored the
/// host again, and what fails here fails the full check on whichever face it is.
///
/// # Errors
///
/// [`InsertError`] for a spent allowance or a stop.
fn near_pole(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Point3>, InsertError> {
    budget.charge(body.faces().len() as u64)?;
    let on_host = body.faces().filter(|f| poled(f.surface()));
    for u in on_host.flat_map(|f| f.loops().flat_map(scx_brep::Loop::uses).collect::<Vec<_>>()) {
        let UseGeom::Pcurve { curve, interval } = &u.record().geom else {
            continue;
        };
        let Curve2::Nurbs(trim) = curve else {
            continue;
        };
        let found = scx_check::trim_shape(u, trim, *interval, budget, cx.stop)
            .map_err(|e| refused(GrooveTipError::Check(e), u.edge().start().id(), cx))?;
        if let Some(scx_check::Finding::TrimShape { at, .. }) = found.first() {
            return Ok(Some(u.face().surface().point(curve.point(*at))));
        }
    }
    Ok(None)
}

/// The lines each way of the grid [`run_round`] looks for a wall's plane on, the halvings that place a
/// crossing on one, and the moves along the rim to the nearest foot after that.
const GRID: usize = 32;
const HALVINGS: usize = 12;
const MOVES: usize = 60;
/// Newton's steps to a station of the cut ([`Rim::along`]), each doubling the digits.
const STEPS: usize = 8;

/// Whether a bevel `s` wide of the groove of the planes through `at` square to `axes`, the walls'
/// normals into their material, runs on round `host`, a net with two poles ([`poled`]), on its own
/// wall's side of the walls' bisector (its normal `n` towards wall 0's side), so that the other bevel
/// does not stop it (issue 1087). Where both stop at each other the blend's own mitre at the tips is
/// option F, and keeps the chamfer.
///
/// Read off each wall's whole rim, the cut of its plane with the host, past the wall's own edges too:
/// the bevel's foot of a station is `s` on along the host square to the rim, on the circle the host
/// bends by there. On a ball that is the foot itself, wherever the net's poles and its seam are. On
/// another net it is only near it, the chamfer's own foot being `s` along the section (ruling D59): on
/// a ball squashed to half across the groove (radius 10, the root 6.15 up, walls at 5 degrees) the
/// bevels run round from 1.4491 and are read to from about 1.4577. The nearest foot to the bisector is
/// looked for on a grid of the net and then along the rim, on no bound. So this only picks a
/// construction, and shows nothing of the body: in between the mitre is asked for, which refused at
/// each size tried there.
///
/// # Errors
///
/// `pay`'s, which is asked for a unit for each reading of the net before it.
fn run_round(
    host: &Surface,
    at: Point3,
    axes: [Vec3; 2],
    n: Vec3,
    s: f64,
    pay: &mut impl FnMut(usize) -> Result<(), InsertError>,
) -> Result<bool, InsertError> {
    let Surface::Nurbs(net) = host else {
        return Ok(false);
    };
    let over = [ParamAxis::U, ParamAxis::V].map(|axis| {
        let over = net.knot_vector(axis).domain();
        (over.min(), over.length(), closes(net, axis))
    });
    let lines = over.map(|(lo, long, _)| {
        let line = |i: usize| lo + long * (i as f64 / GRID as f64);
        (0..=GRID).map(line).collect::<Vec<f64>>()
    });
    let mut grid = Vec::with_capacity(GRID + 1);
    for &u in &lines[0] {
        pay(GRID + 1)?;
        let row = lines[1].iter().map(|&v| Point2::new(u, v));
        grid.push(
            row.map(|uv| (uv, host.point(uv)))
                .collect::<Vec<(Point2, Point3)>>(),
        );
    }
    for (axis, side) in axes.into_iter().zip([n, -n]) {
        let rim = Rim {
            host,
            over,
            at,
            axis,
            side,
            s,
        };
        let mut nearest: Option<(f64, Point2)> = None;
        for (i, row) in grid.iter().enumerate() {
            pay(1 + 2 * row.len() / 16)?;
            let on = row.iter().zip(row.iter().skip(1));
            let across = grid.get(i + 1).map(|next| row.iter().zip(next));
            for (a, b) in on.chain(across.into_iter().flatten()) {
                if rim.above(a.1) == rim.above(b.1) {
                    continue;
                }
                pay(HALVINGS + 1)?;
                let (mut a, mut b) = (*a, *b);
                for _ in 0..HALVINGS {
                    let uv = a.0.midpoint(b.0);
                    let mid = (uv, host.point(uv));
                    if rim.above(mid.1) == rim.above(a.1) {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                if let Some(d) = rim.foot(a.0)
                    && nearest.is_none_or(|(least, _)| d < least)
                {
                    nearest = Some((d, a.0));
                }
            }
        }
        let Some((mut least, mut best)) = nearest else {
            continue;
        };
        // from the nearest place read to a nearer one either way, by ever shorter steps; the first is
        // farther than two lines of the grid are apart
        let reach = grid.iter().flatten().map(|(_, p)| (*p - at).length());
        let mut step = reach.fold(0.0, f64::max) * core::f64::consts::TAU / GRID as f64;
        for _ in 0..MOVES {
            pay(2 * (STEPS + 1))?;
            let nearer = [step, -step]
                .into_iter()
                .filter_map(|x| {
                    let uv = rim.along(best, x)?;
                    Some((rim.foot(uv)?, uv))
                })
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .filter(|(d, _)| *d < least);
            match nearer {
                Some(found) => (least, best) = found,
                None => step *= 0.5,
            }
        }
        if least > 0.0 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A wall's whole rim on a net ([`run_round`]).
struct Rim<'a> {
    host: &'a Surface,
    /// The net's domain along each parameter: where it starts, how long it is, and whether it closes.
    over: [(f64, f64, bool); 2],
    /// A point of the wall's plane and its normal into the material.
    at: Point3,
    axis: Vec3,
    /// The bisector's normal towards the wall's side.
    side: Vec3,
    s: f64,
}

impl Rim<'_> {
    fn above(&self, p: Point3) -> bool {
        (p - self.at).dot(self.axis) > 0.0
    }

    /// How far on the wall's side of the bisector the bevel's foot of the station `uv` is; `None` where
    /// the net has no normal, as at a pole.
    fn foot(&self, uv: Point2) -> Option<f64> {
        let beside = [Approach::Above; 2];
        let up = Vec3::from(self.host.normal(uv, beside)?);
        let on = (self.axis - up * up.dot(self.axis)).normalized()?.as_vec();
        let bend = self.host.normal_curvature(uv, beside, on)?.along;
        let (sin, cos) = fmath::sin_cos(bend * self.s);
        let (along, over) = if bend == 0.0 {
            (self.s, 0.0)
        } else {
            (sin / bend, (1.0 - cos) / bend)
        };
        let foot = self.host.point(uv) + on * along + up * over;
        Some((foot - self.at).dot(self.side))
    }

    /// The station `x` on from `from` along the rim's tangent there, by Newton's steps in the net's
    /// parameters; `None` where they do not get there, as over a pole.
    fn along(&self, from: Point2, x: f64) -> Option<Point2> {
        let beside = [Approach::Above; 2];
        let start = self.host.point(from);
        let up = Vec3::from(self.host.normal(from, beside)?);
        let tangent = up.cross(self.axis).normalized()?.as_vec();
        let mut uv = from;
        for _ in 0..STEPS {
            let jet = self.host.jet::<1>(uv, beside);
            let (p, su, sv) = (self.host.point(uv), jet.get(1, 0)?, jet.get(0, 1)?);
            let off = [(p - self.at).dot(self.axis), (p - start).dot(tangent) - x];
            let [a, b] = [su, sv].map(|d| [d.dot(self.axis), d.dot(tangent)]);
            let det = a[0] * b[1] - a[1] * b[0];
            let u = uv.x - (off[0] * b[1] - off[1] * b[0]) / det;
            let v = uv.y - (a[0] * off[1] - a[1] * off[0]) / det;
            let [u, v] = [(u, self.over[0]), (v, self.over[1])].map(|(t, (lo, long, closed))| {
                if closed {
                    lo + (t - lo).rem_euclid(long)
                } else {
                    t.clamp(lo, lo + long)
                }
            });
            if !(u.is_finite() && v.is_finite()) {
                return None;
            }
            uv = Point2::new(u, v);
        }
        let p = self.host.point(uv);
        let near = 1e-9 * (start - self.at).length().max(x.abs());
        let there = (p - self.at).dot(self.axis).abs() <= near
            && ((p - start).dot(tangent) - x).abs() <= near;
        there.then_some(uv)
    }
}

/// The plane of a wall on `s`: its own, or a net's tangent plane at its domain's middle where
/// the whole net lies within `zone` of it, as far as the wall takes it (`reach`, its face's
/// [`scx_brep::Face::net_reach`]), by its control points ([`Plane::holds_over`]). `None` for any
/// other wall.
fn wall_plane(s: &Surface, reach: Option<Extent2d>, zone: f64) -> Option<Plane> {
    let net = match s {
        Surface::Plane(p) => return Some(*p),
        Surface::Nurbs(net) => net,
        _ => return None,
    };
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| net.knot_vector(axis).domain().mid());
    let uv = Point2::new(u, v);
    let n = Vec3::from(s.normal(uv, [Approach::Above; 2])?);
    let hint = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let plane = Plane::new(Frame::new(s.point(uv), n, hint)?);
    (plane.holds_over(net, &reach?, Length::from_mm(zone))).then_some(plane)
}

/// One wall's whole cut of the host: the part it is made in, the tool taken away, and the net
/// both have the wall on, where it is on one.
struct WallCut {
    part: Brep,
    away: Brep,
    net: Option<Surface>,
}

/// A wall's net as carried on for its cut, with what that owes; `None` for a wall on no net.
type CarriedNet = Option<(Surface, Vec<Owed>)>;

impl WallCut {
    /// Wall `w` of `body` cut by `away`, whose one face on the plane through `at` square to `axis`
    /// is no farther than `reach` from `at`: on the wall's net, where it is on one
    /// ([`wall_on_net`], whose `None` and errors these are), with what that owes. `w` is `None` on a
    /// plain rod, which has no wall yet.
    fn new(
        body: &Brep,
        w: Option<FaceId>,
        away: Brep,
        plane: (Point3, Vec3),
        reach: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Self, Vec<Owed>)>, GrooveTipError> {
        if let Some(w) = w {
            let Some(surface) = body.face(w).map(scx_brep::Face::surface) else {
                return Ok(None);
            };
            if matches!(surface, Surface::Nurbs(_)) {
                return wall_on_net(body, w, surface, &away, plane, reach, budget, cx);
            }
        }
        let part = body.clone();
        let net = None;
        Ok(Some((Self { part, away, net }, Vec::new())))
    }
}

/// Wall `w` of `body`, on the net `surface`, and the tool `away`'s face on the plane through
/// `at` square to `axis`, both put on that net carried on past its sides ([`extend_sides`],
/// ruled: a flat net's straight sides go on straight) as far as the tool goes. The tool's face
/// keeps its edges, and is turned round where the net's normal is the other way. With what the
/// net owes. `None` where the net is not carried on over the tool's whole face, or an edge of
/// the tool does not lie on it to within what the edge records.
///
/// # Errors
///
/// [`GrooveTipError::Boolean`] where the budget or a stop ends the writing.
fn wall_on_net(
    body: &Brep,
    w: FaceId,
    surface: &Surface,
    away: &Brep,
    (at, axis): (Point3, Vec3),
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(WallCut, Vec<Owed>)>, GrooveTipError> {
    let zone = body.resolution().zone().mm();
    let mut caps = on_plane(away, at, axis, zone);
    let (Some(cap), None) = (caps.next(), caps.next()) else {
        return Ok(None);
    };
    let Some(cap) = away.face(cap) else {
        return Ok(None);
    };
    let Surface::Plane(flat) = cap.surface() else {
        return Ok(None);
    };
    // no corner of the tool's face is farther from `at`, a point of the wall, than its side
    let side = 2.0 * reach * (1.0 + super::MARGIN);
    let Ok(ExtendedSides {
        surface: net,
        to,
        owed,
        ..
    }) = extend_sides(surface, ContinueAs::Ruled, side)
    else {
        return Ok(None);
    };
    let mut draft = body.edit();
    let laid = draft.edit_face(w, |r| r.surface = net.clone());
    let (Some(()), Ok((part, _)), Some(normal)) = (
        laid,
        draft.finish(cx.doc),
        net.normal(to.mid(), [Approach::Above; 2]),
    ) else {
        return Ok(None);
    };
    let turned = Vec3::from(normal).dot(Vec3::from(flat.frame().z())) < 0.0;
    let loops: Vec<Vec<_>> = cap
        .loops()
        .map(|lp| {
            let uses = lp.uses().map(|u| (u.record().edge, u.record().sense));
            let mut uses: Vec<_> = uses.collect();
            if turned {
                uses.reverse();
                for (_, s) in &mut uses {
                    *s = s.reversed();
                }
            }
            uses
        })
        .collect();
    let mut draft = away.edit();
    // a line that leans over the net has no exact form on it, its poles being rounded: it is fitted,
    // within what its edge records already (row `PF7393`)
    let (doc, proofs, stop) = (cx.doc, cx.settings.proofs, cx.stop);
    let loops = match draft.fitted_loops(&net, &loops, &[], doc, proofs, budget, stop) {
        Ok((loops, fitted)) if fitted.iter().all(|u| u.raise.is_none()) => loops,
        Ok(_) => return Ok(None),
        Err(e) => return super::host_seam::cut_short(&e, budget, cx).map_or(Ok(None), Err),
    };
    let on_it = |uv: Point2| to.contains_point(uv, 0.0);
    let inside = loops.iter().flat_map(|lp| &lp.uses).all(|u| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            on_it(curve.point(interval.min())) && on_it(curve.point(interval.max()))
        }
        UseGeom::Point(uv) => on_it(*uv),
    });
    if !inside {
        return Ok(None);
    }
    let laid = draft.edit_face(cap.id(), |r| {
        r.surface = net.clone();
        if turned {
            r.sides.reverse();
        }
        r.loops = loops;
    });
    let (Some(()), Ok((away, _))) = (laid, draft.finish(cx.doc)) else {
        return Ok(None);
    };
    let cut = WallCut {
        part,
        away,
        net: Some(net),
    };
    Ok(Some((cut, owed)))
}

/// The direction square to `host`, a torus, a cylinder or a net, at its point nearest `p`, either
/// way; `None` for another kind, or where `p` is on its axis.
///
/// # Errors
///
/// The search's on a net, [`GrooveTipError::HostFoot`].
fn off_host(
    host: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, GrooveTipError> {
    let across = |f: &Frame| {
        let (q, z) = (p - f.origin(), Vec3::from(f.z()));
        q - z * q.dot(z)
    };
    let g = match host {
        Surface::Torus(t) => {
            let Some(out) = across(t.frame()).normalized() else {
                return Ok(None);
            };
            (p - t.frame().origin()) - out.as_vec() * t.major().mm()
        }
        Surface::Cylinder(c) => across(c.frame()),
        // perf: one search a piece of the rim
        Surface::Nurbs(_) => {
            let near = host
                .invert(p, None, None, budget, stop)
                .map_err(GrooveTipError::HostFoot)?;
            let n = host.normal(near.foot().at, [Approach::Above; 2]);
            return Ok(n.map(Vec3::from));
        }
        _ => return Ok(None),
    };
    Ok(g.normalized().map(scx_num::vector3d::UnitVec3::as_vec))
}

/// `chamfer`'s made faces from the part's own rim edges alone. The rim the slab adds to a wall is
/// an edge of the host ([`Origin::Face`] in `cut`), and a bevel along it is no piece of the host.
fn from_rims(cut: &Changes, chamfer: &mut Changes) {
    let added = |o: &Origin| match o {
        Origin::Edge(e) => cut
            .edges
            .origins(*e)
            .is_some_and(|from| !from.iter().any(|x| matches!(x, Origin::Edge(_)))),
        _ => false,
    };
    for (_, from) in &mut chamfer.faces.created {
        *from = scx_brep::Origins::new(from.iter().copied().filter(|o| !added(o)).collect());
    }
}

/// Whether `made`'s distances are held at every station along its edge.
fn held(made: &MadeFace) -> bool {
    use scx_surface::blend::Size;
    made.blend
        .rolled()
        .is_some_and(|b| matches!(b.size(), Size::Setbacks(_)) || b.size().from_edge())
}

/// The solid of `body` that `host` bounds, by itself, its ids and its voids kept; `None` where it is
/// the only one. The walls' cuts are made on it, so that they meet no other solid of the body.
///
/// # Errors
///
/// [`GrooveTipError::OtherSolid`] where the body does not come apart there.
// perf: a count of the solids on a body of one
fn isolated(body: &Brep, host: FaceId, cx: &Cx<'_>) -> Result<Option<Brep>, GrooveTipError> {
    if body.lumps().count() < 2 {
        return Ok(None);
    }
    let picked: Vec<RegionId> = body.face(host).map_or_else(Vec::new, |f| {
        FaceSide::BOTH
            .into_iter()
            .map(|side| f.shell(side).region())
            .filter(|r| r.is_solid())
            .map(scx_brep::Region::id)
            .collect()
    });
    let &[picked] = picked.as_slice() else {
        return Err(GrooveTipError::OtherSolid);
    };
    let (alone, _) = body
        .part(&[picked], cx.doc)
        .map_err(|_| GrooveTipError::OtherSolid)?;
    Ok(Some(alone))
}

/// The faces of `body` on the plane through `at` square to `n`.
fn on_plane(body: &Brep, at: Point3, n: Vec3, zone: f64) -> impl Iterator<Item = FaceId> + '_ {
    body.faces()
        .filter(move |f| match f.surface() {
            Surface::Plane(p) => {
                Vec3::from(p.frame().z()).cross(n).length() <= SAME_AXIS
                    && (p.frame().origin() - at).dot(n).abs() <= zone
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
}

/// The half-space on the `n` side of the plane through `at` square to `n`, as a block
/// holding every point within `reach` of `at` on that side.
///
/// # Errors
///
/// The block's, [`GrooveTipError::Tool`].
fn half_space(
    at: Point3,
    n: Vec3,
    reach: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, GrooveTipError> {
    let defect = || GrooveTipError::Tool(MakeError::Defect(scx_make::Defect::PlaneFrame));
    let hint = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let square = Frame::new(at, n, hint).ok_or_else(defect)?;
    let (x, y) = (Vec3::from(square.x()), Vec3::from(square.y()));
    // twice the reach and a margin on each side (the reach is a box's corner distance)
    let side = 2.0 * reach * (1.0 + super::MARGIN);
    let corner = at - x * (side / 2.0) - y * (side / 2.0);
    let frame = Frame::new(corner, n, x).ok_or_else(defect)?;
    let size = Length::from_mm(side);
    Ok(cx
        .metered(budget, |cx| block(&frame, [size; 3], cx))
        .map_err(GrooveTipError::Tool)?
        .body)
}

/// The loops of `body`'s faces on the wall, each its edges: on its net `net` as carried on
/// ([`wall_on_net`]), or without one on the plane through `at` square to `axis`.
fn wall_loops(
    body: &Brep,
    net: Option<&Surface>,
    (at, axis): (Point3, Vec3),
    zone: f64,
) -> Vec<Vec<EdgeId>> {
    let faces: Vec<FaceId> = match net {
        Some(net) => body
            .faces()
            .filter(|f| f.surface() == net)
            .map(scx_brep::Face::id)
            .collect(),
        None => on_plane(body, at, axis, zone).collect(),
    };
    faces
        .into_iter()
        .filter_map(|f| body.face(f))
        .flat_map(|f| {
            f.loops()
                .map(|lp| lp.uses().map(|u| u.edge().id()).collect())
                .collect::<Vec<_>>()
        })
        .collect()
}

/// The one of `loops` that runs through `point`, a point of the groove's rim good to `within`:
/// the wall's whole rim on the host cut by that wall alone. A loop runs through it where an edge
/// it shares with a face on `host` passes it to within both accuracies, by the curve's
/// certified nearest point.
///
/// # Errors
///
/// [`GrooveTipError::RimLoop`] where none does or more than one, or with the search's cause.
fn rim_loop(
    body: &Brep,
    loops: &[Vec<EdgeId>],
    host: &Surface,
    (point, within): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, GrooveTipError> {
    let mut through = Vec::new();
    for edges in loops {
        for &e in edges {
            let on_host = |f: &FaceId| body.face(*f).is_some_and(|f| f.surface() == host);
            let Some(edge) = body.edge(e) else { continue };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            if !faces_of(body, e).iter().any(on_host) {
                continue;
            }
            let near = curve
                .invert_within(point, Some(interval), budget, stop)
                .map_err(|e| GrooveTipError::RimLoop(Some(e)))?;
            if near.is_inside() && near.foot().distance <= within + accuracy(body, edge) {
                through.push(edges);
                break;
            }
        }
    }
    match through.as_slice() {
        &[one] => Ok(one.clone()),
        _ => Err(GrooveTipError::RimLoop(None)),
    }
}

/// The warning that the bevel whose faces on `body` are `bevel` ran on round the host and
/// closed on itself, or `None` where it did not: its rail on `host` (the edges between the two)
/// ends nowhere, each vertex of it joining as many of its edges as go on. A bevel that met
/// the other one has a rail that stops at the meeting. So the cut itself says which happened,
/// on the edges that are left. The closing point is the rail's nearest to the walls' bisector,
/// the plane through `at` with normal `side`, on the edge it is on.
// perf: a walk over the edges, and 257 points of each rail edge where the rail closes
fn closure(
    body: &Brep,
    bevel: &[FaceId],
    host: &Surface,
    side: Vec3,
    at: Point3,
) -> Option<Warning> {
    let on_host = |f: &FaceId| body.face(*f).is_some_and(|f| f.surface() == host);
    let mut rail = Vec::new();
    let mut ends: Vec<VertexId> = Vec::new();
    for edge in body.edges() {
        let faces = faces_of(body, edge.id());
        if faces.iter().any(|f| bevel.contains(f)) && faces.iter().any(on_host) {
            rail.push(edge.id());
            ends.extend([edge.start().id(), edge.end().id()]);
        }
    }
    let meets = |v: &VertexId| ends.iter().filter(|&x| x == v).count();
    if ends.iter().any(|v| meets(v) % 2 == 1) {
        return None;
    }
    let (edge, (_, point)) = rail
        .iter()
        .filter_map(|&e| Some((e, least(body, e, |p| (p - at).dot(side))?)))
        .min_by(|a, b| a.1.0.total_cmp(&b.1.0))?;
    Some(closes_at(Entity::Edge(edge), point))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::boolean;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};

    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Torus;

    use super::*;
    use scx_brep::RegionId;

    /// A ball's net of radius `big`, its poles along `z` and its seam towards `x`.
    fn ball_net(big: f64, z: Vec3, x: Vec3) -> Surface {
        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let at = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let ball = scx_make::sphere(&at, Length::from_mm(big), &mut plain.cx(&doc)).unwrap();
        let twin = scx_bodyq::nurbs_twin(&ball.body, &[]).unwrap().body;
        let net = twin.faces().next().unwrap().surface().clone();
        assert!(poled(&net));
        net
    }

    /// The planes of a groove along `y` whose root is `za` up, its walls `half` radians off upright: a
    /// point of both, each wall's normal into its material, the bisector's, and the size its bevels run
    /// round a ball of radius `big` from. There the rim is the cut of a plane `za sin(half)` off the
    /// centre, so its farthest point from the bisector is `asin(za sin(half) / big) + half` round.
    fn groove_planes(big: f64, za: f64, half: f64) -> (Point3, [Vec3; 2], Vec3, f64) {
        let (sn, c) = fmath::sin_cos(half);
        let axes = [Vec3::new(c, 0.0, -sn), Vec3::new(-c, 0.0, -sn)];
        let star = big * (fmath::asin(za * sn / big) + half);
        (Point3::new(0.0, 0.0, za), axes, Vec3::X, star)
    }

    /// The bevels of a groove in a ball's own net run round from the size they do in closed form, told a
    /// millionth of it either side, whichever wall is first and wherever the net's poles and seam are.
    #[test]
    fn the_size_bevels_run_round_from_is_read_off_the_net() {
        let turns = [
            (Vec3::Z, Vec3::X),
            (Vec3::Z, Vec3::Y),
            (Vec3::X, Vec3::Y),
            (Vec3::Y, Vec3::X),
            (Vec3::new(0.3, 0.5, 0.8), Vec3::new(1.0, 0.2, 0.0)),
            (Vec3::new(0.005, 0.0, 1.0), Vec3::Y),
        ];
        let grooves = [
            (0.2, 0.09),
            (0.615, 0.09),
            (0.7, 0.35),
            (0.8, 0.8),
            (0.6, 0.02),
        ];
        for big in [0.1, 10.0, 1e4] {
            for (z, x) in turns {
                let net = ball_net(big, z, x);
                for (za, half) in grooves {
                    let (at, [a0, a1], n, star) = groove_planes(big, za * big, half);
                    for share in [0.5, 0.99, 1.0 - 1e-6, 1.0 + 1e-6, 1.01, 1.3] {
                        for (axes, n) in [([a0, a1], n), ([a1, a0], -n)] {
                            let got = run_round(&net, at, axes, n, share * star, &mut |_| Ok(()));
                            let case = format!("{big} {z:?} {za} {half} {share}");
                            assert_eq!(got.unwrap(), share > 1.0, "{case}");
                        }
                    }
                }
            }
        }
    }

    /// The reading of the net ends at the allowance and at a stop, wherever on the way they come.
    #[test]
    fn the_net_is_read_for_what_is_paid() {
        let net = ball_net(10.0, Vec3::Z, Vec3::X);
        let (at, axes, n, star) = groove_planes(10.0, 6.15, 0.09);
        let run = |limit: u64, polls: usize| {
            let mut budget = Budget::new(limit);
            let mut left = polls;
            let out = run_round(&net, at, axes, n, 0.9 * star, &mut |units| {
                left = left.checked_sub(1).ok_or(InsertError::Stopped)?;
                Ok(budget.charge(units as u64)?)
            });
            (out, budget.used(), polls - left)
        };
        let (whole, work, polls) = run(u64::MAX, usize::MAX);
        assert!(!whole.unwrap());
        // at least each point of the grid and each step along both rims
        assert!(work as usize > 33 * 33 + 2 * 60 * 18, "{work}");
        assert!(run(work, polls).0.is_ok());
        for limit in 0..work {
            let out = run(limit, usize::MAX).0;
            assert!(matches!(out, Err(InsertError::Exhausted(_))), "{limit}");
        }
        for at in 0..polls {
            let out = run(u64::MAX, at).0;
            assert!(matches!(out, Err(InsertError::Stopped)), "{at}");
        }
    }

    /// Where the mitre keeps the chamfer this step builds nothing and has no report: its reading of the
    /// net is noted in the scratch, so the blend's report states it, and it is under the call's limit.
    #[test]
    fn a_reading_that_builds_nothing_is_still_charged() {
        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mm = Length::from_mm;
        let mut cx = plain.cx(&doc);
        let ball = scx_make::sphere(&Frame::WORLD, mm(10.0), &mut cx).unwrap();
        let (sn, c) = fmath::sin_cos(5f64.to_radians());
        let mut slab = |at: Point3, z: Vec3, x: Vec3| {
            let at = Frame::new(at, z, x).unwrap();
            let sides = [mm(40.0), mm(30.0), mm(40.0)];
            block(&at, sides, &mut cx).unwrap().body
        };
        let walls = [
            slab(
                Point3::new(-40.0 * c, -15.0, 6.15 + 40.0 * sn),
                Vec3::new(sn, 0.0, c),
                Vec3::new(c, 0.0, -sn),
            ),
            slab(
                Point3::new(0.0, -15.0, 6.15),
                Vec3::new(-sn, 0.0, c),
                Vec3::new(c, 0.0, sn),
            ),
        ];
        let [a, b] = &walls;
        let cut = boolean(a, b, BooleanOp::Intersect, &mut cx).unwrap().body;
        let body = boolean(&ball.body, &cut, BooleanOp::Subtract, &mut cx).unwrap();
        let round = body
            .body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)));
        let round = round.unwrap().id();
        let body = scx_bodyq::nurbs_twin(&body.body, &[]).unwrap().body;
        let rim = |e: &scx_brep::Edge<'_>| {
            let on = e.fins().filter(|f| f.face == round).count();
            on == 1 && e.fins().count() == 2
        };
        let asks = [BlendAsk {
            edges: body.edges().filter(rim).map(scx_brep::Edge::id).collect(),
            size: crate::Size::Chamfer(crate::Chamfer::Equal(mm(0.9))),
            section: scx_surface::blend::Section::Chord,
        }];
        let run = |limit: u64| {
            let settings = Settings::new()
                .with_geometry_promotion_disabled(true)
                .with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let opts = BlendOptions::default();
            let made = crate::groove_tip::chamfer_closing_groove(&body, &asks, &opts, &mut cx);
            (made.map(|made| made.is_some()), scratch.charged())
        };
        let (made, work) = run(u64::MAX);
        assert!(!made.unwrap());
        // at least each point of the grid and each step along both rims
        assert!(work as usize > 33 * 33 + 2 * 60 * 18, "{work}");
        assert!(run(work).0.is_ok());
        let short = run(work - 1).0;
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
    }

    /// A warning on the whole body reaches the result of the step after it: on the same region or
    /// shell where the result still has it, else on the outside region.
    #[test]
    fn a_warning_of_the_whole_body_is_carried() {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let ring = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::torus(&ring, mm(35.0), mm(10.0), &mut cx).unwrap();
        let (changes, body) = (Changes::made(&made.body), &made.body);
        let shell = Entity::Shell(body.shells().next().unwrap().id());
        let outside = Entity::Region(RegionId::OUTSIDE);
        let on = |entity| Warning {
            entity,
            kind: scx_brep::op::WarningKind::Sampled {
                owed: Owed::EditPairs,
            },
        };
        let said = [on(outside), on(shell)];
        assert_eq!(carried(&said, None, &changes, body), said);
        let other = Some(Operand::from_raw(1));
        assert_eq!(carried(&said, other, &changes, body), [on(outside); 2]);
    }

    /// The torus's lower half: its flat face is a ring whose two loops, the circles of radius
    /// 45 and 25, have nested boxes, so a point of the inner circle lies in the outer one's box
    /// too. Each circle's point picks its own loop whichever comes first; a point on neither
    /// (between them, in the outer's box) picks none, and a loop listed twice is ambiguous.
    #[test]
    fn the_rims_loop_is_the_one_through_it_in_any_order() {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let ring = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let whole = scx_make::torus(&ring, mm(35.0), mm(10.0), &mut cx)
            .unwrap()
            .body;
        let mut budget = Budget::unlimited();
        let upper = half_space(Point3::ORIGIN, Vec3::Z, 60.0, &mut budget, &mut cx).unwrap();
        let half = booled(&whole, &upper, BooleanOp::Subtract, &mut budget, &mut cx).unwrap();
        let body = half.body;
        let host = whole.faces().next().unwrap().surface().clone();
        let mut loops = wall_loops(&body, None, (Point3::ORIGIN, Vec3::Z), 1e-5);
        assert_eq!(loops.len(), 2);
        let on = |r: f64| Point3::new(r * 0.6, r * 0.8, 0.0);
        let boxed = |edges: &[EdgeId], p: Point3| {
            let holds = |&e: &EdgeId| {
                let b = body.edge(e).unwrap().bounding_box().unwrap();
                b.contains_point(p, 1e-5)
            };
            edges.iter().any(holds)
        };
        assert!(loops.iter().all(|l| boxed(l, on(25.0))));
        for _ in 0..2 {
            let mut pick = |loops: &[Vec<EdgeId>], r: f64| {
                rim_loop(&body, loops, &host, (on(r), 1e-5), &mut budget, &stop)
            };
            let (inner, outer) = (pick(&loops, 25.0).unwrap(), pick(&loops, 45.0).unwrap());
            assert_ne!(inner, outer);
            for (edges, r) in [(&inner, 25.0), (&outer, 45.0)] {
                for &e in edges {
                    let p = middle(&body, e).unwrap();
                    assert!(((p - Point3::ORIGIN).length() - r).abs() < 1e-5, "{p:?}");
                }
            }
            assert_eq!(pick(&loops, 30.0), Err(GrooveTipError::RimLoop(None)));
            let twice = [inner.clone(), inner];
            assert_eq!(pick(&twice, 25.0), Err(GrooveTipError::RimLoop(None)));
            loops.reverse();
        }
    }

    /// Row `PF7141`: a wall's chamfer is a part to be united, and its net, as it is stored before
    /// the union, keeps every crease of its rim. On slits turned by 0.01 and 0.001 degrees, half 5, at
    /// 0.99 of `s*`: bent as a chamfer asked by itself is, the nets have none of the creases counted
    /// here (and at 0.01 the union is refused). That an edit of a net leaves the creases it stores is
    /// `a_crease_a_net_stores_stays_one` in scx-surface.
    #[test]
    fn a_walls_chamfer_keeps_its_creases_until_the_union() {
        use scx_num::cert::Proofs;
        use scx_nurbs::Approach;
        use scx_surface::Definition;
        use scx_surface::blend::BlendNet;

        // at how many knots the net's normals part by more than rounding, 1e-6: the turns are 2.5e-6
        // to 2.3e-5, and what a sampled knot shows is under 4e-7
        let parts = |n: &BlendNet| -> usize {
            let inner = n.spans().iter().skip(1).map(|s| s.along().min());
            inner
                .filter(|&t| {
                    let normal = |side, tau| {
                        let j = n.net().jet::<1>([t, tau], [side, Approach::Above]).unwrap();
                        let v = |a, b| Vec3::from_array(j.get(a, b).unwrap());
                        v(1, 0).cross(v(0, 1)).normalized().unwrap().as_vec()
                    };
                    let at = |tau| {
                        let [a, b] = [Approach::Below, Approach::Above].map(|x| normal(x, tau));
                        a.cross(b).length()
                    };
                    let most = [0.0, 0.5, 1.0].map(at).into_iter().fold(0.0, f64::max);
                    most > 1e-6
                })
                .count()
        };
        let nets = |surfaces: &[(Surface, crate::MadeBlend)]| -> Vec<BlendNet> {
            surfaces
                .iter()
                .map(|(s, _)| match s {
                    Surface::Procedural(p) => match p.definition() {
                        Definition::Blend(b) => b.base().clone(),
                        _ => panic!("no blend"),
                    },
                    _ => panic!("no net"),
                })
                .collect()
        };
        let lean = 5.0_f64.to_radians();
        let s = 0.99 * 16.15 * fmath::tan(lean);
        // The slit is always cut under Prove, whose rims have the turns, and each wall's creases are
        // counted, more first. (Under Sample the bevels' crossing is refused at 0.01 degrees, row
        // `PF6109`.)
        for (proofs, tilt, want) in [
            (Proofs::Prove, 0.01_f64, [2, 0]),
            (Proofs::Prove, 0.001, [3, 2]),
            (Proofs::Sample, 0.001, [3, 0]),
        ] {
            let tilt = tilt.to_radians();
            let doc = Document::default();
            let settings = Settings::new().with_proofs(Proofs::Prove);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut budget = Budget::unlimited();
            let ring = ring();
            let host = surface(&ring);
            let at = Point3::new(0.0, 0.0, 6.15);
            let ((sn, c), (st, ct)) = (fmath::sin_cos(lean), fmath::sin_cos(tilt));
            let into = [1.0, -1.0].map(|x| Vec3::new(x * c * ct, x * c * st, -sn));
            // the slit's air, on the tube's near side alone
            let mut half =
                |at: Point3, n: Vec3| half_space(at, n, 120.0, &mut budget, &mut cx).unwrap();
            let [a, b] = into.map(|n| half(at, -n));
            let near = half(Point3::new(0.0, -20.0, 0.0), Vec3::Y);
            let mut op =
                |a: &Brep, b: &Brep, op| booled(a, b, op, &mut budget, &mut cx).unwrap().body;
            let both = op(&a, &b, BooleanOp::Intersect);
            let wedge = op(&both, &near, BooleanOp::Intersect);
            let body = op(&ring, &wedge, BooleanOp::Subtract);
            let edges: Vec<EdgeId> = body
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&e| {
                    let on = faces_of(&body, e);
                    let flat =
                        |&f: &FaceId| matches!(body.face(f).unwrap().surface(), Surface::Plane(_));
                    on.iter().any(flat) && !on.iter().all(flat)
                })
                .collect();
            let g = super::super::groove(&body, &edges).unwrap();
            let [(w0, _), (w1, _)] = &g.walls;
            // each wall's own of the two normals
            let axes = [*w0, *w1].map(|w| {
                let wall = body.face(w).unwrap();
                let p = wall_plane(wall.surface(), wall.net_reach(), 1e-5).unwrap();
                let z = Vec3::from(p.frame().z());
                into.into_iter()
                    .find(|n| z.cross(*n).length() < 1e-9)
                    .unwrap()
            });
            let slit = Slit {
                body: &body,
                whole: &body,
                alone: None,
                rod: false,
                host: &host,
                tips: g.tips.map(|v| body.vertex(v).unwrap().point()),
                axes,
                n: (axes[0] - axes[1]).normalized().unwrap().as_vec(),
                reach: 120.0,
                zone: body.resolution().zone().mm(),
                walls: &g.walls,
            };
            let ask = BlendAsk {
                edges,
                size: crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(s))),
                section: scx_surface::blend::Section::Chord,
            };
            let opts = BlendOptions::default();
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = slit.united(&[ask], &opts, g.tips[0], &mut budget, &mut cx);
            let mut has: Vec<usize> = made
                .unwrap()
                .unwrap()
                .made_by
                .iter()
                .map(|(_, _, surfaces)| {
                    // every face of a wall's bevel lies on the wall's one net
                    let has: Vec<usize> = nets(surfaces).iter().map(&parts).collect();
                    assert!(has.iter().all(|&n| n == has[0]), "{has:?}");
                    has[0]
                })
                .collect();
            has.sort_unstable_by(|a, b| b.cmp(a));
            assert_eq!(has, want, "{proofs:?} {tilt}");
        }
    }

    /// Runs `f` with a context of its own.
    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(scx_num::cert::Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// The torus of radii 35 and 10 about z through (0, -35, 0): its tube runs along x at the
    /// origin.
    fn ring() -> Brep {
        let f = Frame::new(Point3::new(0.0, -35.0, 0.0), Vec3::Z, -Vec3::Y).unwrap();
        let mm = Length::from_mm;
        with_cx(|cx| scx_make::torus(&f, mm(35.0), mm(10.0), cx).unwrap().body)
    }

    fn surface(ring: &Brep) -> Surface {
        ring.faces().next().unwrap().surface().clone()
    }

    /// The wall through `at` with its normal `axis` into its material and the root along `root`,
    /// its whole rim the one through `on_rim`, read on `ring` cut by it.
    fn wall(ring: &Brep, at: Point3, axis: Vec3, root: Vec3, on_rim: Point3) -> Wall {
        let host = surface(ring);
        let mut budget = Budget::unlimited();
        let face = ring.faces().next().unwrap().id();
        with_cx(|cx| {
            let away = half_space(at, -axis, 120.0, &mut budget, cx).unwrap();
            // the wall is a plane: no face of the ring is asked for its net
            let cut = WallCut::new(ring, Some(face), away, (at, axis), 120.0, &mut budget, cx)
                .unwrap()
                .unwrap()
                .0;
            Wall::read(
                (Some(face), &cut),
                &host,
                (at, axis),
                (root, -Vec3::Z),
                (on_rim, 1e-6),
                &mut budget,
                cx,
            )
        })
        .unwrap()
    }

    /// One wall of the slit leaning `lean` radians from upright, its root along y through the
    /// tube at height 6.15.
    fn slit_wall(ring: &Brep, lean: f64) -> Wall {
        let (sn, c) = fmath::sin_cos(lean);
        let root = Point3::new(0.0, 0.0, 6.15);
        // the rim's point over the root, on the wall and the tube's section above (0, 0)
        let axis = Vec3::new(-c, 0.0, -sn);
        let (mut lo, mut hi) = (0.0, 9.0);
        let on = |k: f64| root + Vec3::new(-sn, 0.0, c) * k;
        for _ in 0..80 {
            let k = 0.5 * (lo + hi);
            let p = on(k);
            let across = fmath::hypot(p.x, p.y + 35.0) - 35.0;
            if fmath::hypot(across, p.z) < 10.0 {
                lo = k;
            } else {
                hi = k;
            }
        }
        wall(ring, root, axis, Vec3::Y, on(lo))
    }

    /// The slab a wall is cut by asks the part for its sides: one that ends within the tube is
    /// refused, and so is one that reaches the ring's far limb, which the same plane cuts too.
    /// The slab as sized is not.
    #[test]
    fn a_slab_that_misses_the_rim_or_takes_the_far_limb_is_refused() {
        let ring = ring();
        let host = surface(&ring);
        let lean = 5.0_f64.to_radians();
        let one = slit_wall(&ring, lean);
        let other = slit_wall(&ring, -lean);
        // the second wall leans the other way: its air is on the other side
        let other = Wall {
            frame: {
                let f = &other.frame;
                Frame::new(f.origin(), -Vec3::from(f.z()), Vec3::from(f.x())).unwrap()
            },
            ..other
        };
        let sized = || one.slab(&other, 1.2).unwrap();
        let cut = |slab: &Slab| {
            with_cx(|cx| {
                one.cut(&ring, &host, slab, &mut Budget::unlimited(), cx)
                    .map(|c| c.rim)
            })
        };
        let rim = cut(&sized()).unwrap();
        assert!(!rim.is_empty());
        let [x0, x1] = sized().x;
        // the rim spans the tube, 20 across: a slab over the middle half of it
        let narrow = Slab {
            x: [0.75 * x0 + 0.25 * x1, 0.25 * x0 + 0.75 * x1],
            ..sized()
        };
        // the ring's far limb is 70 along the root: its sides clear of the part, the slab whole
        let far = Slab {
            x: [x0 - 90.0, x1 + 90.0],
            ..sized()
        };
        for (what, slab) in [("narrow", narrow), ("far", far)] {
            assert_eq!(cut(&slab), Err(GrooveTipError::SlabSide), "{what}");
        }
    }

    /// The same bound on a rod: each foot's distance from the rim, straight along the wall and along
    /// the rod's section square to the rim, at 90 stations, for walls square to the rod and leaning
    /// up to 0.6 degrees. It is never passed, a square wall's is the exact error, and a wall
    /// along the rod gets none.
    #[test]
    fn the_rods_setback_bound_holds() {
        use scx_num::fmath::sin_cos;
        let mm = Length::from_mm;
        let host = Cylinder::new(Frame::WORLD, mm(10.0), Sense::Forward);
        let host = Surface::Cylinder(host.unwrap());
        let (w, o, d) = (0.7, 0.5, 3.0);
        for lean in [0.0, 1e-7, 1e-4, 1e-2] {
            let (sn, c) = sin_cos(lean);
            let n = Vec3::new(sn, 0.0, c);
            // the point of the plane n . x = d on the rod of radius m at angle phi
            let on = |m: f64, d: f64, phi: f64| {
                let (sp, cp) = sin_cos(phi);
                Point3::new(m * cp, m * sp, (d - sn * m * cp) / c)
            };
            let station = |p: Point3, phi: f64| {
                let far = |x: f64| (p - on(10.0, d, x)).length();
                let (mut lo, mut hi) = (phi - 0.05, phi + 0.05);
                for _ in 0..80 {
                    let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                    if far(a) < far(b) {
                        hi = b;
                    } else {
                        lo = a;
                    }
                }
                0.5 * (lo + hi)
            };
            // the length of the rod's section square to the rim there, out to `p`
            let along = |p: Point3, phi: f64| {
                let x = station(p, phi);
                let (from, step) = (on(10.0, d, x), 1e-6);
                let run = on(10.0, d, x + step) - on(10.0, d, x - step);
                let point = |z: f64| {
                    let mut y = x;
                    for _ in 0..8 {
                        let (sy, cy) = sin_cos(y);
                        let q = Point3::new(10.0 * cy, 10.0 * sy, z);
                        y -= (q - from).dot(run) / (Vec3::new(-sy, cy, 0.0) * 10.0).dot(run);
                    }
                    let (sy, cy) = sin_cos(y);
                    Point3::new(10.0 * cy, 10.0 * sy, z)
                };
                let at = |i: i32| point(from.z + (p.z - from.z) * f64::from(i) / 64.0);
                (0..64).map(|i| (at(i + 1) - at(i)).length()).sum::<f64>()
            };
            let mut off = 0.0_f64;
            for i in 0..90 {
                let phi = f64::from(i) * core::f64::consts::PI / 45.0;
                let p = on(10.0 - o, d + w, phi);
                let (sp, cp) = sin_cos(phi);
                let foot = p - n * w;
                let on_wall = (foot - on(10.0, d, station(foot, phi))).length();
                let on_rod = along(Point3::new(10.0 * cp, 10.0 * sp, p.z), phi);
                off = off.max((on_wall - 1.0).abs()).max((on_rod - 1.0).abs());
            }
            let at = Point3::new(0.0, 0.0, d / c);
            let bound = setback_error(&host, (at, n), [w, o], 1.0).unwrap();
            assert!(off <= bound + 1e-9, "lean {lean}: {off} past {bound}");
            // two moves of the rod's radius by the lean, the offset's own, and 1e-9 of rounding
            assert!(
                bound <= off + 31.0 * lean + 1e-9,
                "lean {lean}: {bound}, {off}"
            );
        }
        let along = setback_error(&host, (Point3::ORIGIN, Vec3::X), [w, o], 1.0);
        assert_eq!(along, None);
    }

    /// The bound on one offset's setbacks against the setbacks themselves: each foot's distance from
    /// the rim in its station's section, straight along the wall and along the torus, at 90 stations, for walls at heights up to
    /// where the tube turns over and leans up to 0.6 degrees. It is never passed; and a wall the
    /// rim or the feet's path can be tangent to gets no bound at all.
    #[test]
    fn the_setback_bound_holds_up_to_the_turn_over() {
        use scx_num::fmath::{asin as sin_angle, hypot, sin_cos};
        let mm = Length::from_mm;
        let host = Torus::new(Frame::WORLD, mm(35.0), mm(10.0), Sense::Forward);
        let host = Surface::Torus(host.unwrap());
        let (w, o) = (0.7, 0.5);
        let mut worst = 0.0_f64;
        for z in [0.0, 5.0, 8.0, 8.7] {
            for lean in [0.0, 1e-7, 1e-4, 1e-2] {
                let (sn, c) = sin_cos(lean);
                // the material above the wall: the rim's tube turns over above it
                let n = Vec3::new(sn, 0.0, c);
                let at = Point3::new(0.0, 0.0, z);
                // the point of the plane n . x = d on the tube of radius m, outside, at angle phi
                let on = |m: f64, d: f64, phi: f64| {
                    let (sp, cp) = sin_cos(phi);
                    let mut h = d / c;
                    for _ in 0..60 {
                        let out = 35.0 + (m * m - h * h).sqrt();
                        h = (d - sn * out * cp) / c;
                    }
                    let out = 35.0 + (m * m - h * h).sqrt();
                    Point3::new(out * cp, out * sp, h)
                };
                let d = z * c;
                // the station of the rim whose section holds `p`: its nearest point
                let station = |p: Point3, phi: f64| {
                    let far = |x: f64| (p - on(10.0, d, x)).length();
                    let (mut lo, mut hi) = (phi - 0.05, phi + 0.05);
                    for _ in 0..80 {
                        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                        if far(a) < far(b) {
                            hi = b;
                        } else {
                            lo = a;
                        }
                    }
                    0.5 * (lo + hi)
                };
                // the length of the torus's section square to the rim there, out to `p`
                let along = |p: Point3, phi: f64| {
                    let x = station(p, phi);
                    let (from, step) = (on(10.0, d, x), 1e-6);
                    let run = on(10.0, d, x + step) - on(10.0, d, x - step);
                    let tube = |q: Point3| sin_angle(q.z / 10.0);
                    let (v0, v1) = (tube(from), tube(p));
                    let point = |v: f64| {
                        let ((sv, cv), mut y) = (sin_cos(v), x);
                        for _ in 0..8 {
                            let ((sy, cy), out) = (sin_cos(y), 35.0 + 10.0 * cv);
                            let q = Point3::new(out * cy, out * sy, 10.0 * sv);
                            let turn = Vec3::new(-out * sy, out * cy, 0.0);
                            y -= (q - from).dot(run) / turn.dot(run);
                        }
                        let ((sy, cy), out) = (sin_cos(y), 35.0 + 10.0 * cv);
                        Point3::new(out * cy, out * sy, 10.0 * sv)
                    };
                    let at = |i: i32, of: i32| point(v0 + (v1 - v0) * f64::from(i) / f64::from(of));
                    let chords = |of: i32| -> f64 {
                        (0..of).map(|i| (at(i + 1, of) - at(i, of)).length()).sum()
                    };
                    (4.0 * chords(64) - chords(32)) / 3.0
                };
                let mut feet = Vec::new();
                for i in 0..90 {
                    let phi = f64::from(i) * core::f64::consts::PI / 45.0;
                    let p = on(10.0 - o, d + w, phi);
                    let ring = Point3::new(p.x, p.y, 0.0) - Point3::ORIGIN;
                    let ring = Point3::ORIGIN + ring * (35.0 / hypot(p.x, p.y));
                    let foot = p - n * w;
                    feet.push((foot - on(10.0, d, station(foot, phi))).length());
                    feet.push(along(ring + (p - ring) * (10.0 / (10.0 - o)), phi));
                }
                let bound = setback_error(&host, (at, n), [w, o], 1.0);
                let off = feet.iter().map(|f| (f - 1.0).abs()).fold(0.0, f64::max);
                // 46 is how far out the wall is met, so how much the lean moves it there
                let clear = z + w + 46.0 * lean < 9.5;
                assert_eq!(bound.is_some(), clear, "z {z} lean {lean}: {bound:?}");
                if let Some(b) = bound {
                    assert!(off <= b + 1e-9, "z {z} lean {lean}: {off} past {b}");
                    worst = worst.max(b - off);
                }
            }
        }
        assert!(worst > 0.0);
        // on a parallel the bound is the error itself
        let level = |z: f64| {
            let at = Point3::new(0.0, 0.0, z);
            setback_error(&host, (at, Vec3::Z), [w, o], 1.0)
        };
        assert!(level(8.7).is_some() && level(8.9).is_none() && level(10.0).is_none());
    }

    /// One offset kept round a rim is its distance only where the rim's section stays the same:
    /// on a wall square to the ring's axis, not on one that leans, however little, nor on one that
    /// holds the axis or misses it by less than the zone. A chamfer held at every station holds on
    /// any wall.
    #[test]
    fn one_offset_holds_its_distance_on_a_parallel_alone() {
        let ring = ring();
        let host = surface(&ring);
        let (s, zone) = (1.2, 1e-5);
        let size = crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(s)));
        let chamfer = |body: &Brep, edges: Vec<EdgeId>| {
            let ask = BlendAsk {
                edges,
                size: size.clone(),
                section: scx_surface::blend::Section::Chord,
            };
            let done =
                with_cx(|cx| crate::insert::blend_with(body, &[ask], &BlendOptions::default(), cx));
            done.unwrap().made
        };
        // the ring's upper half taken off, its outer rim chamfered: a parallel, one offset
        let mut budget = Budget::unlimited();
        let flat = with_cx(|cx| {
            let upper = half_space(Point3::ORIGIN, Vec3::Z, 120.0, &mut budget, cx).unwrap();
            booled(&ring, &upper, BooleanOp::Subtract, &mut budget, cx)
                .unwrap()
                .body
        });
        let loops = wall_loops(&flat, None, (Point3::ORIGIN, Vec3::Z), zone);
        let outer = Point3::new(0.0, 10.0, 0.0);
        let rim = rim_loop(
            &flat,
            &loops,
            &host,
            (outer, 1e-6),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        let one = chamfer(&flat, rim);
        assert!(!one.is_empty() && !one.iter().any(held), "{one:?}");
        let square = wall(&ring, Point3::ORIGIN, -Vec3::Z, Vec3::Y, outer);
        assert!(holds(&host, square.plane(), &one, s, zone));
        let offsets = |m: &MadeFace| {
            let b = m.blend.rolled().unwrap();
            let scx_surface::blend::Size::Offsets(r) = b.size() else {
                panic!("{:?}", b.size());
            };
            let r = r.map(Length::mm);
            // the wall's first
            let host_first = b.supports()[0].surface() == &host;
            if host_first { [r[1], r[0]] } else { r }
        };
        let kept_at = offsets(&one[0]);
        let off = |at: Point3, n: Vec3| setback_error(&host, (at, n), kept_at, s);
        let exact = off(Point3::ORIGIN, -Vec3::Z);
        assert!(exact.is_some_and(|d| d < 1e-9), "{exact:?} {kept_at:?}");

        for (what, at, n, kept) in [
            (
                "leaning 1e-9",
                Point3::ORIGIN,
                Vec3::new(1e-9, 0.0, -1.0),
                true,
            ),
            (
                "leaning 1e-5",
                Point3::ORIGIN,
                Vec3::new(1e-5, 0.0, -1.0),
                false,
            ),
            (
                "leaning 5 degrees",
                Point3::ORIGIN,
                Vec3::new(0.0872, 0.0, -0.9962),
                false,
            ),
            ("holding the axis", Point3::ORIGIN, Vec3::X, false),
            (
                "a zone off the axis",
                Point3::new(zone, 0.0, 0.0),
                Vec3::X,
                false,
            ),
        ] {
            let n = n.normalized().unwrap().as_vec();
            assert_eq!(
                holds(&host, (at, n), &one, s, zone),
                kept,
                "{what}: {:?}",
                off(at, n)
            );
        }

        // the slit's own wall, which leans 5 degrees: its rim is held at every station (row
        // PF1992), one closed edge on the whole ring as well as three links on the slit's part
        let lean = 5.0_f64.to_radians();
        let slit = slit_wall(&ring, lean);
        let rim_of = |body: &Brep, budget: &mut Budget| {
            let (at, axis) = (slit.frame.origin(), -Vec3::from(slit.frame.z()));
            with_cx(|cx| {
                let away = half_space(at, -axis, 120.0, budget, cx).unwrap();
                let cut = booled(body, &away, BooleanOp::Subtract, budget, cx)
                    .unwrap()
                    .body;
                let loops = wall_loops(&cut, None, (at, axis), zone);
                let rim = rim_loop(&cut, &loops, &host, slit.on_rim, budget, cx.stop).unwrap();
                (cut, rim)
            })
        };
        let (cut, rim) = rim_of(&ring, &mut budget);
        let whole = chamfer(&cut, rim);
        assert!(!whole.is_empty() && whole.iter().all(held), "{whole:?}");
        assert!(holds(&host, slit.plane(), &whole, s, zone));
        let air = |lean: f64, cx: &mut Cx<'_>, budget: &mut Budget| {
            let (sn, c) = fmath::sin_cos(lean);
            let n = Vec3::new(c, 0.0, sn);
            half_space(slit.frame.origin(), n, 120.0, budget, cx).unwrap()
        };
        let part = with_cx(|cx| {
            let one = air(lean, cx, &mut budget);
            let two = air(core::f64::consts::PI - lean, cx, &mut budget);
            let wedge = booled(&one, &two, BooleanOp::Intersect, &mut budget, cx).unwrap();
            booled(&ring, &wedge.body, BooleanOp::Subtract, &mut budget, cx)
                .unwrap()
                .body
        });
        let (cut, rim) = rim_of(&part, &mut budget);
        let stations = chamfer(&cut, rim);
        assert!(
            !stations.is_empty() && stations.iter().all(held),
            "{stations:?}"
        );
        assert!(holds(&host, slit.plane(), &stations, s, zone));
    }

    /// Option F trims the two chamfers on the walls' bisector, which holds only where that
    /// plane mirrors the host: off it the two bevels cross the plane in different curves and
    /// the trim leaves a step. So a slit turned about z on the case lab's torus (tube 10 about z
    /// through (0, -35, 0)) or on its rod along x is trimmed by the union, at 15 and 20 degrees as
    /// at a hundredth; only the untilted slit is trimmed on the bisector.
    #[test]
    fn a_tilted_slit_is_not_trimmed_on_the_bisector() {
        let mm = Length::from_mm;
        let ring = Frame::new(Point3::new(0.0, -35.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let rod = Frame::new(Point3::new(-40.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let torus = Surface::Torus(Torus::new(ring, mm(35.0), mm(10.0), Sense::Forward).unwrap());
        let cylinder = Surface::Cylinder(Cylinder::new(rod, mm(10.0), Sense::Forward).unwrap());
        for (tilt, mirrored) in [(0.0_f64, true), (0.01, false), (15.0, false), (20.0, false)] {
            let (sn, c) = fmath::sin_cos(tilt.to_radians());
            // the bisector's normal, x turned about z; the root's tip on y turned the same
            let (n, tip) = (Vec3::new(c, sn, 0.0), Point3::new(-6.0 * sn, 6.0 * c, 8.0));
            for host in [&torus, &cylinder] {
                let got = mirrors(host, n, tip, 90.0, 1e-5);
                assert_eq!(got, mirrored, "{tilt} {host:?}");
            }
        }
    }

    /// The bisector mirrors the host only as far as no point of its image leaves the host by
    /// more than the zone: turned 1e-5 rad off the torus's axis or off a plane through it, or off
    /// square to the rod or its axis, the far points leave it by tens of zones (35 sin(2e-5) =
    /// 7e-4 on the torus's major circle), though the cosine between the two directions is 1 to
    /// 5e-11. A plane beside the centre moves the image by twice its offset.
    #[test]
    fn a_bisector_turned_or_beside_the_centre_is_no_mirror() {
        let mm = Length::from_mm;
        let (sn, c) = fmath::sin_cos(1e-5);
        let at = Point3::new(3.0, -2.0, 1.0);
        let on = |z: Vec3, x: Vec3| Frame::new(at, z, x).unwrap();
        let torus = Torus::new(on(Vec3::Z, Vec3::X), mm(35.0), mm(10.0), Sense::Forward);
        let rod = Cylinder::new(on(Vec3::Z, Vec3::X), mm(10.0), Sense::Forward);
        let hosts = [
            Surface::Torus(torus.unwrap()),
            Surface::Cylinder(rod.unwrap()),
        ];
        for host in &hosts {
            for (n, turned) in [
                (Vec3::Z, Vec3::new(sn, 0.0, c)),
                (Vec3::X, Vec3::new(c, 0.0, sn)),
            ] {
                assert!(mirrors(host, n, at, 60.0, 1e-5), "{n:?} {host:?}");
                assert!(
                    !mirrors(host, turned, at, 60.0, 1e-5),
                    "{turned:?} {host:?}"
                );
            }
            for (off, ok) in [(4e-6, true), (6e-6, false)] {
                let beside = at + Vec3::X * off;
                assert_eq!(
                    mirrors(host, Vec3::X, beside, 60.0, 1e-5),
                    ok,
                    "{off} {host:?}"
                );
            }
        }
        // along the axis a rod is its own image at any offset, a torus is not
        let along = at + Vec3::Z * 6e-6;
        let got = hosts
            .each_ref()
            .map(|h| mirrors(h, Vec3::Z, along, 60.0, 1e-5));
        assert_eq!(got, [false, true]);
    }

    /// Row `PF6337`: a torus's net is read by its control points: the plane its ring starts on,
    /// and the one its tube starts on, mirror it; the same plane 6e-6 aside, or turned 1e-5, does
    /// not (as the torus itself), nor one that mirrors the torus but not the net's start.
    #[test]
    fn a_net_is_mirrored_where_every_point_of_it_is() {
        let mm = Length::from_mm;
        let at = Point3::new(3.0, -2.0, 1.0);
        let ring = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let torus = Torus::new(ring, mm(35.0), mm(10.0), Sense::Forward).unwrap();
        // its parameters count turns
        let turn = Extent1d::new(0.0, 1.0).unwrap();
        let whole = Extent2d::from_intervals(turn, turn);
        let net = torus.to_nurbs(&whole).unwrap();
        let host = Surface::Nurbs(std::sync::Arc::new(net));
        assert!(rings(&host));
        let (sn, c) = fmath::sin_cos(1e-5);
        for (n, p, mirror) in [
            (Vec3::Y, at, true),
            (Vec3::Z, at, true),
            (Vec3::Y, at + Vec3::Y * 4e-6, true),
            (Vec3::Y, at + Vec3::Y * 6e-6, false),
            (Vec3::new(sn, c, 0.0), at, false),
            (Vec3::new(0.6, 0.8, 0.0), at, false),
        ] {
            assert_eq!(mirrors(&host, n, p, 60.0, 1e-5), mirror, "{n:?} {p:?}");
        }
        // and the same ring where its net says that it repeats, one way or both
        let net = torus.to_nurbs(&whole).unwrap();
        let one = net.with_period(ParamAxis::V).unwrap();
        assert!(rings(&Surface::from(one.clone())));
        assert!(rings(&Surface::from(
            one.with_period(ParamAxis::U).unwrap()
        )));
        let half = Extent1d::new(0.0, 0.5).unwrap();
        let part = Extent2d::from_intervals(half, turn);
        let arc = torus.to_nurbs(&part).unwrap();
        assert!(!rings(&Surface::Nurbs(std::sync::Arc::new(arc))));
    }

    /// Review 1292P: a point whose side is not known counts as whichever crosses most, round the end.
    #[test]
    fn the_crossings_of_a_closed_run_are_never_counted_short() {
        let run = |s: &str| {
            let side = |c| match c {
                '+' => Some(true),
                '-' => Some(false),
                _ => None,
            };
            most_crossings(&s.chars().map(side).collect::<Vec<_>>())
        };
        for (s, n) in [
            ("++--", 2),
            ("+0--", 2),
            ("0+--", 2),
            ("0+--0", 4),
            ("+0+-", 4),
            ("+-+-", 4),
            ("--+--+", 4),
            ("+00+", 2),
            ("+++", 0),
        ] {
            assert_eq!(run(s), Some(n), "{s}");
        }
        assert_eq!(run("000"), None);
    }

    /// Review 1292P: an end of the rod is past a bound with all of itself: a flat one leaning by its
    /// plane over the whole section, a net by its middle too, wherever its edges are.
    #[test]
    fn an_end_stands_clear_with_all_of_it() {
        let rod = Straight {
            at: Point3::ORIGIN,
            z: Vec3::X,
            r: 10.0,
            ring: Vec::new(),
        };
        let past = |s: &Surface| rod.past(s, [-30.0, 30.0]);
        let flat = |x: f64, lean: f64| {
            let (sn, c) = fmath::sin_cos(lean);
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::new(c, sn, 0.0), Vec3::Z);
            Surface::Plane(Plane::new(frame.unwrap()))
        };
        assert!(past(&flat(31.0, 0.0)) && past(&flat(-31.0, 0.0)));
        assert!(!past(&flat(29.0, 0.0)));
        // leaning 0.2 it comes back by 10 tan 0.2, 2.03
        assert!(past(&flat(32.1, 0.2)) && !past(&flat(31.9, 0.2)));
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let dented = |middle: f64| {
            let at = |i: usize, j: usize| {
                let x = if (i, j) == (1, 1) { middle } else { 40.0 };
                [x, 12.0 * (i as f64 - 1.0), 12.0 * (j as f64 - 1.0)]
            };
            let points = (0..9).map(|k| at(k / 3, k % 3)).collect();
            let net = Net::new(3, 3, points).unwrap();
            let net = NurbsSurface::<3>::new(knots(), knots(), net, None).unwrap();
            Surface::Nurbs(std::sync::Arc::new(net))
        };
        assert!(past(&dented(35.0)) && !past(&dented(-20.0)));
    }

    /// Row `PF6375`: a rod's net is read as straight, its line the rod's axis. A cone's is not, nor half
    /// a rod's, nor a ring's; nor a rod's with one control point past the zone, along it or across.
    #[test]
    fn a_net_is_straight_where_every_row_of_it_is_the_first_moved() {
        let mm = Length::from_mm;
        let at = Point3::new(3.0, -2.0, 1.0);
        let axis = Vec3::new(0.36, 0.48, 0.8);
        let frame = Frame::new(at, axis, Vec3::X).unwrap();
        let long = Extent1d::new(-40.0, 40.0).unwrap();
        let over = |round| Extent2d::from_intervals(round, long);
        let on = |net: NurbsSurface<3>| Surface::Nurbs(std::sync::Arc::new(net));
        let rod = Cylinder::new(frame, mm(10.0), Sense::Forward).unwrap();
        // a rod's parameter round is a length, a torus's counts turns
        let round = 2.0 * core::f64::consts::PI * 10.0;
        let net = rod.to_nurbs(&over(Extent1d::new(0.0, round).unwrap()));
        let net = net.unwrap();
        let read = Straight::read(&on(net.clone()), 1e-5).unwrap();
        // the same where the net says that it repeats
        let repeats = net.clone().with_period(ParamAxis::U).unwrap();
        let same = Straight::read(&on(repeats), 1e-5).unwrap();
        assert_eq!((same.at, same.z, same.r), (read.at, read.z, read.r));
        assert!(read.z.cross(axis).length() < 1e-12, "{:?}", read.z);
        assert!((read.at - at).cross(axis).length() < 1e-9, "{:?}", read.at);
        // its control points are the square's about the circle
        assert!((read.r - 200.0_f64.sqrt()).abs() < 2e-5, "{}", read.r);
        assert!(!rings(&on(net.clone())));

        let half = Extent1d::new(0.0, round / 2.0).unwrap();
        let part = rod.to_nurbs(&over(half)).unwrap();
        assert!(Straight::read(&on(part), 1e-5).is_none());
        let turn = Extent1d::new(0.0, 1.0).unwrap();
        let ring = Torus::new(frame, mm(35.0), mm(10.0), Sense::Forward).unwrap();
        let ring = ring.to_nurbs(&Extent2d::from_intervals(turn, turn));
        assert!(Straight::read(&on(ring.unwrap()), 1e-5).is_none());

        // a middle control point of the far row, moved
        for (way, by, straight) in [
            (axis, 5e-6, true),
            (axis, 2e-5, false),
            (axis.cross(Vec3::X), 5e-6, true),
            (axis.cross(Vec3::X), 2e-5, false),
        ] {
            let points = net.points();
            let (rows, cols) = (points.nrows(), points.ncols());
            // the far row across, wherever the net has it, one step round from its first
            let k = if rows > cols {
                2 * cols - 1
            } else {
                (rows - 1) * cols + 1
            };
            let mut moved = points.points().to_vec();
            let off = way.normalized().unwrap().as_vec() * by;
            moved[k] = (Point3::from(moved[k]) + off).to_array();
            let moved = net.with_points(Net::new(rows, cols, moved).unwrap());
            let got = Straight::read(&on(moved.unwrap()), 1e-5);
            assert_eq!(got.is_some(), straight, "{way:?} {by}");
        }
    }

    /// A wall's net is flat where all of it lies in the zone of its middle's tangent plane: one
    /// corner of four lifted by `d` tilts that plane, and each corner stands `d / 4` off it.
    #[test]
    fn a_wall_net_is_flat_only_within_the_zone() {
        for (lift, flat) in [(0.0, true), (3.9e-5, true), (4.1e-5, false), (1e-3, false)] {
            let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [0.0, 0.0, 5.0],
                [0.0, 20.0, 5.0],
                [30.0, 0.0, 5.0],
                [30.0, 20.0, 5.0 + lift],
            ];
            let points = Net::new(2, 2, points).unwrap();
            let net = NurbsSurface::new(line(), line(), points, None).unwrap();
            let wall = Surface::Nurbs(std::sync::Arc::new(net));
            let over = |to: f64| Extent2d::from_bounds(0.0, 0.0, to, to);
            assert_eq!(wall_plane(&wall, over(1.0), 1e-5).is_some(), flat, "{lift}");
            // run on to twice its knots, a twist stands nine times as far off
            let on = wall_plane(&wall, over(2.0), 1e-5).is_some();
            assert_eq!(on, lift == 0.0, "{lift}, run on");
        }
    }
}
