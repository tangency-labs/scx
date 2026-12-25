// Written for solidcorex. Apache-2.0.
//! Option F on a torus, and on a rod once row `PF1992` lands (rows `PF6268`, `PF6270`; ruling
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
//! torus (the dispatch in [`super::chamfer_closing_groove`]; a cylinder is read here too, for
//! when a rod's whole-rim chamfer holds its setbacks, row `PF1992`), its walls analytic
//! planes meeting in a concave root. Every other face of the part is the blend's business
//! inside `C_w` (a rod's end discs).
//!
//! A rim whose chamfer keeps one offset where its faces' angle changes along it is refused
//! ([`GrooveTipError::NotHeld`]), never built short (row `PF1992`).
//!
//! The union asks no pair of its result, and on many turned slits the full check leaves the torus
//! against a bevel undecided, most of all where the bevels run round: a body made by it owes the
//! pair ([`scx_num::cert::Owed::EditPairs`], row `PF7435`).
//!
//! Cost: a block and an extruded slab a wall, two equal chamfers of a closed rim, five
//! Booleans by the union; two blocks a wall and the bisector, two chamfers, eight Booleans on the
//! bisector; on one allowance.

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, Warning, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, Operand, Origin, RegionId,
    Tracked, VertexId,
};
use scx_make::{MakeError, Span, block, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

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
    let [(w0, rim0), (w1, rim1)] = &g.walls;
    let (Some(&e0), Some(&e1)) = (rim0.first(), rim1.first()) else {
        return Ok(None);
    };
    let (Some(m0), Some(m1)) = (middle(body, e0), middle(body, e1)) else {
        return Ok(None);
    };
    // each wall a plane, its normal into its material, the other wall's rim on its outer
    // side (the root is concave)
    let mut planes = [(Point3::ORIGIN, Vec3::ZERO); 2];
    for (k, (w, other)) in [(*w0, m1), (*w1, m0)].into_iter().enumerate() {
        let Some(Surface::Plane(p)) = body.face(w).map(|f| f.surface().clone()) else {
            return Ok(None);
        };
        let Some(out) = crate::chain::outward(body, w, Vec3::from(p.frame().z())) else {
            return Ok(None);
        };
        if (other - p.frame().origin()).dot(-out) >= -zone {
            return Ok(None);
        }
        if let Some(a) = planes.get_mut(k) {
            *a = (p.frame().origin(), -out);
        }
    }
    let [(_, a0), (_, a1)] = planes;
    // the bisector through the root, its normal towards wall 0's side
    let Some(n) = (a0 - a1)
        .normalized()
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let Some(reach) = body.bounding_box().map(|b| b.max_distance_to_point(t0)) else {
        return Ok(None);
    };
    // from here the plan applies: where it does not build, that is the answer
    let tip = g.tips[0];
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let slit = Slit {
        body,
        host: &host,
        tips: [t0, t1],
        axes: [a0, a1],
        n,
        reach,
        zone,
        walls: &g.walls,
    };
    // two trims of one law, chosen by the slit's shape: on the bisector where it mirrors the
    // host, by the union where it does not
    let mirrored = mirrors(&host, n, t0, reach, zone);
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

/// The slit option F is cut on.
struct Slit<'a> {
    body: &'a Brep,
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
            host,
            tips: [t0, _],
            axes: [a0, a1],
            n,
            reach,
            zone,
            walls: _,
        } = self;
        let Some(s) = crate::rim_cone::one_distance(asks, opts) else {
            return Ok(None);
        };
        let mut removals = Vec::with_capacity(2);
        let mut made_by = Vec::with_capacity(2);
        for ((axis, side), (_, rim)) in [(a0, n), (a1, -n)].into_iter().zip(self.walls) {
            let Some(&first) = rim.first() else {
                return Ok(None);
            };
            let (Some(at), Some(rim_edge)) = (middle(body, first), body.edge(first)) else {
                return Ok(None);
            };
            let within = accuracy(body, rim_edge);
            let away = half_space(t0, -axis, reach, budget, cx).map_err(|e| refused(e, tip, cx))?;
            let alone = booled(body, &away, BooleanOp::Subtract, budget, cx)
                .map_err(|e| refused(e, tip, cx))?
                .body;
            let loops = wall_loops(&alone, t0, axis, zone);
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
                crate::insert::blend_step(&alone, &[whole], opts, cx)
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
            removals.push(kept);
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
        let first =
            booled(body, r0, BooleanOp::Subtract, budget, cx).map_err(|e| refused(e, tip, cx))?;
        let second = booled(&first.body, r1, BooleanOp::Subtract, budget, cx)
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
            host,
            tips: [t0, t1],
            axes: [a0, a1],
            n,
            reach,
            zone,
            walls: _,
        } = self;
        let mut walls = Vec::with_capacity(2);
        for ((axis, side), (_, rim)) in [(a0, n), (a1, -n)].into_iter().zip(self.walls) {
            let Some(&first) = rim.first() else {
                return Ok(None);
            };
            let (Some(at), Some(rim_edge)) = (middle(body, first), body.edge(first)) else {
                return Ok(None);
            };
            let found = Wall::read(
                body,
                host,
                (t0, axis),
                (t1 - t0, if side == n { a1 } else { a0 }),
                (at, accuracy(body, rim_edge)),
                reach,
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
        let mut made_by = Vec::with_capacity(2);
        for ((wall, side, rim), slab) in walls.iter().zip([d0, d1]) {
            let cut = wall
                .cut(body, host, &slab, budget, cx)
                .map_err(|e| refused(e, tip, cx))?;
            let whole = BlendAsk {
                edges: cut.rim,
                size: ask.size.clone(),
                section: ask.section,
            };
            // the blend's own chamfer of the wall's whole rim
            let chamfered = cx.metered(budget, |cx| {
                crate::insert::blend_step(&cut.done.body, &[whole], opts, cx)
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
            made_by.push((*side, rim.first().copied(), surfaces));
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
        self.name_root(&united.body, &mut united.changes);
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
    fn name_root(&self, body: &Brep, changes: &mut Changes) {
        let [t0, t1] = self.tips;
        let plane = |f: FaceId| self.body.face(f).map(|f| f.surface().clone());
        let [(w0, _), (w1, _)] = self.walls;
        let (Some(p0), Some(p1)) = (plane(*w0), plane(*w1)) else {
            return;
        };
        let between = |b: &Brep, e: EdgeId| {
            let on = faces_of(b, e);
            let has = |p: &Surface| {
                on.iter()
                    .any(|&f| b.face(f).is_some_and(|f| f.surface() == p))
            };
            has(&p0) && has(&p1)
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

/// One wall of the groove: its plane, and its whole rim on the host cut by it alone.
struct Wall {
    /// The plane's frame: its origin at the groove's tip, x along the root, y into the other
    /// wall's material (the way the rim runs on below the root), z into the groove's air.
    frame: Frame,
    /// The whole rim's edges' curves in pieces.
    pieces: Vec<Piece>,
    /// A point of the groove's rim and how near it is good to.
    on_rim: (Point3, f64),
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
    /// the other wall's material on the side of `other`; its whole rim read on `body` cut by the
    /// wall's half-space alone.
    ///
    /// # Errors
    ///
    /// The block's, the Boolean's, and [`rim_loop`]'s.
    fn read(
        body: &Brep,
        host: &Surface,
        (at, axis): (Point3, Vec3),
        (root, other): (Vec3, Vec3),
        on_rim: (Point3, f64),
        reach: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Self, GrooveTipError> {
        let away = half_space(at, -axis, reach, budget, cx)?;
        let alone = booled(body, &away, BooleanOp::Subtract, budget, cx)?.body;
        let zone = body.resolution().zone().mm();
        let loops = wall_loops(&alone, at, axis, zone);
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
                let g = off_host(host, at).ok_or(GrooveTipError::RimLoop(None))?;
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
        let mut done = booled(body, &tool, BooleanOp::Subtract, budget, cx)?;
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
        let ran_out = |o: &scx_brep::Origins| sides.iter().any(|&s| o.contains(s));
        if done.changes.faces.created.iter().any(|(_, o)| ran_out(o)) {
            return Err(GrooveTipError::SlabSide);
        }
        let zone = body.resolution().zone().mm();
        let loops = wall_loops(&done.body, f.origin(), z, zone);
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
        Ok(Cut { done, rim })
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
                let Size::Offsets(r) = b.size() else {
                    return false;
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
/// torus in the rim's own section, as the blend measures them. `None` for another host, a torus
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
    let Surface::Torus(t) = host else {
        return None;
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
        _ => return false,
    };
    let turn = z.dot(n).abs().min(z.cross(n).length());
    2.0 * ((centre - at).dot(n).abs() + turn * far) <= zone
}

/// The direction square to the torus or cylinder `host` at its point nearest `p`; `None` for
/// another kind, or where `p` is on its axis.
fn off_host(host: &Surface, p: Point3) -> Option<Vec3> {
    let across = |f: &Frame| {
        let (q, z) = (p - f.origin(), Vec3::from(f.z()));
        q - z * q.dot(z)
    };
    let g = match host {
        Surface::Torus(t) => {
            let ring = across(t.frame()).normalized()?.as_vec() * t.major().mm();
            (p - t.frame().origin()) - ring
        }
        Surface::Cylinder(c) => across(c.frame()),
        _ => return None,
    };
    g.normalized().map(scx_num::vector3d::UnitVec3::as_vec)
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
        .is_some_and(|b| matches!(b.size(), Size::Setbacks(_) | Size::Chords(_)))
}

/// `warnings` of one part, on what each one's entity became in the union with `changes`: the
/// union's operand 0 (`None`), or the operand given, `out` its result. One on a face, an edge or a
/// vertex that did not reach the result is dropped with it; one on a region or a shell the
/// result does not have under that id is the whole body's, on the outside region.
pub(super) fn carried(
    warnings: &[Warning],
    from: Option<Operand>,
    changes: &Changes,
    out: &Brep,
) -> Vec<Warning> {
    fn became<I: Tracked>(k: &EntityChanges<I>, id: I, from: Option<Operand>) -> Vec<Entity> {
        let Some(from) = from else {
            return k.kept(id).into_iter().map(Into::into).collect();
        };
        let origin = Origin::Operand(from, id.into());
        let made = k.created.iter().filter(|(_, o)| o.contains(origin));
        let took = k.merged.iter().filter(|m| m.taken.contains(&origin));
        let on = |c: &&scx_brep::Coincidence<I>| c.operand == from && c.entity == id;
        let mut out: Vec<Entity> = made
            .map(|(y, _)| (*y).into())
            .chain(took.map(|m| m.survivor.into()))
            .chain(k.coincident.iter().filter(on).map(|c| c.onto.into()))
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }
    warnings
        .iter()
        .flat_map(|w| {
            let to = match w.entity {
                Entity::Face(f) => became(&changes.faces, f, from),
                Entity::Edge(e) => became(&changes.edges, e, from),
                Entity::Vertex(v) => became(&changes.vertices, v, from),
                Entity::Region(r) if from.is_none() && out.region(r).is_some() => vec![w.entity],
                Entity::Shell(s) if from.is_none() && out.shell(s).is_some() => vec![w.entity],
                Entity::Region(_) | Entity::Shell(_) => vec![Entity::Region(RegionId::OUTSIDE)],
            };
            to.into_iter().map(|entity| Warning {
                entity,
                kind: w.kind,
            })
        })
        .collect()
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

/// The loops of `body`'s faces on the plane through `at` square to `axis`, each its edges.
fn wall_loops(body: &Brep, at: Point3, axis: Vec3, zone: f64) -> Vec<Vec<EdgeId>> {
    on_plane(body, at, axis, zone)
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

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};

    use scx_num::frame::Sense;
    use scx_surface::{Cylinder, Torus};

    use super::*;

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
        let mut loops = wall_loops(&body, Point3::ORIGIN, Vec3::Z, 1e-5);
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
        with_cx(|cx| {
            Wall::read(
                ring,
                &host,
                (at, axis),
                (root, -Vec3::Z),
                (on_rim, 1e-6),
                120.0,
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
        let loops = wall_loops(&flat, Point3::ORIGIN, Vec3::Z, zone);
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
                let loops = wall_loops(&cut, at, axis, zone);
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
}
