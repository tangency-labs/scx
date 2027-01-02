// Written for solidcorex. Apache-2.0.
//! Whether a face whose edges lie on one another in pairs may be all of a closed surface.
//!
//! Two edges on each other prove something about the curves, not that the face between them has no
//! area. On a surface that closes up on itself the same loop bounds the strip of no width between
//! the two and all the rest: a ball bounded by its seam, written as two edges. On any other surface
//! the rest runs on to the surface's border or without end, and no loop of such pairs bounds it.

use std::collections::BTreeSet;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::invert::Inversion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_p21::part42::geom as file;
use scx_surface::{Aim, Surface, curve_surface_gap, same_surface};

use super::{CLOSED_KINDS, FileFace, FileFaces, Reading, Use};
use crate::SolidOrSheet;
use crate::geom;

/// The least angle (radians) between two sheets round an edge that tells which comes first.
const APART: f64 = 1e-3;

/// At how many places along a side of a patch its border is looked for.
const PLACES: usize = 9;

/// What the points of the two sides of a patch cost to work out, both ways.
const SIDES_COST: u64 = 4 * PLACES as u64;

/// A face at the middle of one of its edges: the point, the face's unit normal, and the unit
/// direction in the face away from the edge.
pub(super) struct Beside {
    pub at: Point3,
    pub up: UnitVec3,
    pub into: UnitVec3,
}

/// The sides of the loop's edges, each over its piece.
type Sides = Vec<(Curve, Extent1d)>;

impl Reading<'_> {
    /// Whether `face`, its one loop `own` the edges of `pairs`, each pair proved to lie on each
    /// other within the zone, may be all of a closed surface but the line they lie on. `true` also
    /// where that is not settled: the face then stays as the file has it.
    ///
    /// It is no such face where
    /// - its surface does not close up on itself, or is a tube no thicker than `thin`, whose every
    ///   part is as narrow as the wall ([`Self::closes_up`]);
    /// - the edges leave a strip between them and the loop runs round that
    ///   ([`Self::bounds_the_rest`]);
    /// - a face across one of the edges has another edge on the surface ([`Self::covered`]);
    /// - the faces across a pair would run through it there ([`Self::runs_through`]).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn may_be_whole(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        own: usize,
        pairs: &[(Use, u64)],
        thin: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> bool {
        self.whole(body, face, own, pairs, thin, budget, stop)
            .unwrap_or(true)
    }

    /// [`Self::may_be_whole`]; `None` where something could not be read here.
    #[allow(clippy::too_many_arguments)]
    fn whole(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        own: usize,
        pairs: &[(Use, u64)],
        thin: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        // The kind alone settles nearly every face.
        let read = self.surface(face.surface, budget, stop)?;
        if endless(geom::untrimmed(&read).0) {
            return Some(false);
        }
        let mut sides = Sides::new();
        for &((a, _), b) in pairs {
            for e in [a, b] {
                stop.check().ok()?;
                budget.charge(1).ok()?;
                sides.push(self.edge_span(e, budget, stop)?);
            }
        }
        if !self.closes_up(&read, &sides, thin, budget, stop)? {
            return Some(false);
        }
        let (mut strip, mut rest) = (false, false);
        for &((a, forward), b) in pairs {
            match self.bounds_the_rest(face, a, forward, b, budget, stop) {
                Some(true) => rest = true,
                Some(false) => strip = true,
                None => {}
            }
        }
        if rest && CLOSED_KINDS.contains(&face.kind.as_str()) {
            return Some(true);
        }
        if strip && !rest {
            return Some(false);
        }
        for &((a, forward), b) in pairs {
            for e in [a, b] {
                if self.covered(body, face, own, e, &sides, budget, stop)? {
                    return Some(false);
                }
            }
            // A face that leaves a strip between its edges does not lie along them.
            if !rest
                && self.runs_through(body, face, own, ((a, forward), b), budget, stop) == Some(true)
            {
                return Some(false);
            }
        }
        Some(true)
    }

    /// Whether the surface `read` may close up on itself, so that a face can be all of it. It does
    /// not where it runs on without end, or where a side of its patch has a point farther than the
    /// allowance from the side opposite, from the same side the other way round, and from `sides`:
    /// the edges of a face that is all of the patch run along such a border. A tube no thicker
    /// than `thin` is told as open.
    fn closes_up(
        &mut self,
        read: &file::Surface,
        sides: &Sides,
        thin: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let near = self.asm.allowance();
        let surf = match geom::untrimmed(read).0 {
            file::Surface::Sphere { .. } => return Some(true),
            file::Surface::Torus { minor_radius, .. }
            | file::Surface::DegenerateTorus { minor_radius, .. } => {
                return Some(2.0 * minor_radius > thin);
            }
            file::Surface::Revolution { profile, axis } => {
                return closes_round(profile, axis, near, thin);
            }
            // The patch itself: read as a ball, a piece of one would be the whole.
            file::Surface::BSpline(b) => {
                let poles = b.points.len() * b.points.first().map_or(0, Vec::len);
                stop.check().ok()?;
                budget.charge(poles as u64).ok()?;
                if thin_tube(b, thin) {
                    return Some(false);
                }
                Surface::Nurbs(std::sync::Arc::new(geom::nurbs(b).ok()?.with_periods()))
            }
            other => {
                let mut rec = geom::Recognize {
                    accuracy: scx_num::units::Accuracy::ZERO,
                    kind: geom::KIND,
                    rims: Vec::new(),
                    ends: geom::Ends::EACH,
                    hull: None,
                    budget: &mut *budget,
                    stop,
                };
                geom::surface(other, &mut rec).ok()?.0
            }
        };
        stop.check().ok()?;
        budget.charge(SIDES_COST).ok()?;
        let domain = surf.domain();
        let whole = |d: ParamDomain| match d {
            ParamDomain::Bounded(e) => Some((e, false)),
            ParamDomain::Periodic { period, base, .. } => {
                Some((Extent1d::new(base, base + period)?, true))
            }
            _ => None,
        };
        let (Some((u, round_u)), Some((v, round_v))) = (whole(domain.u), whole(domain.v)) else {
            return Some(false);
        };
        for (across, along, round, swap) in [(u, v, round_u, false), (v, u, round_v, true)] {
            if round {
                continue;
            }
            let side = |x: f64| -> [Point3; PLACES] {
                std::array::from_fn(|k| {
                    let t = k as f64 / (PLACES - 1) as f64;
                    let y = along.min() + t * along.length();
                    surf.point(if swap {
                        Point2::new(y, x)
                    } else {
                        Point2::new(x, y)
                    })
                })
            };
            let ends = [side(across.min()), side(across.max())];
            for (one, other) in [(&ends[0], &ends[1]), (&ends[1], &ends[0])] {
                for (k, &p) in one.iter().enumerate() {
                    let back = PLACES - 1 - k;
                    let met = [other.get(k), other.get(back), one.get(back)]
                        .into_iter()
                        .flatten()
                        .any(|&q| (p - q).length() <= near);
                    if !met && off(sides, p, near, budget, stop)? {
                        return Some(false);
                    }
                }
            }
        }
        Some(true)
    }

    /// Whether the face across `edge` of the loop `own` says that `face` is not all the rest of its
    /// surface: an edge of it leaves the lines of `sides`, and the rest would cover it. Either the
    /// other face lies on the same surface, or that edge joins it to a third face and is proved to
    /// lie on the surface within the allowance.
    #[allow(clippy::too_many_arguments)]
    fn covered(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        own: usize,
        edge: u64,
        sides: &Sides,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let Some(other) = body.across(edge, own).and_then(|k| body.faces.get(k)) else {
            return Some(false);
        };
        if other.entity == face.entity {
            return Some(false);
        }
        let same = self.one_surface(face, other, sides, budget, stop)?;
        let near = self.asm.allowance();
        let (first, over) = sides.first()?;
        let about = crate::assemble::box_over(first, *over)?;
        let mut on = None;
        for &(e, _) in other
            .loops
            .iter()
            .filter_map(|&l| body.loops.get(l))
            .flat_map(|l| &l.uses)
        {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            if !same && body.twice(e).is_none() {
                continue;
            }
            let Some((curve, pieces)) = self.edge_pieces(e, budget, stop) else {
                continue;
            };
            for over in pieces {
                let mid = curve.point(over.mid());
                if !off(sides, mid, near, budget, stop)? {
                    continue;
                }
                if same {
                    return Some(true);
                }
                if on.is_none() {
                    on = Some(self.made(face, about, budget, stop)?.0);
                }
                let Some(surf) = &on else {
                    continue;
                };
                // perf: one point tells for nearly every edge that it is not on the surface.
                let foot = surf.invert(mid, None, None, budget, stop).ok()?;
                if (surf.point(foot.into_foot().at) - mid).length() > near {
                    continue;
                }
                let aim = Aim::Against(near);
                let gap = curve_surface_gap(&curve, &over, surf, aim, budget, stop);
                if gap.ok().and_then(|g| g.exceeds(near)) == Some(false) {
                    return Some(true);
                }
            }
        }
        Some(false)
    }

    /// The `EDGE_CURVE`'s curve and the interval it runs over ([`Self::edge_span`]), or the two an
    /// edge over the joint of a closed spline has.
    fn edge_pieces(
        &mut self,
        edge: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Curve, Vec<Extent1d>)> {
        if let Some((curve, over)) = self.edge_span(edge, budget, stop) {
            return Some((curve, vec![over]));
        }
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        let read = self.curve(p.get(3)?.as_ref_id()?, budget, stop)?;
        let (curve, _) = geom::edge_curve(&read).ok()?;
        let ParamDomain::Bounded(whole) = curve.domain() else {
            return None;
        };
        let near = self.asm.allowance();
        if (curve.point(whole.min()) - curve.point(whole.max())).length() > near {
            return None;
        }
        let [a, z] = self.file_ends(edge)?;
        let ends = [self.vertex_at(a)?, self.vertex_at(z)?];
        let same = p.get(4)?.as_bool()?;
        let run = geom::trims::run(&read, &curve, ends, same, near, budget, stop);
        let [from, to] = if run.ok()?.same {
            ends
        } else {
            [ends[1], ends[0]]
        };
        let mut foot = |q: Point3| {
            let at = curve.invert_within(q, None, budget, stop).ok()?;
            Some(at.foot().at)
        };
        let (s, t) = (foot(from)?, foot(to)?);
        let ends = [from, to];
        if s <= t || (self.asm.over_the_gap(&curve, [s, t], ends, budget, stop)).ok()? {
            return None;
        }
        let pieces = [(s, whole.max()), (whole.min(), t)]
            .into_iter()
            .filter(|(lo, hi)| lo < hi)
            .filter_map(|(lo, hi)| Extent1d::new(lo, hi))
            .collect();
        Some((curve, pieces))
    }

    /// Whether the two faces are written on one surface, or on two that are one within the zone.
    fn one_surface(
        &mut self,
        a: &FileFace,
        b: &FileFace,
        sides: &Sides,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        if a.surface == b.surface {
            return Some(true);
        }
        let (curve, over) = sides.first()?;
        let near = crate::assemble::box_over(curve, *over)?;
        let [x, y] = [a, b].map(|f| self.made(f, near, budget, stop));
        let (Some((x, _)), Some((y, _))) = (x, y) else {
            return Some(false);
        };
        Some(same_surface(&x, &y, &near, self.asm.resolution()))
    }

    /// The surface of `face` near the box `near`, and whether its normal is turned.
    fn made(
        &mut self,
        face: &FileFace,
        near: scx_num::extent3d::Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Surface, bool)> {
        let read = self.surface(face.surface, budget, stop)?;
        let (basis, turned) = geom::untrimmed(&read);
        let mut rec = geom::Recognize {
            accuracy: scx_num::units::Accuracy::ZERO,
            kind: geom::KIND,
            rims: Vec::new(),
            ends: geom::Ends::EACH,
            hull: None,
            budget,
            stop,
        };
        let reach = geom::reaches(basis).then_some(near);
        let (surf, _) = geom::cornered(basis, &mut rec, &[], reach.as_ref()).ok()?;
        Some((surf, turned))
    }

    /// `face` at the middle of the piece of its edge `edge`, or at the point of it nearest `by`,
    /// which its loop with the bound sense `sense` runs forward where `forward`: the face lies left of its loop, seen against its
    /// normal (ISO 10303-42).
    pub(super) fn beside(
        &mut self,
        face: &FileFace,
        sense: bool,
        (edge, forward): Use,
        by: Option<Point3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Beside> {
        let (curve, [s, t], same) = self.edge_feet(edge, budget, stop)?;
        // The curve runs from the edge's start to its end where `same`; the loop runs the
        // edge's way where `forward`, and its bound's where the bound's sense is true.
        let along = (same == forward) == sense;
        let over = Extent1d::new(s.min(t), s.max(t))?;
        let mid = match by {
            Some(p) => match curve.invert_within(p, Some(&over), budget, stop).ok()? {
                Inversion::Inside(f) => f.at,
                Inversion::Outside(_) => return None,
            },
            None => over.mid(),
        };
        let jet = curve.jet::<1>(mid, Approach::Above);
        let (at, run) = (jet.point, if along { jet.d[0] } else { -jet.d[0] });
        let near = crate::assemble::box_over(&curve, over)?;
        let (surf, turned) = self.made(face, near, budget, stop)?;
        let uv = surf
            .invert(at, None, None, budget, stop)
            .ok()?
            .into_foot()
            .at;
        let normal = surf.normal(uv, [Approach::Above; 2])?;
        let up = if face.same_sense == turned {
            -normal
        } else {
            normal
        };
        let into = up.cross(run).normalized()?;
        Some(Beside { at, up, into })
    }

    /// Whether the faces joined to `face` edge by edge leave no border: every edge of theirs is
    /// used twice.
    fn closes(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let start = *face.loops.first()?;
        if let Some(&known) = self.joins.closed.get(&start) {
            return Some(known);
        }
        let mut pay = || {
            stop.check().ok()?;
            budget.charge(1).ok()
        };
        let (met, closed) = body.joined(start, &mut pay)?;
        for l in met {
            pay()?;
            self.joins.closed.insert(l, closed);
        }
        Some(closed)
    }

    /// Whether the faces across `pair`, the two uses of `own` that lie on each other, would run
    /// through `face` along them if it were all the rest of its surface. Round the line there are
    /// then four sheets, the two sides of `face` and the two others, each joined to the side its
    /// edge bounds. Two joined sheets that lie on either side of the two others cross them. In a
    /// solid, or a sheet that closes as one ([`Self::closes`]), the two others must also lie on one side of `face`: material on both sides of a sheet
    /// bounds nothing. Decided at the middle of the first edge, where a crossing is one; `None`
    /// where an angle is too small to tell.
    fn runs_through(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        own: usize,
        (first, second): (Use, u64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let sense = *face.loop_senses.first()?;
        let here = self.beside(face, sense, first, None, budget, stop)?;
        let (ahead, up): (Vec3, Vec3) = (*here.into, *here.up);
        let mut angles = [0.0; 2];
        for (angle, e) in angles.iter_mut().zip([first.0, second]) {
            let l = body.twice(e)?.into_iter().find(|&l| l != own)?;
            let lp = body.loops.get(l)?;
            let other = body.faces.get(lp.face)?;
            stop.check().ok()?;
            budget.charge(lp.uses.len() as u64).ok()?;
            let &on = lp.uses.iter().find(|(x, _)| *x == e)?;
            stop.check().ok()?;
            budget.charge(other.loops.len() as u64).ok()?;
            let k = other.loops.iter().position(|&x| x == l)?;
            let sense = *other.loop_senses.get(k)?;
            let there = self.beside(other, sense, on, Some(here.at), budget, stop)?;
            *angle = scx_num::fmath::atan2(there.into.dot(up), there.into.dot(ahead));
        }
        // The first edge's side of `face` lies at 0 and the second's at half a turn.
        let [a, b] = angles;
        let ahead = |x: f64| x.abs() < APART;
        let behind = |x: f64| std::f64::consts::PI - x.abs() < APART;
        let solid =
            self.body.kind == SolidOrSheet::Solid || self.closes(body, face, budget, stop)?;
        // A face that carries on along the other side of `face` crosses the other pair where the
        // two lie on one side, and they may not lie on either.
        if solid && (behind(a) && !behind(b) || ahead(b) && !ahead(a)) {
            return Some(true);
        }
        if [a, b].into_iter().any(|x| ahead(x) || behind(x)) {
            return None;
        }
        if (a > 0.0) != (b > 0.0) {
            return Some(solid);
        }
        ((a - b).abs() >= APART).then_some(a.abs() > b.abs())
    }
}

impl FileFaces {
    /// The loops of the faces joined edge by edge to that of loop `start`, and whether they leave no
    /// border. `pay` is asked before each loop, each bound of a face and each use is read, and every
    /// one of them is read once; its `None` ends the walk.
    pub(super) fn joined(
        &self,
        start: usize,
        pay: &mut impl FnMut() -> Option<()>,
    ) -> Option<(BTreeSet<usize>, bool)> {
        let mut seen = BTreeSet::from([start]);
        let mut faces = BTreeSet::new();
        let mut next = vec![start];
        let mut closed = true;
        while let Some(l) = next.pop() {
            pay()?;
            let lp = self.loops.get(l)?;
            // the other bounds of its face, listed once however many of them are met
            if faces.insert(lp.face) {
                for &m in self.faces.get(lp.face).map_or(&[][..], |f| &f.loops) {
                    pay()?;
                    if seen.insert(m) {
                        next.push(m);
                    }
                }
            }
            for &(e, _) in &lp.uses {
                pay()?;
                match self.twice(e) {
                    Some(two) => next.extend(two.into_iter().filter(|&m| seen.insert(m))),
                    None => closed = false,
                }
            }
        }
        Some((seen, closed))
    }
}

/// Whether a surface of this kind runs on without end, however it is trimmed.
fn endless(s: &file::Surface) -> bool {
    matches!(
        s,
        file::Surface::Plane { .. }
            | file::Surface::Cylinder { .. }
            | file::Surface::Cone { .. }
            | file::Surface::Extrusion { .. }
    )
}

/// Whether the turned `profile` may close up: it closes on itself within `near`, or both its ends
/// lie on the axis.
fn closes_round(profile: &file::Curve, axis: &file::Axis1, near: f64, thin: f64) -> Option<bool> {
    let (curve, _) = geom::edge_curve(profile).ok()?;
    let over = match curve.domain() {
        ParamDomain::Periodic { period, base, .. } => {
            let over = Extent1d::new(base, base + period)?;
            return Some(!within(&curve, over, thin)?);
        }
        ParamDomain::Bounded(over) => over,
        _ => return Some(false),
    };
    let [a, z] = [over.min(), over.max()].map(|t| curve.point(t));
    let at = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
    let along = (axis.direction)
        .map_or(Vec3::Z, |[x, y, z]| Vec3::new(x, y, z))
        .normalized()?;
    let from = at(axis.origin);
    let on = |p: Point3| (p - from).cross(*along).length() <= near;
    if (a - z).length() <= near {
        return Some(!within(&curve, over, thin)?);
    }
    Some(on(a) && on(z))
}

/// Whether all of `curve` over `over` lies in a box no longer than `thin` from corner to corner.
fn within(curve: &Curve, over: Extent1d, thin: f64) -> Option<bool> {
    let size = crate::assemble::box_over(curve, over)?;
    Some((size.max() - size.min()).length() <= thin)
}

/// Whether the patch of `b` is a tube no thicker than `thin`: every row of its points across it, one
/// way or the other, holds no two farther apart than that. Then so does every curve across it, where
/// the weights are those of the rows times those along them.
fn thin_tube(b: &file::BSplineSurface, thin: f64) -> bool {
    let apart = |p: &[f64; 3], q: &[f64; 3]| {
        let ([a, b, c], [x, y, z]) = (p, q);
        Vec3::new(a - x, b - y, c - z).length()
    };
    if let Some(w) = &b.weights {
        let at = |i: usize, j: usize| w.get(i).and_then(|r| r.get(j)).copied();
        let Some(first) = at(0, 0) else {
            return false;
        };
        for (i, row) in w.iter().enumerate() {
            for (j, &x) in row.iter().enumerate() {
                let (Some(p), Some(q)) = (at(i, 0), at(0, j)) else {
                    return false;
                };
                if (x * first - p * q).abs() > 1e-12 * (p * q).abs() {
                    return false;
                }
            }
        }
    }
    let near = |row: &mut dyn Iterator<Item = &[f64; 3]>| {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in row {
            for (k, &x) in p.iter().enumerate() {
                if let (Some(lo), Some(hi)) = (lo.get_mut(k), hi.get_mut(k)) {
                    (*lo, *hi) = (lo.min(x), hi.max(x));
                }
            }
        }
        apart(&hi, &lo) <= thin
    };
    let along = b.points.iter().all(|row| near(&mut row.iter()));
    let across = (0..b.points.first().map_or(0, Vec::len))
        .all(|k| near(&mut b.points.iter().filter_map(|row| row.get(k))));
    along || across
}

/// Whether `p` is farther than `near` from every one of `sides`.
fn off(sides: &Sides, p: Point3, near: f64, budget: &mut Budget, stop: &Stop) -> Option<bool> {
    for (curve, over) in sides {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let least = match curve.invert_within(p, Some(over), budget, stop).ok()? {
            Inversion::Inside(f) => (curve.point(f.at) - p).length(),
            Inversion::Outside(_) => [over.min(), over.max()]
                .map(|t| (curve.point(t) - p).length())
                .into_iter()
                .fold(f64::INFINITY, f64::min),
        };
        if least <= near {
            return Some(false);
        }
    }
    Some(true)
}
