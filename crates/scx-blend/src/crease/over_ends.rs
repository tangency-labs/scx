// Written for solidcorex. Apache-2.0.
//! Whether a convex blend's region may run on past an end of its edge that lies on several faces, for
//! the Boolean to cut it at each (row `PF13001`).
//!
//! **At the end.** Every other edge at the vertex has to be convex there, or smooth with neither face
//! bending out ([`convex_end`]). Each is read at its own end at the vertex: a wall that twists may be
//! convex in the middle of its edge and concave at this end.
//!
//! **Over the reach.** A convex end says nothing of what the walls do farther on, and the region takes
//! all that stands over its section. That is the stock of the picked edge and no more where the part
//! ends once along each line of the section: where no face there leans back over the section, so that
//! its outward normals turn no more than a quarter turn from the way out of the edge.
//! [`Reach::leaning`] proves that over the parts of a face that may stand over the section
//! ([`Surface::normal_past_over_paid`], an enclosure and no sample). A face that leans out by less than
//! would carry it half the coincidence over the whole of the part is taken as upright: a wall that a
//! round runs on into smoothly is upright where they meet.
//!
//! What the proof is asked of: every face at the vertex but the edge's own before the region is made,
//! and after the Boolean each face beyond those that it changed ([`Reach::strayed`]).

use core::f64::consts::FRAC_PI_2;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, CellSides, Changes, EdgeId, Face, FaceId, FaceSide, KeptIndex, UvSide, VertexId,
};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{NormalPast, PaidTrim, Surface, SurfaceError};

use super::past_plate::blocks;
use crate::opposite::pay;
use crate::plan::{Bend, Character, Plan};
use crate::room::touched;
use crate::{InsertError, Overflow, PlanError};

/// Where a blend's region that runs on past an end of its edge may stand: about its section, from the
/// middle of the edge on out past the end.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Reach {
    /// The end.
    pub(crate) vertex: VertexId,
    /// Its place, and the way out of the edge there, a unit.
    at: Point3,
    out: Vec3,
    /// A point `p` with `m . p > most` for one of these `(m, most)` is not in it.
    sides: [(Vec3, f64); 4],
    /// The part's tolerance.
    tol: f64,
    /// How far past a quarter turn from `out` a normal may stand, in radians.
    slack: f64,
}

/// The face's trim and the reach, as [`Surface::normal_past_over_paid`] asks them.
struct Over<'a> {
    reach: &'a Reach,
    surface: &'a Surface,
    trim: CellSides<'a>,
}

/// A step of a trim's answer: the stop polled and `n` units paid before it is read.
fn trim_step(budget: &mut Budget, stop: &Stop, n: u64) -> Result<(), SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    budget.charge(n).map_err(SurfaceError::Exhausted)
}

impl PaidTrim for Over<'_> {
    fn is_off(
        &mut self,
        cell: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        let clear = |(m, most): &(Vec3, f64)| {
            (self.surface.range_along(*m, cell)).is_some_and(|r| r.lo > *most)
        };
        if self.reach.sides.iter().any(clear) {
            return Ok(true);
        }
        let side = (self.trim).side_of_by(cell, |n| trim_step(budget, stop, n))?;
        Ok(side == Some(UvSide::Outside))
    }

    fn is_inside(
        &mut self,
        uv: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        let p = self.surface.point(uv).to_vec();
        if !(self.reach.sides.iter()).all(|(m, most)| m.dot(p) < *most) {
            return Ok(false);
        }
        let side = (self.trim).side_of_point_by(uv, |n| trim_step(budget, stop, n))?;
        Ok(side == Some(UvSide::Inside))
    }
}

impl Reach {
    /// The reach past the end `at` (the vertex `vertex`) of an edge of `body` that starts from
    /// `middle` there, `out` the unit way out of it, of a region whose section holds no point farther
    /// from the edge than the line through `feet`. `None` for a section with no width or
    /// a body with no box.
    pub(crate) fn new(
        body: &Brep,
        (vertex, at, middle): (VertexId, Point3, Point3),
        out: Vec3,
        feet: [Vec3; 2],
        tol: f64,
    ) -> Option<Self> {
        let square = |v: Vec3| v - out * v.dot(out);
        let [a, b] = feet.map(square);
        let across = Vec3::from((b - a).normalized()?);
        // the way from the edge to the line through the feet
        let depth = Vec3::from((a - across * a.dot(across)).normalized()?);
        let wide = a.length().max(b.length());
        let o = at.to_vec();
        let deep = a.dot(depth).max(b.dot(depth));
        // a wall that bulges between the edge and a foot carries the section past them by less than
        // its width
        let ends = [a.dot(across), b.dot(across), 0.0];
        let least = ends.into_iter().fold(f64::INFINITY, f64::min) - wide;
        let most = ends.into_iter().fold(f64::NEG_INFINITY, f64::max) + wide;
        let bx = body.bounding_box()?;
        let (mid, size) = (bx.mid(), bx.size());
        let far = (mid - at).dot(out)
            + 0.5 * (size.x * out.x.abs() + size.y * out.y.abs() + size.z * out.z.abs());
        let slack = 0.5 * tol / (far.max(0.0) + (at - middle).length() + wide);
        (slack.is_finite() && deep > 0.0).then_some(Self {
            vertex,
            at,
            out,
            tol,
            sides: [
                (depth, o.dot(depth) + deep + tol),
                (across, o.dot(across) + most + tol),
                (-across, -(o.dot(across) + least) + tol),
                (-out, -middle.to_vec().dot(out) + tol),
            ],
            slack,
        })
    }

    /// The first of `faces` not proved to stand nowhere over the section leaning back over it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn leaning(
        &self,
        body: &Brep,
        faces: impl IntoIterator<Item = FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        for id in faces {
            pay(budget, stop, 1)?;
            let proved = match body.face(id) {
                Some(f) => self.clears(f, budget, stop)?,
                None => false,
            };
            if !proved {
                return Ok(Some(id));
            }
        }
        Ok(None)
    }

    fn clears(&self, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        let [front, back] =
            [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid());
        if front == back {
            return Ok(false);
        }
        // the way out of the edge, as the surface's own normal is counted
        let out = if front { -self.out } else { self.out };
        let s = f.surface();
        if let Surface::Plane(_) = s
            && let Some(n) = s.normal(Point2::new(0.0, 0.0), [Approach::Above; 2])
            && n.as_vec().dot(out) >= -0.5 * self.slack
        {
            return Ok(true);
        }
        let read = f
            .read_region_within(budget, stop)
            .and_then(|()| f.uv_enclosure_within(budget, stop));
        let uv = match read {
            // the region is read: its box is kept
            Ok(uv) => uv.or_else(|| f.uv_box()),
            Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(false),
        };
        let Some(uv) = uv else {
            return Ok(false);
        };
        let mut over = Over {
            reach: self,
            surface: s,
            trim: f.cell_sides(),
        };
        match s.normal_past_over_paid(uv, out, FRAC_PI_2 + self.slack, &mut over, budget, stop) {
            Ok(found) => Ok(found == NormalPast::Nowhere),
            Err(SurfaceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        }
    }

    /// The first face of `body` the step's `changes` touched that is none of `known` and is not proved
    /// clear of the section past the end ([`Self::leaning`]; on the way to it the region is the blend
    /// itself, run over a hole's rim or not). A face of the step's input is read as every face of
    /// `body` it came from, `came`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn strayed(
        &self,
        body: &Brep,
        came: &CameFrom,
        known: &BTreeSet<FaceId>,
        changes: &Changes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        let mut asked = BTreeSet::new();
        for g in touched(changes) {
            pay(budget, stop, 1)?;
            for f in came.of(body, g) {
                pay(budget, stop, 1)?;
                if !known.contains(&f) {
                    asked.insert(f);
                }
            }
        }
        let mut past = self.clone();
        past.sides[3].1 = self.tol - self.at.to_vec().dot(self.out);
        past.leaning(body, asked, budget, stop)
    }
}

/// The faces of the body the steps began with that each face of a step's input came from, in that
/// body's order, read once for every question asked of the step. `None` where the input is that body.
pub(crate) struct CameFrom(Option<BTreeMap<FaceId, Vec<FaceId>>>);

impl CameFrom {
    /// `so_far`: the changes from `body` to the step's input, none where it is `body`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: a unit for each entry of `so_far`, each slot of `body`'s faces, one left
    /// empty too, and each face one went to, before it is read ([`blocks`]).
    pub(crate) fn read(
        body: &Brep,
        so_far: Option<&Changes>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let Some(c) = so_far else {
            return Ok(Self(None));
        };
        let index = c.faces.kept_index(|n| pay(budget, stop, n))?;
        let live = |i: u32| body.face(FaceId::from_raw(i)).map(Face::id);
        Self::over(body.face_slots(), live, &index, budget, stop)
    }

    /// The faces in `slots` slots, `live` the one in each, and where `index` says they went.
    fn over(
        slots: usize,
        mut live: impl FnMut(u32) -> Option<FaceId>,
        index: &KeptIndex<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut from: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for block in blocks(slots) {
            pay(budget, stop, block.len())?;
            for f in block.filter_map(&mut live) {
                for now in index.of(f) {
                    pay(budget, stop, 1)?;
                    from.entry(now).or_default().push(f);
                }
            }
        }
        Ok(Self(Some(from)))
    }

    fn of(&self, body: &Brep, g: FaceId) -> impl Iterator<Item = FaceId> + '_ {
        let (own, from) = match &self.0 {
            Some(from) => (None, from.get(&g).map_or(&[][..], Vec::as_slice)),
            None => (body.face(g).map(Face::id), &[][..]),
        };
        own.into_iter().chain(from.iter().copied())
    }

    /// The first face a step's `changes` touched that came from a face of `body` outside `ok`, named by
    /// that face: [`super::changed_off`]'s answer, from the index.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: a unit for each of `ok`, each face touched and each it came from.
    pub(crate) fn changed_off(
        &self,
        body: &Brep,
        ok: &[FaceId],
        changes: &Changes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        let mut allowed = BTreeSet::new();
        for f in ok {
            pay(budget, stop, 1)?;
            allowed.insert(*f);
        }
        for g in touched(changes) {
            pay(budget, stop, 1)?;
            for f in self.of(body, g) {
                pay(budget, stop, 1)?;
                if !allowed.contains(&f) {
                    return Ok(Some(f));
                }
            }
        }
        Ok(None)
    }
}

/// What meets at an end `v` of `edge`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Star {
    /// The other edges, in the order of their ids.
    pub(crate) edges: Vec<EdgeId>,
    /// The first face the edge ends on, in the order of those edges.
    pub(crate) first: FaceId,
    /// The faces the edge ends on: every face there but its own two.
    pub(crate) ends: BTreeSet<FaceId>,
}

/// The other edges and faces at the end `v` of `edge`; `None` where it ends on no face.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each edge there and each of their fins, before it is read.
pub(crate) fn star(
    body: &Brep,
    edge: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Star>, InsertError> {
    pay(budget, stop, 1)?;
    let (Some(e), Some(x)) = (body.edge(edge), body.vertex(v)) else {
        return Ok(None);
    };
    let mut own = BTreeSet::new();
    for f in e.fins() {
        pay(budget, stop, 1)?;
        own.insert(f.face);
    }
    let (mut edges, mut ends, mut first) = (Vec::new(), BTreeSet::new(), None);
    for e in x.edges() {
        pay(budget, stop, 1)?;
        for f in e.fins() {
            pay(budget, stop, 1)?;
            if !own.contains(&f.face) {
                first = first.or(Some(f.face));
                ends.insert(f.face);
            }
        }
        if e.id() != edge {
            edges.push(e.id());
        }
    }
    Ok(first.map(|first| Star { edges, first, ends }))
}

/// The faces the region of `chain`'s blend of `edge`, on the faces `own`, may change whatever
/// they do past an end ([`Reach::strayed`]): those, the faces at its `ends`, which are asked before it is
/// made, and one a rail leaves its face onto, which it runs past by design.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each overflow of the plan, and [`star`]'s.
pub(crate) fn known(
    body: &Brep,
    plan: &Plan,
    (chain, edge): (usize, EdgeId),
    (own, ends): ([FaceId; 2], [VertexId; 2]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut known = BTreeSet::from(own);
    for v in ends {
        let star = star(body, edge, v, budget, stop)?;
        known.extend(star.into_iter().flat_map(|s| s.ends));
    }
    for o in plan.overflows() {
        pay(budget, stop, 1)?;
        if let Overflow::Leaves {
            chain: c, leave, ..
        } = o
            && *c == chain
        {
            known.insert(leave.onto);
        }
    }
    Ok(known)
}

/// Whether every one of `edges`, the edges of `body` at `v` beside a blend `size` wide, is convex where
/// it ends there, or smooth there with neither face bending out of the material
/// ([`super::bulges_not_at`]). A face's seam is no edge of the part.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn convex_end(
    body: &Brep,
    v: VertexId,
    edges: &[EdgeId],
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for &e in edges {
        pay(budget, cx.stop, 1)?;
        let Some(x) = body.edge(e) else {
            return Ok(false);
        };
        let mut fins = x.fins();
        if let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next())
            && a.face == b.face
        {
            continue;
        }
        let Ok((_, [lo, hi])) = crate::chain::curve_of(body, e) else {
            return Ok(false);
        };
        // an edge that comes back to `v` ends there twice
        let [starts, ends] = x.ends().map(|w| w == v);
        for t in [starts.then_some(lo), ends.then_some(hi)]
            .into_iter()
            .flatten()
        {
            let convex = match crate::plan::character_at(body, e, t, size, budget, cx.stop) {
                Ok(Character::Sharp(bend)) => bend == Bend::Convex,
                Ok(Character::Smooth) => super::bulges_not_at(body, e, t, size, budget, cx)?,
                Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(PlanError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => false,
            };
            if !convex {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_planar::Segment;

    /// A loft between two outlines at z = 0 and 12, one corner of which is at the origin in both: the wall
    /// beside it runs out to (6, 1) below and to (6, `h`) above, so it twists about the edge there.
    fn twisted(h: f64) -> Brep {
        let doc = scx_brep::Document::default();
        let mut own = PlainCx::new();
        let section = |z: f64, h: f64| {
            let p = [[-6.0, -8.0], [6.0, -8.0], [6.0, h], [0.0, 0.0], [-6.0, 0.0]]
                .map(|[x, y]| Point2::new(x, y));
            let sides = (0..5)
                .map(|k| Segment::line(p[k], p[(k + 1) % 5]))
                .collect();
            let up = Vec3::new(0.0, 0.0, 1.0);
            let at = Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            scx_make::loft::Section::new(at, sides)
        };
        let sections = [section(0.0, 1.0), section(12.0, h)];
        let how = scx_make::loft::Loft::new(scx_make::loft::LoftRules::as_saved());
        scx_make::loft::loft(&sections, &how, &mut own.cx(&doc))
            .unwrap()
            .body
    }

    /// The edge up the twisted wall is concave at its lower end whatever it is in the middle, where it is
    /// read convex from -1.5 on; at its upper end it is convex wherever the wall falls back there.
    #[test]
    fn an_edge_is_read_where_it_ends_and_not_in_its_middle() {
        for (h, middle, above) in [
            (1.0, Bend::Concave, false),
            (-0.5, Bend::Concave, true),
            (-1.5, Bend::Convex, true),
            (-3.0, Bend::Convex, true),
        ] {
            let body = twisted(h);
            let up = |p: Point3| p.x.abs() + p.y.abs() < 1e-9;
            let e = (body.edges())
                .find(|e| up(e.start().point()) && up(e.end().point()))
                .unwrap();
            let doc = scx_brep::Document::default();
            let mut own = PlainCx::new();
            let cx = own.cx(&doc);
            let budget = &mut Budget::unlimited();
            let read = crate::plan::character(&body, e.id(), 1.0, budget, cx.stop);
            assert_eq!(read.unwrap(), Character::Sharp(middle), "{h}");
            for v in [e.start(), e.end()] {
                let got = convex_end(&body, v.id(), &[e.id()], 1.0, budget, &cx).unwrap();
                let want = above && v.point().z > 6.0;
                assert_eq!(got, want, "{h} at {:?}", v.point());
            }
        }
    }

    /// The twisted wall beside the edge at the origin, and the reach past the upper end of that edge's
    /// neighbour along x: a section `deep` wide down the side and in.
    fn at_the_top(body: &Brep, deep: f64) -> (FaceId, Reach) {
        let origin = Point3::new(0.0, 0.0, 12.0);
        let out = Vec3::new(1.0, 0.0, 0.0);
        let v = (body.vertices())
            .find(|v| v.point().distance(origin) < 1e-9)
            .unwrap()
            .id();
        let wall = (body.faces())
            .find(|f| {
                let n = f.uses().filter(|u| {
                    let ends = [u.edge().start().point(), u.edge().end().point()];
                    ends.iter()
                        .all(|p| p.x.abs() + p.y.abs() < 1e-9 || p.x > 5.0 && p.y > -7.0)
                });
                n.count() == 4
            })
            .unwrap()
            .id();
        let feet = [Vec3::new(0.0, -deep, 0.0), Vec3::new(0.0, 0.0, -deep)];
        let place = (v, origin, origin - out * 3.0);
        let tol = scx_brep::Document::default().resolution().approx().mm();
        (wall, Reach::new(body, place, out, feet, tol).unwrap())
    }

    /// What `leaning` answers of `face` on `grant`, and the units it used.
    fn asked(
        body: &Brep,
        (face, reach): &(FaceId, Reach),
        grant: u64,
        stop: &Stop,
    ) -> (Result<Option<FaceId>, InsertError>, u64) {
        let mut budget = Budget::new(grant);
        let got = reach.leaning(body, [*face], &mut budget, stop);
        (got, budget.used())
    }

    /// The same wall seen from its upper end, where it falls back from an edge run on past it: clear of a
    /// section that is no deeper than where it turns, at three quarters of the way down for `h = -3`,
    /// and not of a deeper one. On any grant short of the whole the proof ends as spent, never as a wall
    /// that leans, whether the face was read before or not.
    #[test]
    fn a_wall_that_turns_is_clear_of_a_section_that_ends_before_it_does() {
        let stop = Stop::new();
        let set = Stop::new();
        set.set();
        // the wall is y = x (1 - 4 z / 12) / 6: it leans back below z = 3
        for (deep, clear) in [(1.0, true), (8.5, true), (9.5, false), (11.0, false)] {
            let cold = |grant: u64, stop: &Stop| {
                let mut body = twisted(-3.0);
                let at = at_the_top(&body, deep);
                body.shed_cells();
                assert!(!body.face(at.0).unwrap().uv_box_is_read());
                asked(&body, &at, grant, stop)
            };
            let body = twisted(-3.0);
            let at = at_the_top(&body, deep);
            let warm = |grant: u64, stop: &Stop| asked(&body, &at, grant, stop);
            let (got, all) = warm(u64::MAX, &stop);
            assert_eq!(got.unwrap().is_none(), clear, "{deep}");
            let spent = |(got, used): (Result<_, InsertError>, u64), grant: u64| {
                let ended = matches!(got, Err(InsertError::Exhausted(_)));
                assert!(ended && used > grant, "{deep}, {grant} of {all}: {got:?}");
            };
            for grant in 0..all {
                spent(warm(grant, &stop), grant);
            }
            for grant in (0..all)
                .step_by((all / 16).max(1) as usize)
                .chain([all - 1])
            {
                spent(cold(grant, &stop), grant);
            }
            for (got, used) in [warm(all, &stop), cold(all, &stop)] {
                assert_eq!((got.unwrap().is_none(), used), (clear, all), "{deep}");
            }
            for (got, used) in [warm(u64::MAX, &set), cold(u64::MAX, &set)] {
                assert!(matches!(got, Err(InsertError::Stopped)) && used == 0);
            }
        }
    }

    /// A trim that sets the stop before its question `left`, and counts what is asked after.
    struct Halts<'a, 'b> {
        over: Over<'a>,
        left: usize,
        stop: &'b Stop,
        after: usize,
        /// The units the trim's own answers took.
        paid: u64,
    }

    impl Halts<'_, '_> {
        fn next(&mut self) {
            self.after += usize::from(self.stop.is_set());
            if self.left == 0 {
                self.stop.set();
            }
            self.left = self.left.saturating_sub(1);
        }
    }

    impl PaidTrim for Halts<'_, '_> {
        fn is_off(
            &mut self,
            cell: Extent2d,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, SurfaceError> {
            self.next();
            let before = budget.used();
            let got = self.over.is_off(cell, budget, stop);
            self.paid += budget.used() - before;
            got
        }
        fn is_inside(
            &mut self,
            uv: Point2,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, SurfaceError> {
            self.next();
            let before = budget.used();
            let got = self.over.is_inside(uv, budget, stop);
            self.paid += budget.used() - before;
            got
        }
    }

    /// A stop set on the way ends the proof at once, in the trim or at the next cell, and the trim's own
    /// questions are the most of what the proof pays for. (After its last question nothing is left to end.)
    #[test]
    fn a_stop_on_the_way_ends_the_proof_at_once() {
        let body = twisted(-3.0);
        let (wall, reach) = at_the_top(&body, 8.5);
        let f = body.face(wall).unwrap();
        let uv = f.uv_box().unwrap();
        let front = f.shell(FaceSide::Front).region().is_solid();
        let out = if front { -reach.out } else { reach.out };
        let run = |left: usize| {
            let (stop, mut budget) = (Stop::new(), Budget::unlimited());
            let over = Over {
                reach: &reach,
                surface: f.surface(),
                trim: f.cell_sides(),
            };
            let mut trim = Halts {
                over,
                left,
                stop: &stop,
                after: 0,
                paid: 0,
            };
            let s = f.surface();
            let most = FRAC_PI_2 + reach.slack;
            let got = s.normal_past_over_paid(uv, out, most, &mut trim, &mut budget, &stop);
            (
                got,
                trim.after,
                usize::MAX - trim.left,
                trim.paid,
                budget.used(),
            )
        };
        let (got, _, questions, paid, all) = run(usize::MAX);
        assert_eq!(got, Ok(NormalPast::Nowhere));
        assert!(2 * paid > all, "{paid} of {all}");
        for left in 0..questions - 1 {
            let (got, after, ..) = run(left);
            assert_eq!((got, after), (Err(SurfaceError::Stopped), 0), "{left}");
        }
    }

    /// The slots of faces taken away are paid for as those of live ones, a block at a time, whether they
    /// end the table or a live face comes after: a grant that ends among them is spent there, a stop set
    /// there is heard before the next block, and the faces read are the same.
    #[test]
    fn the_empty_slots_of_a_bodys_faces_are_paid_for() {
        use crate::crease::past_plate::BLOCK;
        let gap = 65_536_u32;
        let doc = scx_brep::Document::default();
        let one = twisted(1.0);
        let far = Point3::new(100.0, 0.0, 0.0);
        let far = Frame::new(far, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let size = [2.0; 3].map(scx_num::units::Length::from_mm);
        let mut own = PlainCx::new();
        let other = scx_make::block(&far, size, &mut own.cx(&doc)).unwrap().body;
        // `skip` empty slots after the first body's faces, then the other's
        let of = |skip: u32, more: bool| {
            let mut draft = one.edit();
            draft.skip(scx_brep::EntityKind::Face, skip).unwrap();
            if more {
                draft.append(&other).unwrap();
            }
            draft.finish(&doc).map_err(|u| u.cause).unwrap().0
        };
        let so_far = Changes::default();
        let go = Stop::new();
        for more in [false, true] {
            let read = |b: &Brep, grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = CameFrom::read(b, Some(&so_far), &mut budget, stop);
                (got.map(|c| c.0.unwrap()), budget.used())
            };
            let (dense, sparse) = (of(0, more), of(gap, more));
            let live = sparse.faces().len();
            assert_eq!(live, dense.faces().len());
            assert_eq!(sparse.face_slots(), live + gap as usize);
            let last = sparse.faces().next_back().unwrap().id();
            assert_eq!(
                last == FaceId::from_raw(sparse.face_slots() as u32 - 1),
                more
            );
            let (few, all) = (
                read(&dense, u64::MAX, &go).1,
                read(&sparse, u64::MAX, &go).1,
            );
            // each slot, and the one face each face went to
            assert_eq!((few, all), (2 * live as u64, few + u64::from(gap)));
            let own: BTreeMap<_, _> = sparse.faces().map(|f| (f.id(), vec![f.id()])).collect();
            assert_eq!(read(&sparse, all, &go).0.unwrap(), own);
            for grant in [0, few, few + 1, all / 2, all - 1] {
                let (got, used) = read(&sparse, grant, &go);
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
                assert!(used <= grant + BLOCK as u64, "{grant}: {used}");
            }
            // a stop set as a slot in the middle of the gap is read
            let index = so_far
                .faces
                .kept_index(|_| Ok::<_, InsertError>(()))
                .unwrap();
            let (stop, mut seen) = (Stop::new(), 0);
            let live = |i: u32| {
                seen = i;
                if i == gap / 2 {
                    stop.set();
                }
                sparse.face(FaceId::from_raw(i)).map(Face::id)
            };
            let free = &mut Budget::unlimited();
            let got = CameFrom::over(sparse.face_slots(), live, &index, free, &stop);
            assert!(matches!(got, Err(InsertError::Stopped)));
            assert!(seen < gap / 2 + BLOCK as u32, "{seen}");
        }
    }

    /// A face of `n` edges that leans over the section: what its proof takes grows with `n` and no faster,
    /// and it ends on one unit less than that.
    #[test]
    fn the_proof_of_a_face_of_many_edges_pays_for_each() {
        let stop = Stop::new();
        let mut each = Vec::new();
        for n in [64_u32, 256, 1024] {
            let (body, _) = crate::opposite::tests::uprights(n, false);
            let bx = body.bounding_box().unwrap();
            let v = (body.vertices())
                .max_by(|a, b| {
                    let on = |v: &scx_brep::Vertex<'_>| v.point().z * 1e3 + v.point().x;
                    on(a).total_cmp(&on(b))
                })
                .unwrap();
            let cap = (body.faces())
                .find(|f| {
                    f.uses().count() == n as usize && {
                        let b = f.bounding_box().unwrap();
                        b.min().z > bx.mid().z
                    }
                })
                .unwrap()
                .id();
            // the way out falls: the cap leans over it
            let out = Vec3::new(0.8, 0.0, -0.6);
            let feet = [Vec3::new(0.0, -0.5, 0.0), Vec3::new(-0.3, 0.0, -0.4)];
            let place = (v.id(), v.point(), v.point() - out * 0.5);
            let at = (cap, Reach::new(&body, place, out, feet, 5e-6).unwrap());
            let (got, all) = asked(&body, &at, u64::MAX, &stop);
            assert_eq!(got.unwrap(), Some(cap));
            assert!(all >= u64::from(n), "{n}: {all}");
            assert_eq!(asked(&body, &at, all, &stop).0.unwrap(), Some(cap));
            let short = asked(&body, &at, all - 1, &stop).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            each.push(all as f64 / f64::from(n));
        }
        // the units a side settle: what does not grow with the sides only falls
        assert!(
            each[1] <= 1.25 * each[0] && each[2] <= 1.25 * each[1],
            "{each:?}"
        );
    }
}
