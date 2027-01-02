// Written for solidcorex. Apache-2.0.
//! The one picked edge of a flat top that its own blend takes whole (row `PF8550`).
//!
//! **The case.** Two bites whose circles cross a little inside a disc's rim leave a sliver of the
//! disc between them, a second body. Its top `F` has three edges, the rim and the two bites', and
//! where the rim is rounded wider than the sliver is deep, the ball's rail on `F` lies past the
//! corner where the bites meet. All of `F` goes; the walls stay where they are and meet the round,
//! and each other in the edge they had, now shorter. The insert has no rail to put on `F` and
//! the crease trim no plane to end on ([`crate::RollWhy`]), and the pin refuses it (`TooLarge`).
//!
//! **Decided** ([`find`]) before anything is built, from closed forms. `F` is a plane face of one
//! loop of lines, circles and ellipses, one of them (a line, or an arc of less than a turn) picked at a
//! constant size, no other edge at its corners picked; a line has a curved face at one of its ends
//! at least (between plane ends the crease trim, [`crate::crease`], answers). A curved face at an
//! end is a bite's, hollow and at a corner: a bulging one carried on past its corner runs through the part, and
//! where the blend ends there is the run-out's to say ([`crate::runout`]). No wall at an end of the
//! picked edge turns out past it (row `PF9226`): `F` would lie partly beyond the edge's end, where the
//! blend stops, and taking all of it would run the blend on along the part. Nor does the edge go on
//! past an opening at its end (row `PF12131`, [`Column::goes_on`]): the top is the other piece's too,
//! which nobody picked. Every wall
//! round `F` is a plane, a cylinder or a cone, square to `F` or leaning (row `PF8743`), and at
//! every corner of `F` one edge runs down into the part and out of the blend's solid. The material
//! under `F` is then the column on `F`, and what of it the blend takes is joined to nothing beside
//! it: each wall is bounded there by `F`'s edges and those drops alone ([`Column::stands_alone`]), so
//! no tab, hole or notch opens it. A plate the column stands on lies deeper, and a neck that opens
//! between two tapering bites lies behind the blend, or ends within it: the blend then runs on over the
//! neck and out at the part's far end, one plane with nothing on it in the blend's reach (row `PF9130`,
//! [`Column::faces_back`]). `F` is used up where each of its edges lies nearer the picked one than the blend's
//! foot does, by more than the tolerance, and none behind it ([`Column::within`]): the greatest
//! distance over a line or a circle is at an end or where it turns ([`Lone::nearest_axis`],
//! [`Lone::turning`]); an ellipse is halved until each piece is shown on its side.
//!
//! **Nets.** A face of these written as a net is read as the plane, cylinder or cone it is proved
//! to be over the whole face ([`read_as`]), so the blend and every length above are the closed forms'; the cut
//! is made of the part as it is written. Where the walls at the picked edge all read as planes the crease trim
//! answers, as for planes ([`Column::curved`]). A net that is none of these leaves the pick to the routes after this one.
//!
//! **Left to the outline** ([`EdgeOverflow::KeepEdges`]): the round of one picked edge whose top has an edge facing it.
//! That edge may be the one to keep, which the outline's routes decide; `F` narrowing to a corner has none.
//!
//! **Built** ([`build`]). The solid between the blend and its edge, run on past all of `F`, meets
//! the part in the column's piece, and may meet others beyond the walls (the neck of the disc
//! behind the sliver). Under a wall that leans out the column is wider than `F`: the solid runs past
//! the drops at the blend's depth too, and the piece is shown to meet none of its ends. The piece that holds `F` is taken away, so nothing else is touched. The
//! other picks are then blended on what is left, which holds their edges as they were.
//!
//! **Left as it was:** a blend wide enough to pass right over a bite that another pick ends on.
//! That is one blend over the bite, not one on each side of it.
//!
//! A corner whose three edges are all picked is another case: there the walls close to a sharp
//! corner and it is their edges that are rounded.

use std::collections::BTreeSet;
use std::convert::Infallible;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Report, carried, marked};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, RegionId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, norm3_upper, round_down, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::balance::nested;
use crate::crease::{CreaseError, Lone, Nets, Under};
use crate::flat::read_as;
use crate::insert::reported;
use crate::keep_features::{carry_made, operand_origins};
use crate::past_opening::{faces_at, pay};
use crate::{
    BlendAsk, BlendOptions, Blended, CornerChoice, EdgeOverflow, InsertError, MadeBlend, MadeFace,
    Size, TurnChoice,
};

/// A flat top its one picked edge's blend takes whole.
pub(crate) struct UsedUp {
    ask: usize,
    edge: EdgeId,
    top: FaceId,
    blend: Lone,
    /// Where the blend's solid begins and ends along the edge, past all of the top.
    span: [f64; 2],
    /// What finding it charged.
    work: u64,
}

/// The first of the picks whose blend takes its flat top whole (module docs).
///
/// # Errors
///
/// A spent budget or a stop, or a reading of the edge that fails.
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<UsedUp>, InsertError> {
    // a turn's or a corner's style is asked of corners this route leaves none of
    if !(opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.turn == TurnChoice::default()
        && opts.corner == CornerChoice::default())
    {
        return Ok(None);
    }
    let picked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // one round asked to keep the edge it would run over: where the top has one, the outline's
    // routes decide
    let keeps = picked.len() == 1 && opts.edge_overflow == EdgeOverflow::KeepEdges;
    let mut budget = cx.budget();
    let mut found = None;
    // perf: PF8550: the topology round each picked edge and the kinds of the faces there; the
    // section is read only where a flat top ends at a curved wall
    'picks: for (i, ask) in asks.iter().enumerate() {
        let constant = matches!(
            ask.size,
            Size::Radius(_) | Size::Chamfer(_) | Size::ChordWidth(_)
        );
        if !constant || !matches!(ask.section, Section::Circle | Section::Chord) {
            continue;
        }
        for &edge in &ask.edges {
            let Some(e) = body.edge(edge) else { continue };
            for top in e.fins().map(|f| f.face) {
                let Some(col) = Column::on(body, top, edge, &picked) else {
                    continue;
                };
                if keeps && ask.section == Section::Circle && col.faces_an_edge(body) {
                    continue;
                }
                let taken = col.taken(body, (i, ask), &picked, &mut budget, cx);
                if taken.is_err() {
                    cx.scratch.note_unreported(budget.uncounted());
                }
                found = taken?;
                if found.is_some() {
                    break 'picks;
                }
            }
        }
    }
    // with nothing found no report carries what was read
    match &mut found {
        Some(f) => {
            f.work = budget.used();
            cx.scratch.note_charged(budget.uncounted());
        }
        None => cx.scratch.note_unreported(budget.uncounted()),
    }
    Ok(found)
}

/// A flat top with one edge down at each of its corners.
struct Column {
    top: FaceId,
    /// The picked edge, and its other face.
    edge: EdgeId,
    wall: FaceId,
    /// The top's edges but the picked one, each with the wall beside it.
    others: Vec<(EdgeId, FaceId)>,
    /// The edges down from the top's corners, each with its corner.
    drops: Vec<(EdgeId, VertexId)>,
    /// The faces round the top, the picked edge's among them.
    walls: BTreeSet<FaceId>,
    /// The top's edges and the edges down from its corners.
    frame: BTreeSet<EdgeId>,
}

/// A point of a top, and the unit normal from it into the part.
#[derive(Clone, Copy)]
struct Down {
    at: Point3,
    down: Vec3,
}

/// A blend over the column under its top.
struct Over<'a> {
    top: FaceId,
    down: Down,
    blend: &'a Lone,
    section: Under,
    tol: f64,
}

impl Over<'_> {
    /// The least `p` stands clear of the blend's solid ([`Under::clear`]), less the tolerance.
    fn clear(&self, p: Point3) -> Option<f64> {
        let in_mm = self.blend.place(self.top, p)?.in_mm;
        Some(clear_at(&self.section, &self.down, in_mm, p, self.tol))
    }

    /// Whether all of the edge `e` is clear of the blend's solid.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: each piece read is charged and polled.
    fn edge_clear(
        &self,
        e: &scx_brep::Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let mut tick = || -> Result<(), InsertError> {
            stop.check()?;
            Ok(budget.charge(1)?)
        };
        match e.shape() {
            EdgeShape::Collapsed => {
                tick()?;
                Ok(self.clear(e.start().point()).is_some_and(|d| d > 0.0))
            }
            EdgeShape::Curve { curve, interval } => {
                all_along_ticked(curve, *interval, tick, |p, reach| {
                    self.clear(p)
                        .is_some_and(|d| under(moved(&self.section, reach), d))
                })
            }
        }
    }

    /// Points of the edge `e` from its end `v` on the top down to where it is clear of the
    /// blend's solid, the last of them there, or down to its end where that is on one of `backs`; `None`
    /// where it does not start down from the top or is never seen clear. The points only place the ends of the blend's solid: [`build`]
    /// shows from the piece itself that it lies between them.
    fn down_to(
        &self,
        body: &Brep,
        (e, v): (EdgeId, VertexId),
        backs: &BTreeSet<FaceId>,
    ) -> Option<Vec<Point3>> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (from, to) = if edge.start().id() == v {
            (interval.min(), interval.max())
        } else {
            (interval.max(), interval.min())
        };
        let at = |s: f64| curve.point(from + (to - from) * s);
        let clear = |p: Point3| self.clear(p).is_some_and(|d| d > 0.0);
        let falls = (at(1.0 / 1024.0) - at(0.0)).dot(self.down.down);
        if !under(0.0, falls) {
            return None;
        }
        let mut points = Vec::new();
        let mut last = 0.0;
        for k in 1..=DROP_STEPS {
            let s = f64::from(k) / f64::from(DROP_STEPS);
            if clear(at(s)) {
                let (mut a, mut b) = (last, s);
                for _ in 0..40 {
                    let m = 0.5 * (a + b);
                    if clear(at(m)) {
                        b = m;
                    } else {
                        a = m;
                    }
                }
                points.push(at(b));
                return Some(points);
            }
            points.push(at(s));
            last = s;
        }
        let end = edge.ends().into_iter().find(|x| *x != v)?;
        (faces_at(body, end).iter().any(|f| backs.contains(f))).then_some(points)
    }

    /// Where the edges of `backs` stand along the picked one, read at places of each: like the drops they
    /// only place the ends of the blend's solid.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: each edge is polled, and each place read on it charged.
    fn along_ends(
        &self,
        body: &Brep,
        backs: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, InsertError> {
        let mut along = Vec::new();
        let edges = backs
            .iter()
            .filter_map(|f| body.face(*f))
            .flat_map(|f| f.uses().map(scx_brep::Use::edge));
        for e in edges {
            let EdgeShape::Curve { curve, interval: t } = e.shape() else {
                continue;
            };
            stop.check()?;
            budget.charge(u64::from(DROP_STEPS) + 1)?;
            for k in 0..=DROP_STEPS {
                let s = f64::from(k) / f64::from(DROP_STEPS);
                let p = curve.point(t.min() + (t.max() - t.min()) * s);
                if !self.clear(p).is_some_and(|d| d > 0.0)
                    && let Some(at) = self.blend.place(self.top, p)
                {
                    along.push(at.along);
                }
            }
        }
        Ok(along)
    }
}

/// The least `p`, `in_mm` in from the edge, stands clear of the blend's solid, less `tol`.
fn clear_at(section: &Under, down: &Down, in_mm: Ivl, p: Point3, tol: f64) -> f64 {
    let below = (p.map(Ivl::from) - down.at.map(Ivl::from)).dot(down.down.map(Ivl::from));
    round_down(section.clear(in_mm, below) - tol)
}

/// The most that changes within `reach` of a point.
fn moved(section: &Under, reach: f64) -> f64 {
    round_up(section.stretch * reach)
}

/// How many places down a drop is read at before it is halved to where it is clear.
const DROP_STEPS: u32 = 64;

/// The most pieces a curve is read in ([`all_along`]).
const PIECES: usize = 1024;

/// Whether `holds` of all of `curve` over `over`: of each piece, halved until it is, given a point
/// and how far from that point the piece reaches at most ([`ball`]). `false` where [`PIECES`] do not
/// settle it, or a piece halves no further.
fn all_along(curve: &Curve, over: Extent1d, holds: impl FnMut(Point3, f64) -> bool) -> bool {
    let Ok(all) = all_along_ticked::<Infallible>(curve, over, || Ok(()), holds);
    all
}

/// [`all_along`] with `tick` called for each piece read, whose error ends the reading.
fn all_along_ticked<E>(
    curve: &Curve,
    over: Extent1d,
    mut tick: impl FnMut() -> Result<(), E>,
    mut holds: impl FnMut(Point3, f64) -> bool,
) -> Result<bool, E> {
    let mut left = vec![[over.min(), over.max()]];
    let mut tried = 0;
    while let Some([from, to]) = left.pop() {
        tick()?;
        let (mid, reach) = ball(curve.enclose_over(from, to));
        if holds(mid, reach) {
            continue;
        }
        tried += 1;
        let m = 0.5 * (from + to);
        if tried > PIECES || !(from < m && m < to) {
            return Ok(false);
        }
        left.extend([[from, m], [m, to]]);
    }
    Ok(true)
}

/// A ball that holds the box `b`: a point near its middle, and an upper bound on how far the box
/// reaches from the point as it is stored. The middle rounds, so along each axis that is the
/// longer way to an end, not half the width; infinite for a box that is not finite.
fn ball(b: Point3<Ivl>) -> (Point3, f64) {
    let mid = b.map(Ivl::mid);
    let off = b - mid.map(Ivl::from);
    (mid, norm3_upper([off.x.mag(), off.y.mag(), off.z.mag()]))
}

/// Whether a wall may stand round a top, by its kind; a net as what it is proved to be
/// ([`Column::read`]).
const fn stands(s: &Surface, nets: bool) -> bool {
    match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => true,
        Surface::Nurbs(_) => nets,
        _ => false,
    }
}

impl Column {
    /// The column under `top`, whose edge `edge` is picked, from the topology and the faces'
    /// kinds (module docs).
    fn on(body: &Brep, top: FaceId, edge: EdgeId, picked: &BTreeSet<EdgeId>) -> Option<Self> {
        let face = body.face(top)?;
        if !matches!(face.surface(), Surface::Plane(_) | Surface::Nurbs(_)) {
            return None;
        }
        let mut loops = face.loops();
        let around: Vec<EdgeId> = loops.next()?.uses().map(|u| u.edge().id()).collect();
        if loops.next().is_some() || around.len() < 2 {
            return None;
        }
        let ends = {
            let e = body.edge(edge)?;
            [e.start().id(), e.end().id()]
        };
        let mut wall = None;
        let mut others = Vec::new();
        // between the plane ends of a straight edge the crease trim answers
        let mut curved = false;
        let mut corners: BTreeSet<VertexId> = BTreeSet::new();
        for &a in &around {
            let e = body.edge(a)?;
            let mut beside = e.fins().map(|f| f.face).filter(|f| *f != top);
            let (Some(side), None) = (beside.next(), beside.next()) else {
                return None;
            };
            if !stands(body.face(side)?.surface(), true) {
                return None;
            }
            let round = match e.shape() {
                EdgeShape::Curve { curve, .. } => match curve {
                    Curve::Line(_) => false,
                    Curve::Circle(_) | Curve::Ellipse(_) => true,
                    _ => return None,
                },
                EdgeShape::Collapsed => return None,
            };
            let at = [e.start().id(), e.end().id()];
            if a == edge {
                wall = Some(side);
                curved |= round;
            } else {
                if picked.contains(&a) {
                    return None;
                }
                curved |= round && at.iter().any(|v| ends.contains(v));
                others.push((a, side));
            }
            corners.extend(at);
        }
        if !curved || others.len() + 1 != around.len() {
            return None;
        }
        let wall = wall?;
        let walls: BTreeSet<FaceId> = others.iter().map(|(_, f)| *f).chain([wall]).collect();
        // the one edge down at each corner, between two of the walls and no other face
        let mut frame: BTreeSet<EdgeId> = around.iter().copied().collect();
        let mut drops = Vec::new();
        for v in corners {
            let mut away = body
                .vertex(v)?
                .edges()
                .filter(|e| !around.contains(&e.id()));
            let (Some(e), None) = (away.next(), away.next()) else {
                return None;
            };
            let beside: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            if picked.contains(&e.id())
                || !matches!(e.shape(), EdgeShape::Curve { .. })
                || beside.len() != 2
                || !beside.iter().all(|f| walls.contains(f))
            {
                return None;
            }
            frame.insert(e.id());
            drops.push((e.id(), v));
        }
        Some(Self {
            top,
            edge,
            wall,
            others,
            drops,
            walls,
            frame,
        })
    }

    /// Whether an edge of the top faces the picked one: it has no corner in common with it.
    fn faces_an_edge(&self, body: &Brep) -> bool {
        let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
        let Some(picked) = ends(self.edge) else {
            return false;
        };
        self.others
            .iter()
            .filter_map(|(o, _)| ends(*o))
            .any(|o| picked.iter().all(|v| !o.contains(v)))
    }

    /// The blend of ask `(i, ask)` where it takes this top whole; `None` where it does not.
    fn taken(
        &self,
        body: &Brep,
        (i, ask): (usize, &BlendAsk),
        picked: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<UsedUp>, InsertError> {
        let tol = cx.doc.resolution().approx().mm();
        let mut nets = Nets::new(cx.promotes());
        if !read(body, [self.top, self.wall], &mut nets, budget, cx)? {
            return Ok(None);
        }
        let Some(down) = self.down(body, &nets) else {
            return Ok(None);
        };
        let Some(blend) = Lone::read(body, (i, ask), self.edge, &nets, budget, cx)? else {
            return Ok(None);
        };
        // perf: the other walls' nets are read only where the top is all within the blend
        let Some(along) = self.within(body, &blend, tol) else {
            return Ok(None);
        };
        if self.goes_on(body, &blend, tol, budget, cx)? {
            return Ok(None);
        }
        if !read(
            body,
            self.others.iter().map(|(_, f)| *f),
            &mut nets,
            budget,
            cx,
        )? || !self.curved(body, &nets)
            || !self.bitten(body, &nets)
        {
            return Ok(None);
        }
        let mut lower = Vec::new();
        let Some(section) = blend.section_under(self.top, down.down) else {
            return Ok(None);
        };
        let over = Over {
            top: self.top,
            down,
            blend: &blend,
            section,
            tol,
        };
        let Some(backs) = self.stands_alone(body, &over, &mut nets, budget, cx)? else {
            return Ok(None);
        };
        for &drop in &self.drops {
            let Some(points) = over.down_to(body, drop, &backs) else {
                return Ok(None);
            };
            let places = points.into_iter().filter_map(|p| blend.place(self.top, p));
            lower.extend(places.map(|at| at.along));
        }
        lower.extend(over.along_ends(body, &backs, budget, cx.stop)?);
        let Some(span) = span(body, &blend, &along, &lower) else {
            return Ok(None);
        };
        if self.passed_over(body, &blend, picked, &mut nets, tol, budget, cx)? {
            return Ok(None);
        }
        Ok(Some(UsedUp {
            ask: i,
            edge: self.edge,
            top: self.top,
            blend,
            span,
            work: 0,
        }))
    }

    /// The top's plane as a place and the way down into the part.
    fn down(&self, body: &Brep, nets: &Nets) -> Option<Down> {
        let s = nets.surface(body, self.top)?;
        let Surface::Plane(plane) = s else {
            return None;
        };
        let at = plane.frame().origin();
        let up = crate::cliff::outward_on(body, self.top, s, at)?;
        Some(Down { at, down: -up })
    }

    /// Whether the picked wall, or a wall at one of the picked edge's ends, is curved as it is read:
    /// an edge between two nets that bow by less than the tolerance can be an arc, and between
    /// planes the crease trim answers.
    fn curved(&self, body: &Brep, nets: &Nets) -> bool {
        let Some(edge) = body.edge(self.edge) else {
            return false;
        };
        let at_an_end = |o: EdgeId| {
            body.edge(o)
                .is_some_and(|o| o.ends().iter().any(|v| edge.ends().contains(v)))
        };
        self.others
            .iter()
            .filter(|(o, _)| at_an_end(*o))
            .map(|(_, side)| *side)
            .chain([self.wall])
            .any(|f| !matches!(nets.surface(body, f), None | Some(Surface::Plane(_))))
    }

    /// Whether no wall at the picked edge's ends turns out past it, where some of the top would lie
    /// beyond the blend's end (row `PF9226`), and each curved one is hollow and meets the picked wall
    /// at a corner: past a bulging one, or one that runs on smoothly, the blend's end is the run-out's
    /// to say ([`crate::runout`]).
    fn bitten(&self, body: &Brep, nets: &Nets) -> bool {
        let Some(edge) = body.edge(self.edge) else {
            return false;
        };
        let outward =
            |f: FaceId, p: Point3| crate::cliff::outward_on(body, f, nets.surface(body, f)?, p);
        self.others.iter().all(|(o, side)| {
            let Some((o, s)) = body.edge(*o).zip(nets.surface(body, *side)) else {
                return false;
            };
            let axis = match s {
                Surface::Cylinder(c) => Some(c.frame()),
                Surface::Cone(c) => Some(c.frame()),
                _ => None,
            };
            edge.ends()
                .into_iter()
                .filter(|v| o.ends().contains(v))
                .filter_map(|v| body.vertex(v))
                .all(|v| {
                    let p = v.point();
                    let turns_in = outward(*side, p)
                        .zip(crate::runout::leaving(body, self.edge, v.id()))
                        .is_some_and(|(away, back)| under(away.dot(back), -crate::crease::SMOOTH));
                    let Some(axis) = axis.filter(|_| turns_in) else {
                        return turns_in;
                    };
                    let w = p - axis.origin();
                    let z = axis.z().as_vec();
                    let radial = w - z * w.dot(z);
                    outward(*side, p)
                        .zip(outward(self.wall, p))
                        .is_some_and(|(away, n)| {
                            under(away.dot(radial), 0.0)
                                && under(crate::crease::SMOOTH, n.cross(away).length())
                        })
                })
        })
    }

    /// The faces the part ends at within the blend's solid, behind the top, where what the blend takes
    /// under the top is joined to nothing beside it: every edge of a wall but the frame's is clear of the
    /// blend's solid, or is where the wall ends at such a face, and so of those faces in turn. All of them
    /// lie in one plane, split or whole. `None` where some edge is neither: a tab or a hole, on a wall, inside
    /// the far end or at its outline, or a part that goes on. A tab whose own faces turn away from the picked
    /// edge as well is no end of the part: the blend can leave its tip standing alone.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: each edge, corner and piece read is charged and polled.
    // perf: PF9130: one recognition of each net face behind the top the blend reaches, and one reading of
    // each edge of the faces there
    fn stands_alone(
        &self,
        body: &Brep,
        over: &Over<'_>,
        nets: &mut Nets,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<BTreeSet<FaceId>>, InsertError> {
        let mut backs = BTreeSet::new();
        // the far end's first face, and the part's box its plane is compared over
        let mut end: Option<(FaceId, Extent3d)> = None;
        let mut look: Vec<FaceId> = self.walls.iter().copied().collect();
        while let Some(f) = look.pop() {
            let edges = (body.face(f).into_iter()).flat_map(|f| f.uses().map(scx_brep::Use::edge));
            for e in edges.filter(|e| !self.frame.contains(&e.id())) {
                if over.edge_clear(&e, budget, cx.stop)? {
                    continue;
                }
                let beside: BTreeSet<FaceId> = e.fins().map(|x| x.face).collect();
                for &g in &beside {
                    if self.walls.contains(&g) || backs.contains(&g) {
                        continue;
                    }
                    if !read(body, [g], nets, budget, cx)?
                        || !self.faces_back(body, over, nets, g, budget, cx.stop)?
                    {
                        return Ok(None);
                    }
                    match &end {
                        None => {
                            let Some(whole) = body.bounding_box() else {
                                return Ok(None);
                            };
                            end = Some((g, whole));
                        }
                        Some((first, whole)) => {
                            let one = nets
                                .surface(body, *first)
                                .zip(nets.surface(body, g))
                                .is_some_and(|(a, b)| {
                                    scx_surface::same_surface(a, b, whole, body.resolution())
                                });
                            if !one {
                                return Ok(None);
                            }
                        }
                    }
                    backs.insert(g);
                    look.push(g);
                }
                if beside.is_disjoint(&backs) {
                    return Ok(None);
                }
            }
        }
        Ok(Some(backs))
    }

    /// Whether the part may end at `f`: a plane that faces away from the picked edge at each of its corners.
    /// That nothing stands on it is [`Self::stands_alone`]'s to tell.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: each corner is charged and polled.
    fn faces_back(
        &self,
        body: &Brep,
        over: &Over<'_>,
        nets: &Nets,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let (Some(face), Some(s @ Surface::Plane(_))) = (body.face(f), nets.surface(body, f))
        else {
            return Ok(false);
        };
        for u in face.uses() {
            stop.check()?;
            budget.charge(1)?;
            let p = u.start().point();
            let back = crate::cliff::outward_on(body, f, s, p)
                .zip(over.blend.inward(self.top, p))
                .is_some_and(|(n, into)| under(crate::crease::SMOOTH, n.dot(into)));
            if !back {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Where the top's corners and turning points stand along the edge, where every edge of the
    /// top is nearer the picked one than the blend's foot by more than `tol`, and none behind it.
    fn within(&self, body: &Brep, blend: &Lone, tol: f64) -> Option<Vec<f64>> {
        let foot = blend.foot(self.top)?;
        // of a point and all within `reach` of it
        let inside = |in_mm: Ivl, reach: f64| {
            let far = Ivl::from(reach) + Ivl::from(tol);
            under((in_mm + far).hi, foot.lo) && under(reach, (in_mm + Ivl::from(tol)).lo)
        };
        let mut along = Vec::new();
        for (o, _) in &self.others {
            let edge = body.edge(*o)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let mut near = |p: Point3| {
                let at = blend.place(self.top, p)?;
                along.push(at.along);
                inside(at.in_mm, 0.0).then_some(())
            };
            let (a, b) = (edge.start().point(), edge.end().point());
            near(a)?;
            near(b)?;
            match curve {
                Curve::Line(_) => {
                    if let Some(p) = blend.nearest_axis(a, b) {
                        near(p)?;
                    }
                }
                Curve::Circle(c) => {
                    let o = c.frame().origin();
                    for p in blend.turning(self.top, o, c.radius().mm()) {
                        let v: Vec3 = p - o;
                        let (x, y) = (
                            c.frame().x().as_vec().dot(v),
                            c.frame().y().as_vec().dot(v) * c.sense().sign(),
                        );
                        let turn = scx_num::fmath::atan2(y, x) - interval.min();
                        let t = interval.min() + turn.rem_euclid(std::f64::consts::TAU);
                        if t <= interval.max() {
                            near(p)?;
                        }
                    }
                }
                // a leaning cylinder's or cone's
                Curve::Ellipse(_) => {
                    let all = all_along(curve, *interval, |p, reach| {
                        blend.place(self.top, p).is_some_and(|at| {
                            along.push(at.along);
                            inside(at.in_mm, reach)
                        })
                    });
                    if !all {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        Some(along)
    }

    /// Whether the picked edge goes on past an opening at its end (row `PF12131`): the top has
    /// another straight edge that faces out as it does, on its line or set back from it, or
    /// another arc of its circle. All of the top is then not the picked piece's to take.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop: each edge of the top is paid for before it is read.
    fn goes_on(
        &self,
        body: &Brep,
        blend: &Lone,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some(top) = body.face(self.top) else {
            return Ok(false);
        };
        // the outline runs one way round: an edge that faces out as the picked one runs its way
        let mut runs: Vec<(EdgeId, Vec3)> = Vec::new();
        for u in top.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, cx)?;
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if !blend.is_turned() {
                if matches!(curve, Curve::Line(_)) {
                    runs.push((e.id(), u.end().point() - u.start().point()));
                }
            } else if e.id() != self.edge && matches!(curve, Curve::Circle(_)) {
                let on = [0.0, 0.5, 1.0].iter().all(|t| {
                    let at = blend.place(self.top, curve.point(interval.evaluate(*t)));
                    at.is_some_and(|at| at.in_mm.mag() <= tol)
                });
                if on {
                    return Ok(true);
                }
            }
        }
        let own = runs.iter().find(|(e, _)| *e == self.edge);
        let Some(d) = own.and_then(|(_, d)| crate::crease::unit(*d)) else {
            return Ok(false);
        };
        Ok(runs
            .iter()
            .any(|(e, run)| *e != self.edge && run.dot(d) > tol && run.cross(d).length() <= tol))
    }

    /// Whether the blend passes over a bite beside the top that another pick ends on: its foot
    /// lies further in than the bite's wall reaches. The two picks are then one blend over the
    /// bite as if it were cut after it ([`crate::past_opening`]), not two each up to its wall.
    #[allow(clippy::too_many_arguments)]
    fn passed_over(
        &self,
        body: &Brep,
        blend: &Lone,
        picked: &BTreeSet<EdgeId>,
        nets: &mut Nets,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let (Some(foot), Some(over), Some(turn)) = (
            blend.foot(self.top),
            body.bounding_box(),
            Extent1d::new(0.0, std::f64::consts::TAU),
        ) else {
            return Ok(false);
        };
        let short =
            |in_mm: Ivl, reach: f64| under((in_mm + Ivl::from(reach) + Ivl::from(tol)).hi, foot.lo);
        let beside = |e: EdgeId| -> BTreeSet<FaceId> {
            body.edge(e)
                .into_iter()
                .flat_map(scx_brep::Edge::ends)
                .flat_map(|v| faces_at(body, v))
                .collect()
        };
        let here = beside(self.edge);
        let mut ends: Option<BTreeSet<FaceId>> = None;
        for (o, side) in &self.others {
            if *side == self.wall || !here.contains(side) {
                continue;
            }
            let Some(EdgeShape::Curve { curve, .. }) = body.edge(*o).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            let passed = match curve {
                Curve::Circle(c) => blend
                    .turning(self.top, c.frame().origin(), c.radius().mm())
                    .into_iter()
                    .filter_map(|p| blend.place(self.top, p))
                    .all(|at| short(at.in_mm, 0.0)),
                Curve::Ellipse(_) => all_along(curve, turn, |p, reach| {
                    blend
                        .place(self.top, p)
                        .is_some_and(|at| short(at.in_mm, reach))
                }),
                _ => false,
            };
            if !passed {
                continue;
            }
            let ends = ends.get_or_insert_with(|| {
                picked
                    .iter()
                    .filter(|e| **e != self.edge)
                    .flat_map(|e| beside(*e))
                    .collect()
            });
            for &f in ends.iter() {
                // one of another kind is no wall of this top
                read(body, [f], nets, budget, cx)?;
                if let (Some(a), Some(b)) = (nets.surface(body, f), nets.surface(body, *side))
                    && scx_surface::same_surface(a, b, &over, body.resolution())
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// The blend's solid's run along the edge, past the column by a tenth of its own length each way,
/// where the top reaches `along` and the drops `lower`. Its ends then cross no corner of the column,
/// and what it meets beyond the walls is not taken.
fn span(body: &Brep, blend: &Lone, along: &[f64], lower: &[f64]) -> Option<[f64; 2]> {
    let reach = |from: [f64; 2], over: &[f64]| {
        let [a, b] = from;
        [
            over.iter().copied().fold(a, f64::min),
            over.iter().copied().fold(b, f64::max),
        ]
    };
    let top = reach([0.0, blend.run(body)?], along);
    let all = reach(top, lower);
    // a wall that bulges and leans between two drops moves out as they do
    let out = (top[0] - all[0]).max(all[1] - top[1]);
    let (from, to) = (top[0] - out, top[1] + out);
    let past = 0.1 * (to - from);
    let span = [from - past, to + past];
    (!blend.is_turned() || span[1] - span[0] < std::f64::consts::PI).then_some(span)
}

/// Reads the nets among `faces` as the planes, cylinders and cones they are; whether every one
/// of the faces is of such a kind.
fn read(
    body: &Brep,
    faces: impl IntoIterator<Item = FaceId>,
    nets: &mut Nets,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    for f in faces {
        // perf: one recognition a net face
        if nets.promotes()
            && nets.of(f).is_none()
            && matches!(
                body.face(f).map(scx_brep::Face::surface),
                Some(Surface::Nurbs(_))
            )
            && let Some(s) = read_as(body, f, tol, budget, cx.stop)?
        {
            nets.give(f, s);
        }
        if !nets.surface(body, f).is_some_and(|s| stands(s, false)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `x` is less than `y`: a length that is no number is under nothing.
fn under(x: f64, y: f64) -> bool {
    x < y
}

/// `body` with the blend `found` built and then the other picks blended by `rest` (module docs).
///
/// # Errors
///
/// [`InsertError::FaceUsedUp`], naming the edge, where a step does not finish; the other picks'
/// own refusal.
pub(crate) fn build(
    body: &Brep,
    asks: &[BlendAsk],
    found: &UsedUp,
    cx: &mut Cx<'_>,
    rest: impl FnOnce(&Brep, &[BlendAsk], &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let edge = found.edge;
    let failed = |cause: CreaseError| cause.or(|cause| InsertError::FaceUsedUp { edge, cause });
    let mut budget = cx.budget();
    let region = found.blend.region(body, found.span, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    let (tool, band) = region
        .map_err(failed)?
        .ok_or_else(|| failed(CreaseError::NoRound))?;
    let within = nested(&mut budget, cx, |cx| {
        boolean(body, &tool, BooleanOp::Intersect, cx)
    })
    .map_err(|e| failed(CreaseError::Boolean(e)))?;
    // the pieces the blend's face has in there
    let bands = made_from(&within, band);
    let held = region_of(&within, found.top).ok_or_else(|| failed(CreaseError::NoRound))?;
    // nothing in the piece but the part's own faces and the blend: it lies within the ends of the
    // blend's solid, which were placed from its corners
    let own: BTreeSet<FaceId> = body
        .faces()
        .flat_map(|f| within.changes.faces.kept(f.id()))
        .chain(bands.iter().copied())
        .collect();
    if within
        .body
        .region(held)
        .into_iter()
        .flat_map(|r| r.shells().collect::<Vec<_>>())
        .flat_map(|s| s.faces().map(|(f, _)| f.id()).collect::<Vec<_>>())
        .any(|f| !own.contains(&f))
    {
        return Err(failed(CreaseError::PastEnds));
    }
    let piece = crate::carry_on::piece(&within.body, held, cx)?
        .ok_or_else(|| failed(CreaseError::NoRound))?;
    let cut = nested(&mut budget, cx, |cx| {
        boolean(body, &piece, BooleanOp::Subtract, cx)
    })
    .map_err(|e| failed(CreaseError::Boolean(e)))?;
    let work = found.work + budget.charged();
    let faces: BTreeSet<FaceId> = bands.iter().flat_map(|b| made_from(&cut, *b)).collect();
    let definition = found
        .blend
        .blend()
        .ok_or_else(|| failed(CreaseError::NoRound))?;
    if faces.is_empty() {
        return Err(failed(CreaseError::NoRound));
    }
    let made: Vec<MadeFace> = faces
        .into_iter()
        .map(|face| MadeFace {
            wedge: None,
            face,
            edge,
            chain: 0,
            ask: found.ask,
            blend: MadeBlend::Rolled(definition.clone()),
        })
        .collect();
    let changes = operand_origins(cut.changes, |e| match e {
        Entity::Face(f) if bands.contains(&f) => vec![Origin::Edge(edge)],
        _ => vec![Origin::Free],
    });
    let done = Done::new(
        cut.body,
        changes,
        Report::new(cut.report.warnings, Vec::new(), Vec::new(), work),
    );
    with_the_rest(
        Blended::new(done, made, Vec::new()),
        asks,
        &BTreeSet::from([edge]),
        cx,
        rest,
    )
}

/// `first`, the blend of the edges `taken` of `asks`, with the other picks blended on its body by `rest`,
/// each still under its own ask.
///
/// # Errors
///
/// Those of `rest`.
pub(crate) fn with_the_rest(
    first: Blended,
    asks: &[BlendAsk],
    taken: &BTreeSet<EdgeId>,
    cx: &mut Cx<'_>,
    rest: impl FnOnce(&Brep, &[BlendAsk], &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let Blended { done, mut made, .. } = first;
    let (mut changes, mut work) = (done.changes, done.report.work);
    // what the cut says of its result, then what the other picks' blend says of its own: that
    // edits the cut's body, so what it names keeps its identity
    let mut said = done.report.warnings;
    let mut out = done.body;
    // the other picks, each still under its own ask
    let mut places = Vec::new();
    let mut left = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let edges: Vec<EdgeId> = a
            .edges
            .iter()
            .copied()
            .filter(|e| !taken.contains(e))
            .collect();
        if !edges.is_empty() {
            places.push(i);
            left.push(BlendAsk { edges, ..a.clone() });
        }
    }
    let mut corners = Vec::new();
    if !left.is_empty() {
        let next = rest(&out, &left, cx)?;
        work += next.done.report.work;
        said = carried(&said, None, &next.done.changes, &next.done.body);
        said.extend(next.done.report.warnings);
        carry_made(&mut made, &mut corners, &next.done.changes, &next.done.body);
        for mut m in next.made {
            m.ask = places.get(m.ask).copied().unwrap_or(m.ask);
            m.chain += 1;
            made.push(m);
        }
        corners = crate::made_corner::joined(
            corners,
            next.corners,
            &changes,
            &next.done.changes,
            &next.done.body,
        );
        changes = changes.then(next.done.changes, &next.done.body, |o| o);
        out = next.done.body;
    }
    let mut report = reported(&out, work);
    said.append(&mut report.warnings);
    report.warnings = marked(said, &out);
    report.warnings.dedup();
    Ok(Blended::new(Done::new(out, changes, report), made, corners))
}

/// The faces of `done` that came of the face `f` of its tool.
fn made_from<K>(done: &Done<K>, f: FaceId) -> Vec<FaceId> {
    let from = Origin::Operand(Operand::from_raw(1), Entity::Face(f));
    done.changes
        .faces
        .created
        .iter()
        .filter(|(g, os)| done.body.face(*g).is_some() && os.contains(from))
        .map(|(g, _)| *g)
        .collect()
}

/// The one solid region of `done` whose boundary holds what is left of the edited body's face
/// `f`.
fn region_of<K>(done: &Done<K>, f: FaceId) -> Option<RegionId> {
    let mut held = BTreeSet::new();
    for g in done.changes.faces.kept(f) {
        let Some(face) = done.body.face(g) else {
            continue;
        };
        for side in [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back] {
            let region = face.shell(side).region();
            if region.is_solid() {
                held.insert(region.id());
            }
        }
    }
    let one = held.pop_first()?;
    held.is_empty().then_some(one)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment};

    use super::*;

    /// A two-span line far out, where neighbouring numbers are 2^-14 apart, from 1 + 2^-14 below
    /// the top to 1 below it, the depth of the wall's foot. Its box's middle rounds onto one end,
    /// so half the box's diagonal does not reach the other.
    #[test]
    fn a_piece_whose_middle_rounds_is_not_clear_of_the_foot_it_ends_on() {
        // 2^38 and 2^-14
        let (h, u) = (274_877_906_944.0, 1.0 / 16_384.0);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let points = vec![[h, 0.0, 0.0], [h, 2e-5, 0.0], [h + u, 4e-5, 0.0]];
        let curve = Curve::Nurbs(Arc::new(
            NurbsCurve::<3>::new(knots, points.clone(), None).unwrap(),
        ));
        let over = Extent1d::new(0.0, 1.0).unwrap();

        let (mid, reach) = ball(curve.enclose_over(0.0, 1.0));
        for [x, y, z] in points {
            let far = (Point3::new(x, y, z) - mid).length();
            assert!(far <= reach, "{far} past {reach}");
        }

        let half = Ivl::from(0.5).sqrt();
        let section = Under {
            foot: Ivl::from(1.0),
            low: Ivl::from(1.0),
            normal: [half; 2],
            stretch: 1.0,
        };
        let down = Down {
            at: Point3::new(h + 1.0 + u, 0.0, 0.0),
            down: -Vec3::X,
        };
        let clear = |p: Point3| clear_at(&section, &down, Ivl::from(0.0), p, 1e-5);
        assert!(clear(curve.point(0.0)) > 0.0 && clear(curve.point(1.0)) < 0.0);
        assert!(!all_along(&curve, over, |p, reach| {
            under(moved(&section, reach), clear(p))
        }));
    }

    /// A sliver between two flat walls under an arc of radius 50, its top gone under a round of 3.
    /// A plate 4 deep, a bore through it beside its edge, and a chamfer of 5.25 on the longer piece: the top
    /// is shared, so nothing is found. What was read is told whether the read ends, runs out at any grant or
    /// is stopped where it goes round the top.
    #[test]
    fn what_a_look_that_ends_early_read_is_told() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_num::error::ErrorKind;

        use crate::past_opening::tests::{fail_after, steps};

        let doc = Document::default();
        let mm = Length::from_mm;
        let body = {
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let plate = scx_make::block(&Frame::WORLD, [15.0, 4.0, 10.0].map(mm), cx).unwrap();
            let at = Frame::new(Point3::new(5.0, 1.0, -1.0), Vec3::Z, Vec3::X).unwrap();
            let bore = scx_make::cylinder(&at, mm(2.125), mm(20.0), cx).unwrap();
            boolean(&plate.body, &bore.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let right = |e: &scx_brep::Edge<'_>| {
            let ends = [e.start().point(), e.end().point()];
            let (low, high) = (ends[0].x.min(ends[1].x), ends[0].x.max(ends[1].x));
            ends.iter().all(|p| p.y.abs() < 1e-9 && p.z > 9.0) && low > 5.0 && high > 14.0
        };
        let asks = [BlendAsk {
            edges: vec![body.edges().find(right).unwrap().id()],
            size: Size::Chamfer(crate::Chamfer::Equal(mm(5.25))),
            section: Section::Chord,
        }];
        let look = |settings: &Settings, stop: &Stop| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
            let found = find(&body, &asks, &BlendOptions::default(), &mut cx);
            let found = found.map(|f| f.is_some()).map_err(|e| e.kind());
            (found, scratch.charged() + scratch.unreported())
        };
        let open = Settings::new();
        let (found, all) = look(&open, &Stop::new());
        assert_eq!(found, Ok(false));
        assert!(all > 2, "{all}");
        for grant in 0..all {
            let (found, told) = look(&Settings::new().with_budget(grant), &Stop::new());
            assert_eq!(found, Err(ErrorKind::Exhausted), "{grant}");
            assert!(
                told > grant && told <= all,
                "{told} of {all}, given {grant}"
            );
        }
        let stop = Stop::new();
        let round = steps(&stop, "pay", || {
            assert!(look(&open, &stop).0.is_ok());
        });
        assert!(round > 0);
        let stop = Stop::new();
        let _last = fail_after(&stop, ("pay", round - 1));
        let (found, told) = look(&open, &stop);
        assert_eq!(found, Err(ErrorKind::Cancelled));
        assert!(told > 0 && told <= all, "{told} of {all}");
    }

    /// The blend's solid stopped short within it is refused by name: an end of it bounds the piece.
    #[test]
    fn a_blend_stopped_short_of_the_column_is_refused_by_name() {
        fn rest(_: &Brep, _: &[BlendAsk], _: &mut Cx<'_>) -> Result<Blended, InsertError> {
            panic!("no other pick")
        }
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let (y, tip) = (1.0, Point2::new(48.0, 0.0));
        let x = (50.0f64 * 50.0 - y * y).sqrt();
        let (a, b) = (Point2::new(x, -y), Point2::new(x, y));
        let segs = vec![
            Segment::line(tip, a),
            Segment::arc(Point2::ORIGIN, a, b, Sense::Forward),
            Segment::line(b, tip),
        ];
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = extrude(&region, &frame, Span::new(mm(0.0), mm(20.0)), cx)
            .unwrap()
            .body;
        let edge = body
            .edges()
            .find(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                ) && e.start().point().z > 10.0
            })
            .unwrap()
            .id();
        let asks = [BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        }];
        let mut found = find(&body, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .unwrap();
        assert!(build(&body, &asks, &found, cx, rest).is_ok());

        let [from, to] = found.span;
        let quarter = 0.25 * (to - from);
        found.span = [from + quarter, to - quarter];
        let refused = build(&body, &asks, &found, cx, rest);
        assert!(
            matches!(
                &refused,
                Err(InsertError::FaceUsedUp { edge: e, cause: CreaseError::PastEnds }) if *e == edge
            ),
            "{:?}",
            refused.err()
        );
    }
}
