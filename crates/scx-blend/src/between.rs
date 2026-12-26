// Written for solidcorex. Apache-2.0.
//! The round between two faces that share no edge (issue 610): the walls of two bosses on a
//! plate, joined by a filling whose free sides are the rounds of a ball that rolls between them.
//!
//! [`blend`](crate::blend) starts at an edge; here there is none. A [`BetweenAsk`] names the
//! faces of side A and of side B, the size and the section, and may name a point near the
//! round it is for. The ball that touches both sides stands in front of the gap or behind it,
//! so a gap has two rounds, and the filling is what they and the two sides close between them.
//!
//! **What is built.** Straight boss walls: each side is faces of one cylinder with the
//! material inside, and the two axes are parallel. Square to the axes the walls are two
//! circles of radii `R1` and `R2`, `D` apart, and a ball of radius `r` that touches both has its
//! centre `R1 + r` from one and `R2 + r` from the other. Its path is a line along the axes, so
//! each round is an exact cylinder, tangent to each wall along a line. Nothing is sampled or
//! fitted.
//!
//! One of the two sides may be flat: faces of one plane along the other side's axis, facing it.
//! The ball's centre is then `r` from the plane and `R + r` from the axis, its path a line as
//! before. Two flat walls leave no such line that closes a gap, and a groove's floor would be
//! swallowed by one round: both are refused as the walls they are ([`BetweenError::Wall`]).
//!
//! **Which rounds.** An ask without a point is for every round of its gap that no other ask
//! names. An ask with a point is for the round on the point's side of the plane through both
//! axes, or through the one axis and square to the flat wall, so the two rounds of a gap can
//! differ in size. One round alone closes no filling and is refused
//! ([`BetweenError::OtherSideOpen`]).
//!
//! **Which sizes.** The ball reaches from wall to wall for `r > (D - R1 - R2) / 2`. That is
//! not enough: up to a larger radius the round in front and the one behind cross, no material
//! stays between them and the ball rolls through the gap ([`section::waist`]; for equal walls
//! and equal balls up to `((D/2)^2 - R^2) / (2 R)`, beside a flat wall `D` from the axis up to
//! `(D - R) / (1 + sqrt(2 R / (R + D)))`). Two balls of different size are judged
//! together: a ball that would cross one of its own size can stand beside a larger one. Both
//! refusals name a radius only where the gap was filled with it, in this body and against the
//! other ball as asked ([`fill`]).
//!
//! **Where it ends.** Along the axes the filling runs as far as both walls stand across the
//! gap ([`wall::reach`]): to the face they stand on, or to the nearer of their own ends, whose
//! surface it carries on. That is a plane, square to the axes or slanting, a ball, a cone or a
//! cylinder across ([`lid`]). A boss whose rim is rounded, chamfered or domed ends at that rim,
//! and the filling ends flat there. Each end of the filling is one surface.
//!
//! **What is in the way.** The filling is united with the body, and what the union did decides:
//! it may touch the two sides and the flat faces at its two ends. Any other face it swallows,
//! cuts or lies flush with is a refusal naming the face ([`BetweenError::InTheWay`]), and so is a filling that
//! stands past the end of the face under it ([`BetweenError::NoFloor`]). A hole under the filling
//! or a pin inside it is found this way though the union closes the one and swallows the other
//! and is a sound body. As in
//! [`blend`](crate::blend), only the space the round fills is asked to be free, not the space
//! the ball rolls in.

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_bodyq::{PointClass, classify_point_under};
use scx_boolean::{BooleanError, BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, Done, Outcome, Warning};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Origin};
use scx_curve::{Curve, Line};
use scx_make::{MakeError, Span, extrude};
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Side, Support};
use scx_surface::{Cylinder, Surface, pcurve_of};

use crate::insert::{NoItems, reported};
use crate::keep_features::operand_origins;
use crate::{MadeBlend, Size};

mod error;
mod lid;
mod section;
mod wall;

pub use error::BetweenError;
use lid::{Ground, Lid};
use section::{Ball, Pair, Shape, waist};
use wall::{End, Level, Reach, Seat, Strip, Wall};

/// The least size built, in zones, of a radius, of the material between two rounds and of
/// the height they run over: [`crate::radius_supported`]'s.
const LEAST_ZONES: f64 = 8.0;

/// Faces to round between, with one size and section (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct BetweenAsk {
    /// The faces of side A and of side B, each in any order.
    pub sides: [Vec<FaceId>; 2],
    /// The size: a ball's radius.
    pub size: Size,
    /// The cross-section.
    pub section: Section,
    /// A point near the wanted round. Without one the ask is for every round of the gap
    /// between the sides that no other ask names by a point. The side it is on does not
    /// depend on which wall is named first, nor on the faces a wall is divided into.
    pub near: Option<Point3>,
}

/// The body with the gaps filled, and the rounds made.
#[derive(Debug, Clone)]
pub struct BlendedBetween {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The rounds made, gap by gap in the order asked: a list, not two faces for each gap.
    ///
    /// Where a gap has two separate rounds, the one in front comes before the one behind
    /// (in front is the side of `z x (B - A)`, with `z` side A's axis, or side B's where A is
    /// flat). Where the sides leave room for one round that runs all the way about, there is no
    /// front and no behind: a point has nothing to choose, and two sizes are refused
    /// ([`BetweenError::AskedTwice`]). Two straight boss walls, or one and a flat wall, always
    /// have two separate rounds, so nothing built today meets that case; read each round by
    /// [`MadeBetween::ask`] and [`MadeBetween::between`], not by its place.
    pub made: Vec<MadeBetween>,
}

impl Outcome for BlendedBetween {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// One round made between two faces: the record that names it, as [`crate::MadeFace`] names a
/// round along an edge.
#[derive(Debug, Clone, PartialEq)]
pub struct MadeBetween {
    face: FaceId,
    between: [FaceId; 2],
    ask: usize,
    blend: MadeBlend,
}

impl MadeBetween {
    /// The face, in the blended body.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The face of side A and the one of side B the round starts on at its lower end, in the
    /// body asked.
    #[must_use]
    pub const fn between(&self) -> [FaceId; 2] {
        self.between
    }

    /// The ask it was made for.
    #[must_use]
    pub const fn ask(&self) -> usize {
        self.ask
    }

    /// The blend definition.
    #[must_use]
    pub const fn blend(&self) -> &MadeBlend {
        &self.blend
    }
}

/// The asks of one gap.
struct Gap {
    /// The two sides' faces in the body asked, ascending, as the first ask names them.
    sides: [Vec<FaceId>; 2],
    /// The asks, with their points.
    asks: Vec<(usize, Option<Point3>)>,
}

/// `body` with the gaps between the faces `asks` name filled between rounds (the module docs),
/// within `cx.doc`'s resolution. Asks that name the same two sides, in either order, are for one
/// gap; gaps are filled one after another in the order they are first asked.
///
/// # Errors
///
/// A [`BetweenError`], `body` as it was:
///
/// - refused, for the caller to change the ask: a face or size that is none, sides that share
///   an edge, one round alone, a ball that does not reach or rolls through (naming a radius
///   that fills the gap, where one was found), walls no ball touches or that stand over no
///   common height, another face in the way, no floor under the filling;
/// - unsupported: a side that is neither a straight boss wall nor a flat wall along the other's
///   axis, two flat sides, axes that lean to each other, an end on a face that is none of those
///   the module docs name or on two that cross in the gap, another size or section, an edge that
///   parts a wall in the gap, such as a groove's, which leaves two stretches of height to choose
///   from;
/// - a spent budget, a stop, or a defect where the filling is not made or united.
pub fn blend_between(
    body: &Brep,
    asks: &[BetweenAsk],
    cx: &mut Cx<'_>,
) -> Result<BlendedBetween, BetweenError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(BetweenError::OtherDocument);
    }
    let gaps = gaps(body, asks)?;
    cx.own_budget(|budget, cx| filled_all(body, &gaps, asks, budget, cx))
}

/// The gaps filled one after another ([`blend_between`]), on one budget.
fn filled_all(
    body: &Brep,
    gaps: &[Gap],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedBetween, BetweenError> {
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let mut made: Vec<MadeBetween> = Vec::new();
    for gap in gaps {
        cx.stop.check()?;
        // the sides as the gaps filled before left them
        let here = gap.sides.clone().map(|side| match &changes {
            None => side,
            Some(c) => {
                let kept: BTreeSet<FaceId> = side.iter().flat_map(|&f| c.faces.kept(f)).collect();
                kept.into_iter().collect()
            }
        });
        let filled = fill(&at, &here, &gap.asks, asks, budget, cx).map_err(|e| match &changes {
            None => e,
            Some(c) => in_asked(e, body, c, &made, gap),
        })?;
        let source = |f: FaceId| changes.as_ref().and_then(|c| asked_face(body, c, f));
        made.extend(filled.made.into_iter().map(|m| MadeBetween {
            between: m.between.map(|f| source(f).unwrap_or(f)),
            ..m
        }));
        changes = Some(match changes {
            None => filled.changes,
            Some(before) => before.then(filled.changes, &filled.body, |o| o),
        });
        at = filled.body;
    }
    let report = reported(&at, budget.used());
    Ok(BlendedBetween {
        done: Done::new(at, changes.unwrap_or_default(), report),
        made,
    })
}

/// The face of the asked `body` that `f` is, or is a piece of, after `changes`.
fn asked_face(body: &Brep, changes: &Changes, f: FaceId) -> Option<FaceId> {
    changes.faces.origins(f).map_or_else(
        || body.face(f).map(scx_brep::Face::id),
        |os| {
            os.iter().find_map(|o| match o {
                Origin::Face(f) => Some(*f),
                _ => None,
            })
        },
    )
}

/// A refusal met after gaps were filled (`changes`), in the entities of the asked body.
fn in_asked(
    e: BetweenError,
    body: &Brep,
    changes: &Changes,
    made: &[MadeBetween],
    gap: &Gap,
) -> BetweenError {
    let ask = gap.asks.first().map_or(0, |a| a.0);
    match e {
        BetweenError::InTheWay { face } | BetweenError::NoFloor { face }
            if made.iter().any(|m| m.face == face) =>
        {
            BetweenError::FillsMeet { ask }
        }
        BetweenError::InTheWay { face } => asked_face(body, changes, face)
            .map_or(BetweenError::FillsMeet { ask }, |face| {
                BetweenError::InTheWay { face }
            }),
        BetweenError::NoFloor { face } => asked_face(body, changes, face)
            .map_or(BetweenError::FillsMeet { ask }, |face| {
                BetweenError::NoFloor { face }
            }),
        // an edge an earlier filling left on the wall
        BetweenError::WallCut { edge } if body.edge(edge).is_none() => {
            BetweenError::FillsMeet { ask }
        }
        e => e,
    }
}

/// The asks read and grouped by the two sides they name.
fn gaps(body: &Brep, asks: &[BetweenAsk]) -> Result<Vec<Gap>, BetweenError> {
    if asks.is_empty() {
        return Err(BetweenError::NoAsks);
    }
    let zone = body.resolution().zone().mm();
    let mut out: Vec<Gap> = Vec::new();
    for (i, ask) in asks.iter().enumerate() {
        let Size::Radius(size) = ask.size else {
            return Err(BetweenError::SizeKind { ask: i });
        };
        if ask.section != Section::Circle {
            return Err(BetweenError::Section { ask: i });
        }
        if !(size.mm().is_finite() && crate::radius_supported(size.mm(), zone)) {
            return Err(BetweenError::Size { size });
        }
        if ask.near.is_some_and(|p| !p.is_finite()) {
            return Err(BetweenError::Near);
        }
        let sides = ask.sides.clone().map(|mut side| {
            side.sort_unstable();
            side.dedup();
            side
        });
        for side in &sides {
            if side.is_empty() {
                return Err(BetweenError::NoFaces);
            }
            if let Some(&face) = side.iter().find(|&&f| body.face(f).is_none()) {
                return Err(BetweenError::NoFace { face });
            }
        }
        let [a, b] = &sides;
        if let Some(&face) = a.iter().find(|f| b.binary_search(f).is_ok()) {
            return Err(BetweenError::BothSides { face });
        }
        let asked = (i, ask.near);
        match out.iter_mut().find(|g| {
            let [c, d] = &g.sides;
            (a, b) == (c, d) || (a, b) == (d, c)
        }) {
            Some(gap) => gap.asks.push(asked),
            None => out.push(Gap {
                sides,
                asks: vec![asked],
            }),
        }
    }
    Ok(out)
}

/// The radius of ask `i`: read by [`gaps`].
fn radius(asks: &[BetweenAsk], i: usize) -> f64 {
    match asks.get(i).map(|a| &a.size) {
        Some(Size::Radius(r)) => r.mm(),
        _ => f64::NAN,
    }
}

/// The ask of the round in front and of the one behind.
fn rounds_asked(
    seat: &Seat,
    gap: &[(usize, Option<Point3>)],
    asks: &[BetweenAsk],
    zone: f64,
) -> Result<[usize; 2], BetweenError> {
    let same = |a: usize, b: usize| {
        if radius(asks, a).to_bits() == radius(asks, b).to_bits() {
            Ok(())
        } else {
            Err(BetweenError::AskedTwice { asks: [a, b] })
        }
    };
    let (mut front, mut behind, mut both) = (None, None, None);
    for &(ask, near) in gap {
        let slot = match near {
            None => &mut both,
            Some(at) => {
                let across = (at - seat.origin).dot(seat.y);
                if across.abs() <= zone {
                    return Err(BetweenError::NearBoth { at });
                }
                if across > 0.0 {
                    &mut front
                } else {
                    &mut behind
                }
            }
        };
        match *slot {
            None => *slot = Some(ask),
            Some(before) => same(before, ask)?,
        }
    }
    match (front.or(both), behind.or(both)) {
        (Some(front), Some(behind)) => Ok([front, behind]),
        (front, behind) => Err(BetweenError::OtherSideOpen {
            ask: front.or(behind).unwrap_or(0),
        }),
    }
}

/// A gap filled.
struct Filled {
    body: Brep,
    changes: Changes,
    made: Vec<MadeBetween>,
}

/// The gap between `sides` (of `body`, ascending) filled between the rounds `gap` asks.
///
/// A refusal of a ball that is too small names a radius only where that radius fills the gap
/// here: it is tried, in place of the ask's and with everything else as asked. A larger ball
/// fills more, so the least radius the section allows is the one with the best chance; it is
/// tried first rounded up to a short number.
fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[(usize, Option<Point3>)],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let refusal = match fill_as_asked(body, sides, gap, asks, budget, cx) {
        Err(e) => e,
        filled => return filled,
    };
    let (BetweenError::TooSmall {
        ask,
        fits: Some(least),
        ..
    }
    | BetweenError::RollsThrough {
        ask,
        fits: Some(least),
        ..
    }) = refusal
    else {
        return Err(refusal);
    };
    let mut tried = asks.to_vec();
    for size in [section::short_above(least.mm()), least.mm()].map(Length::from_mm) {
        if let Some(ask) = tried.get_mut(ask) {
            ask.size = Size::Radius(size);
        }
        match fill_as_asked(body, sides, gap, &tried, budget, cx) {
            Ok(_) => return Err(refusal.with_fit(Some(size))),
            Err(BetweenError::Stopped) => return Err(BetweenError::Stopped),
            Err(_) => {}
        }
    }
    Err(refusal.with_fit(None))
}

/// [`fill`] at the sizes asked. A ball that is too small is refused with the least radius the
/// section allows in its place, which nothing has tried yet.
fn fill_as_asked(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[(usize, Option<Point3>)],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let zone = body.resolution().zone().mm();
    let [a, b] = sides;
    let (wall_a, wall_b) = (Wall::read(body, a)?, Wall::read(body, b)?);
    wall::faces_an_axis(body, [&wall_a, &wall_b])?;
    if let Some(edge) = shared_edge(body, a, b) {
        return Err(BetweenError::SharedEdge { edge });
    }
    if wall_a.solid != wall_b.solid {
        return Err(BetweenError::TwoSolids);
    }
    let (seat, apart) = wall::seat(body, [&wall_a, &wall_b])?;
    let asked = rounds_asked(&seat, gap, asks, zone)?;
    let shapes = [&wall_a, &wall_b].map(Wall::shape);
    let balls = balls(&Pair { shapes, apart }, asked, asks, zone)?;
    let strips = strips(shapes, apart, &balls);
    let ground = Ground::new(&strips, &balls).ok_or(BetweenError::Definition)?;
    let [strip_a, strip_b] = &strips;
    let before = budget.used();
    let read_a = wall_a.over(body, &seat, (strip_a, &ground), budget, cx.stop)?;
    let read_b = wall_b.over(body, &seat, (strip_b, &ground), budget, cx.stop)?;
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    let [read_a, read_b] = wall::together(body, &seat, &ground, [read_a, read_b]);
    let reads = [&read_a, &read_b];
    let reach = wall::reach(body, &seat, reads, (&strips, &ground), zone)?;
    let filling = filling(&seat, &strips, &balls, (&reach, &ground), budget, cx)?;
    let united = united(body, &filling.body, budget, cx)?;
    let faces = placed(
        [body, &united.body],
        &united.changes,
        &filling,
        sides,
        (&seat, &ground),
        &reach,
    )?;
    let mut made = Vec::with_capacity(2);
    for (((ball, ask), face), behind) in balls.iter().zip(asked).zip(faces).zip([false, true]) {
        let [foot_a, foot_b] = ball.feet;
        let between = [
            wall_a.face_at(
                &read_a,
                (&seat, strip_a),
                (foot_a, reach.lower.height),
                zone,
            ),
            wall_b.face_at(
                &read_b,
                (&seat, strip_b),
                (foot_b, reach.lower.height),
                zone,
            ),
        ];
        // from the round's lowest point to its highest
        let arc = ground.round(behind);
        let [[from, _], [_, to]] = [&reach.lower, &reach.upper].map(|l| l.along(arc));
        let heights = [from, to];
        let blend =
            definition(body, &seat, ball, between, heights, cx).ok_or(BetweenError::Definition)?;
        made.push(MadeBetween {
            face,
            between,
            ask,
            blend: MadeBlend::Rolled(blend),
        });
    }
    Ok(Filled {
        body: united.body,
        // the filling's faces stand for nothing of the body
        changes: operand_origins(united.changes, |_| vec![Origin::Free]),
        made,
    })
}

/// The part of each wall between its contacts with the balls in front and behind.
fn strips([a, b]: [Shape; 2], apart: f64, balls: &[Ball; 2]) -> [Strip; 2] {
    let [[front_a, front_b], [behind_a, behind_b]] = balls.map(|ball| ball.feet);
    [
        Strip {
            centre: Point2::new(0.0, 0.0),
            shape: a,
            contacts: [front_a, behind_a],
            toward: 1.0,
        },
        Strip {
            centre: Point2::new(apart, 0.0),
            shape: b,
            contacts: [front_b, behind_b],
            toward: -1.0,
        },
    ]
}

/// `body` united with `filling`.
fn united(
    body: &Brep,
    filling: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, BetweenError> {
    metered(
        budget,
        cx,
        |cx| boolean(body, filling, BooleanOp::Union, cx),
        |d| d.report.work,
    )
}

/// The first edge a face of `a` and one of `b` share.
fn shared_edge(body: &Brep, a: &[FaceId], b: &[FaceId]) -> Option<EdgeId> {
    a.iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().any(|x| b.binary_search(&x.face).is_ok()))
        .map(scx_brep::Edge::id)
        .min()
}

/// The balls in front and behind, or why they close no filling: where one is too small, with
/// the least radius in its place that leaves material between the two.
fn balls(
    pair: &Pair,
    [front, behind]: [usize; 2],
    asks: &[BetweenAsk],
    zone: f64,
) -> Result<[Ball; 2], BetweenError> {
    if pair.nested() {
        return Err(BetweenError::NoBall);
    }
    let gap = pair.gap();
    if gap <= LEAST_ZONES * zone {
        return Err(BetweenError::WallsCross);
    }
    let apart = |f: &Ball, b: &Ball| waist(f, b) > LEAST_ZONES * zone;
    // the least radius for `ask`, the other round as asked
    let fits = |ask: usize| {
        let at = |of: usize, r: f64| if of == ask { r } else { radius(asks, of) };
        pair.least(zone / (64.0 * f64::EPSILON), |r| {
            let (f, b) = (
                pair.ball(at(front, r), false),
                pair.ball(at(behind, r), true),
            );
            f.zip(b).is_some_and(|(f, b)| apart(&f, &b))
        })
        .map(Length::from_mm)
    };
    let ball = |ask: usize, behind: bool| {
        let r = radius(asks, ask);
        // the feet are placed within a few roundings of the radius
        if r * f64::EPSILON * 64.0 > zone {
            return Err(BetweenError::TooLarge { ask });
        }
        let ball = pair.ball(r, behind).ok_or_else(|| BetweenError::TooSmall {
            ask,
            gap: Length::from_mm(gap),
            fits: fits(ask),
        })?;
        // a round that bows less than the zone between its feet is no cylinder there
        if ball.bow() <= zone {
            return Err(BetweenError::TooLarge { ask });
        }
        Ok(ball)
    };
    let (f, b) = (ball(front, false)?, ball(behind, true)?);
    if !apart(&f, &b) {
        let ask = if b.radius < f.radius { behind } else { front };
        return Err(BetweenError::RollsThrough {
            asks: [front, behind],
            ask,
            fits: fits(ask),
        });
    }
    // two large balls meet again beyond the smaller wall
    let mut feet = f.feet.iter().zip(&b.feet);
    if feet.any(|(p, q)| (*p - *q).length() <= LEAST_ZONES * zone) {
        return Err(BetweenError::TooLarge { ask: front });
    }
    Ok([f, b])
}

/// The filling as a body of its own.
struct Filling {
    body: Brep,
    /// Its walls, in the order of its outline.
    walls: [FaceId; 4],
    /// Its lower end and its upper one.
    ends: [FaceId; 2],
}

/// The walls of the filling, in the order of its outline.
const BEHIND: usize = 0;
const FRONT: usize = 2;

/// The filling: its section between the two rounds and the two walls, extruded over `reach`,
/// past an end that is not square to the axes and cut there.
fn filling(
    seat: &Seat,
    [wall_a, wall_b]: &[Strip; 2],
    balls: &[Ball; 2],
    (reach, ground): (&Reach, &Ground),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filling, BetweenError> {
    let make = |e: MakeError| match e {
        MakeError::Stopped(_) => BetweenError::Stopped,
        e => BetweenError::Make(e),
    };
    let [front, back] = balls;
    let [fa, fb] = front.feet;
    let [ba, bb] = back.feet;
    // counter-clockwise: behind from A to B, up B's wall, in front back to A, down A's wall
    let arc = |c: Point2, s: Point2, e: Point2| Segment::arc(c, s, e, Sense::Reversed);
    let along = |wall: &Strip, s: Point2, e: Point2| match wall.shape {
        Shape::Round(_) => arc(wall.centre, s, e),
        Shape::Flat => Segment::line(s, e),
    };
    let outline = vec![
        arc(back.centre, ba, bb),
        along(wall_b, bb, fb),
        arc(front.centre, fb, fa),
        along(wall_a, fa, ba),
    ];
    let region =
        Region::new(outline, Vec::new(), cx.doc.resolution()).map_err(|e| make(e.into()))?;
    let frame = Frame::new(seat.origin, seat.z, seat.x).ok_or(BetweenError::Definition)?;
    let past = |level: &Level| match &level.lid {
        None => Ok::<_, BetweenError>((level.height, None)),
        Some(lid) => {
            let past = lid.past(ground, level.upper).ok_or_else(|| lid.refused())?;
            Ok((past.to, past.other))
        }
    };
    let ((from, under), (to, over)) = (past(&reach.lower)?, past(&reach.upper)?);
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    let made = cx
        .metered(budget, |cx| extrude(&region, &frame, span, cx))
        .map_err(make)?;
    let Some(&[behind, wall_b, in_front, wall_a]) = made.faces.walls.first().map(Vec::as_slice)
    else {
        return Err(BetweenError::Definition);
    };
    // an arc's radius is read back from its ends: each round takes the ball's own
    let mut draft = made.body.into_draft();
    for (f, ball) in [(in_front, front), (behind, back)] {
        let restated = draft.edit_face(f, |rec| {
            let Surface::Cylinder(c) = &rec.surface else {
                return None;
            };
            let radius = Length::from_mm(ball.radius);
            rec.surface = Surface::Cylinder(Cylinder::new(*c.frame(), radius, c.sense()).ok()?);
            Some(())
        });
        restated.flatten().ok_or(BetweenError::Definition)?;
    }
    let (body, _) = draft.finish(cx.doc).map_err(|_| BetweenError::Definition)?;
    let mut made = Filling {
        body,
        walls: [behind, wall_b, in_front, wall_a],
        ends: [made.faces.start, made.faces.end],
    };
    let [lower, upper] = [&reach.lower, &reach.upper].map(|l| l.height);
    let inside = seat.at(ground.middle, (lower + upper) / 2.0);
    for (level, other, far) in [(&reach.lower, under, to), (&reach.upper, over, from)] {
        if let Some(lid) = &level.lid {
            // a quadric's other root cuts the filling too where it comes past its far end
            let parted = other.filter(|(h, _)| if level.upper { *h > far } else { *h < far });
            let cut = Cut {
                lid,
                upper: level.upper,
                to: if level.upper { to } else { from },
                parted: match parted {
                    None => None,
                    Some((_, at)) => Some(at.ok_or_else(|| lid.refused())?),
                },
            };
            made = cut.made(&made, seat, ground, inside, budget, cx)?;
        }
    }
    Ok(made)
}

/// A filling's end cut by a lid.
struct Cut<'a> {
    lid: &'a Lid,
    upper: bool,
    /// The height the filling is made to, past the lid.
    to: f64,
    /// Where the surface crosses the filling again farther in: a height between, past which
    /// alone it cuts.
    parted: Option<f64>,
}

impl Cut<'_> {
    /// `filling` cut, keeping what `inside` lies in.
    fn made(
        &self,
        filling: &Filling,
        seat: &Seat,
        ground: &Ground,
        inside: Point3,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Filling, BetweenError> {
        let by = Tool::Surface(&self.lid.by);
        let front = self.lid.filling_in_front(self.upper);
        let body = match self.parted {
            None => {
                let sides = metered(
                    budget,
                    cx,
                    |cx| split(&filling.body, &by, cx),
                    |s| s.done.report.work,
                )?;
                let kept = if front { &sides.front } else { &sides.back };
                let lump = match kept.as_slice() {
                    [one] => *one,
                    several => {
                        let proofs = cx.settings.proofs;
                        let body = &sides.done.body;
                        match classify_point_under(body, inside, proofs, budget, cx.stop) {
                            Ok(PointClass::In(lump)) if several.contains(&lump) => lump,
                            Err(e) if e.kind() == ErrorKind::Cancelled => {
                                return Err(BetweenError::Stopped);
                            }
                            Err(e) if e.kind() == ErrorKind::Exhausted => {
                                return Err(BetweenError::Exhausted(Exhausted {
                                    limit: budget.limit(),
                                }));
                            }
                            _ => return Err(self.lid.refused()),
                        }
                    }
                };
                let part = sides.done.body.part(&[lump], cx.doc);
                part.map_err(|_| self.lid.refused())?.0
            }
            Some(at) => {
                // what lies past the surface, in a block that starts between its two roots
                let slab = ground.slab(seat, [at, self.to], cx)?;
                let sides = metered(
                    budget,
                    cx,
                    |cx| split(&slab, &by, cx),
                    |s| s.done.report.work,
                )?;
                let past = if front { &sides.back } else { &sides.front };
                let part = sides.done.body.part(past, cx.doc);
                let (past, _) = part.map_err(|_| self.lid.refused())?;
                let cut = |cx: &mut Cx<'_>| boolean(&filling.body, &past, BooleanOp::Subtract, cx);
                metered(budget, cx, cut, |d| d.report.work)?.body
            }
        };
        filling.cut(body, seat).ok_or_else(|| self.lid.refused())
    }
}

impl Filling {
    /// `body`, cut from this filling, with its faces named: its four walls, the end cut and the
    /// other one. `None` where that is not what it has.
    fn cut(&self, body: Brep, seat: &Seat) -> Option<Self> {
        let of = |f: FaceId| self.body.face(f).map(scx_brep::Face::surface);
        let on = |f: FaceId| {
            let own = of(f)?;
            let mut all = body.faces().filter(|g| g.surface() == own);
            let one = all.next()?.id();
            all.next().is_none().then_some(one)
        };
        let [a, b, c, d] = self.walls;
        let in_front = on(c)?;
        let walls = [on(a)?, on(b)?, in_front, on(d)?];
        let rest = |f: &FaceId| !walls.contains(f);
        let ends: Vec<FaceId> = body.faces().map(scx_brep::Face::id).filter(rest).collect();
        let &[one, two] = ends.as_slice() else {
            return None;
        };
        // the two ends keep apart along each side of the filling, but one of them may be higher at
        // the one wall than the other is at the other wall: they are compared where the round in
        // front meets the second wall, its farthest point along x
        let height = |f: FaceId| {
            let edges = body.face(f)?.uses().map(scx_brep::Use::edge);
            let shared = edges.filter(|e| e.fins().any(|x| x.face == in_front));
            shared
                .flat_map(|e| [e.start().point(), e.end().point()])
                .max_by(|p, q| (*p - *q).dot(seat.x).total_cmp(&0.0))
                .map(|p| seat.height(p))
        };
        let ends = if height(one)? < height(two)? {
            [one, two]
        } else {
            [two, one]
        };
        Some(Self { body, walls, ends })
    }
}

/// `f`, a Boolean, on what `budget` has left, charging it the `work` it reports: that is on a
/// budget of its own, which the scratch does not carry.
fn metered<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, BooleanError>,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, BetweenError> {
    let before = budget.used();
    let done = cx.metered(budget, f).map_err(|e| match e {
        BooleanError::Exhausted { limit } => BetweenError::Exhausted(Exhausted { limit }),
        BooleanError::Cancelled => BetweenError::Stopped,
        e => BetweenError::Union(Box::new(e)),
    })?;
    let noted = budget.used().saturating_sub(before);
    let extra = work(&done).saturating_sub(noted);
    cx.scratch.note_charged(extra);
    budget.record(extra);
    if budget.used() > budget.limit() {
        return Err(BetweenError::Exhausted(Exhausted {
            limit: budget.limit(),
        }));
    }
    Ok(done)
}

/// The rounds' faces in the united body, in front and behind, once the union is seen to have
/// put the filling in the gap and nothing else (module docs, "What is in the way").
fn placed(
    [body, after]: [&Brep; 2],
    changes: &Changes,
    filling: &Filling,
    sides: &[Vec<FaceId>; 2],
    (seat, ground): (&Seat, &Ground),
    reach: &Reach,
) -> Result<[FaceId; 2], BetweenError> {
    let faces = &changes.faces;
    // every face of the result a face of the filling is, or is part of
    let from = |f: FaceId| -> Vec<FaceId> {
        let of = |o: &Origin| matches!(*o, Origin::Operand(op, Entity::Face(g)) if op.raw() == 1 && g == f);
        let mut out: Vec<FaceId> = faces
            .created
            .iter()
            .filter(|(_, os)| os.iter().any(of))
            .map(|(c, _)| *c)
            .chain(
                faces
                    .merged
                    .iter()
                    .filter(|m| m.taken.iter().any(of))
                    .map(|m| m.survivor),
            )
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    };
    let of_filling = |o: &Origin| matches!(*o, Origin::Operand(op, _) if op.raw() == 1);
    let filling_faces: BTreeSet<FaceId> = faces
        .created
        .iter()
        .filter(|(_, os)| os.iter().any(of_filling))
        .map(|(f, _)| *f)
        .chain(
            faces
                .merged
                .iter()
                .filter(|m| m.taken.iter().any(of_filling))
                .map(|m| m.survivor),
        )
        .collect();
    let touched: BTreeSet<FaceId> = faces
        .replaced
        .iter()
        .map(|(f, _)| *f)
        .chain(faces.removed.iter().copied())
        .chain(faces.split.iter().map(|s| s.from))
        .chain(faces.merged.iter().flat_map(|m| m.absorbed.iter().copied()))
        .chain(faces.merged.iter().map(|m| m.survivor))
        .chain(faces.coincident.iter().map(|c| c.onto))
        .filter(|&f| {
            body.face(f)
                .is_some_and(|was| is_touched(was, after, &faces.kept(f), &filling_faces))
        })
        .collect();
    let zone = body.resolution().zone().mm();
    // whether a face lies at an end of the filling, facing as that end's surface does
    let lies_at = |f: FaceId, level: &Level| {
        if level.on.contains(&f) {
            return true;
        }
        if let Some(lid) = &level.lid {
            return lid.holds(body, f, seat, ground) && lid.faces_up == level.faces_up();
        }
        let start = body.face(f).and_then(|f| f.uses().next());
        start.is_some_and(|u| {
            let h = seat.height(u.edge().start().point());
            (h - level.height).abs() <= zone
                && wall::level_face(body, f, seat) == Some(level.faces_up())
        })
    };
    let [start, end] = filling.ends;
    for (level, end) in [(&reach.lower, start), (&reach.upper, end)] {
        if level.end == End::Floor && !from(end).is_empty() {
            let face = touched.iter().copied().find(|&f| lies_at(f, level));
            return Err(
                face.map_or(BetweenError::NotPlaced, |face| BetweenError::NoFloor {
                    face,
                }),
            );
        }
    }
    // whether a face that draws in from a wall's rim is met along that rim alone
    let at_rim = |f: FaceId, level: &Level| {
        level.drawn_in.contains(&f)
            && met_along(after, &faces.kept(f), &filling_faces, |p| {
                (seat.height(p) - level.height).abs() <= zone
            })
    };
    if let Some(&face) = touched.iter().find(|&&f| {
        sides.iter().all(|s| s.binary_search(&f).is_err())
            && ![&reach.lower, &reach.upper]
                .iter()
                .any(|l| lies_at(f, l) || at_rim(f, l))
    }) {
        return Err(BetweenError::InTheWay { face });
    }
    let (mut front, mut behind) = (None, None);
    for (i, &wall) in filling.walls.iter().enumerate() {
        match (i, &from(wall)[..]) {
            (FRONT, &[face]) => front = Some(face),
            (BEHIND, &[face]) => behind = Some(face),
            (FRONT | BEHIND, _) | (_, &[_, ..]) => return Err(BetweenError::NotPlaced),
            _ => {}
        }
    }
    match (front, behind) {
        (Some(front), Some(behind)) => Ok([front, behind]),
        _ => Err(BetweenError::NotPlaced),
    }
}

/// Whether the filling reached the face `was` of the body asked, which `kept` are of `after`:
/// it swallowed the face, lies flush with it, or cut it along a new edge. A face the union
/// changed otherwise is one it only tidied: a wall that is no longer a whole ring loses its
/// seam, and the edges on either side of the seam become one.
fn is_touched(
    was: scx_brep::Face<'_>,
    after: &Brep,
    kept: &[FaceId],
    filling: &BTreeSet<FaceId>,
) -> bool {
    let had: BTreeSet<EdgeId> = was.uses().map(|u| u.edge().id()).collect();
    let cut = |f: scx_brep::Face<'_>| {
        f.uses()
            .map(scx_brep::Use::edge)
            .any(|e| !had.contains(&e.id()) && e.fins().any(|x| filling.contains(&x.face)))
    };
    kept.is_empty()
        || kept
            .iter()
            .any(|f| filling.contains(f) || after.face(*f).is_some_and(cut))
}

/// Whether every edge the faces `kept` of `after` share with a face of the filling keeps to
/// where `on` holds, at its ends and between them; and there is no face both are.
fn met_along(
    after: &Brep,
    kept: &[FaceId],
    filling: &BTreeSet<FaceId>,
    on: impl Fn(Point3) -> bool,
) -> bool {
    kept.iter().filter_map(|&f| after.face(f)).all(|f| {
        !filling.contains(&f.id())
            && f.uses()
                .map(scx_brep::Use::edge)
                .filter(|e| e.fins().any(|x| filling.contains(&x.face)))
                .all(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => (0..=8)
                        .map(|i| interval.min() + interval.length() * f64::from(i) / 8.0)
                        .all(|t| on(curve.point(t))),
                    EdgeShape::Collapsed => on(e.start().point()),
                })
    }) && !kept.is_empty()
}

/// The definition of `ball`'s round between the faces `between`: its spine the line of the
/// ball's centre over `heights`, its rails the contact lines.
fn definition(
    body: &Brep,
    seat: &Seat,
    ball: &Ball,
    between: [FaceId; 2],
    heights: [f64; 2],
    cx: &Cx<'_>,
) -> Option<Blend> {
    let over = Extent1d::new(0.0, heights[1] - heights[0])?;
    let line = |p: Point2| {
        Line::new(seat.at(p, heights[0]), seat.z)
            .ok()
            .map(Curve::Line)
    };
    let support = |face: FaceId, foot: Point2| {
        let surface = body.face(face)?.surface();
        // the ball is out of the material, beside a boss wall as beside a flat one
        let side = match wall::material(body, face)? {
            (true, _) => Side::Back,
            (false, _) => Side::Front,
        };
        let rail = pcurve_of(&line(foot)?, surface, over, cx.doc.resolution()).ok()?;
        Some(Support::new(Arc::new(surface.clone()), side, rail))
    };
    let ([face_a, face_b], [foot_a, foot_b]) = (between, ball.feet);
    Blend::new(
        [support(face_a, foot_a)?, support(face_b, foot_b)?],
        line(ball.centre)?,
        scx_surface::blend::Size::Constant(Length::from_mm(ball.radius)),
        Section::Circle,
    )
    .ok()
}
