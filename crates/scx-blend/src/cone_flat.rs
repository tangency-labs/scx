// Written for solidcorex. Apache-2.0.
//! The rounds of a cone's rim and of a flat's outline on that cone where they run into each
//! other (row `PF6586`, decision D97): each is cut where it meets the other, in a sharp line.
//!
//! A cone that narrows towards a top square to its axis is cut by a flat. The rim is the edge
//! between the cone and the top, the outline the edge between the cone and the flat, and both
//! are asked. Three bodies lie close together:
//!
//! - the flat cuts a little off the top: a short straight edge lies between the two, not asked,
//!   and the rounds use it up;
//! - the flat just touches the rim, at one point (SolidCraft #26813's body);
//! - the flat stays a little outside the rim: the outline turns back below it, and the two
//!   rounds overlap on the cone between them.
//!
//! **What is built.** The body less what the rim's round takes off, less what the outline's
//! round takes off, each round made alone on a cone where nothing is in its way. This is the
//! law of the crease trim's joint request (ruling `PF2689`) and of a ball's rim circles
//! ([`crate::crease::rings`], row `PF6404`), and it is continuous through the touch. The pin
//! rolls the ball over the point of the touch, as if the flat and the top had an edge there
//! (`blend::touching_faces`, ported in [`crate::touching_faces`]), and refuses both sizes
//! beside it: docs/12 `pin-round-at-a-cone-rim-s-touch-rolled`.
//!
//! **The regions.** The rim's: the cone's piece under the top, whole round the axis, less
//! itself with its rim rounded. The outline's: the cone carried on past the body's ends, up
//! past the outline's turning point and down past its ends, cut by the flat, less itself with
//! the outline rounded. A round's section stands square to its edge, which leans on the cone,
//! so the section over a point of the body reaches [`CARRY`] radii past it at most: the cone is
//! carried that far, or half way to its apex. Both rounds are the blend's own, asked of a plain
//! body, and the outline's touches the cone and the flat along its rails: stated to the
//! Booleans ([`Fact::TangentAlong`]) where proved, so its contact is not traced.
//!
//! **When** ([`plan`]). Decided up front in closed form, from the cone, the planes and the
//! sizes. With the flat's distance `d` from the axis at the top's plane and the rim's radius
//! `R`:
//!
//! - `d <= R`: the straight edge is `2 sqrt(R² - d²)` long; each round leaves of it what lies
//!   between its rails' ends there. No more than the zone left counts as used up. More: not
//!   this case, and the plan goes on as before.
//! - `d > R`: in the plane through the axis square to the flat the cone, the top and the flat
//!   are three lines and each round a circle tangent to two of them, its feet `r tan(phi / 2)`
//!   from their crossing, `phi` between the two outward normals. The rounds run into each other
//!   where the two feet on the cone pass each other; apart, the blend goes on as before.
//!
//! **Not taken here**: asks that are not circular rounds of one radius, an edge asked that is
//! neither rim nor outline, a rim or outline asked in part, a concave edge, a cone that widens
//! towards the top, a flat leaning so far that its outline does not turn below the rim, NURBS
//! images of the cone.

use scx_boolean::{BooleanOp, Fact, Incidences, Standing, boolean_given};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin};
use scx_make::cone;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Cone, Surface};

use crate::balance::{nested, on_balance, route_tried};
use crate::corner::BlendOptions;
use crate::crease::{CreaseError, keep_side, unit};
use crate::insert::{blend_past_touching, reported};
use crate::keep_features::operand_origins;
use crate::plan::{Bend, Character, Overflow, character};
use crate::touching_faces::{angle, outward};
use crate::{BlendAsk, Blended, InsertError, MadeBlend, MadeFace, PlanError, RollWhy, Size};

/// How many radii past the body the cone is carried for the outline's round. A section of the
/// round reaches no farther from its edge than the ball's two feet, `2 r`, and its edge no
/// farther along the axis; twice that keeps the carried cone's own ends clear of it.
const CARRY: f64 = 4.0;

/// The cone and its top.
struct Rim {
    cone: Cone,
    wall: FaceId,
    top: FaceId,
    /// Where the axis meets the top, and its unit direction out of the body there.
    centre: Point3,
    axis: Vec3,
    /// The cone's radius at the top and its change with the height along `axis`: below zero.
    radius: f64,
    slope: f64,
    edges: Vec<EdgeId>,
    /// The round asked and its ask.
    round: f64,
    ask: usize,
}

/// A flat that cuts the cone, its outline there asked: all the faces on one plane, which another
/// feature may have cut apart.
struct Flat {
    /// Its unit normal out of the body and its distance from [`Rim::centre`] along it.
    out: Vec3,
    far: f64,
    edges: Vec<EdgeId>,
    round: f64,
    ask: usize,
}

/// Where the rounds of a rim and an outline stand to each other.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Meet {
    /// They run into each other; the outline turns at this height above the top.
    Overlap {
        /// The height, below zero where the flat stays outside the rim.
        turn: f64,
    },
    /// They leave something between them, or this is not the class (module docs).
    Not,
}

/// How a rim's round and an outline's stand to each other (module docs): `radius` and `slope`
/// the cone's at the top, `[across, up]` the flat's normal across and along the axis, `far` its
/// distance from the axis' point on the top, `[rim, line]` the two radii.
fn meet(
    [radius, slope]: [f64; 2],
    [across, up]: [f64; 2],
    far: f64,
    [rim, line]: [f64; 2],
    zone: f64,
) -> Meet {
    // the flat's line `across x + up h = far` against the cone's `x = radius + slope h`
    let closing = across * slope + up;
    if !(slope < 0.0 && across > 0.0 && closing < 0.0) {
        return Meet::Not;
    }
    let turn = (far - radius * across) / closing;
    let d = far / across;
    let steep = (1.0 + slope * slope).sqrt();
    if d <= radius {
        // the half length of the top's straight edge each round leaves: to the rim's rail on
        // the top, and to the outline's on the flat, `rim`'s feet from the edge's ends
        let half = |r: f64, x: f64| (r * r - x * x).max(0.0).sqrt();
        let phi = fmath::atan2(1.0, -slope);
        let left_rim = half(radius - rim * fmath::tan(phi / 2.0), d);
        // the ball on the flat and the cone, its foot on the flat at the top's height: its
        // centre stands `line` inside both
        let height = -line * up;
        let inner = radius + slope * height - line * steep;
        let left_line = if inner > 0.0 {
            half(inner, d - line * across)
        } else {
            0.0
        };
        if 2.0 * left_rim.min(left_line) <= zone {
            Meet::Overlap { turn }
        } else {
            Meet::Not
        }
    } else {
        let cone = [1.0 / steep, -slope / steep];
        let foot = |n: [f64; 2], r: f64| {
            let (dot, cross) = (
                n[0] * cone[0] + n[1] * cone[1],
                n[0] * cone[1] - n[1] * cone[0],
            );
            r * fmath::tan(fmath::atan2(cross.abs(), dot) / 2.0)
        };
        let between = -turn * steep;
        if foot([0.0, 1.0], rim) + foot([across, up], line) - between > zone {
            Meet::Overlap { turn }
        } else {
            Meet::Not
        }
    }
}

/// The rim, and each flat with the height above the top at which its outline turns.
type Planned = (Rim, Vec<(Flat, f64)>);

/// The rim and the flats of `asks`, with where each outline turns: `None` where they are not of
/// this class or no two of their rounds run into each other (module docs).
fn plan(
    body: &Brep,
    asks: &[BlendAsk],
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Planned>, PlanError> {
    let mut wall: Option<FaceId> = None;
    // each other face of the asked edges, with the edges and their ask
    let mut beside: Vec<(FaceId, Vec<EdgeId>, usize)> = Vec::new();
    for (k, a) in asks.iter().enumerate() {
        if !matches!((&a.size, a.section), (Size::Radius(r), Section::Circle) if r.mm() > 0.0 && r.mm().is_finite())
        {
            return Ok(None);
        }
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                return Ok(None);
            };
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let [f, g] = faces[..] else {
                return Ok(None);
            };
            let is_cone = |f: FaceId| {
                matches!(
                    body.face(f).map(scx_brep::Face::surface),
                    Some(Surface::Cone(_))
                )
            };
            let (on, other) = match (is_cone(f), is_cone(g)) {
                (true, false) => (f, g),
                (false, true) => (g, f),
                _ => return Ok(None),
            };
            if *wall.get_or_insert(on) != on {
                return Ok(None);
            }
            match beside.iter_mut().find(|b| b.0 == other) {
                Some(b) if b.2 == k => b.1.push(e),
                Some(_) => return Ok(None),
                None => beside.push((other, vec![e], k)),
            }
        }
    }
    let Some(wall) = wall else {
        return Ok(None);
    };
    if beside.len() < 2 {
        return Ok(None);
    }
    let Some(Surface::Cone(cone)) = body.face(wall).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let (origin, z) = (cone.frame().origin(), Vec3::from(cone.frame().z()));
    let radius_of = |k: usize| match asks.get(k).map(|a| &a.size) {
        Some(Size::Radius(r)) => r.mm(),
        _ => f64::NAN,
    };
    let mut rim: Option<Rim> = None;
    // each flat's plane, by a point and its outward normal, its edges, their round and ask
    let mut sides: Vec<(Point3, Vec3, Vec<EdgeId>, f64, usize)> = Vec::new();
    for (face, edges, ask) in beside {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        // the whole of the face's edge with the cone is asked
        let shared = body
            .edges()
            .filter(|e| {
                let mut on = [false; 2];
                for f in e.fins() {
                    on[0] |= f.face == face;
                    on[1] |= f.face == wall;
                }
                on == [true; 2]
            })
            .count();
        let Some((plane, out)) = outward(body, face, acc, budget, stop)? else {
            return Ok(None);
        };
        if shared != edges.len() {
            return Ok(None);
        }
        let round = radius_of(ask);
        for &e in &edges {
            if character(body, e, round, budget, stop)? != Character::Sharp(Bend::Convex) {
                return Ok(None);
            }
        }
        // Where the plane meets the axis, not where its frame happens to stand on it, and how
        // far from square to the axis it stands over the rim: a rim point's distance `x` from
        // the axis is `R + slope h` with `h` its height over that point, at most `lean x`, so
        // `x <= R / (1 - |slope| lean)`.
        let (at, up) = (plane.frame().origin(), out.dot(z));
        let height = (at - origin).dot(out) / up;
        let lean = (out - z * up).length() / up.abs();
        let radius = cone.radius().mm() + cone.slope() * height;
        let widens = 1.0 - cone.slope().abs() * lean;
        let square = up.abs() > 0.5 && widens > 0.0 && lean * radius.abs() <= zone * widens;
        if square {
            let made = Rim {
                cone: *cone,
                wall,
                top: face,
                centre: origin + z * height,
                axis: if up > 0.0 { z } else { -z },
                radius,
                slope: cone.slope() * up.signum(),
                edges,
                round,
                ask,
            };
            if radius <= zone || rim.replace(made).is_some() {
                return Ok(None);
            }
        } else {
            sides.push((at, out, edges, round, ask));
        }
    }
    let Some(rim) = rim else {
        return Ok(None);
    };
    // Measured from the rim's centre, two faces are of one plane where the planes part by no
    // more than the zone as far out as the body reaches.
    let Some(b) = body.bounding_box() else {
        return Ok(None);
    };
    let reach = b
        .corners()
        .iter()
        .map(|p| p.distance(rim.centre))
        .fold(0.0, f64::max);
    let mut flats: Vec<Flat> = Vec::new();
    for (at, out, edges, round, ask) in sides {
        let far = (at - rim.centre).dot(out);
        let one = |f: &&mut Flat| (f.out - out).length() * reach + (f.far - far).abs() <= zone;
        match flats.iter_mut().find(one) {
            Some(f) if f.ask == ask => f.edges.extend(edges),
            Some(_) => return Ok(None),
            None => flats.push(Flat {
                out,
                far,
                edges,
                round,
                ask,
            }),
        }
    }
    let mut any = false;
    let mut with = Vec::with_capacity(flats.len());
    for f in flats {
        let up = f.out.dot(rim.axis);
        let across = (f.out - rim.axis * up).length();
        match meet(
            [rim.radius, rim.slope],
            [across, up],
            f.far,
            [rim.round, f.round],
            zone,
        ) {
            Meet::Overlap { turn } => {
                any = true;
                with.push((f, turn));
            }
            // a second flat clear of the rim's round, or cut by it as before: the whole plan
            // is the blend's own
            Meet::Not => return Ok(None),
        }
    }
    Ok(any.then_some((rim, with)))
}

/// What a round takes off, and its round face.
pub(crate) struct Region {
    pub(crate) body: Brep,
    pub(crate) round: FaceId,
    pub(crate) blend: MadeBlend,
    /// Whether a contact stated for the round rests on its net's sampled distance.
    estimated: bool,
}

/// The piece of `rim`'s cone from the height `lo` to `hi` along the axis, both from the top.
fn piece(rim: &Rim, [lo, hi]: [f64; 2], cx: &mut Cx<'_>) -> Result<Brep, CreaseError> {
    let x = unit(rim.cone.frame().x().into()).ok_or(CreaseError::NoRound)?;
    let frame = Frame::new(rim.centre + rim.axis * lo, rim.axis, x).ok_or(CreaseError::NoRound)?;
    let at = |h: f64| Length::from_mm(rim.radius + rim.slope * h);
    Ok(cone(&frame, [at(lo), at(hi)], Length::from_mm(hi - lo), cx)
        .map_err(CreaseError::Make)?
        .body)
}

/// `whole` less itself with its edges `edges` rounded `round`: what that round takes off. Its steps
/// share `on`, the caller's budget, or each has the context's own.
pub(crate) fn taken_off(
    whole: &Brep,
    edges: Vec<EdgeId>,
    round: f64,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Region, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(round)),
        section: Section::Circle,
    };
    let rounded = on_balance(
        budget,
        cx,
        |cx| {
            blend_past_touching(
                whole,
                &[ask],
                &BlendOptions::default(),
                crate::plan::Earlier::default(),
                cx,
            )
        },
        |made| made.as_ref().map_or(0, |made| made.done.report.work),
    )??;
    let [made] = &rounded.made[..] else {
        return Err(InsertError::Crease {
            chain,
            cause: CreaseError::NoRound,
        });
    };
    let (facts, estimated) = on_balance(
        budget,
        cx,
        |cx| contacts(&rounded.done.body, made.face, whole, cx),
        |_| 0,
    )??;
    let cut = on_balance(
        budget,
        cx,
        |cx| boolean_given(whole, &rounded.done.body, BooleanOp::Subtract, &facts, cx),
        |cut| cut.as_ref().map_or(0, |cut| cut.report.work),
    )?
    .map_err(|e| InsertError::Crease {
        chain,
        cause: CreaseError::Boolean(e),
    })?;
    let of = Origin::Operand(Operand::from_raw(1), Entity::Face(made.face));
    let mut round = cut
        .changes
        .faces
        .created
        .iter()
        .filter(|(f, os)| os.contains(of) && cut.body.face(*f).is_some())
        .map(|(f, _)| *f);
    let (Some(face), None) = (round.next(), round.next()) else {
        return Err(InsertError::Crease {
            chain,
            cause: CreaseError::NoRound,
        });
    };
    drop(round);
    Ok(Region {
        body: cut.body,
        round: face,
        blend: made.blend.clone(),
        estimated,
    })
}

/// The contacts of `tool`'s face `round` along its rails with the planes and cones of `on`,
/// each stated only where it stands on its own ([`Fact::stands_alone`]): one that does not is
/// traced. With them whether one of them is an estimate, no proof: the blend made of it owes it
/// ([`first`]).
fn contacts(
    tool: &Brep,
    round: FaceId,
    on: &Brep,
    cx: &mut Cx<'_>,
) -> Result<(Incidences, bool), InsertError> {
    let Some(face) = tool.face(round) else {
        return Ok((Incidences::NONE, false));
    };
    if !matches!(face.surface(), Surface::Procedural(_)) {
        return Ok((Incidences::NONE, false));
    }
    let zone = tool.resolution().zone().mm();
    let mut budget = cx.budget();
    let mut facts: Vec<Fact> = Vec::new();
    let mut estimated = false;
    for u in face.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let middle = curve.point(interval.mid());
        for g in on.faces() {
            let s = g.surface();
            if !matches!(s, Surface::Plane(_) | Surface::Cone(_)) {
                continue;
            }
            cx.stop.check()?;
            let off = s
                .invert(middle, None, None, &mut budget, cx.stop)
                .map_or(f64::INFINITY, |i| i.foot().distance);
            let fact = Fact::TangentAlong {
                operand: Operand::from_raw(1),
                edge: edge.id(),
                own: round,
                face: g.id(),
                order: 1,
            };
            if off > zone {
                continue;
            }
            let stands = fact.stands_alone(tool, on);
            if stands != Standing::NoProof {
                estimated |= stands == Standing::Estimated;
                facts.push(fact);
            }
        }
    }
    cx.scratch.note_charged(budget.uncounted());
    Ok((facts.into_iter().collect(), estimated))
}

/// What the rim's round takes off.
fn rim_region(
    rim: &Rim,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Region, InsertError> {
    let make = |cause| InsertError::Crease { chain, cause };
    let whole = piece(rim, [-CARRY * rim.round, 0.0], cx).map_err(make)?;
    let edges = between(&whole, |s, n| {
        matches!(s, Surface::Plane(_)) && n.dot(rim.axis) > 0.5
    });
    taken_off(&whole, edges, rim.round, chain, &mut *budget, cx)
}

/// What the round of `flat`'s outline takes off, the outline turning at the height `turn`.
fn outline_region(
    body: &Brep,
    rim: &Rim,
    (flat, turn): &(Flat, f64),
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Region, InsertError> {
    let make = |cause| InsertError::Crease { chain, cause };
    let Some(b) = body.bounding_box() else {
        return Err(make(CreaseError::NoRound));
    };
    let low = b
        .corners()
        .iter()
        .map(|p| (*p - rim.centre).dot(rim.axis))
        .fold(0.0, f64::min);
    let carry = CARRY * flat.round;
    let top = turn.max(0.0);
    let apex = -rim.radius / rim.slope;
    let span = [low - carry, (top + carry).min(0.5 * (top + apex))];
    let whole = piece(rim, span, cx).map_err(make)?;
    let big = 4.0 * ((span[1] - span[0]) + rim.radius + rim.slope * span[0]);
    let foot = rim.centre + flat.out * flat.far;
    let along = unit(rim.axis.cross(flat.out)).ok_or_else(|| make(CreaseError::NoRound))?;
    let cut = keep_side(&whole, foot, -flat.out, along, big, budget, cx).map_err(make)?;
    let edges = between(&cut, |s, n| {
        matches!(s, Surface::Plane(_)) && angle(n, flat.out) < 1e-6
    });
    taken_off(&cut, edges, flat.round, chain, &mut *budget, cx)
}

/// The edges of `body` between its cone and the plane face `is` names by its outward normal.
fn between(body: &Brep, is: impl Fn(&Surface, Vec3) -> bool) -> Vec<EdgeId> {
    let faces: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = Vec3::from(p.frame().z());
            let out = if f.shell(scx_brep::FaceSide::Front).region().is_solid() {
                -n
            } else {
                n
            };
            is(f.surface(), out)
        })
        .map(scx_brep::Face::id)
        .collect();
    let on_cone = |f: FaceId| {
        matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Cone(_))
        )
    };
    body.edges()
        .filter(|e| e.fins().any(|f| faces.contains(&f.face)) && e.fins().any(|f| on_cone(f.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// `asks` blended where a cone's rim and the outline of a flat on it are asked and their
/// rounds run into each other (module docs); `None`, nothing built, anywhere else, and where a
/// setback or a swept turn is asked.
///
/// # Errors
///
/// The plan's, a spent budget or a stop; the refusal of a round alone on its cone, or of a
/// Boolean ([`InsertError::Crease`]); [`RollWhy::Blocked`] where a region would take material
/// of another feature.
// perf: PF6586: two rounds on plain bodies and four Booleans where the pin's roll takes one
// Boolean and one blend
pub(crate) fn first(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    route_tried(cx, |budget, cx| first_on(body, asks, opts, budget, cx))
}

/// [`first`] on `budget`, its report's work still to be stated.
///
/// # Errors
///
/// Those of [`first`].
fn first_on(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if !opts.setbacks.is_empty() || opts.any_swept() {
        return Ok(None);
    }
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    let planned = plan(body, asks, acc, budget, cx.stop).map_err(InsertError::Plan)?;
    let Some((rim, flats)) = planned else {
        return Ok(None);
    };
    // the regions, the rim's first, each with the edges it rounds and its ask
    let region = rim_region(&rim, 0, budget, cx).map_err(|e| e.end_on_part_of(&rim.edges));
    let mut regions = vec![(region?, &rim.edges, rim.ask)];
    for (k, f) in flats.iter().enumerate() {
        let region = outline_region(body, &rim, f, k + 1, budget, cx)
            .map_err(|e| e.end_on_part_of(&f.0.edges))?;
        regions.push((region, &f.0.edges, f.0.ask));
    }
    let asked: Vec<EdgeId> = regions.iter().flat_map(|r| r.1).copied().collect();
    // a region stands out past the body, into space a lone vertex may be in
    let points = crate::set_aside::points(body, budget, cx)?;
    let mut at = points.as_ref().map_or(body, |p| &p.part).clone();
    let mut changes: Option<Changes> = None;
    for (chain, (region, edges, _)) in regions.iter_mut().enumerate() {
        let (facts, estimated) = on_balance(
            budget,
            cx,
            |cx| contacts(&region.body, region.round, &at, cx),
            |_| 0,
        )??;
        region.estimated |= estimated;
        let cut = nested(budget, cx, |cx| {
            boolean_given(&at, &region.body, BooleanOp::Subtract, &facts, cx)
        })
        .map_err(|e| InsertError::Crease {
            chain,
            cause: CreaseError::Boolean(e),
        })?;
        let mapped = operand_origins(cut.changes, |e| match e {
            Entity::Face(f) if f == region.round => {
                edges.iter().map(|e| Origin::Edge(*e)).collect()
            }
            _ => vec![Origin::Free],
        });
        let next = match changes {
            None => mapped,
            Some(before) => before.then(mapped, &cut.body, |o| o),
        };
        // of the region's faces only its round is left on the body, and the body's faces it
        // changed are the asked edges' own (the rim's round cuts the flat below an outline
        // that turns under it) and those they end on
        if let Some(face) = strayed(body, &rim, &asked, &next) {
            return Err(InsertError::Unrolled {
                overflow: Box::new(Overflow::Crosses {
                    chain,
                    other: usize::from(chain == 0),
                    face: rim.wall,
                    at: rim.centre,
                }),
                why: RollWhy::Blocked { face },
            });
        }
        changes = Some(next);
        at = cut.body;
    }
    let mut changes = changes.unwrap_or_default();
    if let (Some(points), Some(edge)) = (points, asked.first()) {
        at = (points.put_back(&at, &mut changes, 0, budget, cx)?)
            .ok_or(InsertError::InTheWay { edge: *edge })?;
    }
    let mut made = Vec::new();
    for (chain, (region, edges, ask)) in regions.iter().enumerate() {
        for &edge in *edges {
            let mut any = false;
            for (face, os) in &changes.faces.created {
                if os.contains(Origin::Edge(edge)) && runs_beside(body, &at, edge, *face) {
                    any = true;
                    made.push(MadeFace {
                        wedge: None,
                        face: *face,
                        edge,
                        chain,
                        ask: *ask,
                        blend: region.blend.clone(),
                    });
                }
            }
            // a pick the other rounds took away whole is named
            if !any {
                let by = regions
                    .iter()
                    .filter(|r| !r.1.contains(&edge))
                    .find_map(|r| r.1.first().copied());
                cx.scratch.note_warning(scx_brep::op::Warning {
                    entity: Entity::Edge(edge),
                    kind: scx_brep::op::WarningKind::PickNotHonoured {
                        why: scx_brep::op::NotHonoured::TakenByRound { by },
                    },
                });
            }
        }
    }
    // The Booleans note a sampled contact on one edge of the pair, which a later cut may take
    // away: the blend owes it for each round's face it leaves.
    for m in &made {
        if regions.get(m.chain).is_some_and(|r| r.0.estimated) {
            cx.scratch
                .owe(Owed::TangentContact, Some(Entity::Face(m.face)));
        }
    }
    crate::room::room(&at, &made, &[], budget, cx)?;
    let report = reported(&at, 0);
    Ok(Some(Blended::new(
        Done::new(at, changes, report),
        made,
        Vec::new(),
    )))
}

/// Whether `face` of the result runs along `edge` of the body: their boxes meet.
fn runs_beside(body: &Brep, at: &Brep, edge: EdgeId, face: FaceId) -> bool {
    let (Some(e), Some(f)) = (
        body.edge(edge).and_then(scx_brep::Edge::bounding_box),
        at.face(face).and_then(scx_brep::Face::bounding_box),
    ) else {
        return false;
    };
    boxes_run_beside(&e, &f, body.resolution().zone().mm())
}

/// Whether the box `e` of an edge and `f` of a face meet along the edge, by more than the point two
/// pieces of one outline share.
pub(crate) fn boxes_run_beside(e: &Extent3d, f: &Extent3d, zone: f64) -> bool {
    let over = |a: [f64; 2], b: [f64; 2]| a[1].min(b[1]) - a[0].max(b[0]);
    let (el, eh, fl, fh) = (e.min(), e.max(), f.min(), f.max());
    let along = [
        ([el.x, eh.x], [fl.x, fh.x]),
        ([el.y, eh.y], [fl.y, fh.y]),
        ([el.z, eh.z], [fl.z, fh.z]),
    ];
    along
        .iter()
        .all(|(a, b)| a[1] - a[0] <= 10.0 * zone || over(*a, *b) > 10.0 * zone)
}

/// A face of `body` that `changes` changed though it is neither a face of the asked `edges` nor
/// one at their ends, or the cone where a region left a face of its own beside its round.
fn strayed(body: &Brep, rim: &Rim, edges: &[EdgeId], changes: &Changes) -> Option<FaceId> {
    if changes
        .faces
        .created
        .iter()
        .any(|(_, os)| os.as_slice().iter().all(|o| *o == Origin::Free))
    {
        return Some(rim.wall);
    }
    let mut may = vec![rim.wall, rim.top];
    for e in edges {
        let Some(edge) = body.edge(*e) else { continue };
        may.extend(edge.fins().map(|f| f.face));
        for v in [edge.start(), edge.end()] {
            for x in v.edges() {
                may.extend(x.fins().map(|f| f.face));
            }
        }
    }
    changes
        .faces
        .replaced
        .iter()
        .map(|(f, _)| *f)
        .chain(changes.faces.removed.iter().copied())
        .find(|f| body.face(*f).is_some() && !may.contains(f))
}

#[cfg(test)]
mod tests {
    use super::{Meet, meet};

    /// The cone of radius 100 at z 0 and 50 at z 100, an upright flat at `d`, both rounds `r`.
    fn at(d: f64, r: f64) -> Meet {
        meet([50.0, -0.5], [1.0, 0.0], d, [r, r], 1e-5)
    }

    #[test]
    fn the_rounds_run_into_each_other_on_both_sides_of_the_touch() {
        assert_eq!(at(49.5, 5.0), Meet::Overlap { turn: 1.0 });
        assert_eq!(at(50.0, 5.0), Meet::Overlap { turn: 0.0 });
        assert_eq!(at(50.5, 5.0), Meet::Overlap { turn: -1.0 });
    }

    /// Below, the edge between them keeps a piece once the outline's rail or the rim's stops
    /// short of its middle: the rim's rail is `r tan(phi / 2)` in from the rim, `phi` the angle
    /// whose tangent is 2, so its radius there is `50 - 5 (sqrt 5 - 1) / 2`.
    #[test]
    fn a_flat_further_in_keeps_a_piece_of_the_edge() {
        let rail = 50.0 - 5.0 * (5.0_f64.sqrt() - 1.0) / 2.0;
        assert_eq!(at(rail - 0.5, 5.0), Meet::Not);
        assert!(matches!(at(rail + 0.5, 5.0), Meet::Overlap { .. }));
    }

    /// Outside, the feet on the cone are `r tan(phi / 2)` up and down it: `(sqrt 5 - 1) / 2` and
    /// `sqrt 5 - 2` radii, against `sqrt 5` times the flat's distance past the rim.
    #[test]
    fn a_flat_further_out_leaves_cone_between_the_rounds() {
        let s = 5.0_f64.sqrt();
        let last = 5.0 * ((s - 1.0) / 2.0 + s - 2.0) / s;
        assert_eq!(at(50.0 + last + 1e-3, 5.0), Meet::Not);
        assert!(matches!(at(50.0 + last - 1e-3, 5.0), Meet::Overlap { .. }));
    }
}
