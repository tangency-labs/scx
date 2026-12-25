// Written for solidcorex. Apache-2.0.
//! A plane face whose every edge is blended, taken whole by its blends (pin #2401: the
//! pin's `fit_size::polygon_fit`, the fork's one face of
//! `SmFilletExecutive::NoteFitOfPolygonsTakenWhole`, and `refuse_polygons_taken_whole`).
//!
//! A convex polygon face each of whose straight edges is blended with a constant ball (a
//! round of one radius, or a chamfer of equal offsets) keeps some of itself only while the
//! balls stay short of its deepest point in their terms. Near edge `i` the ball touching the
//! face at inward depth `d` has radius `t_i d` (`t_i` 1 between square faces); so the largest
//! radius that leaves some of the face is the largest `rho` with `rho <= t_i (a_i . q + b_i)`
//! for every edge's line `a_i . q + b_i = 0` (inward unit normal `a_i`) at some point `q`: a
//! linear programme, at its best a vertex where three of the constraints are tight. Once the
//! least of the face's balls reaches it, to within the edge's accuracy, the face is taken
//! whole: its blends have no length on it, and the blend is refused as too large, naming that
//! bound less the pin's fit margin (open: at it the face is a point or a segment).
//!
//! Decided before the blend, from the face's geometry ([`taken_whole`]): the pin judges it
//! before its corners and the trace, whose rails of no length would fail first (scx refused
//! these as [`InsertError::CornerSolve`], naming no size).
//!
//! **At the limit** (row `PF7618`, pin #34897, #34947). Where every face taken is taken within the
//! edge's accuracy of its bound, and none past it, the face is a point or a segment: blends of
//! one size that meet only at mitres ([`mitred`]) then build the face's limiting shape (a roof's
//! ridge, a pyramid's apex) at the bound itself, each blend alone and the bodies intersected
//! ([`Taken::AtLimit`], the pin's `taken_whole::at_limit_apart`). A convex blend removes only
//! material beside its own edge, and two that meet where the third edge stays sharp and convex
//! meet where their surfaces cross, which is what the intersection keeps. The pin builds this
//! after its session refuses; here the face's geometry decides it first.
//!
//! How near the bound that is, is read on the face ([`judged`]): the bands that meet there each stand
//! off their place at the bound by no more than their own edge's accuracy, so the strip left is
//! no wider than the section tolerance. A round's foot moves by its radius's change over
//! `tan(wedge / 2)`, many times that change beside a sharp edge: such a strip is kept. That holds
//! between planes, so nothing is built at its limit where a support of a picked edge is anything
//! else: beside a cylinder the foot does not move in proportion to the size, and a ball read
//! near the edge does not tell where it stands. Only the
//! ring round such a face takes the bound's size (row `PF7857`: the strip was built with its ends one
//! vertex, a body that failed its check).
//!
//! Chamfers are judged in setbacks, not in their balls' radii: equal setbacks between unequal
//! walls have unequal balls, and the bound of a common ball is no common setback.
//!
//! An edge whose corners take its whole length is refused the same way ([`corners_take`]:
//! the fork's `sm_CornerTakesPerRadius`, the pin's `corner_takes_per_radius`).
//!
//! **Differs from the pin.** The pin reads any plane face whose edges are all blended; here
//! only a convex face of one loop is read. Of a face with a hole or a reflex corner the half
//! planes of its edges do not bound the face (the pin's "toward the middle" normal can point
//! out of it), so the programme's answer is not the face's deepest point; those keep the
//! blend as it was. A chamfer's fit is named in its own size (its setback), the pin's in its
//! ball's radius; the two agree between square faces. The pin takes an edge's corners only
//! between three planes; here also a corner beside a curved face where the face across the
//! edge is a plane square to it (row `PF2602`: the #851 knife-edge plate's upright at its
//! arc, rounded with the arc's and the front's top edges at its height, 10, which the pin
//! fails inside its build, its code 4, and scx failed at the corner as a defect).

// the pin's NaN-safe tests (`!(a > b)`) are kept as written
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::fit::{Ball, ball_through};
use crate::flat::line_of;
use crate::insert::edge_ball;
use crate::plan::{Character, FIT_MARGIN, character};
use crate::{Bend, BlendAsk, Chamfer, InsertError, PlanError, Size};

/// The pin's inward step from an edge's middle at which its ball is read, as a share of the
/// edge's length (`polygon_fit`: `d_in = 1e-3 length`).
const STEP_IN: f64 = 1.0e-3;

/// The pin's slack of a constraint at a vertex of the programme (`polygon_fit`:
/// `rho > t (a . q + b) (1 + 1e-12) + 1e-12` is infeasible), its `EFF_ZERO`.
const SLACK: f64 = 1.0e-12;

/// One asked edge's ball: its ask, the ball's radius (offset) and the ask's size per unit of
/// that radius.
#[derive(Clone, Copy)]
struct Rolled {
    radius: f64,
    per_radius: f64,
}

/// The refusal of an equal chamfer that takes a ball's flat whole (row `PF7129`): the flat is
/// the disc a plane cuts off a solid ball, its whole rim asked, and the chamfer's foot on it is
/// the size in from the rim. So at the rim's own radius nothing is left of the flat: the size
/// named is that radius less the fit margin. Read ahead of the plan, whose trace stops there at a ball tighter than the
/// chamfer needs, naming no size of the chamfer's.
fn ball_flat_taken(
    body: &Brep,
    asks: &[BlendAsk],
    (zone, tol): (f64, f64),
    budget: &mut Budget,
) -> Result<Option<InsertError>, InsertError> {
    let mut least: Option<(f64, EdgeId)> = None;
    for ask in asks {
        let Size::Chamfer(Chamfer::Equal(size)) = ask.size else {
            continue;
        };
        for &e in &ask.edges {
            budget.charge(1)?;
            let Some(edge) = body.edge(e) else { continue };
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } = edge.shape()
            else {
                continue;
            };
            let radius = c.radius().mm();
            if size.mm() < radius - zone {
                continue;
            }
            let (mut flat, mut ball) = (None, false);
            for f in edge.fins() {
                let Some(face) = body.face(f.face) else {
                    continue;
                };
                match face.surface() {
                    Surface::Plane(_) => flat = Some(face),
                    // the part inside the ball: the rim is convex
                    Surface::Sphere(s) => {
                        let away = edge.start().point() - s.frame().origin();
                        ball = crate::chain::outward(body, f.face, away)
                            .is_some_and(|n| n.dot(away) > 0.0);
                    }
                    _ => {}
                }
            }
            // the disc itself: one loop, all of it asked at sizes that take it
            let whole = flat.is_some_and(|f| {
                f.loops().count() == 1
                    && f.uses().all(|u| {
                        let x = u.edge().id();
                        let asked = asks.iter().any(|a| {
                            a.edges.contains(&x)
                                && matches!(a.size, Size::Chamfer(Chamfer::Equal(s)) if s.mm() >= radius - zone)
                        });
                        let same = body.edge(x).is_some_and(|x| {
                            matches!(x.shape(), EdgeShape::Curve { curve: Curve::Circle(d), .. }
                                if (d.radius().mm() - radius).abs() <= zone
                                    && (d.frame().origin() - c.frame().origin()).length() <= zone)
                        });
                        asked && same
                    })
            });
            if ball && whole && least.is_none_or(|(r, _)| radius < r) {
                least = Some((radius, e));
            }
        }
    }
    // at the rim's radius itself the flat is a point: the size named is short of it, as for a
    // polygon ([`taken_whole`]), and is built before it is named (`fit_named_if_built`)
    Ok(least.map(|(radius, e)| {
        let accuracy = body
            .edge(e)
            .map_or(0.0, |x| crate::chain::accuracy(body, x));
        InsertError::too_large(e, radius - FIT_MARGIN * accuracy.max(tol))
    }))
}

/// What the asks do to the polygon faces whose every edge they blend ([`taken_whole`]).
pub(crate) enum Taken {
    /// No face is taken whole, or what is taken builds as any other blend (a full round).
    No,
    /// A face is taken whole: the refusal, naming the size that leaves some of it.
    Refused(InsertError),
    /// Every face taken is taken at its limit by mitred blends (module docs): built each alone
    /// and intersected, each ask at its size here, its own where `None`.
    AtLimit(Vec<Option<Length>>),
}

/// Whether `asks` take a convex polygon face whole (module docs). Refused:
/// [`InsertError::TooLarge`] on the face's first asked edge, naming the least bound over the
/// faces sized, less the fit margin. `mitres`: the caller's options leave two blends that meet
/// at a vertex their mitre; without it nothing is built at the limit.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn taken_whole(
    body: &Brep,
    asks: &[BlendAsk],
    mitres: bool,
    cx: &mut Cx<'_>,
) -> Result<Taken, InsertError> {
    let mut budget = cx.budget();
    let near = cx.doc.resolution();
    let near = (near.zone().mm(), near.approx().mm());
    if let Some(refused) = ball_flat_taken(body, asks, near, &mut budget)? {
        return Ok(Taken::Refused(refused));
    }
    let sized = sized_edges(asks);
    if sized.len() < 3 {
        return Ok(Taken::No);
    }
    let of = |e: EdgeId| sized.get(&e).copied();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for &e in sized.keys() {
        if let Some(edge) = body.edge(e) {
            faces.extend(edge.fins().map(|f| f.face));
        }
    }
    // only between planes does a band's foot move in proportion to its size (module docs)
    let flat = asks
        .iter()
        .flat_map(|a| &a.edges)
        .all(|&e| between_planes(body, e));
    let mut taken = false;
    // the edges round faces met at their bound, with it, and whether one is passed
    let (mut limit, mut past): (BTreeMap<EdgeId, f64>, bool) = (BTreeMap::new(), false);
    let mut least: Option<(f64, EdgeId)> = None;
    for f in faces {
        budget.charge(1)?;
        let Some(face) = body.face(f) else { continue };
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        let mut loops = face.loops();
        let (Some(l), None) = (loops.next(), loops.next()) else {
            continue;
        };
        let edges: Vec<EdgeId> = l.uses().map(|u| u.edge().id()).collect();
        if edges.len() < 3 || edges.iter().any(|&e| of(e).is_none()) {
            continue;
        }
        let frame = plane.frame();
        let (x, y): (Vec3, Vec3) = (*frame.x(), *frame.y());
        let o = frame.origin();
        let local = |p: Point3| [(p - o).dot(x), (p - o).dot(y)];
        // the loop's corners in order, and the loop convex
        let corners: Vec<[f64; 2]> = l.uses().map(|u| local(u.start().point())).collect();
        if !convex(&corners) {
            continue;
        }
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = corners.len() as f64;
        let middle = corners
            .iter()
            .fold([0.0, 0.0], |m, c| [m[0] + c[0] / n, m[1] + c[1] / n]);
        // chamfers alone are read in setbacks (module docs), anything else in balls' radii
        let setbacks = flat
            && edges
                .iter()
                .all(|&e| of(e).is_some_and(|a| matches!(a.size, Size::Chamfer(_))));
        let mut bands: Vec<Band> = Vec::with_capacity(edges.len());
        let mut first: Option<(EdgeId, f64)> = None;
        let mut fits = true;
        for &e in &edges {
            let (Some(edge), Some(ask)) = (body.edge(e), of(e)) else {
                fits = false;
                break;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                fits = false;
                break;
            };
            let accuracy = crate::chain::accuracy(body, edge);
            if line_of(curve, *interval, accuracy).is_none() {
                fits = false;
                break;
            }
            let (pa, pb) = (curve.point(interval.min()), curve.point(interval.max()));
            let half = curve.point(interval.mid());
            let length = (pb - pa).length();
            if !(length > accuracy) {
                fits = false;
                break;
            }
            let Some((ball, roll)) = roll_of(body, e, ask, &mut budget, cx.stop)? else {
                fits = false;
                break;
            };
            let Some(k) = ball.faces.iter().position(|&g| g == f) else {
                fits = false;
                break;
            };
            // the edge's line in the face's plane, its unit normal toward the face's middle
            let [ux, uy] = local(pa);
            let [vx, vy] = local(pb);
            let (dx, dy) = ((vx - ux) / length, (vy - uy) / length);
            let (mut ax, mut ay) = (-dy, dx);
            let mut b = -(ax * ux + ay * uy);
            if ax * middle[0] + ay * middle[1] + b < 0.0 {
                (ax, ay, b) = (-ax, -ay, -b);
            }
            let d_in = STEP_IN * length;
            let q = half + (x * ax + y * ay) * d_in;
            let touch = ball_through(
                crate::fit::Feet::Proved,
                &ball,
                k,
                q,
                roll.radius,
                [1.0, 1.0],
                &mut budget,
                cx.stop,
            );
            // what the centres' drops owe (row PF5557), noted on the operation
            ball.owes.take().noted(cx);
            // only a ball shown to touch judges the face (row PF5557)
            let Some(through) = touch?.and_then(crate::fit::Touch::shown) else {
                fits = false;
                break;
            };
            let (unit, own) = if setbacks {
                (roll.per_radius, 1.0)
            } else {
                (1.0, roll.per_radius)
            };
            bands.push(Band {
                line: [ax, ay, b, through.rho / d_in * unit],
                size: roll.radius * unit,
                accuracy,
            });
            first = first.or(Some((e, own)));
        }
        if !fits {
            continue;
        }
        let j = if flat {
            judged(&bands)
        } else {
            judged_by_balls(&bands)
        };
        let (Some(j), Some((first, own))) = (j, first) else {
            continue;
        };
        match j.reach {
            Reach::Short => {}
            Reach::Past => (taken, past) = (true, true),
            // (a segment is a full round where nothing builds it at its limit)
            Reach::At => {
                taken |= j.point;
                limit.extend(edges.iter().map(|&e| (e, j.best * own)));
            }
        }
        // open: less the pin's fit margin, in the ask's own size
        let named = (j.best * own - FIT_MARGIN * j.accuracy).max(0.0);
        if least.is_none_or(|(l, _)| named < l) {
            least = Some((named, first));
        }
    }
    if flat
        && mitres
        && !limit.is_empty()
        && !past
        && let Some(own) = mitred(body, asks, &mut budget, cx.stop)?
    {
        if let Some(sizes) = sizes_at(asks, own, &limit) {
            return Ok(Taken::AtLimit(sizes));
        }
        // one ask of two rings that would take two sizes: neither is what was asked
        taken = true;
    }
    Ok(taken
        .then_some(least)
        .flatten()
        .map_or(Taken::No, |(fits, edge)| {
            Taken::Refused(InsertError::too_large(edge, fits))
        }))
}

/// Whether both faces of edge `e` are planes (a net put on its plane is one, `flat_corner::nets`).
fn between_planes(body: &Brep, e: EdgeId) -> bool {
    body.edge(e).is_some_and(|x| {
        x.fins().all(|f| {
            body.face(f.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        })
    })
}

/// Each ask's size where the edges of `limit` take their faces' bounds and any other keeps `own`:
/// `None` for an ask that keeps it, also where only roundings part the two; `None` for all
/// where the edges of one ask would take different sizes.
fn sizes_at(
    asks: &[BlendAsk],
    own: Length,
    limit: &BTreeMap<EdgeId, f64>,
) -> Option<Vec<Option<Length>>> {
    let alike = |a: f64, b: f64| (a - b).abs() <= gamma(1024) * b;
    asks.iter()
        .map(|a| {
            let mut sizes = a
                .edges
                .iter()
                .map(|e| limit.get(e).copied().unwrap_or_else(|| own.mm()));
            let one = sizes.next()?;
            if !sizes.all(|s| alike(s, one)) {
                return None;
            }
            Some((!alike(one, own.mm())).then(|| Length::from_mm(one)))
        })
        .collect()
}

/// The one size of `asks` where their blends meet only at mitres (the pin's `at_limit_apart`):
/// all circular rounds of one radius or all equal chamfers of one setback, every asked edge
/// straight and convex, and each of its ends a vertex of three edges, two of them asked, the
/// third convex too. At an inside corner of the face (a plus's) a blend alone ends at the
/// corner, where the blends together go on to meet: the intersection would keep the wedge
/// between.
fn mitred(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Length>, InsertError> {
    let Some(first) = asks.first() else {
        return Ok(None);
    };
    let own = first.size.scale();
    let one = asks.iter().all(|a| {
        let alike = match (&first.size, &a.size) {
            (Size::Radius(_), Size::Radius(_)) => a.section == Section::Circle,
            (Size::Chamfer(Chamfer::Equal(_)), Size::Chamfer(Chamfer::Equal(_))) => {
                a.section == Section::Chord
            }
            _ => false,
        };
        alike && (a.size.scale().mm() - own.mm()).abs() <= SLACK * (1.0 + own.mm())
    });
    if !one {
        return Ok(None);
    }
    let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut beside: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in &asked {
        budget.charge(1)?;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        if line_of(curve, *interval, crate::chain::accuracy(body, edge)).is_none() {
            return Ok(None);
        }
        for v in [edge.start(), edge.end()] {
            let at: BTreeSet<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
            if at.len() != 3 || at.intersection(&asked).count() != 2 {
                return Ok(None);
            }
            beside.extend(at);
        }
    }
    for e in beside {
        match character(body, e, own.mm(), budget, stop) {
            Ok(Character::Sharp(Bend::Convex)) => {}
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => return Ok(None),
        }
    }
    Ok(Some(own))
}

/// The ball asked edge `e` rolls under `ask` (the pin's `rolls_a_ball`): a round's, or a
/// chamfer's of equal offsets, with the ask's size per unit of its radius; `None` where the
/// edge does not read or the chamfer's offsets differ.
fn roll_of<'b>(
    body: &'b Brep,
    e: EdgeId,
    ask: &BlendAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Ball<'b>, Rolled)>, InsertError> {
    let own = ask.size.scale().mm();
    let Some((ball, m)) = edge_ball(body, e, own, budget, stop)? else {
        return Ok(None);
    };
    let roll = if let Size::Radius(_) = &ask.size {
        Rolled {
            radius: own,
            per_radius: 1.0,
        }
    } else {
        let Some(wedge) = m.wedge else {
            return Ok(None);
        };
        let Ok(at) = ask.size.at_wedge(e, ball.faces, wedge, ask.section) else {
            return Ok(None);
        };
        let [a, b] = at.offsets;
        // the pin's ball: both offsets one (`rolls_a_ball`)
        if !(a > 0.0) || (a - b).abs() > SLACK * (1.0 + a) {
            return Ok(None);
        }
        Rolled {
            radius: a,
            per_radius: own / a,
        }
    };
    Ok(Some((ball, roll)))
}

/// The asked edges of a ball's size (module docs): a round of one radius or a chamfer of
/// equal setbacks.
fn sized_edges(asks: &[BlendAsk]) -> BTreeMap<EdgeId, &BlendAsk> {
    let mut sized = BTreeMap::new();
    for ask in asks {
        if matches!(ask.size, Size::Radius(_) | Size::Chamfer(Chamfer::Equal(_))) {
            for &e in &ask.edges {
                sized.entry(e).or_insert(ask);
            }
        }
    }
    sized
}

/// The refusal of `asks` on `body` where the corners at a straight edge's ends take its
/// whole length (the fork's a3d6d81: the session's `note_fit_of_corners_taking_the_edge`
/// over `fit_size::corner_takes_per_radius`, `sm_CornerTakesPerRadius`).
///
/// A convex or concave corner of three planes whose three edges are all asked at one ball
/// ends their rounds on the plane through its ball's centre `c = V + r u` (`<n_f, u> = -1`
/// for the faces' outward normals) square to each edge, so the edge `e` loses `r <u, e>`
/// there ([`corner_of`]); beside a curved face, one radius where the face across the edge is
/// a plane square to it ([`square_across`], row `PF2602`); 0 at any other vertex. Once its ends take, at the edge's ball, its
/// whole length to within its accuracy (past it where both ends take: there the two corners
/// meet as one ball, a full round that builds), the blend is refused as too large
/// on that edge, naming the length over what its ends take per radius, less the pin's fit
/// margin (open: at it the edge has no length left), in the ask's own size; the least over
/// the edges so taken.
///
/// Decided before the blend, as [`taken_whole`]: scx refused these at the corner
/// ([`InsertError::CornerSolve`] or an unrolled overflow), naming no size.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn corners_take(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let sized = sized_edges(asks);
    // a corner that takes needs three asked edges
    if sized.len() < 3 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut least: Option<(f64, EdgeId)> = None;
    for (&e, &ask) in &sized {
        budget.charge(1)?;
        let Some(edge) = body.edge(e) else { continue };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let accuracy = crate::chain::accuracy(body, edge);
        if line_of(curve, *interval, accuracy).is_none() {
            continue;
        }
        let (pa, pb) = (curve.point(interval.min()), curve.point(interval.max()));
        let length = (pb - pa).length();
        if !(length > accuracy) {
            continue;
        }
        // the corners first, by topology and the edges' lines; the balls only where one takes
        let ends = [(edge.start().id(), pa, pb), (edge.end().id(), pb, pa)];
        let mut corners = Vec::new();
        for (v, at, to) in ends {
            let Some(along) = (to - at).normalized().map(UnitVec3::as_vec) else {
                continue;
            };
            let per = match corner_of(body, v, &sized) {
                Some(u) => u.dot(along).max(0.0),
                // row PF2602: a corner beside a curved face, across a plane square to the edge
                None if square_across(body, v, e, along, &sized) => 1.0,
                None => continue,
            };
            if per > 0.0 {
                corners.push((v, per));
            }
        }
        if corners.is_empty() {
            continue;
        }
        let Some((_, roll)) = roll_of(body, e, ask, &mut budget, cx.stop)? else {
            continue;
        };
        // each corner's three edges at the one ball (the pin: offsets within `EFF_ZERO`)
        let (mut per, mut taking) = (0.0, 0);
        for (v, p) in corners {
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            let mut one = true;
            for other in vertex.edges() {
                let o = other.id();
                if o == e {
                    continue;
                }
                let Some(&oask) = sized.get(&o) else {
                    one = false;
                    break;
                };
                let Some((_, r)) = roll_of(body, o, oask, &mut budget, cx.stop)? else {
                    one = false;
                    break;
                };
                if (r.radius - roll.radius).abs() > SLACK * (1.0 + roll.radius) {
                    one = false;
                    break;
                }
            }
            if one {
                per += p;
                taking += 1;
            }
        }
        // at the length itself, two corners taking from both ends meet as one ball: the
        // edge closes to a point of a full round, which builds (the pin's #25477); one
        // corner alone runs onto the far vertex, which has no corner to take it
        let reach = roll.radius * per;
        let past = if taking > 1 {
            reach > length + accuracy
        } else {
            reach >= length - accuracy
        };
        if !(per > 0.0) || !past {
            continue;
        }
        // open: less the pin's fit margin, in the ask's own size
        let named = (length / per * roll.per_radius - FIT_MARGIN * accuracy).max(0.0);
        if least.is_none_or(|(l, _)| named < l) {
            least = Some((named, e));
        }
    }
    Ok(least.map(|(fits, edge)| InsertError::too_large(edge, fits)))
}

/// The direction `u` of a corner's ball centre from vertex `v` per unit radius (the pin's
/// `corner_takes_per_radius`): `v` ends exactly three edges, all asked and straight, between
/// exactly three planes; `<n_f, u> = -1` for each face's normal turned away from the edge
/// it does not hold (Cramer's rule). `None` at any other vertex or a degenerate corner.
fn corner_of(body: &Brep, v: VertexId, sized: &BTreeMap<EdgeId, &BlendAsk>) -> Option<Vec3> {
    let vertex = body.vertex(v)?;
    let at = vertex.point();
    let mut dir = [Vec3::ZERO; 3];
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut n = 0;
    for edge in vertex.edges() {
        let slot = dir.get_mut(n)?;
        if !sized.contains_key(&edge.id()) {
            return None;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        line_of(curve, *interval, crate::chain::accuracy(body, edge))?;
        let (a, b) = (edge.start(), edge.end());
        let to = if a.id() == v { b.point() } else { a.point() };
        *slot = (to - at).normalized().map(UnitVec3::as_vec)?;
        faces.extend(edge.fins().map(|f| f.face));
        n += 1;
    }
    if n != 3 || faces.len() != 3 {
        return None;
    }
    for f in faces {
        if !matches!(body.face(f)?.surface(), Surface::Plane(_)) {
            return None;
        }
    }
    // each face between two of the edges: its plane's normal, away from the third
    let [d0, d1, d2] = dir;
    let mut normal = [Vec3::ZERO; 3];
    for (slot, (a, b, c)) in normal
        .iter_mut()
        .zip([(d1, d2, d0), (d2, d0, d1), (d0, d1, d2)])
    {
        let s = a.cross(b);
        if !(s.length() > SLACK) {
            return None;
        }
        let s = s.normalized()?.as_vec();
        *slot = if s.dot(c) > 0.0 { -s } else { s };
    }
    let [a, b, c] = normal;
    let det = a.dot(b.cross(c));
    if !(det.abs() > SLACK) {
        return None;
    }
    Some((b.cross(c) + c.cross(a) + a.cross(b)) * (-1.0 / det))
}

/// Row `PF2602`: whether the corner at `v` takes straight edge `e` (running from `v` along
/// the unit `along`) one radius per radius where [`corner_of`] does not read it because a
/// face beside `e` is curved: `v` ends exactly three edges, all asked, between exactly three
/// faces, and the face that does not hold `e` is a plane square to `e` (to the pin's slack).
/// The corner's ball touches that plane, so its centre lies one radius from it along `e`,
/// whatever the other two faces are: `<u, along> = 1`. Any other corner beside a curved face
/// gives no limit (its centre needs the ball solved), never a guess.
fn square_across(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    along: Vec3,
    sized: &BTreeMap<EdgeId, &BlendAsk>,
) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut held: BTreeSet<FaceId> = BTreeSet::new();
    let mut n = 0;
    for edge in vertex.edges() {
        if !sized.contains_key(&edge.id()) {
            return false;
        }
        faces.extend(edge.fins().map(|f| f.face));
        if edge.id() == e {
            held.extend(edge.fins().map(|f| f.face));
        }
        n += 1;
    }
    if n != 3 || faces.len() != 3 || held.len() != 2 {
        return false;
    }
    let mut across = faces.difference(&held);
    let (Some(&p), None) = (across.next(), across.next()) else {
        return false;
    };
    let Some(face) = body.face(p) else {
        return false;
    };
    let Surface::Plane(plane) = face.surface() else {
        return false;
    };
    plane.frame().z().as_vec().dot(along).abs() >= 1.0 - SLACK
}

/// Whether the polygon of `corners` (in order) is convex: every turn the same way, none
/// straight back.
fn convex(corners: &[[f64; 2]]) -> bool {
    let n = corners.len();
    let mut sign = 0.0_f64;
    for i in 0..n {
        let (Some(a), Some(b), Some(c)) = (
            corners.get(i),
            corners.get((i + 1) % n),
            corners.get((i + 2) % n),
        ) else {
            return false;
        };
        let turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
        if turn == 0.0 {
            continue;
        }
        if sign == 0.0 {
            sign = turn.signum();
        } else if turn.signum() != sign {
            return false;
        }
    }
    sign != 0.0
}

/// One edge of a polygon face with its blend's band on the face.
#[derive(Debug, Clone, Copy)]
struct Band {
    /// The edge's line, its unit normal toward the face's middle, and the size whose foot stands
    /// a unit in from it: `[ax, ay, b, t]`.
    line: [f64; 4],
    /// The size asked, in the same unit.
    size: f64,
    /// How far the edge may stand off its curve.
    accuracy: f64,
}

/// How far the bands round a face take it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// Some of the face is left.
    Short,
    /// Nothing of it but a point or a segment, to the edges' accuracy.
    At,
    /// They pass its bound; or the bands that bound it meet to the accuracy, and another of the
    /// ring would have to move by more than its own to meet them there.
    Past,
}

/// [`Reach`] with the bound.
#[derive(Debug, Clone, Copy)]
struct Judged {
    /// The largest common size that leaves some of the face.
    best: f64,
    /// Whether the face shrinks to a point there, else to a segment.
    point: bool,
    /// The largest accuracy round the face.
    accuracy: f64,
    reach: Reach,
}

/// [`judged`] where a support is no plane: the balls' radii compared as they are, to the first
/// edge's accuracy, as the pin compares them. It names a size or leaves the blend to be built as
/// asked; nothing is put at its limit by it.
fn judged_by_balls(bands: &[Band]) -> Option<Judged> {
    let lines: Vec<[f64; 4]> = bands.iter().map(|b| b.line).collect();
    let (best, deep) = deepest(&lines)?;
    let accuracy = bands.first()?.accuracy;
    let smallest = bands.iter().map(|b| b.size).fold(f64::INFINITY, f64::min);
    let left = best - smallest;
    Some(Judged {
        best,
        point: spread(&deep) <= accuracy,
        accuracy,
        reach: if left < -accuracy {
            Reach::Past
        } else if left <= accuracy {
            Reach::At
        } else {
            Reach::Short
        },
    })
}

/// How far apart the points `deep` lie.
fn spread(deep: &[[f64; 3]]) -> f64 {
    deep.iter()
        .flat_map(|a| {
            deep.iter()
                .map(move |b| fmath::hypot(a[0] - b[0], a[1] - b[1]))
        })
        .fold(0.0, f64::max)
}

/// Where the least of the bands' sizes stands against the face's bound (module docs: **At the
/// limit**); `None` where the bound is not read. No edge of the loop counts as its first.
fn judged(bands: &[Band]) -> Option<Judged> {
    let lines: Vec<[f64; 4]> = bands.iter().map(|b| b.line).collect();
    let (best, deep) = deepest(&lines)?;
    let accuracy = bands.iter().map(|b| b.accuracy).fold(0.0, f64::max);
    let smallest = bands.iter().map(|b| b.size).fold(f64::INFINITY, f64::min);
    let left = best - smallest;
    // the bound is a programme's vertex, some hundreds of roundings of its size off: that much
    // more is still the accuracy (the pin's `gamma(1024)`, #34947)
    let rounding = gamma(1024) * best;
    // the foot's way on the face from where it stands to where the bound has it
    let near = |b: &Band| {
        let [_, _, _, t] = b.line;
        (left.abs() - rounding).max(0.0) <= b.accuracy * t
    };
    // the bands that meet all along what the face shrinks to; the others only end it
    let bounds = |b: &Band| {
        let [ax, ay, c, t] = b.line;
        deep.iter()
            .all(|[x, y, _]| t * (ax * x + ay * y + c) - best <= rounding + SLACK * (1.0 + best))
    };
    let reach = if bands.iter().filter(|b| bounds(b)).all(near) {
        if bands.iter().all(near) {
            Reach::At
        } else {
            Reach::Past
        }
    } else if left < 0.0 {
        Reach::Past
    } else {
        Reach::Short
    };
    Some(Judged {
        best,
        point: spread(&deep) <= accuracy,
        accuracy,
        reach,
    })
}

/// The programme's best: the largest `rho > 0` with `rho <= t (a . q + b)` for every line
/// `[ax, ay, b, t]`, at a vertex where three are tight (the pin's Cramer's rule over each
/// triple), and the vertices at that best (a rectangle's two ends of its middle line, or a
/// single point, once a triple); `None` where no vertex is feasible.
fn deepest(lines: &[[f64; 4]]) -> Option<(f64, Vec<[f64; 3]>)> {
    let det3 = |m: &[[f64; 3]; 3]| -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    let n = lines.len();
    for i in 0..n {
        for j in i + 1..n {
            for l in j + 1..n {
                let (Some(li), Some(lj), Some(ll)) = (lines.get(i), lines.get(j), lines.get(l))
                else {
                    continue;
                };
                let mut m = [[0.0_f64; 3]; 3];
                let mut r = [0.0_f64; 3];
                for (row, (mr, rr)) in [li, lj, ll].iter().zip(m.iter_mut().zip(r.iter_mut())) {
                    let [ax, ay, b, t] = **row;
                    *mr = [t * ax, t * ay, -1.0];
                    *rr = -t * b;
                }
                let det = det3(&m);
                // the pin's `EFF_ZERO` test (the same 1e-12): no single vertex
                if !(det.abs() > SLACK) {
                    continue;
                }
                let mut sol = [0.0_f64; 3];
                for (c, s) in sol.iter_mut().enumerate() {
                    let mut cm = m;
                    for (row, rr) in cm.iter_mut().zip(r) {
                        if let Some(cell) = row.get_mut(c) {
                            *cell = rr;
                        }
                    }
                    *s = det3(&cm) / det;
                }
                let [qx, qy, rho] = sol;
                let feasible = rho > 0.0
                    && lines.iter().all(|&[ax, ay, b, t]| {
                        rho <= t * (ax * qx + ay * qy + b) * (1.0 + SLACK) + SLACK
                    });
                if feasible {
                    vertices.push([qx, qy, rho]);
                }
            }
        }
    }
    let best = vertices
        .iter()
        .map(|v| v[2])
        .fold(f64::NEG_INFINITY, f64::max);
    if !(best > 0.0) {
        return None;
    }
    // the vertices at the best, to the programme's slack
    let at: Vec<[f64; 3]> = vertices
        .into_iter()
        .filter(|v| v[2] >= best * (1.0 - SLACK) - SLACK)
        .collect();
    Some((best, at))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bands of a rectangle `[l, w]`: `t` a pair for its long sides and one for its short,
    /// `size` asked on each, the edges good to a hundred-thousandth.
    fn rectangle([l, w]: [f64; 2], [long, short]: [f64; 2], size: f64) -> [Band; 4] {
        [
            [0.0, 1.0, 0.0, long],
            [-1.0, 0.0, l, short],
            [0.0, -1.0, w, long],
            [1.0, 0.0, 0.0, short],
        ]
        .map(|line| Band {
            line,
            size,
            accuracy: 1e-5,
        })
    }

    /// The same answer from every edge the loop may start at.
    fn from_each_start(mut bands: [Band; 4]) -> Judged {
        let first = judged(&bands).unwrap();
        for _ in 0..3 {
            bands.rotate_left(1);
            let j = judged(&bands).unwrap();
            assert!((j.best - first.best).abs() < 1e-12, "{j:?}, {first:?}");
            assert_eq!((j.reach, j.point), (first.reach, first.point));
        }
        first
    }

    #[test]
    fn a_rectangle_is_taken_at_half_its_width_from_any_start() {
        for (l, point) in [(10.0, true), (30.0, false)] {
            for (off, reach) in [
                (-1.2e-5, Reach::Short),
                (-0.9e-5, Reach::At),
                (0.0, Reach::At),
                (0.9e-5, Reach::At),
                (1.2e-5, Reach::Past),
            ] {
                let j = from_each_start(rectangle([l, 10.0], [1.0, 1.0], 5.0 + off));
                assert!((j.best - 5.0).abs() < 1e-12, "{j:?}");
                assert_eq!((j.reach, j.point), (reach, point), "{l} off {off:e}");
            }
        }
    }

    /// The foot moves by the size's change over `t`: beside a sharp edge (`t` a quarter) four times
    /// as far, so the strip is kept where a square wall's is not. An end band that would
    /// have to move further than its edge's accuracy leaves nothing to build.
    #[test]
    fn a_strip_is_measured_on_the_face_and_band_by_band() {
        for (off, reach) in [(-0.9e-5, Reach::Short), (-0.2e-5, Reach::At)] {
            let j = from_each_start(rectangle([60.0, 40.0], [0.25, 1.0], 5.0 + off));
            assert!((j.best - 5.0).abs() < 1e-12, "{j:?}");
            assert_eq!(j.reach, reach, "off {off:e}");
        }
        let j = from_each_start(rectangle([120.0, 10.0], [1.0, 0.25], 5.0 - 0.9e-5));
        assert_eq!(j.reach, Reach::Past);
        // the bounding bands' own accuracy counts, not the ends'
        let mut bands = rectangle([30.0, 10.0], [1.0, 1.0], 5.0 - 0.9e-5);
        for b in bands.iter_mut().skip(1).step_by(2) {
            b.accuracy = 1e-3;
        }
        assert_eq!(from_each_start(bands).reach, Reach::At);
        for b in bands.iter_mut().step_by(2) {
            b.accuracy = 1e-6;
        }
        assert_eq!(from_each_start(bands).reach, Reach::Short);
    }

    #[test]
    fn a_reflex_corner_is_not_convex() {
        assert!(convex(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]));
        assert!(!convex(&[
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0]
        ]));
    }
}
