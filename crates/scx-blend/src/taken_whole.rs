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
//! after its session refuses; here the face's geometry decides it first. Chamfers between planes
//! may also meet all three at a corner (row `PF8950`, #35064), each being the part cut by its own
//! plane; and a plate's corner chamfered by exactly its thickness goes the same way
//! ([`at_thickness`], #39488).
//!
//! How near the bound that is, is read on the face ([`judged`]): the bands that meet there each stand
//! off their place at the bound by no more than their own edge's accuracy, so the strip left is
//! no wider than the section tolerance. A round's foot moves by its radius's change over
//! `tan(wedge / 2)`, many times that change beside a sharp edge: such a strip is kept. The bands
//! that only end what is left (the ends of a ridge) are not asked: there is no strip for them to
//! keep the width of, and they take the bound's size with the others, as the pin's do. Only the
//! ring round such a face takes the bound's size (row `PF7857`: the strip was built with its ends one
//! vertex, a body that failed its check). A strip wider than the zone that goes so, or one a band's
//! foot moves more than the zone to close, is warned of and recorded ([`Lost`], row `PF8426`).
//!
//! **A side that closes** (issue #3231). A face keeps some of itself where only some of its sides are
//! blended, but the blends of three in a row may close the middle one: at half the width of a rib
//! those of its long edges meet over the end edge's in one point. Below that size the end edge's
//! blend has a rail on the face, past it the long edges' meet in a ridge the end edge's cuts, and
//! at the size itself its rail is a point no trace has. A rail strictly shorter than the zone, or that
//! much past closed, is taken for that point; one of a zone or more stays. The size is the same
//! programme's, of the three lines alone, and the blends are built as at a face's limit, each alone
//! and the bodies intersected ([`sides_closed`]). An end no other blend meets stays as its
//! blend alone has it: a chamfer's always, a round's where its band runs out over the sides there
//! ([`runs_out`]). Where any of that cannot be read the blends go on as before.
//!
//! **Beside a cylinder** (row `PF8426`) a straight edge is one of its rulings, so a band's foot is
//! a line on the face as between planes, but it does not move in proportion to the radius: inside
//! a wall of radius 24 square to the top a round of `r` stands `d` in, `r = d - d^2 / 48`. The foot
//! is a closed form ([`Beside::foot`]), and the programme is read with each such band's line
//! tangent to it at the size asked: what is left there is then exact, and how it moves with the
//! size is right to the first order. The bound itself is Newton's on those lines. A chamfer's
//! foot is its setback along the plane whatever the wall is (ruling D59). Beside any other
//! surface the balls are compared as before, and nothing is built at its limit.
//!
//! **A face with arcs** (issue #636): the lens two round posts have in common, a D, a plate with
//! bowed ends. Where every wall is square to it its bound is the radius of its largest circle
//! ([`crate::arched_top`]), the same rule decides how near the size asked is, and at the bound the
//! blends are built each alone and intersected. A size past it is refused naming the bound where
//! that builds, else the bound less the margin. Where both ends of a wall are such faces and it is
//! shorter than twice their bound, half the wall is the limit named: the blends would pass one
//! another on it. Two things are left to the blends as they are. The
//! rounds of two lines that run along one another, past their half way: they meet under the top and
//! build (a plate with bowed ends 4 wide, rounded by 2.1). And a top with a hole or a post in it:
//! where its blends leave a part between two of their own rails on one line, the finished body is refused ([`used_up`]).
//!
//! Chamfers are judged in setbacks, not in their balls' radii: equal setbacks between unequal
//! walls have unequal balls, and the bound of a common ball is no common setback.
//!
//! An edge whose corners take its whole length is refused the same way ([`corners_take`]:
//! the fork's `sm_CornerTakesPerRadius`, the pin's `corner_takes_per_radius`).
//!
//! **Differs from the pin.** The pin reads any plane face whose edges are all blended; here
//! only a convex face of one loop is read, of lines or of lines and arcs between square walls.
//! Of a face with a hole or a reflex corner the half planes of its edges do not bound the face
//! (the pin's "toward the middle" normal can point out of it), so the programme's answer is not
//! the face's deepest point; those keep the blend as it was. A chamfer's fit is named in its
//! own size (its setback), the pin's in its ball's radius; the two agree between square faces.
//! The pin takes an edge's corners only between three planes; here also a corner beside a
//! curved face where the face across the edge is a plane square to it (row `PF2602`: the #851
//! knife-edge plate's upright at its arc, rounded with the arc's and the front's top edges at
//! its height, 10, which the pin fails inside its build, its code 4, and scx failed at the
//! corner as a defect).

// the pin's NaN-safe tests (`!(a > b)`) are kept as written
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::convert::Infallible;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::predicates::orient2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::arched_top::{self, Fit};
use crate::fit::{Ball, ball_through};
use crate::flat::line_of;
use crate::insert::{Blended, edge_ball};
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
    /// and intersected, each ask at its size here, its own where `None`; with each strip wider
    /// than the zone that goes so.
    AtLimit(Vec<Option<Length>>, Vec<Lost>),
    /// As [`Taken::AtLimit`] where a face taken has arcs; with the refusal to answer where the
    /// intersection finds no section at the bound: it names the size short of it.
    ArchedAtLimit(Vec<Option<Length>>, Vec<Lost>, InsertError),
}

/// What is left of a face at the size asked, narrower than the section tolerance, that the blends
/// at the bound do not leave (row `PF8426`).
pub(crate) struct Lost {
    /// The face it was of.
    pub(crate) face: FaceId,
    /// Its area, an upper bound (mm²): [`left_of`].
    pub(crate) area: f64,
    /// An upper bound on the volume between the blends asked and those at the bound (mm³):
    /// [`between`].
    pub(crate) bound: f64,
}

/// Refuses a blend whose finished body keeps a plane face, or a part of one, between two edges of the
/// blend's own faces that are one line (row `PF9836`): the size asked uses that part up, and the body
/// has no closed shape there. Asked of the body as the user gets it: on the way a post set aside may be
/// put back over such a part. One line: nowhere further apart than a rail may stand from its own curve,
/// the approximation tolerance. A strip wider than that is a face (row `PF7192`, one of 1e-5).
/// The work, charged to what `spent` left of the operation's budget.
///
/// # Errors
///
/// [`InsertError::TooLarge`], naming no size; a spent budget or a stop.
// perf: the uses of each made face's edges walked once; two curves compared for each loop of two such
pub(crate) fn used_up(made: &Blended, spent: u64, cx: &mut Cx<'_>) -> Result<u64, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let one = cx.doc.resolution().approx();
    let found = between_rails(made, one, &mut budget, cx.stop);
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    match found? {
        Some(edge) => Err(InsertError::too_large(edge, 0.0)),
        None => Ok(work),
    }
}

/// The asked edge of a blend face beside such a part.
fn between_rails(
    made: &Blended,
    width: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    let out = &made.done.body;
    let own: BTreeMap<FaceId, EdgeId> = made.made.iter().map(|m| (m.face, m.edge)).collect();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for &f in own.keys() {
        budget.charge(1)?;
        let Some(face) = out.face(f) else { continue };
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            stop.check()?;
            for g in u.edge().fins().map(|x| x.face).filter(|g| *g != f) {
                let Some(beside) = out.face(g) else { continue };
                if !matches!(beside.surface(), Surface::Plane(_)) || !seen.insert(g) {
                    continue;
                }
                for l in beside.loops() {
                    stop.check()?;
                    let mut uses = l.uses();
                    let (Some(a), Some(b), None) = (uses.next(), uses.next(), uses.next()) else {
                        continue;
                    };
                    let (a, b) = (a.edge(), b.edge());
                    let blend =
                        |e: scx_brep::Edge<'_>| e.fins().find_map(|x| own.get(&x.face).copied());
                    let (Some(edge), Some(_)) = (blend(a), blend(b)) else {
                        continue;
                    };
                    let (
                        EdgeShape::Curve {
                            curve: p,
                            interval: s,
                        },
                        EdgeShape::Curve {
                            curve: q,
                            interval: t,
                        },
                    ) = (a.shape(), b.shape())
                    else {
                        continue;
                    };
                    let one = |of, from, budget: &mut Budget| {
                        crate::strip::unresolved(of, from, width, budget, stop)
                    };
                    if a.id() != b.id()
                        && (one((p, *s), (q, *t), budget)? || one((q, *t), (p, *s), budget)?)
                    {
                        return Ok(Some(edge));
                    }
                }
            }
        }
    }
    Ok(None)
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
    // each chamfer keeps the size asked there, so no strip goes with it
    let at_thickness = if mitres && at_thickness(body, asks, &sized, &mut budget, cx.stop)? {
        Taken::AtLimit(vec![None; asks.len()], Vec::new())
    } else {
        Taken::No
    };
    if sized.len() < 2 {
        return Ok(at_thickness);
    }
    let of = |e: EdgeId| sized.get(&e).copied();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for &e in sized.keys() {
        if let Some(edge) = body.edge(e) {
            faces.extend(edge.fins().map(|f| f.face));
        }
    }
    // beside planes and cylinders alone is a band's foot a line, known at every size (module docs)
    let ruled = asks
        .iter()
        .flat_map(|a| &a.edges)
        .all(|&e| between_ruled(body, e));
    let mut lost: Vec<Lost> = Vec::new();
    let mut taken = false;
    // the edges round faces met at their bound, with it, and whether one is passed
    let (mut limit, mut past): (BTreeMap<EdgeId, f64>, bool) = (BTreeMap::new(), false);
    // the faces of arcs ([`crate::arched_top`]) with how the size asked fits each and whether rounds
    // are among it, and their edges, all of them before any is judged: the blends round one are built
    // each alone only where those round every other are
    let mut tops: BTreeMap<FaceId, (arched_top::Top, f64, Fit, bool)> = BTreeMap::new();
    let mut arched: BTreeSet<EdgeId> = BTreeSet::new();
    // those faces by the walls they stand on, each with its edges there
    let mut stood: Stood = BTreeMap::new();
    // (each face is charged once, where it is judged; the read of one with arcs charges its own)
    for &f in &faces {
        let Some(face) = body.face(f) else { continue };
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        let mut loops = face.loops();
        let (Some(l), None) = (loops.next(), loops.next()) else {
            continue;
        };
        let uses: Vec<_> = l.uses().collect();
        let Some(own) = uses
            .iter()
            .map(|u| of(u.edge().id()))
            .collect::<Option<Vec<&BlendAsk>>>()
        else {
            continue;
        };
        let Some(top) = arched_top::Top::of(body, f, plane, &uses, &mut budget, cx.stop)? else {
            continue;
        };
        let size = own
            .iter()
            .map(|a| a.size.scale().mm())
            .fold(f64::INFINITY, f64::min);
        let (fit, rounds) = (
            top.fit(size),
            own.iter().any(|a| matches!(a.size, Size::Radius(_))),
        );
        // Past the bound the rounds of two edges that run along one another roll past the top
        // and meet under it, as anywhere (row `PF2798`): not each alone.
        if !(fit == Fit::Past && rounds && top.strip) {
            arched.extend(uses.iter().map(|u| u.edge().id()));
        }
        for u in &uses {
            let e = u.edge();
            for wall in e.fins().map(|x| x.face).filter(|g| *g != f) {
                let on = stood.entry(wall).or_default();
                on.entry(f).or_default().push(e.id());
            }
        }
        tops.insert(f, (top, size, fit, rounds));
    }
    let rooms = rooms(body, &stood, &mut budget, cx.stop)?;
    // whether each of the blends is built alone, once it is asked
    let mut alone: Option<bool> = None;
    // the least size short of the bound of a face of arcs by the margin
    let mut short: Option<(f64, EdgeId)> = None;
    let mut least: Option<(f64, EdgeId)> = None;
    // that size before its margin
    let mut bound = 0.0;
    // whether `limit` is of sides that close with others of their face left sharp
    let mut open = false;
    for &f in &faces {
        budget.charge(1)?;
        let Some(face) = body.face(f) else { continue };
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        // (a face with holes or bosses is left to the blend itself)
        let mut loops = face.loops();
        let (Some(l), None) = (loops.next(), loops.next()) else {
            continue;
        };
        let edges: Vec<EdgeId> = l.uses().map(|u| u.edge().id()).collect();
        if edges.iter().any(|&e| of(e).is_none()) {
            continue;
        }
        if let Some((top, size, fit, rounds)) = tops.remove(&f) {
            let Some(&first) = edges.first() else {
                continue;
            };
            // the wall between two such faces is used up before they are: it is the limit
            let room = rooms.get(&f).copied().unwrap_or(f64::INFINITY);
            if fit != Fit::Short && room < top.best - top.accuracy {
                (taken, past) = (true, true);
                let named = (room - FIT_MARGIN * top.accuracy).max(0.0);
                if least.is_none_or(|(l, _)| named < l) {
                    least = Some((named, first));
                    bound = room;
                }
                continue;
            }
            let on = fit == Fit::Short || (fit == Fit::Past && rounds && top.strip);
            if !on {
                let builds = mitres
                    && ruled
                    && top.builds(rounds)
                    && match alone {
                        Some(known) => known,
                        None => *alone
                            .insert(mitred(body, asks, &arched, &mut budget, cx.stop)?.is_some()),
                    };
                let open = (top.best - FIT_MARGIN * top.accuracy).max(0.0);
                if short.is_none_or(|(l, _)| open < l) {
                    short = Some((open, first));
                }
                taken = true;
                if let (Fit::At { width, area }, true) = (fit, builds) {
                    limit.extend(edges.iter().map(|&e| (e, top.best)));
                    if width > near.0
                        && let Some(b) = body.bounding_box()
                    {
                        let bound = top.between(size, rounds, edges.len(), b.max() - b.min());
                        lost.push(Lost {
                            face: f,
                            area,
                            bound,
                        });
                    }
                } else {
                    past = true;
                }
                let named = if builds { top.best } else { open };
                if least.is_none_or(|(l, _)| named < l) {
                    least = Some((named, first));
                    bound = top.best;
                }
            }
            continue;
        }
        if edges.len() < 3 {
            continue;
        }
        let frame = plane.frame();
        let Some(at) = l.uses().next().map(|u| u.start().point()) else {
            continue;
        };
        let ground = Ground {
            at,
            axes: [*frame.x(), *frame.y()],
        };
        // the loop's corners in order, and the loop convex
        let corners: Vec<[f64; 2]> = l.uses().map(|u| ground.local(u.start().point())).collect();
        if !convex(&corners) {
            continue;
        }
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = corners.len() as f64;
        let middle = corners
            .iter()
            .fold([0.0, 0.0], |m, c| [m[0] + c[0] / n, m[1] + c[1] / n]);
        // chamfers alone are read in setbacks (module docs), anything else in balls' radii
        let setbacks = ruled
            && edges
                .iter()
                .all(|&e| of(e).is_some_and(|a| matches!(a.size, Size::Chamfer(_))));
        let mut bands: Vec<Band> = Vec::with_capacity(edges.len());
        let mut feet: Vec<Foot> = Vec::with_capacity(edges.len());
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
            let span = Span::of(curve, *interval, accuracy);
            let length = span.length;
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
            // the band's line, its foot and its slope are measured from one place: the line the two
            // surfaces meet in, whatever the edge's accuracy lets the edge do
            let top = Top {
                ground,
                corners: &corners,
                middle,
            };
            let met = ruled
                .then(|| Meet::of(&ball, k))
                .flatten()
                .and_then(|m| m.met(&top, &span, setbacks))
                .or_else(|| {
                    Some(Met {
                        laid: top.laid(&span.line)?,
                        at: span.half,
                        foot: Foot::Read,
                    })
                });
            let Some(Met { laid, at, foot }) = met else {
                fits = false;
                break;
            };
            let [ax, ay, b] = laid.line;
            let d_in = STEP_IN * length;
            let q = at + laid.inward * d_in;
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
            // a chamfer's foot stands its setback in along the plane, whatever the wall is
            let slope = foot.slope().unwrap_or(if setbacks {
                1.0
            } else {
                through.rho / d_in * unit
            });
            bands.push(Band {
                line: [ax, ay, b, slope],
                size: roll.radius * unit,
                accuracy,
                along: laid.along,
                swing: laid.swing,
                off: laid.off,
            });
            feet.push(foot);
            first = first.or(Some((e, own)));
        }
        if !fits {
            continue;
        }
        let j = if ruled {
            judged_beside(&bands, &feet)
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
                let rest = left_of(&corners, &bands, &feet);
                let way = moves(&bands, &feet, j.best);
                if ruled && (matches!(rest, Rest::Unread) || way.is_none()) {
                    // what goes cannot be measured: nothing is built at the limit
                    (taken, past) = (true, true);
                }
                if let (Rest::Some(left), Some(way)) = (rest, way)
                    && (left.width > near.0 || way > near.0)
                {
                    let bound = body
                        .bounding_box()
                        .and_then(|b| between(&bands, &feet, j.best, b.max() - b.min()));
                    if let Some(bound) = bound {
                        lost.push(Lost {
                            face: f,
                            area: left.area,
                            bound,
                        });
                    } else {
                        // what goes cannot be bounded: nothing is built at the limit
                        (taken, past) = (true, true);
                    }
                }
            }
        }
        // open: less the pin's fit margin, in the ask's own size
        let named = (j.best * own - FIT_MARGIN * j.accuracy).max(0.0);
        if least.is_none_or(|(l, _)| named < l) {
            least = Some((named, first));
            bound = j.best * own;
        }
    }
    // where the ball fills the part across at the bound the rounds build there: it is the size
    // named (rows `PF8765`, `PF8908`)
    if past
        && mitres
        && let Some((named, _)) = &mut least
        && (crate::ball_filled::at_limit(body, asks, bound, &mut budget, cx.stop)?
            || crate::ball_ends::at_limit(body, asks, bound, &mut budget, cx)?)
    {
        *named = bound;
    }
    // beside faces of arcs that all keep some of them a polygon's limit is as without them
    if short.is_none() {
        arched.clear();
    }
    // no face goes whole by the blends of all its sides: one that the blends of some of them close
    if ruled && mitres && !taken && !past && limit.is_empty() && short.is_none() {
        limit = sides_closed(body, &faces, &sized, near.0, &mut budget, cx.stop)?;
        open = !limit.is_empty();
    }
    if ruled
        && mitres
        && !limit.is_empty()
        && !past
        && let Some(own) = mitred(body, asks, &arched, &mut budget, cx.stop)?
    {
        if let Some(sizes) = sizes_at(asks, own, &limit) {
            return Ok(match short {
                None => Taken::AtLimit(sizes, lost),
                Some((fits, edge)) => {
                    Taken::ArchedAtLimit(sizes, lost, InsertError::too_large(edge, fits))
                }
            });
        }
        // one ask of two rings that would take two sizes: neither is what was asked
        taken = !open;
    }
    if open {
        // not one build of blends each alone: the blends answer
        limit.clear();
    }
    // the faces' own limits first: a plate's thickness says nothing of a top passed or closed
    if !taken && !past && limit.is_empty() {
        return Ok(at_thickness);
    }
    Ok(taken
        .then_some(least)
        .flatten()
        .map_or(Taken::No, |(fits, edge)| {
            Taken::Refused(InsertError::too_large(edge, fits))
        }))
}

/// Faces of arcs by the walls they stand on, each with its edges on the wall.
type Stood = BTreeMap<FaceId, BTreeMap<FaceId, Vec<EdgeId>>>;

/// Half the way from each of the faces `stood` to the nearest it looks away from on a wall square
/// to both, one of its edges over one of the other's: blended by more all round, the blends of the
/// two pass one another on the wall. Two that stand beside one another on it do not.
// perf: a few products for each two faces of arcs on one wall, all their edges asked, and for each
// two of their edges there
fn rooms(
    body: &Brep,
    stood: &Stood,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, f64>, InsertError> {
    let mut rooms: BTreeMap<FaceId, f64> = BTreeMap::new();
    let read = |f: FaceId| {
        let at = body.face(f)?.loops().next()?.uses().next()?.start().point();
        Some((at, crate::runout::outward(body, f)?))
    };
    for on in stood.values().filter(|on| on.len() > 1) {
        for (i, (&f, own)) in on.iter().enumerate() {
            stop.check()?;
            let Some((p, n)) = read(f) else { continue };
            for (&g, other) in on.iter().skip(i + 1) {
                stop.check()?;
                budget.charge(1)?;
                let Some((q, m)) = read(g) else { continue };
                let way = (p - q).dot(n);
                if n.dot(m) < 0.0
                    && n.cross(m).length() <= gamma(1024)
                    && way > 0.0
                    && over(body, [own, other], n, budget, stop)?
                {
                    for k in [f, g] {
                        let room = rooms.entry(k).or_insert(f64::INFINITY);
                        *room = room.min(0.5 * way);
                    }
                }
            }
        }
    }
    Ok(rooms)
}

/// Whether one of the first edges stands over one of the second along `n` ([`shared`]), all of them
/// on one wall along `n`, by more than the two edges' accuracies.
fn over(
    body: &Brep,
    [own, other]: [&[EdgeId]; 2],
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let read = |e: EdgeId| {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        Some((curve, *interval, crate::chain::accuracy(body, edge)))
    };
    for &e in own {
        for &g in other {
            stop.check()?;
            budget.charge(1)?;
            let (Some((c, s, a)), Some((d, t, b))) = (read(e), read(g)) else {
                continue;
            };
            if shared([(c, s), (d, t)], n) > a + b {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How far two edges on one wall along `n` stand over one another, seen along `n`; negative the gap
/// between them. Of straight stretches it is the length they share, read between their ends: a rational
/// one's middle parameter may stand anywhere on it. Of arcs about one axis it is an overlap margin, the
/// half widths of both less the turn between their middles: more than the shared length where one is
/// inside the other.
fn shared([(c, s), (d, t)]: [(&Curve, Extent1d); 2], n: Vec3) -> f64 {
    let flat = |v: Vec3| v - n * v.dot(n);
    if let (Curve::Circle(a), Curve::Circle(b)) = (c, d) {
        let (p, q) = (c.point(s.mid()), d.point(t.mid()));
        let (x, y) = (flat(p - a.frame().origin()), flat(q - b.frame().origin()));
        let turn = fmath::atan2(x.cross(y).length(), x.dot(y));
        let half = |t: Extent1d| 0.5 * (t.max() - t.min()).abs();
        return a.radius().mm() * (half(s) + half(t) - turn);
    }
    let o = c.point(s.min());
    let Some(along) = flat(c.point(s.max()) - o).normalized() else {
        return f64::NEG_INFINITY;
    };
    let along = Vec3::from(along);
    let place = |c: &Curve, t: f64| (c.point(t) - o).dot(along);
    let ends = |c: &Curve, t: Extent1d| {
        let (a, b) = (place(c, t.min()), place(c, t.max()));
        [a.min(b), a.max(b)]
    };
    let ([a0, a1], [b0, b1]) = (ends(c, s), ends(d, t));
    a1.min(b1) - a0.max(b0)
}

/// Whether `asks` are equal chamfers between planes whose rails, somewhere two of them meet, end
/// on the far edge of a face they stand on: a plate's corner chamfered by exactly the plate's
/// thickness (the pin's #39488). The top edges' chamfers take the plate's sides whole there, so
/// the upright's has no rail left on them. Each is the part cut by its own plane, so the corner
/// is cut by each alone, as at a face's limit ([`mitred`]). Within the edge's accuracy of the
/// thickness, neither short of it nor past it.
// perf: true costs one blend an edge and one Boolean an edge but the first (`blend_at_limit`),
// only at sizes refused before
fn at_thickness(
    body: &Brep,
    asks: &[BlendAsk],
    sized: &BTreeMap<EdgeId, &BlendAsk>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let chamfers = |a: &BlendAsk| {
        matches!(a.size, Size::Chamfer(Chamfer::Equal(_))) && a.section == Section::Chord
    };
    if sized.len() < 2 || !asks.iter().all(chamfers) {
        return Ok(false);
    }
    // an asked edge that meets another, its rail on a face's far edge
    let mut reaches = false;
    for (&e, ask) in sized {
        budget.charge(1)?;
        let d = ask.size.scale().mm();
        let (Some(edge), Some(pick)) = (body.edge(e), Straight::of(body, e)) else {
            return Ok(false);
        };
        let Some(sides) = pick.sides(body, e) else {
            return Ok(false);
        };
        if reaches {
            continue;
        }
        let mut meets = false;
        // what ends the rails: at each end the face there and the cuts of the picks met there
        let mut stops: Vec<Stop3> = Vec::new();
        for v in [edge.start(), edge.end()] {
            let at = v.point();
            let own = sides.map(|(f, _)| f);
            for x in v.edges().filter(|x| x.id() != e) {
                budget.charge(1)?;
                for f in x.fins().map(|f| f.face).filter(|f| !own.contains(f)) {
                    if let Some(n) = crate::runout::outward(body, f) {
                        stops.push(Stop3::keeping((at, n), pick.middle()));
                    }
                }
                let Some(other) = sized.get(&x.id()) else {
                    continue;
                };
                meets = true;
                let cut = Straight::of(body, x.id())
                    .and_then(|s| s.cut(body, x.id(), other.size.scale().mm()));
                let Some(cut) = cut else { return Ok(false) };
                stops.push(cut);
            }
        }
        if !meets {
            continue;
        }
        for (f, inward) in sides {
            let Some(face) = body.face(f) else { continue };
            let rail = (pick.ends[0] + inward * d, pick.along);
            let Some(run) = run_of(rail, &stops, pick.accuracy) else {
                continue;
            };
            for far in face.loops().flat_map(|l| l.uses().map(|u| u.edge().id())) {
                budget.charge(1)?;
                if far == e || sized.contains_key(&far) {
                    continue;
                }
                let Some(on) = Straight::of(body, far) else {
                    continue;
                };
                let near = pick.accuracy.max(on.accuracy);
                reaches |= lies_along(rail, inward, run, on.ends, near);
            }
        }
    }
    Ok(reaches && mitred(body, asks, &BTreeSet::new(), budget, stop)?.is_some())
}

/// A straight edge: its ends, its unit direction and its accuracy.
#[derive(Debug, Clone, Copy)]
struct Straight {
    ends: [Point3; 2],
    along: Vec3,
    accuracy: f64,
}

/// A plane and the side of it that stays: where `(x - at) . out <= 0`.
#[derive(Debug, Clone, Copy)]
struct Stop3 {
    at: Point3,
    out: Vec3,
}

impl Straight {
    fn of(body: &Brep, e: EdgeId) -> Option<Self> {
        match Self::read(body, e, || Ok::<_, Infallible>(())) {
            Ok(read) => read,
            Err(never) => match never {},
        }
    }

    /// [`Self::of`], each pole of a spline paid for before it is read.
    fn paid(
        body: &Brep,
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        Self::read(body, e, || pay(budget, stop))
    }

    /// [`Self::of`], with `each` asked as [`Curve::line_within_paid`] does.
    fn read<E>(
        body: &Brep,
        e: EdgeId,
        each: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let accuracy = crate::chain::accuracy(body, edge);
        if curve.line_within_paid(*interval, accuracy, each)?.is_none() {
            return Ok(None);
        }
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
        Ok((ends[1] - ends[0]).normalized().map(|along| Self {
            ends,
            along: along.into(),
            accuracy,
        }))
    }

    fn middle(&self) -> Point3 {
        self.ends[0] + (self.ends[1] - self.ends[0]) * 0.5
    }

    /// The two plane faces of the convex edge `e`, each with the unit direction in it square to
    /// the edge and into the face: away from the other's outside. `None` beside any other face.
    fn sides(&self, body: &Brep, e: EdgeId) -> Option<[(FaceId, Vec3); 2]> {
        let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        let [f, g] = *faces.as_slice() else {
            return None;
        };
        let (n, m) = (
            crate::runout::outward(body, f)?,
            crate::runout::outward(body, g)?,
        );
        let into = |own: Vec3, other: Vec3| -> Option<Vec3> {
            let x: Vec3 = own.cross(self.along).normalized()?.into();
            let off = x.dot(other);
            (off != 0.0).then(|| if off > 0.0 { -x } else { x })
        };
        Some([(f, into(n, m)?), (g, into(m, n)?)])
    }

    /// What the equal chamfer `d` of this convex edge `e` between planes leaves.
    fn cut(&self, body: &Brep, e: EdgeId, d: f64) -> Option<Stop3> {
        let [(_, a), (_, b)] = self.sides(body, e)?;
        let out: Vec3 = self.along.cross(b - a).normalized()?.into();
        let at = self.ends[0] + a * d;
        let past = (self.ends[0] - at).dot(out) > 0.0;
        Some(Stop3 {
            at,
            out: if past { out } else { -out },
        })
    }
}

impl Stop3 {
    /// The plane at `at` square to `n`, keeping `inside`'s side of it.
    fn keeping((at, n): (Point3, Vec3), inside: Point3) -> Self {
        let out = if (inside - at).dot(n) > 0.0 { -n } else { n };
        Self { at, out }
    }
}

/// Where the line `rail` (a point and a unit direction) runs between `stops`; `None` where they
/// leave nothing of it, or do not end it. One along the rail ends it nowhere, and leaves nothing
/// of it where the rail is outside by more than `near`.
fn run_of((at, along): (Point3, Vec3), stops: &[Stop3], near: f64) -> Option<[f64; 2]> {
    let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
    for s in stops {
        let (off, way) = ((at - s.at).dot(s.out), along.dot(s.out));
        if way.abs() <= 1e-9 {
            if off > near {
                return None;
            }
            continue;
        }
        let t = -off / way;
        if way > 0.0 {
            to = to.min(t);
        } else {
            from = from.max(t);
        }
    }
    (from.is_finite() && to.is_finite() && from < to).then_some([from, to])
}

/// Whether the straight edge between `ends` lies on `rail` within `near`, on neither side of it
/// (`inward` the way the rail was set back), over more than `near` of the rail's own `run`: an
/// edge past the rail's ends, or as far to the pick's other side, is none of its face's end.
fn lies_along(
    (at, along): (Point3, Vec3),
    inward: Vec3,
    run: [f64; 2],
    ends: [Point3; 2],
    near: f64,
) -> bool {
    let on = ends.map(|x| (x - at).dot(along));
    let from = on[0].min(on[1]).max(run[0]);
    let to = on[0].max(on[1]).min(run[1]);
    ends.iter().all(|&x| (x - at).dot(inward).abs() <= near) && to - from > near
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

/// Whether both faces of edge `e` are planes (a net put on its plane is one, `flat_corner::nets`)
/// or cylinders, whose straight edges are rulings.
fn between_ruled(body: &Brep, e: EdgeId) -> bool {
    body.edge(e).is_some_and(|x| {
        x.fins().all(|f| {
            body.face(f.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        })
    })
}

/// A plane face's own place and axes, for its corners and edges: seen from one of its corners, not
/// from the plane's origin, which may lie far off and take their digits.
#[derive(Debug, Clone, Copy)]
struct Ground {
    at: Point3,
    axes: [Vec3; 2],
}

/// A polygon face as its edges are laid on it: its corners in its own axes, and their middle.
#[derive(Debug, Clone, Copy)]
struct Top<'a> {
    ground: Ground,
    corners: &'a [[f64; 2]],
    middle: [f64; 2],
}

impl Top<'_> {
    fn laid(&self, line: &Drawn) -> Option<Laid> {
        self.ground.laid(line, self.middle, self.corners)
    }
}

/// A straight edge: its line, its midpoint, its length and how far it may stand off its curve.
#[derive(Debug, Clone, Copy)]
struct Span {
    line: Drawn,
    half: Point3,
    length: f64,
    accuracy: f64,
}

impl Span {
    fn of(curve: &Curve, interval: Extent1d, accuracy: f64) -> Self {
        let line = Drawn::of(curve, interval);
        Self {
            line,
            half: curve.point(interval.mid()),
            length: (curve.point(interval.max()) - line.at).length(),
            accuracy,
        }
    }
}

/// How a plane face meets the surface beside it.
#[derive(Debug, Clone, Copy)]
enum Meet {
    Crease(Crease),
    Wall(Wall),
}

/// An edge laid where its surfaces meet ([`Meet::met`]).
#[derive(Debug, Clone, Copy)]
struct Met {
    laid: Laid,
    /// A place on the line, which the foot and any step into the face are measured from.
    at: Point3,
    foot: Foot,
}

impl Meet {
    /// How support `k` of `ball` meets the other; `None` but for a plane beside a plane or a
    /// cylinder.
    fn of(ball: &Ball<'_>, k: usize) -> Option<Self> {
        (Crease::of(ball, k).map(Self::Crease)).or_else(|| Wall::of(ball, k).map(Self::Wall))
    }

    /// The edge `span` of `top` laid where the surfaces meet, with the foot of its blend in from
    /// there, a chamfer's where `setbacks`; `None` where that line cannot be read.
    fn met(&self, top: &Top<'_>, span: &Span, setbacks: bool) -> Option<Met> {
        match self {
            Self::Crease(crease) => {
                let line = crease.line(span.half)?;
                Some(Met {
                    laid: top.laid(&line)?,
                    at: line.at,
                    foot: if setbacks {
                        Foot::Setback(Ivl::from(0.0))
                    } else {
                        crease.foot()
                    },
                })
            }
            Self::Wall(wall) => {
                let near = wall.generator(span)?;
                let laid = top.laid(&near)?;
                // from the edge to the generator the cylinder leaves the face by
                let rim = Beside::seen(wall, span.half, &laid).rim();
                let line = Drawn {
                    at: span.half + laid.inward * rim.map_or(0.0, Ivl::mid),
                    ..near
                };
                let laid = top.laid(&line)?;
                let seen = Beside::seen(wall, line.at, &laid);
                Some(Met {
                    laid,
                    at: line.at,
                    foot: if setbacks {
                        // what is left of the way to it: its roundings
                        seen.rim().map_or(Foot::Read, Foot::Setback)
                    } else {
                        Foot::Beside(seen)
                    },
                })
            }
        }
    }
}

/// A line in space, on its way to a face's plane: a straight edge as its curve gives it, or the one
/// its two surfaces meet in ([`Wall::generator`], [`Crease::line`]).
#[derive(Debug, Clone, Copy)]
struct Drawn {
    /// A place on it.
    at: Point3,
    /// The way it runs, of any length, and how far a unit of it may be off.
    run: Vec3,
    swing: f64,
    /// How far `at` may be off by the parameter's own size: a line whose origin lies far off
    /// multiplies, then adds two large numbers that all but cancel.
    read: f64,
}

impl Drawn {
    /// A line runs as it is stored; any other curve from end to end, as its two rounded ends say.
    fn of(curve: &Curve, interval: Extent1d) -> Self {
        let at = curve.point(interval.min());
        if let Curve::Line(l) = curve {
            let most = interval.min().abs().max(interval.max().abs());
            return Self {
                at,
                run: l.direction(),
                swing: PLACED,
                // half a rounding for the product, half for the sum, in each coordinate
                read: 2.0 * f64::EPSILON * (l.direction().length() * most + far(l.origin())),
            };
        }
        let end = curve.point(interval.max());
        let run = end - at;
        let place = far(at).max(far(end));
        Self {
            at,
            run,
            swing: PLACED * (1.0 + 2.0 * place / run.length()),
            read: 0.0,
        }
    }
}

/// An edge's line on its face ([`Ground::laid`]).
#[derive(Debug, Clone, Copy)]
struct Laid {
    /// Its unit normal toward the face's middle, and its place: `[ax, ay, b]`.
    line: [f64; 3],
    /// That normal in space, and the edge's direction, both units.
    inward: Vec3,
    along: Vec3,
    /// How far either may stand from the true one, a length ([`Drawn`]).
    swing: f64,
    /// How far the face goes from the place the line is laid through.
    reach: f64,
    /// How far the line may stand off the edge's own over the face, by that and by the roundings of
    /// its places.
    off: f64,
}

impl Ground {
    fn local(&self, p: Point3) -> [f64; 2] {
        self.axes.map(|a| (p - self.at).dot(a))
    }

    /// The line `drawn`, of an edge of the face with `corners` about `middle`. Its direction is
    /// taken in space and made a unit in the plane: two places projected apart and divided by the
    /// length in space give one that is off a unit by the roundings of the places, and a cylinder's
    /// whole radius is read along it. `None` for an edge with no direction there.
    fn laid(&self, drawn: &Drawn, middle: [f64; 2], corners: &[[f64; 2]]) -> Option<Laid> {
        let [x, y] = self.axes;
        let (run, swing) = (drawn.run, drawn.swing);
        let (dx, dy) = (run.dot(x), run.dot(y));
        let length = fmath::hypot(dx, dy);
        if !(length > 0.0) {
            return None;
        }
        let (dx, dy) = (dx / length, dy / length);
        let [ux, uy] = self.local(drawn.at);
        let (mut ax, mut ay) = (-dy, dx);
        let mut b = -(ax * ux + ay * uy);
        if ax * middle[0] + ay * middle[1] + b < 0.0 {
            (ax, ay, b) = (-ax, -ay, -b);
        }
        let places = far(drawn.at).max(far(self.at));
        let reach = corners
            .iter()
            .map(|c| fmath::hypot(c[0] - ux, c[1] - uy))
            .fold(0.0, f64::max);
        Some(Laid {
            line: [ax, ay, b],
            inward: x * ax + y * ay,
            along: x * dx + y * dy,
            swing,
            reach,
            off: 2.0 * PLACED * places + drawn.read + swing * reach,
        })
    }
}

/// Two planes that meet in an edge, as they are stored: each one's unit normal on the ball's side
/// and a place on it, the face's own first.
#[derive(Debug, Clone, Copy)]
struct Crease {
    normals: [Vec3; 2],
    places: [Point3; 2],
}

impl Crease {
    /// The planes of `ball`, its support `k` first; `None` where one is none.
    fn of(ball: &Ball<'_>, k: usize) -> Option<Self> {
        let j = 1 - k.min(1);
        let (Surface::Plane(face), Surface::Plane(wall)) =
            (ball.surfaces.get(k)?, ball.surfaces.get(j)?)
        else {
            return None;
        };
        Some(Self {
            normals: [
                Vec3::from(face.frame().z()) * ball.sides.get(k)?.sign(),
                Vec3::from(wall.frame().z()) * ball.sides.get(j)?.sign(),
            ],
            places: [face, wall].map(|p| p.frame().origin()),
        })
    }

    /// The line the planes meet in, through its place nearest `at`. An edge without a record may
    /// stand the resolution off it, one with a record that much, and a straight curve says nothing
    /// of where it lies; the feet are measured from the planes. `None` for planes that all but lie
    /// in one another.
    fn line(&self, at: Point3) -> Option<Drawn> {
        let [n, m] = self.normals;
        let run = n.cross(m);
        let sine = run.length();
        if !(sine > SLACK) {
            return None;
        }
        // down on the face's plane, then in it to the other
        let [face, wall] = self.places;
        let (up, over) = ((at - face).dot(n), (at - wall).dot(m));
        let cosine = n.dot(m);
        let across = (m - n * cosine) / sine;
        let on = at - n * up - across * ((over - up * cosine) / sine);
        let size = far(at) + far(face) + far(wall);
        Some(Drawn {
            at: on,
            run,
            swing: PLACED * (1.0 + 1.0 / sine),
            read: PLACED * size * (1.0 + 1.0 / sine),
        })
    }

    /// The foot of a round between the planes.
    fn foot(&self) -> Foot {
        let [u, v] = self.normals;
        if !(1.0 + u.dot(v) > SLACK) {
            return Foot::Read;
        }
        // both hold their few roundings; by the test before, the divisor is well past its own
        let about = |a: f64| Ivl::checked(a - PLACED, a + PLACED);
        Foot::Radii(about(u.cross(v).length()) / about(1.0 + u.dot(v)))
    }
}

/// A cylinder beside a plane face, as the two surfaces are stored.
#[derive(Debug, Clone, Copy)]
struct Wall {
    /// A place on the axis, and the axis' unit direction.
    axis: Point3,
    along: Vec3,
    radius: f64,
    /// `1` for a ball outside the cylinder, `-1` for one inside.
    out: f64,
    /// The plane's unit normal on the ball's side, and a place on it.
    up: Vec3,
    flat: Point3,
}

impl Wall {
    /// The wall of `ball` across from its plane support `k`; `None` where it is no cylinder.
    fn of(ball: &Ball<'_>, k: usize) -> Option<Self> {
        let j = 1 - k.min(1);
        let (Surface::Plane(face), Surface::Cylinder(wall)) =
            (ball.surfaces.get(k)?, ball.surfaces.get(j)?)
        else {
            return None;
        };
        Some(Self {
            axis: wall.frame().origin(),
            along: Vec3::from(wall.frame().z()),
            radius: wall.radius().mm(),
            out: ball.sides.get(j)?.sign() * wall.sense().sign(),
            up: Vec3::from(face.frame().z()) * ball.sides.get(k)?.sign(),
            flat: face.frame().origin(),
        })
    }

    /// How far the axis may lean out of the plane, a length.
    fn lean(&self) -> f64 {
        self.along.dot(self.up).abs() + PLACED
    }

    /// The generator the straight edge `span` stands for, through its midpoint: the feet run along
    /// the cylinder, and an edge good to its accuracy may turn against it, by little over its own
    /// length and by much over the way to where the axis is given. `None` for an edge that turns, or
    /// an axis that leans, by more than that accuracy allows.
    fn generator(&self, span: &Span) -> Option<Drawn> {
        let run = span.line.run;
        let turn = run.cross(self.along).length() / run.length();
        let most = 2.0 * span.accuracy / span.length;
        (turn <= most && self.lean() <= most).then_some(Drawn {
            at: span.half,
            run: self.along,
            swing: PLACED,
            read: 0.0,
        })
    }
}

/// The cylinder beside a plane face along one of its straight edges, in the section square to the
/// edge: a point there is how far in from the edge it lies on the face, and how far off the face on
/// the ball's side.
#[derive(Debug, Clone, Copy)]
struct Beside {
    /// The axis.
    axis: [f64; 2],
    radius: f64,
    /// `1` for a ball outside the cylinder, `-1` for one inside.
    out: f64,
    /// How far the axis may stand from where it was read, by roundings and by how far it leans out
    /// of the plane.
    loose: f64,
}

impl Beside {
    /// `wall` seen from `at` near its generator `laid`, in the section square to that. Only the two
    /// surfaces are read: `at` is a place to measure from, on the edge or not.
    fn seen(wall: &Wall, at: Point3, laid: &Laid) -> Self {
        // to the axis' place nearest `at`, wherever along itself it is given
        let whole = wall.axis - at;
        let to = whole - wall.along * whole.dot(wall.along);
        // an axis that leans out of the plane goes up and down over the face, and is cut aslant
        let lean = wall.lean();
        let leant = lean * (laid.reach + lean * (wall.radius + to.length()));
        Self {
            axis: [to.dot(laid.inward), ((at - wall.flat) + to).dot(wall.up)],
            radius: wall.radius,
            out: wall.out,
            loose: PLACED * (far(wall.axis) + far(at) + far(wall.flat))
                + laid.swing * to.length()
                + leant,
        }
    }

    /// Where the cylinder itself meets the face, in from the place it is seen from: a ball of no
    /// size, from which every foot is measured. `None` where it only grazes the face.
    fn rim(&self) -> Option<Ivl> {
        let loosened = |a: f64| Ivl::checked(a - self.loose, a + self.loose);
        let [across, off] = self.axis.map(loosened);
        let radius = Ivl::from(self.radius);
        let square = (radius + off) * (radius - off);
        if !square.is_positive() || across.mig() == 0.0 {
            return None;
        }
        let root = square.sqrt();
        let rim = if across.is_positive() {
            across - root
        } else {
            across + root
        };
        rim.is_finite().then_some(rim)
    }

    /// Where the ball of radius `size` that touches both stands on the face, in from the edge, and
    /// how fast the radius grows with that. Its centre is `size` off the face and `radius` more or
    /// less `size` from the axis, on the edge's side of the axis. `None` where no such ball is.
    fn foot(&self, size: f64) -> Option<[f64; 2]> {
        let [across, off] = self.axis;
        let (reach, rise) = (self.radius + self.out * size, size - off);
        let square = reach * reach - rise * rise;
        if !(reach > 0.0) || !(square > 0.0) {
            return None;
        }
        let root = square.sqrt();
        let side = -across.signum();
        let foot = across + side * root;
        let slope = root / (side * (self.out * reach - rise));
        (foot > 0.0 && slope > 0.0 && slope.is_finite()).then_some([foot, slope])
    }

    /// Intervals that hold the foot and how fast it goes with the size, for any size in `size` and
    /// the axis within `loose` of where it was read: [`Self::foot`] with its difference of squares
    /// as a product, in which the size's own square is gone. `None` where they do not part the root
    /// or the foot from 0.
    fn enclosed(&self, size: Ivl) -> Option<[Ivl; 2]> {
        let loosened = |a: f64| Ivl::checked(a - self.loose, a + self.loose);
        let [across, off] = self.axis.map(loosened);
        let radius = Ivl::from(self.radius);
        // out: (R + off) (R + 2 r - off); in: (R - off) (R - 2 r + off)
        let (whole, rest) = if self.out > 0.0 {
            (radius + off, radius + size + size - off)
        } else {
            (radius - off, radius - size - size + off)
        };
        let square = whole * rest;
        if !(whole.is_positive() && rest.is_positive() && square.is_positive()) {
            return None;
        }
        let root = square.sqrt();
        let foot = if across.is_positive() {
            across - root
        } else if across.hi < 0.0 {
            across + root
        } else {
            return None;
        };
        // the root's own derivative is `out * whole / root`, taken on the edge's side of the axis
        let cot = whole / root;
        let grows = (self.out > 0.0) == (across.hi < 0.0);
        (grows && foot.is_positive() && foot.is_finite() && cot.is_finite()).then_some([foot, cot])
    }
}

/// Where a band's foot stands on its face, in from the edge, by the size: closed forms, read from
/// the edge's two surfaces.
#[derive(Debug, Clone, Copy)]
enum Foot {
    /// A chamfer's: its setback, along the face, from where the surfaces meet: this far in from
    /// the band's line.
    Setback(Ivl),
    /// A round's between planes: this many radii, `cot(w / 2)` of their wedge.
    Radii(Ivl),
    /// A round's beside a cylinder.
    Beside(Beside),
    /// None is known: the band's slope is all there is.
    Read,
}

impl Foot {
    /// The size whose foot stands a unit in, where that is one number and known.
    fn slope(&self) -> Option<f64> {
        match self {
            Self::Setback(_) => Some(1.0),
            Self::Radii(cot) => Some(1.0 / cot.mid()),
            Self::Beside(_) | Self::Read => None,
        }
    }

    /// Intervals that hold how far in the foot stands at `size`, itself known to its roundings, and
    /// how fast it goes with the size there; `None` where they cannot be read.
    fn enclosed(&self, size: f64) -> Option<[Ivl; 2]> {
        let size = Ivl::checked(size * (1.0 - PLACED), size * (1.0 + PLACED));
        match self {
            Self::Setback(rim) => Some([size + *rim, Ivl::from(1.0)]),
            Self::Radii(cot) => cot.is_finite().then(|| [size * *cot, *cot]),
            Self::Beside(wall) => wall.enclosed(size),
            Self::Read => None,
        }
    }
}

/// How far a place read from a body's coordinates, or a direction, may be off, for each unit of its
/// size: the roundings of a few products and sums.
const PLACED: f64 = 64.0 * f64::EPSILON;

/// How far out `p` lies.
fn far(p: Point3) -> f64 {
    (p - Point3::ORIGIN).length()
}

/// What the bands leave of a face.
#[derive(Debug, Clone, Copy)]
struct Left {
    area: f64,
    /// Its least width over all directions.
    width: f64,
}

/// [`left_of`]'s answer.
#[derive(Debug, Clone, Copy)]
enum Rest {
    /// A foot cannot be read: nothing is known of what is left.
    Unread,
    /// Nothing is left, shown with every line at its furthest out.
    Nothing,
    Some(Left),
}

/// What the `bands` at the sizes asked leave of the convex face with `corners`: the polygon within
/// their feet, an upper bound of its area and its width.
///
/// Each foot is taken at the lower end of what it may be ([`Foot::enclosed`]), and its line outward
/// by how far the line the two surfaces meet in may stand off it, and by a thousand roundings of the face's
/// coordinates, so what is cut out holds the strip: a corner found between two of the lines is off
/// them by a few roundings, however sharp it is. The shoelace sum, about its first corner, is off
/// by a few roundings times the way round. The least width of a convex
/// polygon is square to one of its sides.
fn left_of(corners: &[[f64; 2]], bands: &[Band], feet: &[Foot]) -> Rest {
    let most = corners
        .iter()
        .flatten()
        .chain(bands.iter().map(|b| &b.size))
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let rounding = gamma(1024) * most;
    let mut left = corners.to_vec();
    for (b, foot) in bands.iter().zip(feet) {
        let [ax, ay, c, _] = b.line;
        let Some([foot, _]) = foot.enclosed(b.size) else {
            return Rest::Unread;
        };
        let inside = |q: &[f64; 2]| ax * q[0] + ay * q[1] + c - foot.lo + b.off + rounding;
        let mut kept = Vec::with_capacity(left.len() + 1);
        for (p, q) in left.iter().zip(left.iter().cycle().skip(1)) {
            let (at_p, at_q) = (inside(p), inside(q));
            if at_p >= 0.0 {
                kept.push(*p);
            }
            if (at_p < 0.0) != (at_q < 0.0) {
                let t = at_p / (at_p - at_q);
                kept.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
            }
        }
        left = kept;
    }
    let Some(&first) = left.first() else {
        return Rest::Nothing;
    };
    let (mut twice, mut round, mut width) = (0.0, 0.0, f64::INFINITY);
    for (p, q) in left.iter().zip(left.iter().cycle().skip(1)) {
        let (px, py) = (p[0] - first[0], p[1] - first[1]);
        let (qx, qy) = (q[0] - first[0], q[1] - first[1]);
        twice += px * qy - py * qx;
        let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
        let length = fmath::hypot(dx, dy);
        round += length;
        if length > 0.0 {
            let far = |v: &[f64; 2]| ((v[0] - p[0]) * dy - (v[1] - p[1]) * dx).abs() / length;
            width = width.min(left.iter().map(far).fold(0.0, f64::max));
        }
    }
    if left.len() < 3 || width == f64::INFINITY {
        // a point or a segment, of lines that all stand outward: the strip in it has no area
        return Rest::Nothing;
    }
    let area = 0.5 * twice.abs() + round * rounding;
    if !area.is_finite() {
        return Rest::Unread;
    }
    Rest::Some(Left { area, width })
}

/// The furthest any band's foot may go from the size asked to the bound `best`, the bands that only
/// end the strip among them; `None` where one cannot be read.
fn moves(bands: &[Band], feet: &[Foot], best: f64) -> Option<f64> {
    bands.iter().zip(feet).try_fold(0.0_f64, |most, (b, foot)| {
        let [to, from] = [foot.enclosed(best)?[0], foot.enclosed(b.size)?[0]];
        Some(most.max((to - from).mag()))
    })
}

/// `bands` with the line of each beside a cylinder tangent to its foot at `size`; `None` where one
/// has no foot there.
fn tangent_at(bands: &[Band], feet: &[Foot], size: f64) -> Option<Vec<Band>> {
    bands
        .iter()
        .zip(feet)
        .map(|(b, foot)| {
            let Foot::Beside(wall) = foot else {
                return Some(*b);
            };
            let [foot, slope] = wall.foot(size)?;
            let [ax, ay, c, _] = b.line;
            Some(Band {
                line: [ax, ay, c + size / slope - foot, slope],
                ..*b
            })
        })
        .collect()
}

/// Newton's steps on the bound beside cylinders, at most: each doubles the digits, and 53 bits are
/// there in seven from one.
const TANGENTS: usize = 8;

/// [`judged`] where some of the bands stand beside a cylinder (module docs). Where a ball of the
/// size asked fits none of the walls, or the bound is not reached, the balls are compared as they
/// are near the edges ([`judged_by_balls`]), which only names a size.
fn judged_beside(bands: &[Band], feet: &[Foot]) -> Option<Judged> {
    if !feet.iter().any(|f| matches!(f, Foot::Beside(_))) {
        return judged(bands);
    }
    let near_edges = judged_by_balls(bands)?;
    // at the size asked: whether some of the face is left is exact
    let asked = bands.iter().map(|b| b.size).fold(f64::INFINITY, f64::min);
    let first = tangent_at(bands, feet, asked).and_then(|b| judged(&b));
    if let Some(j) = first
        && j.reach == Reach::Short
    {
        return Some(j);
    }
    let named = Some(Judged {
        reach: match near_edges.reach {
            Reach::At => Reach::Past,
            r => r,
        },
        ..near_edges
    });
    let mut best = first.map_or(near_edges.best, |j| j.best);
    for _ in 0..TANGENTS {
        let Some(j) = tangent_at(bands, feet, best).and_then(|b| judged(&b)) else {
            return named;
        };
        if (j.best - best).abs() <= gamma(1024) * best {
            return Some(j);
        }
        best = j.best;
    }
    named
}

/// An upper bound on the volume between the blends of `bands` at the sizes asked and at the bound
/// `best`, on a body whose box is `size` on its sides; `None` where a foot is not known.
///
/// The blends take what each alone does ([`mitred`]), so what changes is within the sum over the
/// edges of what each one's own blend changes: a section square to the edge, the same all along it
/// since both supports are ruled along it, times how far it runs.
///
/// - A round's section, as its radius grows by `dr`: its arc's normal speed summed along it is
///   `2 r (cot(w / 2) - (pi - w) / 2)`, `w` the wedge of the walls at its two feet, beside a
///   cylinder too. `cot(w / 2)` is how fast the foot goes. Between planes it is constant; beside a
///   cylinder the slope's square is linear in `r` ([`Beside::foot`]: its divisor is the axis' own),
///   so it is most at one end of the way, at the smaller radius outside the cylinder. The share
///   grows with it, and `r` is most at the larger size.
/// - A chamfer's: two chords no longer than `2 s` with feet `ds` apart on each wall enclose no more
///   than `2 s ds`, and the wall between two feet bows out of its own chord by less than `ds^2`.
///
/// It may run further than the edge: under a top whose ends flare, a blend's lower rail goes on
/// past the edge's own ends. Both its rails lie on the body's own faces, though, so along the edge
/// it runs no further than the body's box does.
fn between(bands: &[Band], feet: &[Foot], best: f64, size: Vec3) -> Option<f64> {
    let mut volume = 0.0;
    for (b, foot) in bands.iter().zip(feet) {
        let most = best.max(b.size) * (1.0 + PLACED);
        let way = (best - b.size).abs() + 2.0 * PLACED * most;
        let cot = foot.enclosed(best)?[1].hi.max(foot.enclosed(b.size)?[1].hi);
        let section = if matches!(foot, Foot::Setback(_)) {
            2.0 * way * (most + way)
        } else {
            2.0 * way * most * (cot - fmath::atan2(cot, 1.0) + PLACED * cot)
        };
        let run = (b.along.x * size.x).abs()
            + (b.along.y * size.y).abs()
            + (b.along.z * size.z).abs()
            + 2.0 * b.swing * size.length();
        volume += section * run;
    }
    volume.is_finite().then(|| volume * (1.0 + gamma(1024)))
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
/// straight, or one of `arched`, and convex, and each of its ends a vertex of three edges, two
/// of them asked, the third convex too. At an inside corner of the face (a plus's) a blend alone
/// ends at the corner, where the blends together go on to meet: the intersection would keep the
/// wedge between.
fn mitred(
    body: &Brep,
    asks: &[BlendAsk],
    arched: &BTreeSet<EdgeId>,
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
    let cuts =
        matches!(first.size, Size::Chamfer(_)) && asked.iter().all(|&e| between_planes(body, e));
    let mut beside: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in &asked {
        budget.charge(1)?;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        if !arched.contains(&e)
            && line_of(curve, *interval, crate::chain::accuracy(body, edge)).is_none()
        {
            return Ok(None);
        }
        beside.insert(e);
        for v in [edge.start(), edge.end()] {
            let at: BTreeSet<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
            // a chamfer between planes takes what lies past its own plane, so any that meet at a
            // corner of three convex edges are cut each alone, all three asked too, and one asked
            // alone at its end stands there as it does by itself
            // (a round's end that no other blend meets stands as it does by itself too, where its
            // band runs out over the sides beside it: [`runs_out`])
            let met = at.intersection(&asked).count();
            if met == 1 && (cuts || runs_out(body, e, v, &first.size, budget, stop)?) {
                continue;
            }
            if at.len() != 3 || !(met == 2 || (cuts && met == 3)) {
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

/// Pays for one more thing read, unless the call is stopped.
fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check()?;
    budget.charge(1)?;
    Ok(())
}

/// Whether the band of the blend of `size` on the convex edge `e` between planes runs out at `v` as
/// that blend alone has it: on both faces the side next to `e` there is straight and goes at least as
/// far across as the band does, or turns away from it, as a wall the blend runs into does. Past the far
/// end of a shorter side, a corner cut off beside the edge, a blend alone may stop where its surface
/// goes on.
fn runs_out(
    body: &Brep,
    e: EdgeId,
    v: scx_brep::Vertex<'_>,
    size: &Size,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(pick) = Straight::paid(body, e, budget, stop)? else {
        return Ok(false);
    };
    let Some(sides) = pick.sides(body, e) else {
        return Ok(false);
    };
    let out = sides.map(|(f, _)| crate::runout::outward(body, f));
    let [Some(n), Some(m)] = out else {
        return Ok(false);
    };
    let over = match size {
        Size::Chamfer(_) => size.scale().mm(),
        // a ball touches both planes this far from their edge
        _ => size.scale().mm() * n.cross(m).length() / (1.0 + n.dot(m)),
    };
    for (f, inward) in sides {
        let mut next = None;
        for x in v.edges().filter(|x| x.id() != e) {
            pay(budget, stop)?;
            if x.fins().any(|g| g.face == f) && next.replace(x.id()).is_some() {
                return Ok(false);
            }
        }
        let side = match next {
            Some(x) => Straight::paid(body, x, budget, stop)?,
            None => None,
        };
        let Some(side) = side else {
            return Ok(false);
        };
        let across = side
            .ends
            .iter()
            .map(|p| (*p - v.point()).dot(inward))
            .fold(0.0, |far: f64, a| if a.abs() > far.abs() { a } else { far });
        let near = pick.accuracy.max(side.accuracy);
        if across >= -near && across < over - near {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The sides of the plane `faces` that the blends of the two sides beside them close (module docs:
/// **A side that closes**), each with its neighbours and the size it closes at: those whose rail,
/// at the size asked, is strictly shorter than `zone` either way.
fn sides_closed(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    sized: &BTreeMap<EdgeId, &BlendAsk>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, f64>, InsertError> {
    let mut limit: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        let axes = [*plane.frame().x(), *plane.frame().y()];
        for l in face.loops() {
            let mut uses = Vec::new();
            for u in l.uses() {
                pay(budget, stop)?;
                uses.push(u);
            }
            if uses.len() < 4 {
                continue;
            }
            for (i, u) in uses.iter().enumerate() {
                pay(budget, stop)?;
                let at = |k: usize| uses.get((i + k) % uses.len());
                let (Some(v), Some(w)) = (at(1), at(2)) else {
                    continue;
                };
                let edges = [u, v, w].map(|u| u.edge().id());
                let asked = edges.map(|e| sized.get(&e).copied());
                let [Some(a), Some(b), Some(c)] = asked else {
                    continue;
                };
                let ends = [
                    u.start().point(),
                    v.start().point(),
                    w.start().point(),
                    w.end().point(),
                ];
                let ground = Ground { at: ends[1], axes };
                let mouth = ends.map(|p| ground.local(p));
                if !convex(&mouth) {
                    continue;
                }
                let Some(best) = closes_at(
                    body,
                    f,
                    (edges, [a, b, c]),
                    (ground, mouth),
                    zone,
                    budget,
                    stop,
                )?
                else {
                    continue;
                };
                for e in edges {
                    let least = limit.entry(e).or_insert(best);
                    *least = least.min(best);
                }
            }
        }
    }
    Ok(limit)
}

/// The size at which the rail of the middle one of three sides of face `f` closes between the rails
/// of the two beside it, where at the size asked it is strictly shorter than `zone`, or that much past closed.
/// `mouth`: the ends of the three sides in turn, a convex outline that the way from the last to the
/// first closes. `None` too where that size's rails meet past that way.
fn closes_at(
    body: &Brep,
    f: FaceId,
    (edges, asked): ([EdgeId; 3], [&BlendAsk; 3]),
    (ground, mouth): (Ground, [[f64; 2]; 4]),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let chamfers = asked.map(|a| matches!(a.size, Size::Chamfer(_)));
    if chamfers.iter().any(|c| *c != chamfers[0]) {
        return Ok(None);
    }
    let middle = mouth
        .iter()
        .fold([0.0, 0.0], |[x, y], p| [x + p[0] / 4.0, y + p[1] / 4.0]);
    let top = Top {
        ground,
        corners: &mouth,
        middle,
    };
    let mut lines = [[0.0_f64; 4]; 3];
    let mut feet = [0.0_f64; 3];
    for (((e, ask), line), in_by) in edges.into_iter().zip(asked).zip(&mut lines).zip(&mut feet) {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let accuracy = crate::chain::accuracy(body, edge);
        if !between_planes(body, e) {
            return Ok(None);
        }
        let straight = curve.line_within_paid(*interval, accuracy, || pay(budget, stop))?;
        if straight.is_none() {
            return Ok(None);
        }
        let Some((ball, _)) = roll_of(body, e, ask, budget, stop)? else {
            return Ok(None);
        };
        let span = Span::of(curve, *interval, accuracy);
        let met = ball.faces.iter().position(|&g| g == f);
        let met = met
            .and_then(|k| Meet::of(&ball, k))
            .and_then(|m| m.met(&top, &span, chamfers[0]));
        let Some((Met { laid, .. }, slope)) = met.and_then(|m| Some((m, m.foot.slope()?))) else {
            return Ok(None);
        };
        let [ax, ay, b] = laid.line;
        *line = [ax, ay, b, slope];
        *in_by = ask.size.scale().mm() / slope;
    }
    let Some((best, at)) = deepest(&lines) else {
        return Ok(None);
    };
    let [first, own, last] = lines;
    let [from, across, to] = feet;
    // the middle rail runs along its own side, from the first's rail to the last's
    let run = [own[1], -own[0]];
    let on = [-own[0] * (own[2] - across), -own[1] * (own[2] - across)];
    let crossed = |[ax, ay, b, _]: [f64; 4], foot: f64| {
        let rate = ax * run[0] + ay * run[1];
        (rate.abs() > SLACK).then(|| -(ax * on[0] + ay * on[1] + b - foot) / rate)
    };
    let (Some(s), Some(t)) = (crossed(first, from), crossed(last, to)) else {
        return Ok(None);
    };
    if !((s - t).abs() < zone) {
        return Ok(None);
    }
    // they meet before the way across from the last side's end to the first's start
    let [p, _, _, q] = mouth;
    let way = [p[0] - q[0], p[1] - q[1]];
    let side = |x: f64, y: f64| way[0] * (y - q[1]) - way[1] * (x - q[0]);
    let inside = side(middle[0], middle[1]).signum();
    let length = fmath::hypot(way[0], way[1]);
    let before = at.iter().all(|x| side(x.x, x.y) * inside > zone * length);
    Ok(before.then_some(best))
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
/// the edges so taken. `mitres`: the caller's options leave the rounds their plain corners, so
/// that length itself builds where [`crate::ball_ends`] takes it, and is then named.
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
    mitres: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let sized = sized_edges(asks);
    // a corner that takes needs three asked edges
    if sized.len() < 3 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut least: Option<(f64, EdgeId)> = None;
    // that size before its margin
    let mut bound = 0.0;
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
            bound = length / per * roll.per_radius;
        }
    }
    // where the rounds build at the length itself, the ball then standing at the edge's end, it
    // is the size named (row `PF8803`)
    if mitres
        && let Some((named, _)) = &mut least
        && crate::ball_ends::at_limit(body, asks, bound, &mut budget, cx)?
    {
        *named = bound;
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
    /// The edge's direction, a unit, and how far it may stand from the true one.
    along: Vec3,
    swing: f64,
    /// How far the line the edge's two surfaces meet in may stand off this one on the face.
    off: f64,
}

/// How far the bands round a face take it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// Some of the face is left.
    Short,
    /// Nothing of it but a point or a segment, to the edges' accuracy.
    At,
    /// They pass its bound.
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
        point: within(&deep, accuracy),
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

/// Whether no two of the points `deep` lie further apart than `reach`. Their box says so but where
/// it is all but that size.
fn within(deep: &[Point2], reach: f64) -> bool {
    let side = |c: fn(&Point2) -> f64| {
        let (lo, hi) = deep
            .iter()
            .map(c)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
        (hi - lo).max(0.0)
    };
    let (wide, high) = (side(|p| p.x), side(|p| p.y));
    if wide.max(high) > reach {
        return false;
    }
    fmath::hypot(wide, high) <= reach
        || deep.iter().enumerate().all(|(i, a)| {
            deep.iter()
                .skip(i + 1)
                .all(|b| fmath::hypot(a.x - b.x, a.y - b.y) <= reach)
        })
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
            .all(|q| t * (ax * q.x + ay * q.y + c) - best <= rounding + SLACK * (1.0 + best))
    };
    let reach = if bands.iter().filter(|b| bounds(b)).all(near) {
        Reach::At
    } else if left < 0.0 {
        Reach::Past
    } else {
        Reach::Short
    };
    Some(Judged {
        best,
        point: within(&deep, accuracy),
        accuracy,
        reach,
    })
}

/// The programme's best: the largest `rho > 0` with `rho <= t (a . q + b)` for every line
/// `[ax, ay, b, t]`, at a vertex where three are tight (the pin's Cramer's rule over each
/// triple), and the corners of the convex hull of the vertices at that best (a rectangle's two ends
/// of its middle line, or a single point); `None` where no vertex is feasible. The hull has every
/// band's farthest vertex and the two farthest apart, all that is asked of them. On a regular
/// outline every triple meets at the one point, millions of them on a few hundred edges, and the
/// hull of their roundings has a few corners. The best is found first: were vertices let go under a
/// lower one, those that let them go might not be at the best themselves.
pub(crate) fn deepest(lines: &[[f64; 4]]) -> Option<(f64, Vec<Point2>)> {
    let mut best = 0.0_f64;
    let Ok(()) = each_vertex(lines, |v| {
        if v[2] > best && feasible(lines, v) {
            best = v[2];
        }
        Ok::<(), Infallible>(())
    });
    if !(best > 0.0) {
        return None;
    }
    // the vertices at the best, to the programme's slack
    let least = best * (1.0 - SLACK) - SLACK;
    let mut hull: Vec<Point2> = Vec::new();
    let Ok(()) = each_vertex(lines, |v| {
        let q = Point2::new(v[0], v[1]);
        if v[2] > 0.0 && v[2] >= least && !in_hull(&hull, q) && feasible(lines, v) {
            hull.push(q);
            hull = hull_of(core::mem::take(&mut hull));
        }
        Ok::<(), Infallible>(())
    });
    Some((best, hull))
}

/// Whether `rho <= t (a . q + b)` for every line, to the slack.
pub(crate) fn feasible(lines: &[[f64; 4]], [qx, qy, rho]: [f64; 3]) -> bool {
    lines
        .iter()
        .all(|&[ax, ay, b, t]| rho <= t * (ax * qx + ay * qy + b) * (1.0 + SLACK) + SLACK)
}

/// Every triple's vertex `[qx, qy, rho]`, where the three lines are tight; `see` ends the search by an
/// error, and is shown `rho = 0` for three with no single vertex.
pub(crate) fn each_vertex<E>(
    lines: &[[f64; 4]],
    mut see: impl FnMut([f64; 3]) -> Result<(), E>,
) -> Result<(), E> {
    let det3 = |m: &[[f64; 3]; 3]| -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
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
                    see([0.0; 3])?;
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
                see(sol)?;
            }
        }
    }
    Ok(())
}

/// Whether `q` lies in the convex hull whose corners are `hull`, counter-clockwise (one point, or
/// the two ends of a segment, too). Exact.
fn in_hull(hull: &[Point2], q: Point2) -> bool {
    let Some(&last) = hull.last() else {
        return false;
    };
    let mut from = last;
    for &to in hull {
        if orient2d(from, to, q) == Ordering::Less {
            return false;
        }
        from = to;
    }
    // of a point or a segment only its line is asked so far
    let spans = |c: fn(&Point2) -> f64| {
        hull.iter().any(|p| c(p) <= c(&q)) && hull.iter().any(|p| c(p) >= c(&q))
    };
    hull.len() > 2 || (spans(|p| p.x) && spans(|p| p.y))
}

/// The corners of the convex hull of `points`, counter-clockwise. Exact.
fn hull_of(mut points: Vec<Point2>) -> Vec<Point2> {
    // `+ 0.0`: the two zeros are one
    points.sort_by(|a, b| {
        let [ax, ay, bx, by] = [a.x, a.y, b.x, b.y].map(|c| c + 0.0);
        ax.total_cmp(&bx).then(ay.total_cmp(&by))
    });
    points.dedup();
    if points.len() < 3 {
        return points;
    }
    // the corners from the first point to the last, the hull on the left
    let side = |way: &mut dyn Iterator<Item = Point2>| {
        let mut kept: Vec<Point2> = Vec::new();
        for p in way {
            while let [.., a, b] = kept.as_slice()
                && orient2d(*a, *b, p) != Ordering::Greater
            {
                kept.pop();
            }
            kept.push(p);
        }
        // the other side starts there
        kept.pop();
        kept
    };
    let mut hull = side(&mut points.iter().copied());
    hull.extend(side(&mut points.iter().rev().copied()));
    hull
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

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
            along: Vec3::new(-line[1], line[0], 0.0),
            swing: 0.0,
            off: 0.0,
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
    /// as far, so the strip is kept where a square wall's is not. An end band beside a sharp edge
    /// does not count: it only ends the ridge.
    #[test]
    fn a_strip_is_measured_on_the_face_and_band_by_band() {
        for (off, reach) in [(-0.9e-5, Reach::Short), (-0.2e-5, Reach::At)] {
            let j = from_each_start(rectangle([60.0, 40.0], [0.25, 1.0], 5.0 + off));
            assert!((j.best - 5.0).abs() < 1e-12, "{j:?}");
            assert_eq!(j.reach, reach, "off {off:e}");
        }
        let j = from_each_start(rectangle([120.0, 10.0], [1.0, 0.25], 5.0 - 0.9e-5));
        assert_eq!(j.reach, Reach::At);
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

    /// Two vertices 2e-11 apart may still disagree on whether an end beside a sharp edge sets the
    /// bound. It does on a top of 15 x 10, which closes to a point: its foot is 1.6e-5 off there. It
    /// does not on one 2e-11 longer, which closes to a ridge whose other end is off it. Both ends are
    /// asked, whichever comes first.
    #[test]
    fn an_end_that_all_but_sets_the_bound_does_not_count_from_any_start() {
        for (longer, off, reach) in [
            (2e-11, 8e-6, Reach::At),
            (2e-11, -8e-6, Reach::At),
            (2e-11, 1.2e-5, Reach::Past),
            (2e-11, -1.2e-5, Reach::Short),
            (0.0, 8e-6, Reach::Past),
            (0.0, -8e-6, Reach::Short),
            (0.0, 4e-6, Reach::At),
            (0.0, -4e-6, Reach::At),
        ] {
            // the half-slope end's foot at the bound is 10 in, the others' 5
            let mut bands = rectangle([15.0 + longer, 10.0], [1.0, 1.0], 5.0 + off);
            bands[1].line[3] = 0.5;
            let j = from_each_start(bands);
            assert_eq!((j.reach, j.point), (reach, true), "{longer:e}, {off:e}");
        }
    }

    /// The corners alone are kept, whatever order the points come in, and what lies in or on the hull
    /// adds nothing.
    #[test]
    fn a_hull_is_its_corners() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let square = [p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.0, 2.0)];
        let mut all = vec![p(1.0, 1.0), p(1.0, 0.0), p(2.0, 2.0)];
        all.extend(square);
        for _ in 0..all.len() {
            all.rotate_left(1);
            assert_eq!(hull_of(all.clone()), square);
        }
        for (q, inside) in [
            (p(1.0, 1.0), true),
            (p(1.0, 0.0), true),
            (p(2.0, 2.0), true),
            (p(1.0, -f64::MIN_POSITIVE), false),
            (p(3.0, 0.0), false),
        ] {
            assert_eq!(in_hull(&square, q), inside, "{q:?}");
        }
        // a segment and a point
        let ends = [p(0.0, 0.0), p(2.0, 2.0)];
        assert_eq!(hull_of(vec![ends[1], p(1.0, 1.0), ends[0], ends[1]]), ends);
        assert!(in_hull(&ends, p(1.0, 1.0)) && in_hull(&ends, ends[1]));
        assert!(!in_hull(&ends, p(3.0, 3.0)) && !in_hull(&ends, p(1.0, 1.5)));
        assert!(in_hull(&ends[..1], ends[0]) && !in_hull(&ends[..1], ends[1]));
        assert!(!in_hull(&[], ends[0]));
    }

    /// Inside a wall of radius 24 square to the face a ball of `r` stands `24 - sqrt(576 - 48 r)`
    /// in; outside one of radius `R`, `sqrt(R^2 + 2 R r) - R` past the ruling facing the face.
    /// A top 30 x 20 with its long sides such walls closes at `10 - 100 / 48`, one with its ends
    /// such at 10.
    #[test]
    fn a_top_beside_cylinders_closes_where_their_feet_meet() {
        let inside = Beside {
            axis: [24.0, 0.0],
            radius: 24.0,
            out: -1.0,
            loose: 0.0,
        };
        for r in [0.5, 7.0, 95.0 / 12.0, 10.0, 11.9] {
            let [foot, slope] = inside.foot(r).unwrap();
            let want = 24.0 - (576.0 - 48.0 * r).sqrt();
            assert!((foot - want).abs() < 1e-13 * 24.0, "{r}: {foot}, {want}");
            assert!((slope - (1.0 - want / 24.0)).abs() < 1e-12, "{r}: {slope}");
        }
        assert!(inside.foot(12.1).is_none());
        let outside = Beside {
            axis: [-5.0, 0.0],
            radius: 5.0,
            out: 1.0,
            loose: 0.0,
        };
        let [foot, slope] = outside.foot(2.0).unwrap();
        assert!((foot - (45.0_f64.sqrt() - 5.0)).abs() < 1e-14, "{foot}");
        // d (d + 10) = 10 r
        assert!((slope - (2.0 * foot + 10.0) / 10.0).abs() < 1e-14);
        let closes = 95.0 / 12.0;
        for (long, bound, sizes) in [
            (
                true,
                closes,
                [
                    (closes - 0.9e-5, Reach::Short),
                    (closes - 0.5e-5, Reach::At),
                    (closes, Reach::At),
                    (7.0, Reach::Short),
                    (closes + 0.9e-5, Reach::Past),
                    (9.0, Reach::Past),
                    (11.0, Reach::Past),
                ],
            ),
            (
                false,
                10.0,
                [
                    (10.0 - 1.2e-5, Reach::Short),
                    (10.0 - 0.9e-5, Reach::At),
                    (10.0, Reach::At),
                    (7.0, Reach::Short),
                    (10.0 + 1.2e-5, Reach::Past),
                    (11.0, Reach::Past),
                    (11.9, Reach::Past),
                ],
            ),
        ] {
            let walls = [0, 1, 2, 3]
                .map(|i| ((i % 2 == 0) == long).then_some(inside))
                .map(|w| w.map_or_else(|| Foot::Radii(Ivl::from(1.0)), Foot::Beside));
            for (size, reach) in sizes {
                let bands = rectangle([30.0, 20.0], [1.0, 1.0], size);
                let j = judged_beside(&bands, &walls).unwrap();
                assert_eq!(j.reach, reach, "long {long}, {size}: {j:?}");
                if reach != Reach::Short {
                    assert!((j.best - bound).abs() < 1e-11, "long {long}, {size}: {j:?}");
                }
            }
        }
    }

    fn kept(rest: Rest) -> Left {
        let Rest::Some(left) = rest else {
            panic!("{rest:?}")
        };
        left
    }

    /// Inside a wall nearly flat against the size of the top, and at one whose feet all but reach the
    /// far side of the circle, the foot worked out plainly is too far in by more than the top's
    /// roundings, and the strip came out smaller than it is. The strips, to 60 digits: the foot is
    /// `R - sqrt(R (R - 2 s))`, the area `(20 - 2 foot) (30 - 2 s)`, both rounded down here.
    #[test]
    fn a_strip_beside_a_cylinder_is_never_recorded_short() {
        let corners = [[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]];
        for (radius, size, area, foot) in [
            (1.0e6, 9.999941, 1.800_039_240_434e-4, 9.999_990_999_909_998),
            (
                10.0 + 7.0 / 131_072.0,
                5.000_026_702_686_136,
                3.600_018_186_084e-4,
                9.999_990_999_930_502,
            ),
        ] {
            let wall = |loose: f64| {
                Foot::Beside(Beside {
                    axis: [radius, 0.0],
                    radius,
                    out: -1.0,
                    loose,
                })
            };
            let bands = rectangle([30.0, 20.0], [1.0, 1.0], size);
            let ends = Foot::Radii(Ivl::from(1.0));
            let [held, _] = wall(0.0).enclosed(size).unwrap();
            assert!(held.lo <= foot && foot <= held.hi, "{held:?}, {foot}");
            // near the double root a rounding of the size moves the foot 2e5 times as far
            let left = kept(left_of(
                &corners,
                &bands,
                &[wall(0.0), ends, wall(0.0), ends],
            ));
            assert!(
                left.area >= area && left.area <= area * (1.0 + 1e-2),
                "{radius}: {left:?}, {area}"
            );
            // an axis known only to 1e-9 widens it by as much, unless the root is within that of 0:
            // then the foot is not read, whatever the plain formula says
            let loose = left_of(&corners, &bands, &[wall(1e-9), ends, wall(1e-9), ends]);
            if radius > 11.0 {
                assert!(
                    kept(loose).width >= left.width + 1.8e-9,
                    "{loose:?}, {left:?}"
                );
            } else {
                assert!(matches!(loose, Rest::Unread), "{loose:?}");
            }
        }
        // a ball that reaches the axis' far side has no foot to read, and that is not "nothing left"
        let shut = Foot::Beside(Beside {
            axis: [10.0, 0.0],
            radius: 10.0,
            out: -1.0,
            loose: 0.0,
        });
        let bands = rectangle([30.0, 20.0], [1.0, 1.0], 5.0);
        let left = left_of(&corners, &bands, &[shut; 4]);
        assert!(matches!(left, Rest::Unread), "{left:?}");
        assert!(moves(&bands, &[shut; 4], 5.0).is_none());
        assert!(between(&bands, &[shut; 4], 5.0, Vec3::new(1.0, 1.0, 1.0)).is_none());
    }

    fn straight(a: Point3, b: Point3) -> (Curve, Extent1d) {
        let line = scx_curve::Line::through(a, b).unwrap();
        (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
    }

    /// A cylinder rounded from inside, on the plane `z = 0`.
    fn wall(axis: Point3, along: Vec3, radius: f64) -> Wall {
        Wall {
            axis,
            along,
            radius,
            out: -1.0,
            up: Vec3::Z,
            flat: Point3::ORIGIN,
        }
    }

    /// The bands and feet of rounds of `size` on a four-sided top in the plane `z = 0` as they are
    /// read from its edges' curves: the first and third beside `walls`, where there are any, the others beside
    /// the upright planes through the corners.
    fn laid_out(
        ground: &Ground,
        corners: &[[f64; 2]; 4],
        curves: &[(Curve, Extent1d); 4],
        walls: Option<[Wall; 2]>,
        (size, setbacks): (f64, bool),
    ) -> (Vec<Band>, Vec<Foot>) {
        let top = Top {
            ground: *ground,
            corners,
            middle: [0, 1].map(|i| corners.iter().map(|c| c[i]).sum::<f64>() / 4.0),
        };
        (0..4)
            .map(|i| {
                let (curve, interval) = &curves[i];
                let [a, b] = [corners[i], corners[(i + 1) % 4]]
                    .map(|c| ground.at + ground.axes[0] * c[0] + ground.axes[1] * c[1]);
                let upright = Meet::Crease(Crease {
                    normals: [Vec3::Z * -1.0, Vec3::Z.cross(b - a) / (b - a).length()],
                    places: [Point3::ORIGIN, a],
                });
                let meet = walls
                    .filter(|_| i % 2 == 0)
                    .map_or(upright, |w| Meet::Wall(w[i / 2]));
                let span = Span::of(curve, *interval, 1e-5);
                let Met { laid, foot, .. } = meet.met(&top, &span, setbacks).unwrap();
                assert!((laid.inward.length() - 1.0).abs() < 1e-15, "{laid:?}");
                let [ax, ay, b] = laid.line;
                let band = Band {
                    // (beside a cylinder the foot's own tangent takes the slope's place)
                    line: [ax, ay, b, foot.slope().unwrap_or(1.0)],
                    size,
                    accuracy: 1e-5,
                    along: laid.along,
                    swing: laid.swing,
                    off: laid.off,
                };
                (band, foot)
            })
            .unzip()
    }

    /// The same where it is an edge's line that starts far off, 3e8 away: its far end is read 1.5e-8
    /// off, which over 30 turns the inward direction by 4e-10, and the axis, given by a point 10000
    /// along it, stood 4e-6 too far in. The line's own direction does not turn.
    #[test]
    fn a_strip_is_never_recorded_short_beside_an_edge_drawn_from_far_away() {
        let far_off = 67_108_864.0; // 2^26
        let hair = 1.0 / far_off;
        let (radius, size) = (1000.0, 9.949_991_09);
        // to 60 digits, rounded down: `(20 - 2 foot) (long - 2 s)`, `long` 30 + 5 / 2^26
        let area = 1.818_003_212_898e-4;
        let (t, n) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(-0.8, 0.6, 0.0));
        let step = Vec3::new(3.0, 4.0, 0.0);
        let o = Point3::ORIGIN;
        let end = o + step * (6.0 + hair);
        let over = Vec3::new(-16.0, 12.0, 0.0);
        let places = [o, end, end + over, o + over];
        let first = scx_curve::Line::new(o - step * far_off, step).unwrap();
        let spans = Extent1d::new(far_off, far_off + 6.0 + hair).unwrap();
        assert!(first.point(spans.max()) != end, "the far end reads exactly");
        let curves = [
            (Curve::Line(first), spans),
            straight(places[1], places[2]),
            straight(places[2], places[3]),
            straight(places[3], places[0]),
        ];
        let ground = Ground {
            at: o,
            axes: [Vec3::X, Vec3::Y],
        };
        let corners = places.map(|p| ground.local(p));
        for slid in [0.0, 1.0e4, -1.0e4] {
            let walls = [
                wall(o + n * radius + t * slid, t, radius),
                wall(o + n * (20.0 - radius), t, radius),
            ];
            let (bands, feet) = laid_out(&ground, &corners, &curves, Some(walls), (size, false));
            let left = kept(left_of(&corners, &bands, &feet));
            assert!(
                left.area >= area && left.area <= area * 1.1,
                "{slid}: {left:?}, {area}"
            );
        }
    }

    /// An edge good to 1e-5 may turn against its cylinder: here it rises 1e-7 a unit, 1.5e-6 off at
    /// either end. Read along the edge, an axis given 300 further along stood 3e-5 further in, and
    /// the strip came out smaller than it is, or not at all. The foot is the cylinder's own, wherever
    /// its axis is given; at the bound itself nothing is there to warn of; and an edge that turns
    /// more than its accuracy lets it is not measured.
    #[test]
    fn a_strip_beside_a_cylinder_does_not_turn_with_its_edge() {
        let radius = 1000.0;
        let places = [[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]]
            .map(|[x, y]| Point3::new(x, y, 0.0));
        let ground = Ground {
            at: places[0],
            axes: [Vec3::X, Vec3::Y],
        };
        let corners = places.map(|p| ground.local(p));
        let mut curves = [0, 1, 2, 3].map(|i| straight(places[i], places[(i + 1) % 4]));
        let rising = |by: f64| straight(Point3::new(0.0, -by, 0.0), Point3::new(30.0, by, 0.0));
        curves[0] = rising(1.5e-6);
        for slid in [0.0, -300.0, 300.0] {
            let walls = [
                wall(Point3::new(slid, radius, 0.0), Vec3::X, radius),
                wall(Point3::new(0.0, 20.0 - radius, 0.0), Vec3::X, radius),
            ];
            // to 60 digits, rounded down: `(20 - 2 foot) (30 - 2 s)`
            let (size, area) = (9.949_991_09, 1.818_003_199_487e-4);
            let (bands, feet) = laid_out(&ground, &corners, &curves, Some(walls), (size, false));
            let left = kept(left_of(&corners, &bands, &feet));
            assert!(
                left.area >= area && left.area <= area * (1.0 + 1e-3),
                "{slid}: {left:?}, {area}"
            );
            // the feet meet at 10, by a round of `10 - 100 / 2000`
            let (bands, feet) = laid_out(&ground, &corners, &curves, Some(walls), (9.95, false));
            if let Rest::Some(left) = left_of(&corners, &bands, &feet) {
                assert!(left.width < 1e-8, "{slid}: {left:?}");
            }
            let way = moves(&bands, &feet, 9.95).unwrap();
            assert!(way < 1e-8, "{slid}: {way}");
        }
        let (curve, interval) = rising(1.5e-4);
        let level = wall(Point3::new(0.0, radius, 0.0), Vec3::X, radius);
        let span = Span::of(&curve, interval, 1e-5);
        assert!(level.generator(&span).is_none());
    }

    /// An edge between two planes need not lie where they meet: a net from `(off, 20)` to `(off, 0)`
    /// is as straight as can be and, with no accuracy on record, may stand the resolution off. The
    /// round's foot is measured from the plane, so the strip goes on to that, and it is recorded the
    /// same beside either edge, net or line. At the bound itself there is nothing to warn of.
    #[test]
    fn a_strip_ends_where_the_planes_put_it_not_the_edge() {
        let places = [[0.0, 0.0], [20.25, 0.0], [20.25, 20.0], [0.0, 20.0]]
            .map(|[x, y]| Point3::new(x, y, 0.0));
        let ground = Ground {
            at: places[0],
            axes: [Vec3::X, Vec3::Y],
        };
        let corners = places.map(|p| ground.local(p));
        // to 60 digits, rounded down: `(20.25 - 2 s) (20 - 2 s)`
        let (size, area) = (9.999_991, 4.500_324_000_184e-6);
        for off in [0.0, 6e-6, -6e-6] {
            let net = scx_nurbs::NurbsCurve::new(
                scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[off, 20.0, 0.0], [off, 0.0, 0.0]],
                None,
            )
            .unwrap();
            let span = Extent1d::new(0.0, 1.0).unwrap();
            let line = straight(Point3::new(off, 20.0, 0.0), Point3::new(off, 0.0, 0.0));
            for end in [(Curve::Nurbs(Arc::new(net)), span), line] {
                let mut curves = [0, 1, 2, 3].map(|i| straight(places[i], places[(i + 1) % 4]));
                curves[3] = end;
                let (bands, feet) = laid_out(&ground, &corners, &curves, None, (size, false));
                let left = kept(left_of(&corners, &bands, &feet));
                assert!(
                    left.area >= area && left.area <= area * (1.0 + 1e-4),
                    "{off}: {left:?}, {area}"
                );
                let (bands, feet) = laid_out(&ground, &corners, &curves, None, (10.0, false));
                if let Rest::Some(left) = left_of(&corners, &bands, &feet) {
                    assert!(left.width < 1e-8, "{off}: {left:?}");
                }
                let way = moves(&bands, &feet, 10.0).unwrap();
                assert!(way < 1e-8, "{off}: {way}");
            }
        }
    }

    /// Every three of a regular outline's sides meet at its middle: one vertex says it, not one for
    /// each of the 341,376 triples of 128 sides, which were then compared in pairs.
    #[test]
    fn a_regular_outline_is_deepest_at_one_place() {
        let n = 128;
        let lines: Vec<[f64; 4]> = (0..n)
            .map(|i| {
                let turn = f64::from(i) * core::f64::consts::TAU / f64::from(n);
                [fmath::cos(turn), fmath::sin(turn), 50.0, 1.0]
            })
            .collect();
        let (best, deep) = deepest(&lines).unwrap();
        // to the slack a vertex is feasible within
        assert!((best - 50.0).abs() <= SLACK * 51.0, "{best}");
        assert!(deep.len() < 100, "{} places", deep.len());
        assert!(within(&deep, 1e-9));
        let two = [[0.0, 0.0], [3.0, 4.0]].map(|[x, y]| Point2::new(x, y));
        assert!(!within(&two, 4.9) && within(&two, 5.0));
        // within the box' corners' way, not within any pair's
        let three = [[0.0, 0.0], [2.0, 1.0], [1.0, 2.0]].map(|[x, y]| Point2::new(x, y));
        assert!(within(&three, 2.3) && !within(&three, 2.2));
    }

    /// The side that sets the bound may be the one drawn off: 6e-6 either way it moved the bound of 10
    /// by 1.5e-3, as the step into the face was taken from the edge and the band's line from where
    /// the surfaces meet. Both are measured from there now: rounds meet at 10 between planes and at
    /// `10 - 100 / 48` between cylinders of radius 24, chamfers at 10 in both, and what is left just
    /// under that is the strip between the feet.
    #[test]
    fn the_bound_does_not_move_with_the_edge_that_sets_it() {
        let places = [[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]]
            .map(|[x, y]| Point3::new(x, y, 0.0));
        let ground = Ground {
            at: places[0],
            axes: [Vec3::X, Vec3::Y],
        };
        let corners = places.map(|p| ground.local(p));
        let sides = [24.0, -4.0].map(|y| wall(Point3::new(0.0, y, 0.0), Vec3::X, 24.0));
        for (walls, setbacks, bound, cot) in [
            (None, false, 10.0, 1.0),
            (None, true, 10.0, 1.0),
            (Some(sides), false, 95.0 / 12.0, 24.0 / 14.0),
            (Some(sides), true, 10.0, 1.0),
        ] {
            for off in [0.0, 6e-6, -6e-6] {
                let mut curves = [0, 1, 2, 3].map(|i| straight(places[i], places[(i + 1) % 4]));
                curves[0] = straight(Point3::new(0.0, off, 0.0), Point3::new(30.0, off, 0.0));
                let what = format!("{} {setbacks} {off:e}", walls.is_some());
                for (short, reach) in [
                    (0.0, Reach::At),
                    (3e-6, Reach::At),
                    (3e-5, Reach::Short),
                    (-3e-5, Reach::Past),
                ] {
                    let size = bound - short;
                    let (bands, feet) =
                        laid_out(&ground, &corners, &curves, walls, (size, setbacks));
                    let j = judged_beside(&bands, &feet).unwrap();
                    assert_eq!(j.reach, reach, "{what} {short:e}: {j:?}");
                    if reach == Reach::Past {
                        continue;
                    }
                    // (short of the bound beside a cylinder it is the tangent's, not the bound)
                    if reach == Reach::At {
                        assert!((j.best - bound).abs() < 1e-10, "{what} {short:e}: {j:?}");
                    }
                    if short > 0.0 {
                        let left = kept(left_of(&corners, &bands, &feet));
                        let width = 2.0 * cot * short;
                        assert!(
                            (left.width - width).abs() < 1e-4 * width,
                            "{what} {short:e}: {left:?}, {width}"
                        );
                        let area = width * (30.0 - 2.0 * size);
                        assert!(
                            (left.area - area).abs() < 1e-3 * area,
                            "{what} {short:e}: {left:?}, {area}"
                        );
                    }
                }
            }
        }
    }

    /// The first strip above, from the plane's own frame on: its origin a million millimetres along
    /// the long sides, whose length is a hair under 30, so that the two ends projected apart lose
    /// that hair and the direction between them came out 2e-12 too long. The walls' whole radius of
    /// a million was read along it, 2e-6 too far in.
    #[test]
    fn a_strip_is_never_recorded_short_from_a_plane_seen_from_far_away() {
        let long = 30.0 - 1.0 / 17_179_869_184.0;
        let (radius, size) = (1.0e6, 9.999941);
        // to 60 digits, rounded down: `(20 - 2 foot) (long - 2 s)`
        let area = 1.800_039_240_424e-4;
        let places = [[0.0, 0.0], [long, 0.0], [long, 20.0], [0.0, 20.0]]
            .map(|[x, y]| Point3::new(x, y, 0.0));
        for at in [places[0], places[2], Point3::new(-1_048_576.0, 0.0, 0.0)] {
            let ground = Ground {
                at,
                axes: [Vec3::X, Vec3::Y],
            };
            let corners = places.map(|p| ground.local(p));
            let walls =
                [radius, 20.0 - radius].map(|y| wall(Point3::new(0.0, y, 0.0), Vec3::X, radius));
            let curves = [0, 1, 2, 3].map(|i| straight(places[i], places[(i + 1) % 4]));
            let (bands, feet) = laid_out(&ground, &corners, &curves, Some(walls), (size, false));
            let left = kept(left_of(&corners, &bands, &feet));
            assert!(
                left.area >= area && left.area <= area * 1.1,
                "{at:?}: {left:?}, {area}"
            );
        }
    }

    /// What is left of a triangle all of whose bands are `d` short of its inradius is the triangle
    /// itself, scaled: its area `d^2 (a + b + c) / (2 r)`, its width its least height. The sharp corner of a
    /// 5, 12, 13 is over three times as long as the inradius says. Of a rectangle it is the
    /// rectangle, and its ends count where they go further than the strip is wide.
    #[test]
    fn what_is_left_is_measured_as_it_is() {
        for [a, b] in [[30.0, 40.0], [50.0, 120.0], [3.0, 400.0]] {
            let c = fmath::hypot(a, b);
            let r = (a + b - c) / 2.0;
            let corners = [[0.0, 0.0], [a, 0.0], [0.0, b]];
            let lines = [
                [0.0, 1.0, 0.0, 1.0],
                [-b / c, -a / c, a * b / c, 1.0],
                [1.0, 0.0, 0.0, 1.0],
            ];
            for d in [9e-6, 1e-3, 0.1 * r] {
                let bands = lines.map(|line| Band {
                    line,
                    size: r - d,
                    accuracy: 1e-5,
                    along: Vec3::new(-line[1], line[0], 0.0),
                    swing: 0.0,
                    off: 0.0,
                });
                let left = kept(left_of(
                    &corners,
                    &bands,
                    &[Foot::Setback(Ivl::from(0.0)); 3],
                ));
                let k = d / r;
                let (area, width) = (0.5 * a * b * k * k, a * b / c * k);
                assert!(left.area >= area, "{a} {b} {d}: {left:?}, {area}");
                assert!(
                    left.area <= area * (1.0 + 1e-3),
                    "{a} {b} {d}: {left:?}, {area}"
                );
                assert!(
                    (left.width - width).abs() <= 1e-3 * width,
                    "{left:?}, {width}"
                );
            }
            let bands = lines.map(|line| Band {
                line,
                size: r + 1e-6,
                accuracy: 1e-5,
                along: Vec3::new(-line[1], line[0], 0.0),
                swing: 0.0,
                off: 0.0,
            });
            let left = left_of(&corners, &bands, &[Foot::Setback(Ivl::from(0.0)); 3]);
            assert!(matches!(left, Rest::Nothing), "{left:?}");
        }
        let corners = [[0.0, 0.0], [120.0, 0.0], [120.0, 10.0], [0.0, 10.0]];
        let bands = rectangle([120.0, 10.0], [1.0, 0.01], 5.0 - 1e-6);
        let feet = [1.0, 100.0, 1.0, 100.0].map(|cot| Foot::Radii(Ivl::from(cot)));
        let left = left_of(&corners, &bands, &feet);
        // the ends, 500 in, have passed each other: nothing is left
        assert!(matches!(left, Rest::Nothing), "{left:?}");
        let feet = [1.0, 11.0, 1.0, 11.0].map(|cot| Foot::Radii(Ivl::from(cot)));
        let left = kept(left_of(&corners, &bands, &feet));
        let area = 2e-6 * (120.0 - 22.0 * (5.0 - 1e-6));
        assert!(
            left.area >= area && left.area <= area * (1.0 + 1e-4),
            "{left:?}, {area}"
        );
        assert!((left.width - 2e-6).abs() < 1e-10, "{left:?}");
        let way = moves(&bands, &feet, 5.0).unwrap();
        assert!((1.1e-5 - 1e-15..1.1e-5 + 1e-11).contains(&way), "{way}");
    }

    /// The bound on what goes holds what a round's section loses on the way, over ways long
    /// enough for the wedge at its feet to change: inside a cylinder the foot goes faster with the
    /// size, outside slower. The section lost is the wedge's corner less the ball's sector, integrated.
    #[test]
    fn the_volume_bound_holds_whichever_way_the_wall_bends() {
        let inside = Beside {
            axis: [24.0, 0.0],
            radius: 24.0,
            out: -1.0,
            loose: 0.0,
        };
        let outside = Beside {
            axis: [-5.0, 0.0],
            radius: 5.0,
            out: 1.0,
            loose: 0.0,
        };
        for (wall, faster) in [(inside, true), (outside, false)] {
            let foot = Foot::Beside(wall);
            let [from, to] = [1.0, 9.0];
            let rate = |r: f64| {
                let cot = foot.enclosed(r).unwrap()[1].mid();
                2.0 * r * (cot - fmath::atan2(cot, 1.0))
            };
            assert_eq!(
                foot.enclosed(to).unwrap()[1].lo > foot.enclosed(from).unwrap()[1].hi,
                faster
            );
            let n = 2000;
            let step = (to - from) / f64::from(n);
            let lost: f64 = (0..n)
                .map(|i| rate(from + step * (f64::from(i) + 0.5)) * step)
                .sum();
            let band = Band {
                line: [0.0, 1.0, 0.0, 1.0],
                size: from,
                accuracy: 1e-5,
                along: Vec3::new(1.0, 0.0, 0.0),
                swing: 0.0,
                off: 0.0,
            };
            let held = between(&[band], &[foot], to, Vec3::new(1.0, 7.0, 7.0)).unwrap();
            assert!(held >= lost && held < 8.0 * lost, "{held}, {lost}");
        }
    }

    /// A rail 2 in from a pick along x from 0 to 20, begun at 2 by the cut it meets: an edge on it
    /// counts; one past its end, before its start, only touching it, or 2 to the pick's other side
    /// does not.
    #[test]
    fn a_far_edge_counts_only_along_the_rail_itself() {
        let (x, down) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0));
        let p = |x: f64, z: f64| Point3::new(x, 0.0, z);
        let rail = (p(0.0, -2.0), x);
        let stops = [
            Stop3 {
                at: p(0.0, 0.0),
                out: -x,
            },
            Stop3 {
                at: p(2.0, 0.0),
                out: -x,
            },
            Stop3 {
                at: p(20.0, 0.0),
                out: x,
            },
        ];
        let run = run_of(rail, &stops, 1e-5).unwrap();
        assert!(
            (run[0] - 2.0).abs() + (run[1] - 20.0).abs() < 1e-12,
            "{run:?}"
        );
        let on = |a: f64, b: f64, z: f64| lies_along(rail, down, run, [p(a, z), p(b, z)], 1e-5);
        assert!(on(0.0, 20.0, -2.0) && on(30.0, 15.0, -2.0) && on(5.0, 6.0, -2.0));
        assert!(!on(26.0, 30.0, -2.0), "past the pick");
        assert!(!on(0.0, 2.0, -2.0) && !on(20.0, 25.0, -2.0), "touches only");
        assert!(!on(5.0, 15.0, 2.0), "on the other side");
        assert!(!on(5.0, 15.0, -2.1), "not at the setback");
        assert_eq!(run_of(rail, &stops[..2], 1e-5), None, "a rail nothing ends");
        // a stop along the rail: nothing is left where the rail is outside it
        for (by, left) in [(-1.0, true), (0.0, true), (1.0, false)] {
            let mut stops = stops.to_vec();
            stops.push(Stop3 {
                at: rail.0 - down * by,
                out: down,
            });
            assert_eq!(run_of(rail, &stops, 1e-5).is_some(), left, "{by}");
        }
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
    /// Rounds of `10 - 0.9e-5` on the top of a block 30 x 20 x 18, which closes at 10, where the
    /// long sides' rounds meet: the ring is taken at that limit between planes, and with the short
    /// sides curved too (cylinders of radius 24 about axes in the top's plane), whose rounds' feet
    /// are known at every size (row `PF8426`) and at 10 stand 14.2 in, 1.6 apart. The plan alone:
    /// `taken_at_limit` holds the bodies to their volumes.
    #[test]
    fn a_ring_is_moved_to_its_limit_beside_planes_and_cylinders() {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_num::budget::Stop;
        use scx_num::frame::Frame;

        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let up = Frame::new(Point3::new(0.0, 0.0, -18.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&up, [mm(30.0), mm(20.0), mm(18.0)], &mut cx);
        let block = block.unwrap().body;
        let mut round_sided = block.clone();
        for x in [24.0, 6.0] {
            let at = Point3::new(x, -5.0, 0.0);
            let f = Frame::new(at, Vec3::new(0.0, 1.0, 0.0), Vec3::X).unwrap();
            let side = scx_make::cylinder(&f, mm(24.0), mm(40.0), &mut cx);
            let side = side.unwrap().body;
            let cut = boolean(&round_sided, &side, BooleanOp::Intersect, &mut cx);
            round_sided = cut.unwrap().body;
        }
        for (what, body) in [("planes", block), ("curved", round_sided)] {
            let top = |e: &scx_brep::Edge| {
                let ends = [e.start().point(), e.end().point()];
                ends.iter().all(|p| p.z.abs() < 1e-9)
            };
            let edges: Vec<EdgeId> = body
                .edges()
                .filter(|e| top(e))
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(edges.len(), 4, "{what}");
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(10.0 - 0.9e-5)),
                section: Section::Circle,
            };
            let taken = taken_whole(&body, &[ask], true, &mut cx).unwrap();
            let Taken::AtLimit(sizes, _) = taken else {
                panic!("{what}: not at its limit");
            };
            let [Some(size)] = sizes[..] else {
                panic!("{what}: {sizes:?}");
            };
            assert!((size.mm() - 10.0).abs() < 1e-9, "{what}: {size:?}");
        }
    }
    /// Straight stretches on one wall are over one another by what their ends say, however their
    /// parameters run: `1` and `9` for weights put the middle parameter at nine tenths. In both orders,
    /// each run either way, and on a leaned wall.
    #[test]
    fn stretches_over_one_another_are_read_by_their_ends() {
        use scx_num::frame::Frame;
        use scx_nurbs::{KnotVector, NurbsCurve};

        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let places = [
            Frame::WORLD,
            Frame::new(
                Point3::new(30.0, -20.0, 10.0),
                Vec3::new(1.0, 2.0, 2.0) / 3.0,
                Vec3::X,
            )
            .unwrap(),
        ];
        for place in places {
            let n = Vec3::from(place.z());
            let line = |[a, b]: [f64; 2], high: f64, w: [f64; 2]| {
                let at = |x: f64| place.origin() + *place.x() * x + n * high;
                let points = [a, b].map(|x| at(x).to_array()).to_vec();
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                Curve::Nurbs(Arc::new(
                    NurbsCurve::new(knots, points, Some(w.to_vec())).unwrap(),
                ))
            };
            let (up, down, even) = ([1.0, 9.0], [9.0, 1.0], [1.0, 1.0]);
            for (own, w, other, v, want) in [
                ([0.0, 2.0], up, [2.5, 4.5], down, -0.5),
                ([0.0, 2.0], even, [2.5, 4.5], even, -0.5),
                ([0.0, 2.0], down, [1.0, 3.0], up, 1.0),
                ([0.0, 2.0], even, [1.0, 3.0], even, 1.0),
                ([0.0, 2.0], up, [0.5, 1.0], down, 0.5),
            ] {
                let turned = |[a, b]: [f64; 2]| [b, a];
                for (p, w) in [(own, w), (turned(own), turned(w))] {
                    for (q, v) in [(other, v), (turned(other), turned(v))] {
                        let (a, b) = (line(p, 5.0, w), line(q, 2.0, v));
                        for two in [[&a, &b], [&b, &a]] {
                            let got = shared(two.map(|c| (c, whole)), n);
                            assert!((got - want).abs() < 1e-12, "{p:?} {w:?} {q:?} {v:?}: {got}");
                        }
                    }
                }
            }
        }
    }

    /// The walk over two faces' edges on a wall is paid for by the pair and looks at the stop itself.
    #[test]
    fn the_walk_over_a_walls_edges_stops_when_asked() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;

        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let size = [3.0, 4.0, 5.0].map(Length::from_mm);
        let block = scx_make::block(&Frame::WORLD, size, &mut cx).unwrap();
        let at = |high: f64| -> Vec<EdgeId> {
            let on = |e: &scx_brep::Edge| {
                let ends = [e.start().point(), e.end().point()];
                ends.iter()
                    .all(|p| (p.z - high).abs() < 1e-9 && p.y.abs() < 1e-9)
            };
            let edges = block.body.edges().filter(|e| on(e));
            edges.map(scx_brep::Edge::id).collect()
        };
        let (low, high) = (at(0.0), at(5.0));
        assert_eq!((low.len(), high.len()), (1, 1));
        let mut budget = Budget::new(100);
        let ask = |budget: &mut Budget, stop: &Stop| {
            over(&block.body, [&low, &high], Vec3::Z, budget, stop)
        };
        assert!(ask(&mut budget, &Stop::new()).unwrap());
        assert_eq!(budget.used(), 1);
        let halt = Stop::new();
        halt.set();
        let told = ask(&mut budget, &halt);
        assert!(matches!(told, Err(InsertError::Stopped)), "{told:?}");
        assert_eq!(budget.used(), 1);
    }

    /// A rib 20 x 2.4 x 10 about its top edges, that across x = 0 stored as a spline of degree one and `poles`
    /// poles, or as it is drawn: the rib, and the edges along y = 0, across x = 0 and along y = 2.4.
    fn rib(poles: Option<u32>) -> (Brep, [EdgeId; 3]) {
        use scx_brep::Document;
        use scx_num::frame::Frame;
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made;

        let doc = Document::default();
        let at = [[0.0, 0.0], [20.0, 0.0], [20.0, 2.4], [0.0, 2.4]].map(|[x, y]| Point2::new(x, y));
        let sides = at.iter().zip(at.iter().cycle().skip(1));
        let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc);
        let body = body.unwrap().body;
        let on = |b: &Brep, [x, y]: [f64; 2]| {
            let q = Point3::new(x, y, 10.0);
            let near = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            };
            b.edges().find(near).unwrap().id()
        };
        let across = on(&body, [0.0, 1.2]);
        let body = match poles {
            None => body,
            Some(n) => {
                let edge = body.edge(across).unwrap();
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    unreachable!("a straight edge")
                };
                let (from, to) = (interval.min(), interval.max());
                let t = |i: u32| from + (to - from) * f64::from(i) / f64::from(n - 1);
                let mut knots = vec![from];
                knots.extend((0..n).map(t));
                knots.push(to);
                let points = (0..n).map(|i| curve.point(t(i)));
                let points = points.map(|p| [p.x, p.y, p.z]).collect();
                let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
                let net = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
                let mut draft = body.edit();
                draft.edge_mut(across).unwrap().shape = EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::new(net)),
                    interval: *interval,
                };
                draft.finish(&doc).map_err(|u| u.cause).unwrap().0
            }
        };
        let edges = [[10.0, 0.0], [0.0, 1.2], [10.0, 2.4]].map(|q| on(&body, q));
        (body, edges)
    }

    /// `ask` of the rib with its side across a spline: the line's `answer`, each pole paid for; on less the
    /// budget runs out by name, and a stop is a stop.
    fn paid_by_the_pole<T: PartialEq + core::fmt::Debug>(
        ask: impl Fn(&Brep, [EdgeId; 3], &mut Budget, &Stop) -> Result<T, InsertError>,
    ) -> T {
        let run = |poles, limit, stopped: bool| {
            let (body, edges) = rib(poles);
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if stopped {
                stop.set();
            }
            let made = ask(&body, edges, &mut budget, &stop);
            (made, budget.used())
        };
        let (line, short) = run(None, u64::MAX, false);
        let line = line.unwrap();
        for poles in [8, 256, 32_769] {
            let (made, all) = run(Some(poles), u64::MAX, false);
            assert_eq!(made.unwrap(), line, "{poles}");
            assert!(all >= short + u64::from(poles), "{poles}: {short}, {all}");
            for limit in [0, 1, short - 1, short, all / 2, all - 1] {
                let (made, _) = run(Some(poles), limit, false);
                let spent = matches!(made, Err(InsertError::Exhausted(_)));
                assert!(spent, "{poles}: {limit} of {all}: {made:?}");
            }
            let (made, used) = run(Some(poles), u64::MAX, true);
            assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
            assert_eq!(used, 0, "{poles}");
        }
        line
    }

    /// The side next to a round's open end is read pole by pole, though nobody picked it.
    #[test]
    fn a_long_side_beside_an_open_end_is_paid_for() {
        let runs = paid_by_the_pole(|body, [pick, _, _], budget, stop| {
            let edge = body.edge(pick).unwrap();
            let mut ends = [edge.start(), edge.end()].into_iter();
            let v = ends.find(|v| v.point().x.abs() < 1e-9).unwrap();
            let size = Size::Radius(Length::from_mm(1.2));
            runs_out(body, pick, v, &size, budget, stop)
        });
        assert!(runs);
    }

    /// So are the three sides whose blends may close the middle one, at half the rib's width.
    #[test]
    fn a_long_side_that_closes_is_paid_for() {
        let closed = paid_by_the_pole(|body, edges, budget, stop| {
            let ask = BlendAsk {
                edges: edges.to_vec(),
                size: Size::Radius(Length::from_mm(1.2)),
                section: Section::Circle,
            };
            let sized: BTreeMap<_, _> = edges.iter().map(|e| (*e, &ask)).collect();
            let of = |e: EdgeId| body.edge_faces(e).into_iter().collect::<BTreeSet<_>>();
            let top = &of(edges[0]) & &of(edges[1]);
            let limit = sides_closed(body, &top, &sized, 1e-5, budget, stop)?;
            Ok(edges.map(|e| limit.get(&e).is_some_and(|x| (x - 1.2).abs() < 1e-9)))
        });
        assert_eq!(closed, [true; 3]);
    }
}
