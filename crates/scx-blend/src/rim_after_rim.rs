// Written for solidcorex. Apache-2.0.

//! The round of a ball's rim circle after the round of another rim of the same ball has run
//! over it (issue 2585): the same body as both rounds asked together.
//!
//! Two plane faces cut a ball and their rim circles touch, or pass close by each other. The
//! round of the one takes a piece of the other's circle away: what is left of that circle ends
//! at both sides on the first round, a torus. The ball rolling along what is left would have to
//! roll on over that torus, whose edge with the plane nobody asked for.
//!
//! **What is built.** The body less what the round takes off the whole circle. That is what
//! both rounds asked together are ([`crate::crease::rings`], row `PF6404`, decision D97): the
//! part less the one circle's region, less the other's. Taking the regions away in turn, in
//! either order, is the same difference, so the rounds meet in the same sharp line. The region
//! is the ball cut by the rim's plane, less itself with that rim rounded ([`taken_off`], as for
//! a cone's rim in [`crate::cone_flat`]).
//!
//! **When** ([`plan`]). Decided up front from the surfaces: every pick is an arc between a plane
//! face and one ball, the part inside the ball, at one radius and convex; each loop of a plane
//! face that holds a pick is made of picked arcs of its one circle and, at one place or more, of
//! edges to a round of the same ball ([`rounds_a_rim`]): a torus about an axis through the
//! ball's centre, that holds the part and touches the ball from inside and a plane face square to
//! that axis. Where two picked arcs join, nothing else ends but the ball's own seam or another rim
//! of the ball that touches there ([`rims_touch`]). The region is made on the circle the ball and
//! the plane have in common, so every picked arc is shown to lie on that circle within the zone,
//! all differences of the two taken together ([`off_circle`]), and so is the circle the region was
//! made on ([`cap`]). The circle is enclosed from the numbers the ball and the plane store
//! ([`Section`]): a plane whose origin lies far away gives its height with the rounding of numbers
//! that large. Where that leaves it unsure, nothing is built here.
//!
//! **Work.** All of it is on the caller's one balance: each edge, use and face looked at, found
//! or not, and each step on what the ones before it left, a route given up included.
//!
//! **Not taken here**, and blended or refused as before: a chamfer, a circle of which an arc is
//! not picked or that still has a straight edge to another face, a round that does not fit the
//! ball, and one whose region would change a face that is neither beside the picks nor beside
//! the rounds they end on.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, FaceSide, Operand, Origin,
    Tracked,
};
use scx_curve::{Circle, Curve};
use scx_make::sphere;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Sphere, Surface, Torus};

use crate::balance::{noted, on_balance};
use crate::cone_flat::{Region, boxes_run_beside, taken_off};
use crate::corner::BlendOptions;
use crate::crease::{CreaseError, Nets, half_of, rims_touch, unit};
use crate::insert::{reported, retold};
use crate::keep_features::operand_origins;
use crate::plan::convex;
use crate::touching_faces::outward;
use crate::{BlendAsk, Blended, InsertError, MadeFace, PlanError, Size};

/// A rim circle of a ball, asked whole as far as it is left.
struct Rim {
    /// The ball's frame, radius and centre.
    ball: Sphere,
    /// The plane face, its unit normal out of the part and a point of it.
    top: FaceId,
    out: Vec3,
    at: Point3,
    edges: BTreeSet<EdgeId>,
    round: f64,
    ask: usize,
    /// The faces the region may change: those beside the picks and beside the rounds they end on.
    may: BTreeSet<FaceId>,
    /// The circle its ball and its plane have in common, with how far a pick may be off it.
    on: Option<(Common, f64)>,
}

/// A vector, each coordinate enclosed.
type Enclosed = [Ivl; 3];

fn stored(v: Vec3) -> Enclosed {
    [v.x, v.y, v.z].map(Ivl::from)
}

/// `a - b`.
fn apart(a: Point3, b: Point3) -> Enclosed {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| Ivl::difference(a, b))
}

fn dot([a, b, c]: Enclosed, [x, y, z]: Enclosed) -> Ivl {
    a * x + b * y + c * z
}

fn cross([a, b, c]: Enclosed, [x, y, z]: Enclosed) -> Enclosed {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

fn length(v: Enclosed) -> Ivl {
    let [x, y, z] = v.map(Ivl::square);
    (x + y + z).sqrt()
}

/// How far `at` stands from `from` along `out`, whose length is one but for rounding.
fn height(at: Point3, from: Point3, out: Vec3) -> Ivl {
    let n = stored(out);
    dot(apart(at, from), n) / length(n)
}

/// The circle a ball and a plane have in common, enclosed: its centre, its unit axis, its radius.
#[derive(Debug, Clone, Copy)]
struct Common {
    foot: Enclosed,
    axis: Enclosed,
    radius: Ivl,
}

impl Common {
    /// That of `ball` and the plane through `at` square to `out`; `None` where it is not sure that the
    /// plane cuts the ball, by a height near the pole or one that rounding leaves too wide.
    fn of(ball: &Sphere, at: Point3, out: Vec3) -> Option<Self> {
        let centre = ball.frame().origin();
        let n = stored(out);
        let axis = n.map(|x| x / length(n));
        let h = height(at, centre, out);
        let r = Ivl::from(ball.radius().mm());
        let square = (r - h) * (r + h);
        if !(square.is_finite() && square.is_positive()) {
            return None;
        }
        let [x, y, z] = [centre.x, centre.y, centre.z].map(Ivl::from);
        let [a, b, c] = axis;
        Some(Self {
            foot: [x + a * h, y + b * h, z + c * h],
            axis,
            radius: square.sqrt(),
        })
    }
}

fn surface(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// `n` things looked at: charged, and the stop polled.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), PlanError> {
    stop.check()?;
    Ok(budget.charge(u64::try_from(n).unwrap_or(u64::MAX))?)
}

/// The faces of `e`'s fins, each paid for.
fn beside(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, PlanError> {
    let mut faces = Vec::new();
    for fin in body.edge(e).iter().flat_map(|e| e.fins()) {
        pay(1, budget, stop)?;
        faces.push(fin.face);
    }
    Ok(faces)
}

/// Whether two balls are one within `zone`: no point of the one is farther from the other than their
/// centres are apart and their radii differ, together.
fn one(a: &Sphere, b: &Sphere, zone: f64) -> bool {
    let apart = a.frame().origin().distance(b.frame().origin());
    apart + (a.radius().mm() - b.radius().mm()).abs() <= zone
}

/// No point of `c` is farther than this from the circle `on`, wherever in its enclosure that lies: the
/// centres' distance, the radii's difference, what the axes of `c` as stored are short of square and
/// of length one, and what they lean out of the plane of `on`. Infinite where they lean by a half or
/// more.
fn off_circle(c: &Circle, on: &Common) -> f64 {
    let [x, z] = [c.frame().x(), c.frame().z()].map(|d| stored(d.into()));
    let y = cross(z, x);
    let (unit, r) = (Ivl::from(1.0), Ivl::from(c.radius().mm()));
    let most = |v: Ivl| Ivl::from(v.mag());
    let uneven = most(dot(x, x) - unit) + most(dot(y, y) - unit) + most(dot(x, y));
    let lean = (dot(x, on.axis).square() + dot(y, on.axis).square()).sqrt();
    if !(uneven.hi <= 0.5 && lean.hi <= 0.5) {
        return f64::INFINITY;
    }
    let o = c.frame().origin();
    let [a, b, c] = on.foot;
    let centre = [Ivl::from(o.x) - a, Ivl::from(o.y) - b, Ivl::from(o.z) - c];
    // a point leans out of the plane by `lean` at the most, and is by no more than twice its square
    // nearer the axis for that
    let lean = most(lean);
    let turned = uneven + lean + (lean * lean + lean * lean);
    (most(length(centre)) + most(r - on.radius) + r * turned).hi
}

/// Whether the plane through `at` with the unit normal `out` out of the part ends the part on the tube
/// of `t`: no point of the circle where the tube is farthest out that way is more than `zone` off the
/// plane, by the axes the torus stores, which may be a little short of square. That circle is on the
/// side of the torus's axis that `out` points to, or on the other where `out` runs against the axis;
/// `false` where it is not sure which.
fn ends_tube(t: &Torus, (at, out): (Point3, Vec3), zone: f64) -> bool {
    let n = stored(out);
    let n = n.map(|c| c / length(n));
    let along = |d: UnitVec3| dot(n, stored(d.into()));
    let frame = t.frame();
    let pole = Ivl::from(t.minor().mm()) * along(frame.z());
    let pole = if pole.lo > 0.0 {
        pole
    } else if pole.hi < 0.0 {
        Ivl::from(0.0) - pole
    } else {
        return false;
    };
    let off = pole - height(at, frame.origin(), out);
    let lean = (along(frame.x()).square() + along(frame.y()).square()).sqrt();
    (Ivl::from(off.mag()) + Ivl::from(t.major().mm()) * lean).hi <= zone
}

/// The faces round the face `f` where it is the round of a rim of `ball`: a torus about an axis through
/// the ball's centre whose tube holds the part and touches the ball from inside, beside that ball and a
/// plane face its tube ends on, each within `zone`. `None` for any other face, a torus that touches the
/// ball and rounds no rim of it among them.
fn rounds_a_rim(
    body: &Brep,
    f: FaceId,
    ball: &Sphere,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<FaceId>>, PlanError> {
    pay(1, budget, stop)?;
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Surface::Torus(t) = face.surface() else {
        return Ok(None);
    };
    // the part is inside the tube where the side its normal points to is not solid
    if face.shell(FaceSide::Front).region().is_solid() != (t.sense() == Sense::Reversed) {
        return Ok(None);
    }
    let w = t.frame().origin() - ball.frame().origin();
    let z = Vec3::from(t.frame().z());
    let up = w.dot(z);
    let deep = fmath::hypot(up, t.major().mm());
    let touch = (deep + t.minor().mm() - ball.radius().mm()).abs();
    if (w - z * up).length() + touch > zone {
        return Ok(None);
    }
    let mut round = BTreeSet::new();
    for u in face.uses() {
        pay(1, budget, stop)?;
        round.extend(beside(body, u.record().edge, budget, stop)?);
    }
    let (mut on_ball, mut on_flat) = (false, false);
    for g in &round {
        pay(1, budget, stop)?;
        match surface(body, *g) {
            Some(Surface::Sphere(s)) => on_ball |= one(s, ball, zone),
            Some(Surface::Plane(_)) => {
                let flat = body.face(*g).and_then(scx_brep::Face::outward_flat);
                on_flat |= flat.is_some_and(|flat| ends_tube(t, flat, zone));
            }
            _ => {}
        }
    }
    Ok((on_ball && on_flat).then_some(round))
}

/// The picks of `asks` by their plane face; `None` where one is not a circular round of an arc
/// between a plane and a ball that holds the part.
fn picks(
    body: &Brep,
    asks: &[BlendAsk],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Rim>>, PlanError> {
    let mut rims: Vec<Rim> = Vec::new();
    let mut by_top: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (ask, a) in asks.iter().enumerate() {
        // paid for by its edges: one that names none does not come here ([`names_none`])
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return Ok(None);
        };
        let round = r.mm();
        if !(round > 0.0 && round.is_finite()) {
            return Ok(None);
        }
        for &e in &a.edges {
            pay(1, budget, stop)?;
            let Some(EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }) = body.edge(e).map(scx_brep::Edge::shape)
            else {
                return Ok(None);
            };
            let [f, g] = beside(body, e, budget, stop)?[..] else {
                return Ok(None);
            };
            let (top, wall, ball) = match (surface(body, f), surface(body, g)) {
                (Some(Surface::Plane(_)), Some(Surface::Sphere(s))) => (f, g, *s),
                (Some(Surface::Sphere(s)), Some(Surface::Plane(_))) => (g, f, *s),
                _ => return Ok(None),
            };
            // the part is inside the ball where the side its normal points to is not solid
            let front = body
                .face(wall)
                .map(|w| w.shell(FaceSide::Front).region().is_solid());
            if front != Some(ball.sense() == Sense::Reversed) {
                return Ok(None);
            }
            let known = by_top.get(&top).and_then(|k| rims.get_mut(*k));
            if let Some(x) = known {
                if x.ask != ask || !one(&x.ball, &ball, zone) || !x.edges.insert(e) {
                    return Ok(None);
                }
                x.may.insert(wall);
            } else {
                by_top.insert(top, rims.len());
                rims.push(Rim {
                    ball,
                    top,
                    out: Vec3::ZERO,
                    at: Point3::new(0.0, 0.0, 0.0),
                    edges: BTreeSet::from([e]),
                    round,
                    ask,
                    may: BTreeSet::from([top, wall]),
                    on: None,
                });
            }
        }
    }
    Ok(Some(rims))
}

/// The edges other than `rim`'s picks of the one loop of its plane face that holds them all; `None`
/// where no one loop does.
fn unpicked(
    body: &Brep,
    rim: &Rim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<EdgeId>>, PlanError> {
    let mut held = None;
    for l in body.face(rim.top).iter().flat_map(|f| f.loops()) {
        let (mut rest, mut found) = (BTreeSet::new(), BTreeSet::new());
        for u in l.uses() {
            pay(1, budget, stop)?;
            let e = u.record().edge;
            if rim.edges.contains(&e) {
                found.insert(e);
            } else {
                rest.insert(e);
            }
        }
        if found.is_empty() {
            continue;
        }
        if held.is_some() || found.len() != rim.edges.len() {
            return Ok(None);
        }
        held = Some(rest);
    }
    Ok(held)
}

/// Whether the loop of `rim`'s plane face that holds its picks is made of them and of edges to
/// rounds of the same ball, each noted in `rim.may` with the faces beside it; with it whether
/// there is such an edge. `None` where it is made of anything else.
fn left_of(
    body: &Brep,
    rim: &mut Rim,
    nets: &Nets,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    let Some(rest) = unpicked(body, rim, budget, stop)? else {
        return Ok(None);
    };
    // each round once, however many edges it has on the plane
    let mut rounds = BTreeSet::new();
    for &e in &rest {
        let mut faces = beside(body, e, budget, stop)?.into_iter();
        let Some(round) = faces.find(|f| *f != rim.top) else {
            return Ok(None);
        };
        if !rounds.insert(round) {
            continue;
        }
        match rounds_a_rim(body, round, &rim.ball, zone, budget, stop)? {
            Some(around) => rim.may.extend(around),
            None => return Ok(None),
        }
    }
    // where two arcs join, nothing ends but the ball's own seam or a rim that touches there
    let mut seen = BTreeSet::new();
    for &e in &rim.edges {
        for v in body.edge(e).iter().flat_map(|e| e.ends()) {
            pay(1, budget, stop)?;
            if !seen.insert(v) {
                continue;
            }
            let (mut met, mut ends, mut others) = (false, 0, 0);
            for x in body.vertex(v).iter().flat_map(|v| v.edges()) {
                pay(1, budget, stop)?;
                ends += 1;
                if rest.contains(&x.id()) {
                    met = true;
                    break;
                }
                if rim.edges.contains(&x.id()) {
                    continue;
                }
                let seam = beside(body, x.id(), budget, stop)?.into_iter().all(|f| {
                    matches!(surface(body, f), Some(Surface::Sphere(s)) if one(s, &rim.ball, zone))
                });
                others += usize::from(!seam);
            }
            if met || others == 0 {
                continue;
            }
            // the rim that touches here ends twice at the most, as one closed edge or as two arcs
            if others > 2 {
                return Ok(None);
            }
            // its reading of the same edges and their faces
            pay(3 * ends, budget, stop)?;
            let Some(two) = rims_touch(body, nets, v, zone) else {
                return Ok(None);
            };
            rim.may.extend(two);
        }
    }
    Ok(Some(!rest.is_empty()))
}

/// The circle `rim`'s ball and its plane have in common and how far a pick may be off it, where every
/// pick lies on it within `zone` all along; `None` where one does not, or where it is not sure.
fn on_circle(
    body: &Brep,
    rim: &Rim,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Common, f64)>, PlanError> {
    let Some(on) = Common::of(&rim.ball, rim.at, rim.out) else {
        return Ok(None);
    };
    let mut most = 0.0_f64;
    for &e in &rim.edges {
        pay(1, budget, stop)?;
        let Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let off = off_circle(c, &on);
        let near = off <= zone;
        if !near {
            return Ok(None);
        }
        most = most.max(off);
    }
    Ok(Some((on, most)))
}

/// The rims `asks` picks, where the rounds of other rims have run over at least one of them
/// (module docs); `None` anywhere else.
///
/// # Errors
///
/// A spent budget or a stop.
fn plan(
    body: &Brep,
    asks: &[BlendAsk],
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Rim>>, PlanError> {
    let zone = body.resolution().zone().mm();
    let Some(mut rims) = picks(body, asks, zone, budget, stop)? else {
        return Ok(None);
    };
    let nets = Nets::new(false);
    let mut any = false;
    for rim in &mut rims {
        match left_of(body, rim, &nets, zone, budget, stop)? {
            Some(met) => any |= met,
            None => return Ok(None),
        }
    }
    if !any {
        return Ok(None);
    }
    for rim in &mut rims {
        let Some((plane, out)) = outward(body, rim.top, acc, budget, stop)? else {
            return Ok(None);
        };
        (rim.out, rim.at) = (out, plane.frame().origin());
        rim.on = on_circle(body, rim, zone, budget, stop)?;
        if rim.on.is_none() {
            return Ok(None);
        }
        for &e in &rim.edges {
            if !convex(body, e, rim.round, budget, stop)? {
                return Ok(None);
            }
        }
    }
    Ok(Some(rims))
}

/// The ball cut by `rim`'s plane, its poles on the rim's axis, and the rim's edges on it. The plane
/// it is cut by is through a rounded foot, so the circle it was given is asked as well: where that and
/// the picks may be a zone apart, there is no round of them here ([`CreaseError::NoRound`]).
fn cap(
    rim: &Rim,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Vec<EdgeId>), InsertError> {
    let crease = |cause| InsertError::Crease { chain, cause };
    let centre = rim.ball.frame().origin();
    // the ball's own seam direction, or its pole where the rim's axis is along that
    let [x, z] = [rim.ball.frame().x(), rim.ball.frame().z()].map(Vec3::from);
    let along = [x, z]
        .map(|d| d - rim.out * d.dot(rim.out))
        .into_iter()
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .and_then(unit)
        .ok_or_else(|| crease(CreaseError::NoRound))?;
    let frame = Frame::new(centre, rim.out, along).ok_or_else(|| crease(CreaseError::NoRound))?;
    let ball = on_balance(
        budget,
        cx,
        |cx| sphere(&frame, rim.ball.radius(), cx),
        |_| 0,
    )?
    .map_err(|e| crease(CreaseError::Make(e)))?
    .body;
    let foot = centre + rim.out * (rim.at - centre).dot(rim.out);
    let big = 4.0 * rim.ball.radius().mm();
    // the half space notes its work in the scratch, the cut states its own in the report alone
    let (cut, _) = on_balance(
        budget,
        cx,
        |cx| {
            let before = cx.scratch.charged();
            let cut = half_of(&ball, foot, -rim.out, along, big, cx);
            (cut, cx.scratch.charged().saturating_sub(before))
        },
        |(cut, inside)| inside + cut.as_ref().map_or(0, |c| c.report.work),
    )?;
    let cut = cut.map_err(crease)?.body;
    let mut edges = Vec::new();
    for e in cut.edges() {
        spend(1, budget, cx)?;
        if e.fins()
            .any(|f| matches!(surface(&cut, f.face), Some(Surface::Plane(_))))
        {
            let off = match (e.shape(), &rim.on) {
                (
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    },
                    Some((on, picks)),
                ) => (Ivl::from(off_circle(c, on)) + Ivl::from(*picks)).hi,
                _ => f64::INFINITY,
            };
            let near = off <= cut.resolution().zone().mm();
            if !near {
                return Err(crease(CreaseError::NoRound));
            }
            edges.push(e.id());
        }
    }
    Ok((cut, edges))
}

/// Whether an error is no answer about the shape: a spent budget, a stop or a defect.
const fn ends(kind: ErrorKind) -> bool {
    matches!(
        kind,
        ErrorKind::Exhausted | ErrorKind::Cancelled | ErrorKind::Defect
    )
}

/// What `rim`'s round takes off the ball; `None` where it does not fit it.
///
/// # Errors
///
/// A spent budget, a stop, a defect, or an end whose place was not told.
fn region(
    rim: &Rim,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Region>, InsertError> {
    let made = cap(rim, chain, budget, cx).and_then(|(whole, edges)| {
        let on = &mut *budget;
        taken_off(&whole, edges, rim.round, chain, on, cx)
    });
    match made {
        Ok(r) => Ok(Some(r)),
        // (the cap's own edges mean nothing to the caller)
        Err(e) if e.is_final() || ends(e.kind()) => Err(match rim.edges.first() {
            Some(&edge) => e.end_on_part(edge),
            None => e,
        }),
        Err(_) => Ok(None),
    }
}

/// Whether `changes` changed a face of `body` outside `may`, or left a face of a region that is
/// not its round.
fn strayed(body: &Brep, may: &BTreeSet<FaceId>, changes: &Changes) -> bool {
    let faces = &changes.faces;
    faces
        .created
        .iter()
        .any(|(_, os)| os.as_slice().iter().all(|o| *o == Origin::Free))
        || (faces.replaced.iter().map(|(f, _)| *f))
            .chain(faces.removed.iter().copied())
            .any(|f| body.face(f).is_some() && !may.contains(&f))
}

/// How much `changes` tells of, paid for as it is counted: each record, each origin and piece it
/// names, and the `picks` that stand for each time the face `round` of a region is named.
fn history(
    changes: &Changes,
    (round, picks): (Option<FaceId>, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<usize, PlanError> {
    fn of<I>(
        k: &EntityChanges<I>,
        named: &impl Fn(&[Origin]) -> usize,
        pay: &mut impl FnMut(usize) -> Result<(), PlanError>,
    ) -> Result<(), PlanError> {
        for (_, os) in &k.created {
            pay(1 + os.as_slice().len())?;
            pay(named(os.as_slice()))?;
        }
        for m in &k.merged {
            pay(1 + m.absorbed.len() + m.taken.len())?;
            pay(named(&m.taken))?;
        }
        for x in &k.split {
            pay(1 + x.pieces.len())?;
        }
        pay(k.replaced.len() + k.coincident.len() + k.removed.len())
    }
    let round = round.map(|f| Origin::Operand(Operand::from_raw(1), Entity::Face(f)));
    let named = |os: &[Origin]| os.iter().filter(|o| Some(**o) == round).count() * picks;
    let mut size = 0_usize;
    let mut told = |n: usize| {
        size = size.saturating_add(n);
        pay(n, budget, stop)
    };
    of(&changes.faces, &named, &mut told)?;
    of(&changes.edges, &named, &mut told)?;
    of(&changes.vertices, &named, &mut told)?;
    Ok(size)
}

/// How many entities of each kind a list of origins names as those it is part of, and how many others.
#[derive(Debug, Clone, Copy, Default)]
struct Names {
    faces: usize,
    edges: usize,
    vertices: usize,
    others: usize,
}

impl Names {
    fn add(&mut self, o: Self) {
        self.faces = self.faces.saturating_add(o.faces);
        self.edges = self.edges.saturating_add(o.edges);
        self.vertices = self.vertices.saturating_add(o.vertices);
        self.others = self.others.saturating_add(o.others);
    }

    const fn all(self) -> usize {
        (self.faces.saturating_add(self.edges))
            .saturating_add(self.vertices)
            .saturating_add(self.others)
    }

    fn one(o: Origin) -> Self {
        let mut n = Self::default();
        match o.part_of() {
            Some(Entity::Face(_)) => n.faces = 1,
            Some(Entity::Edge(_)) => n.edges = 1,
            Some(Entity::Vertex(_)) => n.vertices = 1,
            _ => n.others = 1,
        }
        n
    }

    fn of<'a>(os: impl IntoIterator<Item = &'a Origin>) -> Self {
        let mut n = Self::default();
        for &o in os {
            n.add(Self::one(o));
        }
        n
    }

    /// How many are of the kind of `e`: those it may be a piece of.
    const fn like(self, e: Entity) -> usize {
        match e {
            Entity::Face(_) => self.faces,
            Entity::Edge(_) => self.edges,
            Entity::Vertex(_) => self.vertices,
            _ => 0,
        }
    }
}

/// What the entities an edit made or merged stand for in the terms before it.
struct Stood(BTreeMap<Entity, Names>);

impl Stood {
    fn of(c: &Changes) -> Self {
        fn kind<I: Tracked>(k: &EntityChanges<I>, to: &mut BTreeMap<Entity, Names>) {
            for m in &k.merged {
                let mut n = Names::one(m.survivor.origin());
                for a in &m.absorbed {
                    n.add(Names::one(a.origin()));
                }
                n.add(Names::of(&m.taken));
                to.insert(m.survivor.into(), n);
            }
            // an entity the edit made stands for its origins, whatever else tells of it
            for (id, os) in &k.created {
                to.insert((*id).into(), Names::of(os.as_slice()));
            }
        }
        let mut to = BTreeMap::new();
        kind(&c.faces, &mut to);
        kind(&c.edges, &mut to);
        kind(&c.vertices, &mut to);
        Self(to)
    }

    /// What the origin `o` of a later edit stands for.
    fn names(&self, o: Origin) -> Names {
        let own = |e: Entity| self.0.get(&e).copied();
        match o {
            Origin::Offset(e) => Names {
                others: own(e).map_or(1, Names::all),
                ..Names::default()
            },
            o => o.part_of().and_then(own).unwrap_or_else(|| Names::one(o)),
        }
    }
}

/// Pays for what each origin of `next` stands for in the terms before the edit `stood` tells of, where
/// that is more than itself: composing the two writes it out each time `next` names it.
fn expansion(
    stood: &Stood,
    next: &Changes,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PlanError> {
    fn named<I>(
        k: &EntityChanges<I>,
        stood: &Stood,
        pay: &mut impl FnMut(usize) -> Result<(), PlanError>,
    ) -> Result<(), PlanError> {
        let made = k.created.iter().flat_map(|(_, os)| os.as_slice());
        for &o in made.chain(k.merged.iter().flat_map(|m| &m.taken)) {
            let n = stood.names(o).all();
            if n > 1 {
                pay(n)?;
            }
        }
        Ok(())
    }
    let mut told = |n: usize| pay(n, budget, stop);
    named(&next.faces, stood, &mut told)?;
    named(&next.edges, stood, &mut told)?;
    named(&next.vertices, stood, &mut told)
}

/// Pays for the outlines that composing `before`, which `stood` tells of, with `next`, whose result is
/// `body`, reads to put the pieces of each split in order: that of every piece for each entity of its kind
/// it may be a piece of, and that of the entity itself where it is still there. An outline is each use of
/// a face, or each end and fin of an edge, and all that what bounds it there came from.
fn outlines(
    (before, stood): (&Changes, &Stood),
    next: &Changes,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PlanError> {
    /// What the pieces came from in the first terms, and every entity an origin names.
    #[derive(Default)]
    struct Pieces {
        made: BTreeMap<Entity, Names>,
        named: BTreeSet<Entity>,
    }
    impl Pieces {
        fn add(&mut self, id: Entity, from: Names, os: &[Origin]) {
            self.made.entry(id).or_default().add(from);
            self.named.extend(os.iter().filter_map(|o| o.part_of()));
        }

        fn first<I: Tracked>(&mut self, k: &EntityChanges<I>) {
            let made = k.created.iter().map(|(id, os)| (*id, os.as_slice()));
            for (id, os) in made.chain(k.merged.iter().map(|m| (m.survivor, m.taken.as_slice()))) {
                self.add(id.into(), Names::of(os), os);
            }
        }

        fn then<I: Tracked>(&mut self, k: &EntityChanges<I>, stood: &Stood) {
            let made = k.created.iter().map(|(id, os)| (*id, os.as_slice()));
            for (id, os) in made.chain(k.merged.iter().map(|m| (m.survivor, m.taken.as_slice()))) {
                let mut from = Names::default();
                for &o in os {
                    from.add(stood.names(o));
                }
                self.add(id.into(), from, os);
            }
            for m in &k.merged {
                for a in &m.absorbed {
                    let o = a.origin();
                    self.add(m.survivor.into(), stood.names(o), &[o]);
                }
            }
        }

        /// How much is copied for `e` where it bounds a piece.
        fn bounding(&self, e: Entity) -> usize {
            1 + self.made.get(&e).map_or(1, |n| n.all().max(1))
        }

        /// Pays for the outline of `e`, `times` over.
        fn outline(
            &self,
            body: &Brep,
            (e, times): (Entity, usize),
            pay: &mut impl FnMut(usize) -> Result<(), PlanError>,
        ) -> Result<(), PlanError> {
            let mut each = |by: Entity| pay(self.bounding(by).saturating_mul(times));
            match e {
                Entity::Face(f) => {
                    for u in body.face(f).iter().flat_map(|f| f.uses()) {
                        each(Entity::Edge(u.record().edge))?;
                    }
                }
                Entity::Edge(e) => {
                    if let Some(e) = body.edge(e) {
                        each(Entity::Vertex(e.start().id()))?;
                        each(Entity::Vertex(e.end().id()))?;
                        for fin in e.fins() {
                            each(Entity::Face(fin.face))?;
                        }
                    }
                }
                _ => pay(times)?,
            }
            Ok(())
        }
    }
    let mut pieces = Pieces::default();
    pieces.first(&before.faces);
    pieces.first(&before.edges);
    pieces.first(&before.vertices);
    pieces.then(&next.faces, stood);
    pieces.then(&next.edges, stood);
    pieces.then(&next.vertices, stood);
    let mut told = |n: usize| pay(n, budget, stop);
    for (&e, from) in &pieces.made {
        let times = from.like(e);
        if times > 0 {
            pieces.outline(body, (e, times), &mut told)?;
        }
    }
    for &e in &pieces.named {
        pieces.outline(body, (e, 1), &mut told)?;
    }
    Ok(())
}

/// Whether one of `asks` names no edge, each look paid for and noted in the scratch.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn names_none(asks: &[BlendAsk], cx: &mut Cx<'_>) -> Result<bool, InsertError> {
    let mut budget = cx.budget();
    for a in asks {
        spend(1, &mut budget, cx)?;
        if a.edges.is_empty() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`history`] past the plan, noted in the scratch.
fn told(
    changes: &Changes,
    round: (Option<FaceId>, usize),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<usize, InsertError> {
    noted(budget, cx, |budget, cx| {
        history(changes, round, budget, cx.stop)
    })
    .map_err(InsertError::Plan)
}

/// `asks` blended where they round rims of a ball that the rounds of other rims have run over
/// (module docs); `None`, nothing built, anywhere else and where a setback or a swept turn is
/// asked. All it does is charged to `budget`, which the report states, built or not, and noted in
/// the scratch.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
// perf: issue 2585: one round on a plain ball and three Booleans a rim, on picks that end on
// another rim's round only; elsewhere one look at the picks' surfaces and their loops. Where a
// region does not fit or would change another face, that work is spent and the caller's own route
// says why it refuses
pub(crate) fn first(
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
    let planned = noted(budget, cx, |budget, cx| {
        plan(body, asks, acc, budget, cx.stop)
    });
    let Some(rims) = planned.map_err(InsertError::Plan)? else {
        return Ok(None);
    };
    // the body so far with its changes from `body` and what the cuts said; none before the first
    // (and how much those changes tell of)
    let mut at: Option<(Brep, Changes, usize)> = None;
    let mut said = Report::empty(0);
    let mut may = BTreeSet::new();
    let mut blends = Vec::with_capacity(rims.len());
    for rim in &rims {
        may.extend(rim.may.iter().copied());
    }
    for (chain, rim) in rims.iter().enumerate() {
        let Some(region) = region(rim, chain, budget, cx)? else {
            return Ok(None);
        };
        let on = at.as_ref().map_or(body, |(at, ..)| at);
        let cut = on_balance(
            budget,
            cx,
            |cx| boolean(on, &region.body, BooleanOp::Subtract, cx),
            |cut| cut.as_ref().map_or(0, |cut| cut.report.work),
        )?;
        let cut = match cut {
            Ok(cut) => cut,
            Err(e) if ends(BooleanError::kind(&e)) => {
                return Err(InsertError::Crease {
                    chain,
                    cause: CreaseError::Boolean(e),
                });
            }
            Err(_) => return Ok(None),
        };
        #[cfg(test)]
        tests::cut_made(cx.stop);
        // all that the passes below walk is paid for before the first of them
        let step = told(
            &cut.changes,
            (Some(region.round), rim.edges.len()),
            budget,
            cx,
        )?;
        // each note is looked up in what the cut changed
        let notes = said.warnings.len() + said.raised.len();
        spend(notes.saturating_mul(1 + step), budget, cx)?;
        spend(
            cut.report.warnings.len() + cut.report.raised.len(),
            budget,
            cx,
        )?;
        let before = at.as_ref().map_or(0, |(.., size)| *size);
        spend(before.saturating_add(step), budget, cx)?;
        let mapped = operand_origins(cut.changes, |e| match e {
            Entity::Face(f) if f == region.round => {
                rim.edges.iter().map(|e| Origin::Edge(*e)).collect()
            }
            _ => vec![Origin::Free],
        });
        // what the cuts before said, on what this one made of it
        said = retold(said, on, &mapped, &cut.body);
        said.extend(cut.report.kind());
        let changes = match at.take() {
            None => mapped,
            Some((_, before, _)) => {
                noted(budget, cx, |budget, cx| {
                    let stood = Stood::of(&before);
                    expansion(&stood, &mapped, budget, cx.stop)?;
                    outlines((&before, &stood), &mapped, &cut.body, budget, cx.stop)
                })
                .map_err(InsertError::Plan)?;
                before.then(mapped, &cut.body, |o| o)
            }
        };
        let size = told(&changes, (None, 0), budget, cx)?;
        if strayed(body, &may, &changes) {
            return Ok(None);
        }
        at = Some((cut.body, changes, size));
        blends.push(region.blend);
    }
    let Some((at, changes, _)) = at else {
        return Ok(None);
    };
    // the faces made of each pick, and the box of each such face, read once
    let mut of: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut boxes: BTreeMap<FaceId, Extent3d> = BTreeMap::new();
    for (f, os) in &changes.faces.created {
        spend(1 + os.as_slice().len(), budget, cx)?;
        let mut picked = false;
        for o in os.as_slice() {
            if let Origin::Edge(e) = o {
                of.entry(*e).or_default().push(*f);
                picked = true;
            }
        }
        // the box is grown by what is on record along the face's edges
        if picked && let Some(face) = at.face(*f) {
            for _ in face.uses() {
                spend(1, budget, cx)?;
            }
            boxes.extend(face.bounding_box().map(|b| (*f, b)));
        }
    }
    let zone = body.resolution().zone().mm();
    let mut made = Vec::new();
    for (chain, (rim, blend)) in rims.iter().zip(&blends).enumerate() {
        for &edge in &rim.edges {
            let mut any = false;
            spend(1, budget, cx)?;
            let along = body.edge(edge).and_then(scx_brep::Edge::bounding_box);
            for &face in of.get(&edge).into_iter().flatten() {
                spend(1, budget, cx)?;
                if let (Some(e), Some(f)) = (&along, boxes.get(&face))
                    && boxes_run_beside(e, f, zone)
                {
                    any = true;
                    made.push(MadeFace {
                        wedge: None,
                        face,
                        edge,
                        chain,
                        ask: rim.ask,
                        blend: blend.clone(),
                    });
                }
            }
            // a pick that leaves no face of its own is not this case
            if !any {
                return Ok(None);
            }
        }
    }
    noted(budget, cx, |budget, cx| {
        crate::room::room(&at, &made, &[], budget, cx)
    })?;
    // the last body's own records say what is sampled on it; a raise is told once, on that body
    for _ in at.faces() {
        spend(1, budget, cx)?;
    }
    for _ in at.edges() {
        spend(1, budget, cx)?;
    }
    for _ in at.vertices() {
        spend(1, budget, cx)?;
    }
    spend(said.warnings.len() + said.raised.len(), budget, cx)?;
    said.work = 0;
    let said = retold(said, &at, &Changes::default(), &at);
    let report = reported(&at, budget.used()).then(said);
    Ok(Some(Blended::new(
        Done::new(at, changes, report),
        made,
        Vec::new(),
    )))
}

/// [`pay`] past the plan, noted in the scratch.
fn spend(n: usize, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    noted(budget, cx, |budget, cx| pay(n, budget, cx.stop)).map_err(InsertError::Plan)
}

#[cfg(test)]
mod tests;
