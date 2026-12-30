// Written for solidcorex. Apache-2.0.

//! Row `PF6404`: rounds and chamfers of a ball's rim circles that use up the straight edge
//! between them, or that touch with no edge there at all.
//!
//! A cube cut by a ball a little larger than its edges' distance (radius 14.2 on a cube of
//! half side 10) keeps a short straight piece of each cube edge between two corners of the
//! ball. The two arcs of one face's circle on either side of that piece are picked, the piece
//! itself is not. At a small size each corner's rounds end on the piece; once the circle's
//! rail on the face no longer reaches the piece's line the piece lies wholly in what the round
//! takes off, no end is left to cut the round at, and the round of the one arc runs on along
//! the circle into the next.
//!
//! **What is built.** The body less each circle's region, every circle rounded alone, all
//! taken away together (the law of the crease trim's joint request, ruling `PF2689`): two
//! rounds that meet where the edge was meet in a sharp crease, as the edge was sharp and was
//! not picked. The region is the crease trim's own ([`turned_region`]: the section between the
//! edge and its rails, turned about the circle's axis), one for each run of picked arcs. It
//! is not the pin's: its blend refuses each of these (`ContinuesInto`); its crease trim's
//! mechanism is.
//!
//! **The touch.** A ball of radius `10 sqrt 2` on that cube leaves of each cube edge its middle
//! point: the circles of two faces touch there, four arcs meet at the vertex and no edge was
//! left to pick. The rounds run into each other from the first, and meet in the same sharp
//! crease (Brett's decision D97: continuous from the smaller sizes). The pin rolls the ball on
//! from the one plane to the other there, as if the edge had been picked.
//!
//! **When.** Decided up front ([`reach`]) from each circle's own reach: the rail's radius on
//! the plane against the distance from the axis to each wall the circle is cut by, exactly on
//! the ball, the planes and the asked size. An edge of which no more than one zone would be
//! left counts as used up; a case the surfaces do not decide is refused by name
//! ([`RollWhy::ReachUndecided`]). Each circle is asked apart, so an off-centre ball needs no case of
//! its own: one circle may pass an edge that the other, cut by the first one's face, still
//! reaches. No Boolean's failure chooses or changes the route, and no plan without a used-up
//! unpicked edge comes here.
//!
//! **Why the turn takes nothing it should not.** In the angles between two arcs the plane
//! face ends at the wall, at distance `d` from the axis. The whole section lies at the rail's
//! radius `m` or farther from the axis. Where `m > d`, what the turn meets there of the part
//! is the round run on past the arc's end up to the wall, which is where the round ends, and
//! at the wall's own direction it meets nothing: a run that stops at an arc not picked stops
//! there, in the air. Where `m <= d` it takes the edge. Any other face changed is refused by
//! [`stray_ok`].
//!
//! **No pick is lost in silence.** Two circles' rounds can take the whole of a third's between
//! them. The body is then the same law's, the third round adding nothing, and its arc is named
//! in a warning ([`NotHonoured::TakenByRound`](scx_brep::op::NotHonoured::TakenByRound), as
//! for any picked edge another round takes away): each arc is looked for on the faces of the
//! result ([`arcs_beside`]).
//!
//! **Not taken here** (the plan goes on as before): a chain that is not one arc between a
//! plane square to the arc's axis and a ball, a law or a size that differs round one circle,
//! an edge between two arcs that is not one straight convex edge to a wall square to the
//! plane, and a ball whose centre is past the wall. NURBS arcs are not read as circles.
//!
//! **Nets** (rows `PF6508`, `PF6451`). A ball or a plane written as a rational net is read as the
//! one it is proved to be ([`Nets`]), for these decisions and the sections, where the operation
//! promotes geometry (row `PF6194`). Where it does not, a net is neither, and the plan goes on.
//!
//! **Below the touch** (row `PF7129`) the ball's circles stand apart, each whole, and past some
//! size the rounds of two of them run into each other over the ball between ([`crossing`]). Nothing else
//! differs: every circle's region is taken away together, and two rounds meet in the same sharp
//! line. Each may there reach over the other's edge onto its plane, which it may then change.

use crate::Chamfer;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::round_up;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_surface::{Plane, Sphere, Torus};

use super::{
    BTreeMap, BTreeSet, Bend, BlendAsk, Brep, Budget, CreaseError, Creased, Curve, Cx, EdgeId,
    EdgeShape, ErrorKind, FaceId, Flats, InsertError, Ivl, Length, Nets, Overflow, Plan, PlanError,
    Point3, Ready, RollWhy, Round, Section, Sense, Size, Surface, Turned, Vec3, VertexId, Wall,
    fmath, own_seam, read, section, take, tools_of, turned_region, unit,
};

/// What lies between two arcs of a circle on its plane face.
#[derive(Clone, Copy)]
enum Gap {
    /// Nothing: the two arcs join at a vertex.
    Split,
    /// A vertex where the circle touches a circle of the same ball on another plane face, the
    /// part convex there: a straight edge with no length left ([`touch`]).
    Touch { vertex: VertexId, face: FaceId },
    /// A straight convex edge to a wall square to the plane.
    Wall {
        edge: EdgeId,
        face: FaceId,
        /// The unit direction from the axis square to the wall, out of the part.
        out: Vec3,
        /// The distance from the axis to the wall along `out`.
        far: f64,
    },
}

/// An arc of a circle on its plane face, and the pick that rounds it.
#[derive(Clone, Copy)]
struct Arc1 {
    edge: EdgeId,
    /// The loop runs with the edge.
    with: bool,
    ball: FaceId,
    picked: Option<(usize, usize)>,
}

/// A circle of the part: its arcs in the plane face's loop order, `gaps[i]` between arc `i` and
/// the next.
struct Circle1 {
    plane: FaceId,
    arcs: Vec<Arc1>,
    gaps: Vec<Gap>,
    /// The section at one picked arc's start (every picked arc of the circle has the same).
    round: Round,
    /// Which arc `round` was read at.
    read_at: usize,
    rail: Rail1,
}

/// Where a circle's round meets its plane and its ball.
#[derive(Debug, Clone, Copy)]
struct Rail1 {
    /// The rail's radius on the plane.
    radius: f64,
    /// The unit direction of the axis out of the part, at the plane.
    up: Vec3,
    /// How far below the plane the round's foot on the ball is.
    depth: f64,
    /// The radius about the axis of the round's foot on the ball.
    foot: f64,
}

/// A run of picked arcs of one circle: the round, its regions' turn, and what it may change.
struct RunOf {
    round: Round,
    walls: Vec<FaceId>,
}

/// The circles of a plan whose rounds meet ([`meeting`]).
struct Rings {
    circles: Vec<Circle1>,
    /// Every meeting, with why it is refused where it is.
    met: Vec<(Overflow, Option<RollWhy>)>,
    /// The plane faces each circle's round may reach over the ball, by the circle's place.
    reached: Vec<Vec<FaceId>>,
}

/// Whether [`rings`] answers for `plan`: its circles' rounds meet, so the picks are one blend
/// whichever asks they come from, and none goes before another.
pub(crate) fn rings_meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    Ok(meeting(body, plan, asks, budget, cx)?.is_some())
}

/// The circles of `plan` where a round uses up a straight edge between two arcs, or two circles
/// touch or their rounds cross; `None` where none does or the plan is not of the class.
fn meeting(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Rings>, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let tol = cx.doc.resolution().approx().mm();
    // perf: one section read a circle, on every plan of two or more ball rims, before the
    // corners read their own; not measured
    let mut nets = Nets::new(cx.promotes());
    let Some(circles) = circles(body, plan, asks, &mut nets, budget, cx)? else {
        return Ok(None);
    };
    let mut met: Vec<(Overflow, Option<RollWhy>)> = Vec::new();
    for c in &circles {
        for (i, gap) in c.gaps.iter().enumerate() {
            let (Some(a), Some(b)) = (c.arcs.get(i), c.arcs.get((i + 1) % c.arcs.len())) else {
                continue;
            };
            let Some((chain, _)) = a.picked.or(b.picked) else {
                continue;
            };
            let edge = match *gap {
                Gap::Split => continue,
                // the arcs either side of a touch are picked alike ([`circle`])
                Gap::Touch { vertex, .. } => {
                    met.push((Overflow::Touches { chain, vertex }, None));
                    continue;
                }
                Gap::Wall { edge, .. } => edge,
            };
            // the round runs on into the next arc, which is not asked: refused there, never
            // rounded unasked nor stopped at a place of our own
            let beside = [a, b].into_iter().find(|x| x.picked.is_none());
            let why = match reach(body, asks, &nets, c, gap, [a, b], zone, tol) {
                Reach::Leaves => continue,
                Reach::Undecided => Some(RollWhy::ReachUndecided { edge }),
                Reach::UsesUp => beside.map(|x| RollWhy::RunsInto { edge: x.edge }),
            };
            met.push((Overflow::UsesUp { chain, edge }, why));
        }
    }
    // the plane faces each circle's round may reach over the ball, by the circle's place
    let mut reached: Vec<Vec<FaceId>> = vec![Vec::new(); circles.len()];
    for (i, a) in circles.iter().enumerate() {
        for (j, b) in circles.iter().enumerate().skip(i + 1) {
            budget.charge(1)?;
            let Some((overflow, why)) = crossing(body, &nets, a, b, cx.doc.resolution()) else {
                continue;
            };
            met.push((overflow, why));
            for (k, face) in [(i, b.plane), (j, a.plane)] {
                if let Some(r) = reached.get_mut(k) {
                    r.push(face);
                }
            }
        }
    }
    if met.is_empty() {
        return Ok(None);
    }
    // and those beside it that no pick rounds
    let picked: BTreeSet<FaceId> = circles.iter().map(|c| c.plane).collect();
    for (c, r) in circles.iter().zip(&mut reached) {
        r.extend(run_over(body, &nets, c, &picked, zone, budget)?);
    }
    for c in &circles {
        if !alike(body, asks, &nets, c, budget, cx)? {
            return Ok(None);
        }
    }
    Ok(Some(Rings {
        circles,
        met,
        reached,
    }))
}

/// The body less the region of every picked circle, where a picked circle's round uses up an
/// unpicked straight edge between two of its arcs, or two circles touch or their rounds cross
/// over the ball between them (module docs); `None`
/// where neither is so or the plan is not of this class.
///
/// # Errors
///
/// [`InsertError::Unrolled`] with [`RollWhy::RunsInto`] where the round would run on into an
/// arc that is not picked, and the crease trim's own refusals ([`take`]);
/// [`InsertError::Crease`] where a region or a Boolean does not finish.
pub(crate) fn rings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(Rings {
        circles,
        met,
        reached,
    }) = meeting(body, plan, asks, budget, cx)?
    else {
        return Ok(None);
    };
    let mut first = None;
    for (overflow, why) in met {
        if let Some(why) = why {
            return Err(InsertError::Unrolled {
                overflow: Box::new(overflow),
                why,
            });
        }
        first = first.or(Some(overflow));
    }
    let Some(overflow) = first else {
        return Ok(None);
    };
    let mut runs = Vec::new();
    for (c, over) in circles.into_iter().zip(reached) {
        budget.charge(1)?;
        let Some(of) = runs_of(c) else {
            return Ok(None);
        };
        runs.extend(of.into_iter().map(|mut run| {
            run.walls.extend(&over);
            run
        }));
    }
    let mut rounds = Vec::with_capacity(runs.len());
    let mut regions = Vec::with_capacity(runs.len());
    for run in runs {
        let mut r = run.round;
        r.across = run.walls;
        let Some(t) = r.turned else {
            return Ok(None);
        };
        // a ball wider than its centre's circle: decided here, its region has no torus face
        if let Some((c, radius)) = r.circle {
            let w = r.start + c - t.centre;
            if (w - t.axis * w.dot(t.axis)).length() < radius {
                return Err(InsertError::Unrolled {
                    overflow: Box::new(overflow),
                    why: RollWhy::PastAxis { edge: r.edge },
                });
            }
        }
        match turned_region(&r, &t, &[None, None], &[], None, budget, cx) {
            Ok(Ok(w)) => regions.push(w),
            Ok(Err(why)) => {
                return Err(InsertError::Unrolled {
                    overflow: Box::new(overflow),
                    why,
                });
            }
            Err(cause) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause,
                });
            }
        }
        rounds.push(r);
    }
    let tools = tools_of(&rounds, (regions, Vec::new()), Vec::new(), tol, budget, cx)?;
    let ready = Ready {
        overflow,
        rounds,
        tools,
        cuts_of: Vec::new(),
        cliffs_of: Vec::new(),
        besides_of: Vec::new(),
        touches_of: Vec::new(),
        net_ends: Vec::new(),
        ledges_of: Vec::new(),
        flats: Flats::default(),
        tol,
        fill: false,
        walls_of: Vec::new(),
        tips: Vec::new(),
        pairs: BTreeMap::new(),
    };
    // where circles touch, the Boolean's refusal is named for the touch: the body is the rounds
    // cut where they meet, and it is their crossing there that is not made (row PF6453: small
    // rounds, whose tubes run almost side by side). A defect stays one
    let touched = match overflow {
        Overflow::Touches { vertex, .. } => Some(vertex),
        _ => None,
    };
    let made = take(body, plan, asks, ready, budget, cx).map_err(|e| match (&e, touched) {
        (
            InsertError::Crease {
                cause: CreaseError::Boolean(b),
                ..
            },
            Some(vertex),
        ) if b.kind() == ErrorKind::Unsupported => InsertError::Unrolled {
            overflow: Box::new(overflow),
            why: RollWhy::TouchUncut { vertex },
        },
        _ => e,
    })?;
    own_seam::at_corners(made, budget, cx).map(Some)
}

/// What a circle's round leaves of the straight edge between two of its arcs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// More of the edge than the part resolves: the round ends on it.
    Leaves,
    /// Nothing, or a piece no longer than the zone: one zone counts as used up, the edge there
    /// being no longer than the part resolves.
    UsesUp,
    /// The surfaces and the size do not decide it.
    Undecided,
}

/// Where the rail on the plane lies, from the asked size.
#[derive(Clone, Copy)]
enum Foot1 {
    /// The foot of the point `off_plane` off the plane and `off_ball` inside the ball (a
    /// rolling ball's centre, or a chamfer given by offsets).
    Offsets { off_plane: f64, off_ball: f64 },
    /// `back` from the circle, along the plane (a chamfer's distance).
    Back(f64),
    /// The section's own, within the tolerance it is read to (a chord's width, an angle from
    /// the ball).
    Read,
}

impl Foot1 {
    fn of(size: &Size, plane: FaceId) -> Self {
        match *size {
            Size::Radius(r) => Self::Offsets {
                off_plane: r.mm(),
                off_ball: r.mm(),
            },
            Size::Chamfer(Chamfer::Equal(s)) => Self::Back(s.mm()),
            Size::Chamfer(Chamfer::Distances {
                first,
                second,
                along,
            }) => Self::Back(if along == plane { first } else { second }.mm()),
            Size::Chamfer(Chamfer::Offsets {
                first,
                second,
                along,
            }) => {
                let (p, b) = if along == plane {
                    (first, second)
                } else {
                    (second, first)
                };
                Self::Offsets {
                    off_plane: p.mm(),
                    off_ball: b.mm(),
                }
            }
            Size::Chamfer(Chamfer::DistanceAngle {
                distance, along, ..
            }) if along == plane => Self::Back(distance.mm()),
            Size::Chamfer(_) | Size::ChordWidth(_) | Size::Touches(_) | Size::Law(_) => Self::Read,
        }
    }
}

/// What the rounds of the picked arcs either side of `gap` leave of its edge. The arcs lie on
/// one ball within the tolerance, not to the bit, and may be asked apart: each is judged on its
/// own ball and size, and where they differ the gap is undecided.
#[allow(clippy::too_many_arguments)]
fn reach(
    body: &Brep,
    asks: &[BlendAsk],
    nets: &Nets,
    c: &Circle1,
    gap: &Gap,
    arcs: [&Arc1; 2],
    zone: f64,
    tol: f64,
) -> Reach {
    let Gap::Wall { face, .. } = *gap else {
        return Reach::Leaves;
    };
    let mut found = None;
    for a in arcs {
        let Some((_, ask)) = a.picked else {
            continue;
        };
        let on = |f: FaceId| nets.surface(body, f);
        // a net is within `tol` of what it is read as: the rail's own reading decides, the
        // wall's error with it
        let read = [c.plane, a.ball, face]
            .iter()
            .any(|f| nets.of(*f).is_some());
        let one = match (asks.get(ask), on(c.plane), on(a.ball), on(face)) {
            (
                Some(x),
                Some(Surface::Plane(p)),
                Some(Surface::Sphere(b)),
                Some(Surface::Plane(w)),
            ) => {
                let (foot, off) = if read {
                    (Foot1::Read, tol)
                } else {
                    (Foot1::of(&x.size, c.plane), 0.0)
                };
                judged(foot, c.rail, (p, b, w), off, zone, tol)
            }
            _ => Reach::Undecided,
        };
        found = match found {
            None => Some(one),
            Some(x) if x == one => found,
            Some(_) => Some(Reach::Undecided),
        };
    }
    found.unwrap_or(Reach::Leaves)
}

/// [`reach`] for one arc of the rim of plane `p` on ball `b`, against wall `w`.
///
/// The edge left is a chord of the rail's circle, `2 sqrt(m^2 - d^2)` long for the rail's
/// radius `m` and the wall's distance `d` from the axis, so it is at most the zone where
/// `m^2 - d^2 - zone^2 / 4 <= 0`. With the ball's radius `R`, its centre `H` below the plane
/// and `D` from the wall, `m^2` is `(R - b)^2 - (H - a)^2` at offsets `a` and `b`, and `m` is
/// `sqrt(R^2 - H^2) - a` at `a` back along the plane, where one square removes the root. Both
/// are signs of polynomials in the surfaces' own numbers, taken exactly: `m` and `d`
/// themselves, rounded, cannot tell a chord of 13 zones from a touch at a half side of 10 m.
///
/// The planes' normals are units to rounding and the wall is square to the plane to 1e-9
/// ([`wall`]). What that leaves open, the wall's lean over the heights the round reaches
/// included, is an error of `H` and `D` bounded here; it is nothing where the normals are
/// exact, and a sign it can change is undecided. `off` is how far the wall may be from `w` (a net
/// read as its plane, [`Nets`]).
fn judged(
    foot: Foot1,
    rail: Rail1,
    (p, b, w): (&Plane, &Sphere, &Plane),
    off: f64,
    zone: f64,
    tol: f64,
) -> Reach {
    let of = Expansion::of;
    let dot = |a: Vec3, b: Vec3| {
        of(a.x)
            .mul(&of(b.x))
            .add(&of(a.y).mul(&of(b.y)))
            .add(&of(a.z).mul(&of(b.z)))
    };
    let magnitude = |x: Expansion| if x.sign() < 0 { x.neg() } else { x };
    let twice = |x: &Expansion| x.add(x);
    let square = |x: &Expansion| x.mul(x);
    let centre = b.frame().origin();
    // the signed distance of a plane from the ball's centre along its normal, and how far that
    // normal is from a unit
    let from = |n: Vec3, q: Point3| {
        of(n.x)
            .mul(&Expansion::difference(q.x, centre.x))
            .add(&of(n.y).mul(&Expansion::difference(q.y, centre.y)))
            .add(&of(n.z).mul(&Expansion::difference(q.z, centre.z)))
    };
    let unit_off = |n: Vec3| magnitude(dot(n, n).sub(&of(1.0)));
    let (z, n): (Vec3, Vec3) = (p.frame().z().into(), w.frame().z().into());
    let up = z.dot(rail.up) > 0.0;
    let h = from(z, p.frame().origin());
    let h = if up { h } else { h.neg() };
    let d = magnitude(from(n, w.frame().origin()));
    let lean = magnitude(dot(n, z));
    // twice the first-order errors, for the terms of second order in numbers under 1e-9
    let dh = twice(&magnitude(h.clone()).mul(&unit_off(z)));
    let heights = magnitude(h.clone()).add(&of(rail.depth));
    let dd = twice(
        &d.mul(&unit_off(n).add(&square(&lean)))
            .add(&lean.mul(&heights)),
    )
    .add(&of(off));
    let within =
        |x: &Expansion, dx: &Expansion| twice(&magnitude(x.clone())).mul(dx).add(&square(dx));
    let r = of(b.radius().mm());
    let most = square(&d).add(&square(&of(zone)).mul(&of(0.25)));
    let most_off = within(&d, &dd);
    let rail2 = square(&r).sub(&square(&h));
    // the closed form stands for the section's own foot, which is read to `tol`
    let agrees = |m: f64| (m - rail.radius).abs() <= tol;
    let root = |x: &Expansion| x.enclosure().mid().max(0.0).sqrt();
    let signs = |low: Expansion, high: Expansion| {
        if high.sign() <= 0 {
            Reach::UsesUp
        } else if low.sign() > 0 {
            Reach::Leaves
        } else {
            Reach::Undecided
        }
    };
    let read = || {
        let (m, dm) = (of(rail.radius), of(tol));
        let (over, off) = (square(&m).sub(&most), within(&m, &dm).add(&most_off));
        signs(over.sub(&off), over.add(&off))
    };
    match foot {
        Foot1::Offsets {
            off_plane,
            off_ball,
        } => {
            let up = h.sub(&of(off_plane));
            let m2 = square(&r.sub(&of(off_ball))).sub(&square(&up));
            if !agrees(root(&m2)) {
                return read();
            }
            let (over, off) = (m2.sub(&most), within(&up, &dh).add(&most_off));
            signs(over.sub(&off), over.add(&off))
        }
        Foot1::Back(back) => {
            if !agrees(root(&rail2) - back) {
                return read();
            }
            // sqrt(rail2) <= back + sqrt(most), squared twice
            let back = of(back);
            let k = rail2.sub(&square(&back)).sub(&most);
            let k_off = within(&h, &dh).add(&most_off);
            let four = square(&twice(&back));
            let (q, q_off) = (four.mul(&most), four.mul(&most_off));
            let sign = |k: Expansion, q: Expansion| {
                if k.sign() <= 0 { k } else { square(&k).sub(&q) }
            };
            signs(
                sign(k.sub(&k_off), q.add(&q_off)),
                sign(k.add(&k_off), q.sub(&q_off)),
            )
        }
        Foot1::Read => read(),
    }
}

/// The circles of `plan`'s picks (module docs), by their plane face's id; `None` where a pick
/// is not of the class.
fn circles(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    nets: &mut Nets,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Circle1>>, InsertError> {
    let mut picks: BTreeMap<EdgeId, (usize, usize)> = BTreeMap::new();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let constant = asks.get(planned.ask()).is_some_and(|a| {
            !matches!(a.size, Size::Law(_)) && matches!(a.section, Section::Circle | Section::Chord)
        });
        // a chain with no trace is one whose foot is off its face, over a neighbour's flat: the
        // sections here are read from the surfaces and the size, not from the trace
        if planned.bend() != Bend::Convex || !constant {
            return Ok(None);
        }
        for l in planned.chain().links() {
            let Some(edge) = l.pieces().single() else {
                return Ok(None);
            };
            if !body.edge(edge).is_some_and(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
            }) {
                return Ok(None);
            }
            picks.insert(edge, (chain, planned.ask()));
        }
    }
    // read from the faces alone, before any section: every other plan leaves here at no cost.
    // One circle alone, whole, has no edge beside it to use up and no other to cross
    let rim = |e: EdgeId| {
        body.edge(e).is_some_and(|e| {
            let on = |sphere: bool| {
                e.fins()
                    .any(|f| match body.face(f.face).map(scx_brep::Face::surface) {
                        Some(Surface::Sphere(_)) => sphere,
                        Some(Surface::Plane(_)) => !sphere,
                        // which of the two a net is, is asked below
                        Some(Surface::Nurbs(_)) => nets.promotes(),
                        _ => false,
                    })
            };
            on(true) && on(false)
        })
    };
    // one closed edge alone may still be touched by another rim, which ends at its vertex, and
    // one arc be all of its circle but for a gap
    let alone = |e: EdgeId| {
        body.edge(e)
            .is_none_or(|e| e.start().edges().nth(1).is_none())
    };
    if !picks.keys().all(|e| rim(*e)) || (picks.len() < 2 && picks.keys().all(|e| alone(*e))) {
        return Ok(None);
    }
    // the nets beside the picks, the walls round their planes and the flats round their balls
    let tol = cx.doc.resolution().approx().mm();
    nets.read_beside(body, picks.keys().copied(), tol, budget, cx.stop)?;
    let round: BTreeSet<EdgeId> = picks
        .keys()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter_map(|f| body.face(f))
        .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>())
        .collect();
    nets.read_beside(body, round, tol, budget, cx.stop)?;
    let mut out: Vec<Circle1> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let edges: Vec<EdgeId> = picks.keys().copied().collect();
    for e in edges {
        if seen.contains(&e) {
            continue;
        }
        budget.charge(1)?;
        let Some(c) = circle(body, asks, nets, &picks, e, budget, cx)? else {
            return Ok(None);
        };
        seen.extend(c.arcs.iter().map(|a| a.edge));
        out.push(c);
    }
    out.sort_by_key(|c| c.plane);
    Ok(Some(out))
}

/// The circle picked edge `e` is an arc of, read from its plane face's loop.
fn circle(
    body: &Brep,
    asks: &[BlendAsk],
    nets: &Nets,
    picks: &BTreeMap<EdgeId, (usize, usize)>,
    e: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Circle1>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(&(chain, ask_at)) = picks.get(&e) else {
        return Ok(None);
    };
    let Some(ask) = asks.get(ask_at) else {
        return Ok(None);
    };
    let mut flats = Flats::default();
    let Ok(round) = section(
        body, chain, ask_at, ask, e, false, nets, &mut flats, budget, cx,
    )?
    else {
        return Ok(None);
    };
    let Some(t) = round.turned else {
        return Ok(None);
    };
    let is = |f: FaceId, plane: bool| match nets.surface(body, f) {
        Some(Surface::Plane(_)) => plane,
        Some(Surface::Sphere(_)) => !plane,
        _ => false,
    };
    let Some(k) = (0..2).find(|&k| {
        round.faces.get(k).is_some_and(|f| is(*f, true))
            && round.faces.get(1 - k).is_some_and(|f| is(*f, false))
    }) else {
        return Ok(None);
    };
    let of = |v: &[Vec3; 2], i: usize| v.get(i).copied();
    let (Some(&plane), Some(&ball), Some(on_plane), Some(on_ball)) = (
        round.faces.get(k),
        round.faces.get(1 - k),
        of(&round.feet, k),
        of(&round.feet, 1 - k),
    ) else {
        return Ok(None);
    };
    let Some(x0) = unit(round.start - t.centre) else {
        return Ok(None);
    };
    let rail = t.radius + on_plane.dot(x0);
    // into the part, along the axis: the side the ball's foot is on
    let down = on_ball.dot(t.axis);
    let Some(uses) = body.face(plane).and_then(|f| {
        f.loops()
            .find(|l| l.uses().any(|u| u.record().edge == e))
            .map(|l| {
                l.uses()
                    .map(|u| (u.record().edge, u.sense() == Sense::Forward))
                    .collect::<Vec<_>>()
            })
    }) else {
        return Ok(None);
    };
    // whether an edge is an arc of this circle, against the same ball
    let on = |x: EdgeId| -> Option<FaceId> {
        let edge = body.edge(x)?;
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let z: Vec3 = c.frame().z().into();
        let same = (c.frame().origin() - t.centre).length() <= tol
            && (c.radius().mm() - t.radius).abs() <= tol
            && z.cross(t.axis).length() <= 1e-9;
        let across = edge.fins().map(|f| f.face).find(|f| *f != plane)?;
        (same && one_ball(body, nets, ball, across, tol)).then_some(across)
    };
    // start at the arc read, so no gap runs over the list's end but the last
    let Some(at) = uses.iter().position(|(x, _)| *x == e) else {
        return Ok(None);
    };
    let mut arcs: Vec<Arc1> = Vec::new();
    let mut gaps: Vec<Gap> = Vec::new();
    // the gap standing open since the last arc
    let mut open: Option<Gap> = None;
    for &(x, with) in uses.iter().cycle().skip(at).take(uses.len()) {
        budget.charge(1)?;
        if let Some(face) = on(x) {
            if let Some(last) = arcs.last() {
                gaps.push(match open.take() {
                    Some(g) => g,
                    None => touch(body, nets, plane, last, tol),
                });
            }
            arcs.push(Arc1 {
                edge: x,
                with,
                ball: face,
                picked: picks.get(&x).copied(),
            });
            continue;
        }
        let gap = wall(body, nets, plane, x, (&t, down), tol, budget, cx)?;
        let (Some(gap), None) = (gap, open) else {
            return Ok(None);
        };
        open = Some(gap);
    }
    // a whole circle is one arc, and no gap but where another touches it at its one vertex
    if t.whole {
        let met = arcs.last().map(|last| touch(body, nets, plane, last, tol));
        gaps.extend(met.filter(|g| matches!(g, Gap::Touch { .. })));
    } else {
        gaps.push(match (open.take(), arcs.last()) {
            (Some(g), _) => g,
            (None, Some(last)) => touch(body, nets, plane, last, tol),
            (None, None) => Gap::Split,
        });
    }
    // the part lies on the axis's side of every wall there; one size round the circle, and no
    // arc picked up to a vertex where the next, joined to it, is not
    let near = arcs.iter().all(|a| {
        let Some((x, y)) = body
            .edge(a.edge)
            .map(|x| (x.start().point(), x.end().point()))
        else {
            return false;
        };
        gaps.iter().all(|g| match *g {
            Gap::Split | Gap::Touch { .. } => true,
            Gap::Wall { out, far, .. } => {
                [x, y].iter().all(|p| (*p - t.centre).dot(out) <= far + tol)
            }
        })
    });
    let joined = gaps.iter().enumerate().all(|(i, g)| {
        matches!(g, Gap::Wall { .. })
            || arcs.get(i).map(|a| a.picked.is_some())
                == arcs.get((i + 1) % arcs.len()).map(|a| a.picked.is_some())
    });
    if !(near && joined) {
        return Ok(None);
    }
    Ok(Some(Circle1 {
        plane,
        arcs,
        gaps,
        round,
        read_at: 0,
        rail: Rail1 {
            radius: rail,
            up: if down < 0.0 { t.axis } else { -t.axis },
            depth: down.abs(),
            foot: t.radius + on_ball.dot(x0),
        },
    }))
}

/// Whether every picked arc of `c` has the one section `c` was read with, so that one round
/// goes round the circle: the feet and the ball's centre, out from the axis and along it.
fn alike(
    body: &Brep,
    asks: &[BlendAsk],
    nets: &Nets,
    c: &Circle1,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    for a in c.arcs.iter().filter(|a| a.edge != c.round.edge) {
        let Some((chain, k)) = a.picked else {
            continue;
        };
        let Some(ask) = asks.get(k) else {
            return Ok(false);
        };
        let Ok(o) = section(
            body, chain, k, ask, a.edge, false, nets, &mut flats, budget, cx,
        )?
        else {
            return Ok(false);
        };
        if !same_section(&c.round, &o, c.plane, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether rounds `a` and `b` of arcs of one circle on `plane` have one section: the feet, and
/// the ball's centre and radius, at the same distance out from the axis and height along it.
fn same_section(a: &Round, b: &Round, plane: FaceId, tol: f64) -> bool {
    let read = |r: &Round| {
        let t = r.turned?;
        let x0 = unit(r.start - t.centre)?;
        let k = r.faces.iter().position(|f| *f == plane)?;
        // the axis turned to the first round's side
        let up = a.turned?.axis;
        let at = |v: Vec3| [v.dot(x0), v.dot(up)];
        let (on, off) = (at(*r.feet.get(k)?), at(*r.feet.get(1 - k)?));
        Some((on, off, r.circle.map(|(c, rad)| (at(c), rad))))
    };
    let near = |p: [f64; 2], q: [f64; 2]| p.iter().zip(q).all(|(x, y)| (x - y).abs() <= tol);
    let (Some(a), Some(b)) = (read(a), read(b)) else {
        return false;
    };
    near(a.0, b.0)
        && near(a.1, b.1)
        && match (a.2, b.2) {
            (None, None) => true,
            (Some((c, r)), Some((d, s))) => near(c, d) && (r - s).abs() <= tol,
            _ => false,
        }
}

/// Whether the faces lie on one ball, within `tol`.
fn one_ball(body: &Brep, nets: &Nets, a: FaceId, b: FaceId, tol: f64) -> bool {
    if a == b {
        return true;
    }
    match (nets.surface(body, a), nets.surface(body, b)) {
        (Some(Surface::Sphere(x)), Some(Surface::Sphere(y))) => {
            (x.frame().origin() - y.frame().origin()).length() <= tol
                && (x.radius().mm() - y.radius().mm()).abs() <= tol
        }
        _ => false,
    }
}

/// A whole circle seen from its ball's centre: the directions at the angle `rim` from `axis`,
/// and those at the angle `foot` where its round ends on the ball.
#[derive(Debug, Clone, Copy)]
struct Seen {
    axis: Vec3,
    rim: f64,
    foot: f64,
}

/// `c` seen from the centre `o` of its ball.
fn seen(c: &Circle1, o: Point3) -> Option<Seen> {
    let t = c.round.turned?;
    let h = (t.centre - o).dot(c.rail.up);
    Some(Seen {
        axis: c.rail.up,
        rim: fmath::atan2(t.radius, h),
        foot: fmath::atan2(c.rail.foot, h - c.rail.depth),
    })
}

/// The angle between two unit directions.
fn between(u: Vec3, v: Vec3) -> f64 {
    fmath::atan2(u.cross(v).length(), u.dot(v))
}

/// A direction in which the rounds of `a` and `b` run into each other over the ball between
/// their circles, `None` where the circles do not stand clear of each other, the rounds do not
/// meet, or the one round reaches over the other's altogether. `band` is one zone as an angle;
/// `beside` is any direction square to `a.axis`.
///
/// With the axes `g` apart the ball between the circles is, on the great circle through both
/// axes, the angles from `a.rim` to `g - b.rim` from `a.axis`. The rounds take it up to `a.foot`
/// from the one side and down to `g - b.foot` from the other: they meet where those pass each
/// other, and the middle of what both take is the place named; where they stop short of each
/// other by no more than `band`, it is the middle of the gap, within `band` of both. That holds
/// whether the feet's circles cross or the two rounds cover the ball together
/// and the feet never meet. Only exactly opposed axes have a great circle through them in every
/// direction, and there `beside`'s is read: short of that, the way to `b` the other way round is
/// longer by twice what the axes lack of opposition.
fn run_together(a: &Seen, b: &Seen, band: f64, beside: Vec3) -> Option<Vec3> {
    let g = between(a.axis, b.axis);
    let clear = g - a.rim - b.rim > band;
    let meet = g - a.foot - b.foot <= band && (a.foot - b.foot).abs() < g;
    if !(clear && meet) {
        return None;
    }
    // the way from `a` to `b`, square to `a`: read from their sum, which near opposition is that
    // way itself, with nothing nearly equal left to subtract
    let square = |v: Vec3| unit(v - a.axis * v.dot(a.axis));
    let toward = square(a.axis + b.axis).or_else(|| square(beside))?;
    let mid = 0.5 * (a.rim.max(g - b.foot) + a.foot.min(g - b.rim));
    Some(a.axis * fmath::cos(mid) + toward * fmath::sin(mid))
}

/// The [`Overflow::Crosses`] of two whole circles of one ball that stand apart, where their
/// rounds run into each other over the ball (row `PF7129`): below the size of the touch no edge
/// and no vertex joins the two circles. No more than one zone of the ball left between the
/// rounds counts as none, as for a straight edge ([`reach`]). The feet are read to `tol`, far
/// under the zone, so the reading moves that limit by `tol` and no body: either side of it the
/// strip is one zone. The place named is on the ball, in what both rounds take away or, where
/// such a strip is left, within a zone of both ([`run_together`]).
fn crossing(
    body: &Brep,
    nets: &Nets,
    a: &Circle1,
    b: &Circle1,
    res: Resolution,
) -> Option<(Overflow, Option<RollWhy>)> {
    let (zone, tol) = (res.zone().mm(), res.approx().mm());
    let whole = |c: &Circle1| c.arcs.iter().all(|x| x.picked.is_some());
    let (x, y) = (a.arcs.first()?, b.arcs.first()?);
    if !(whole(a) && whole(b) && one_ball(body, nets, x.ball, y.ball, tol)) {
        return None;
    }
    let Some(Surface::Sphere(ball)) = nets.surface(body, x.ball) else {
        return None;
    };
    let (o, r) = (ball.frame().origin(), ball.radius().mm());
    let beside = a.round.start - a.round.turned?.centre;
    let (sa, sb) = (seen(a, o)?, seen(b, o)?);
    let at = run_together(&sa, &sb, zone / r, beside)?;
    let round = a.round.circle.is_some() && b.round.circle.is_some();
    let shallow = narrow(&sa, &sb, r, zone, round)
        || lens(&sa, &sb, [a.round.circle, b.round.circle], r)
            .is_some_and(|deep| deep <= 2.0 * zone)
            && !cut_in_closed_form(a, b, res);
    Some((
        Overflow::Crosses {
            chain: x.picked?.0,
            other: y.picked?.0,
            face: x.ball,
            at: o + at * r,
        },
        shallow.then_some(RollWhy::LensUnresolved {
            edge: x.edge,
            other: y.edge,
        }),
    ))
}

/// Whether the lens two blends of a ball of radius `r` that run together leave on it is neither a
/// touch nor a lens (row `PF8508`): the rims pass each other there by more than one zone, so they
/// are not one place, and by so little that what lies between them is an edge's width. Within a
/// zone the two just meet, and the body is built so. In between the Boolean finds some of the
/// narrow pieces beside the sharp line and not the others, and ends in a defect. Measured, not
/// proved, at ball radii from 13 to 14.1 in both modes, in zones:
///
/// | section | builds as a touch | defect | builds with its line |
/// |---|---|---|---|
/// | round | to 0.96 | 1.0 to 3.2 | from 4.2 |
/// | chamfer | to 1.0 | 1.2 to 2.4 | from 2.8 |
fn narrow(a: &Seen, b: &Seen, r: f64, zone: f64, round: bool) -> bool {
    let wide = r * (a.foot + b.foot - between(a.axis, b.axis));
    wide > zone && wide <= if round { 4.0 } else { 2.6 } * zone
}

/// Whether the rounds of `a` and `b` are cut in closed form, each over its face from its rim on
/// the plane to its rim on the ball (row `PF8508`): two of one size whose circles the ball's centre
/// sees alike mirror each other, and meet in the mirror plane however thin the lens between them
/// is. Rounds that do not, about a ball off the cube's centre or of two sizes, are marched, and a
/// thin lens is what the march does not resolve.
fn cut_in_closed_form(a: &Circle1, b: &Circle1, res: Resolution) -> bool {
    let tube = |c: &Circle1| {
        let (t, (w, s)) = (c.round.turned?, c.round.circle?);
        let up = c.rail.up;
        let w = c.round.start + w - t.centre;
        let height = w.dot(up);
        let out = unit(w - up * height)?;
        let big = w.dot(out);
        let frame = Frame::new(t.centre + up * height, up, out)?;
        let (big_mm, small) = (Length::from_mm(big), Length::from_mm(s));
        let torus = Torus::new(frame, big_mm, small, Sense::Forward).ok()?;
        let foot = fmath::atan2(-c.rail.depth - height, c.rail.foot - big);
        let (turn, top) = (core::f64::consts::TAU, core::f64::consts::FRAC_PI_2);
        let over = Extent2d::spanning(
            torus.from_step(Point2::new(0.0, foot)),
            torus.from_step(Point2::new(turn, top)),
        )?;
        Some((Surface::Torus(torus), over))
    };
    let (Some((x, over_x)), Some((y, over_y))) = (tube(a), tube(b)) else {
        return false;
    };
    // Asked at half the bar the Boolean asks at: the tori it makes and turns are these to rounding
    // only, and that rounding is what the form weighs. A pair it would answer by a hair is refused
    // here, by name, never left to the march.
    let half = Length::from_mm(0.5 * res.approx().mm());
    scx_ssi::general::in_closed_form(&x, &over_x, &y, &over_y, res, half)
}

/// How deep the lens between two rounds of a ball of radius `r` is that run together
/// ([`run_together`]), row `PF7547`: how far the rim of the one stands off the other round, the
/// less of the two. `None` where there is none: where the rims do not pass each other, for
/// [`run_together`] also answers for rounds up to a zone short of each other, whose body is built;
/// where they do by a lens no deeper than the rounding of the ball's own points, which is the two
/// rims meeting and may be built so; and for a section with no ball, as a chamfer crosses the ball
/// at an angle, and the wedge of two is as deep as it is wide.
///
/// Each round is tangent to the ball at its rim, so on the great circle through both axes a point
/// of the ball at the angle `w` past the rim of a round of radius `s` is
/// `sqrt(s^2 + 4 r (r - s) sin^2(w / 2)) - s` off it. Each round is where it is to within a zone: a
/// lens no deeper than two is not told from a touch. The Boolean then takes ends of the tori's own
/// seams onto the other torus and leaves the sharp line out: of 40 sizes from 1e-6 to 1.6e-5 deep,
/// ball radii 12.6 to 14.1 in the cube of side 20, 22 gave a body that is not a manifold, 18 were
/// refused and none was sound; at 2e-5 and deeper none was unsound. That is measured, not proved: a
/// stop for those bodies until the thin lens itself is made (row `PF7980`), no promise past it.
/// Rounds that mirror each other are not stopped ([`cut_in_closed_form`]).
fn lens(a: &Seen, b: &Seen, circles: [Option<(Vec3, f64)>; 2], r: f64) -> Option<f64> {
    let past = a.foot + b.foot - between(a.axis, b.axis);
    if past <= 0.0 {
        return None;
    }
    let half = fmath::sin(0.5 * past);
    let off = |s: f64| {
        let q = 4.0 * r * (r - s) * half * half;
        q / ((s * s + q).sqrt() + s)
    };
    let [(_, s), (_, t)] = [circles[0]?, circles[1]?];
    let deep = off(s).min(off(t));
    // a point of the ball is known to a few roundings of its size
    (deep > 16.0 * f64::EPSILON * r).then_some(deep)
}

/// The plane faces cut off `c`'s ball, none of `picked`, whose rims `c`'s round reaches over the
/// ball (row `PF7338`): it cuts them back as it does the ball, wherever round the circle the
/// plan began to read its foot.
fn run_over(
    body: &Brep,
    nets: &Nets,
    c: &Circle1,
    picked: &BTreeSet<FaceId>,
    zone: f64,
    budget: &mut Budget,
) -> Result<Vec<FaceId>, InsertError> {
    let mut out = Vec::new();
    for x in &c.arcs {
        let Some(face) = body.face(x.ball) else {
            continue;
        };
        let Some(Surface::Sphere(ball)) = nets.surface(body, x.ball) else {
            continue;
        };
        let (o, band) = (ball.frame().origin(), zone / ball.radius().mm());
        let Some(own) = seen(c, o) else {
            continue;
        };
        for u in face.uses() {
            budget.charge(1)?;
            let Some(e) = body.edge(u.record().edge) else {
                continue;
            };
            let EdgeShape::Curve {
                curve: Curve::Circle(rim),
                ..
            } = e.shape()
            else {
                continue;
            };
            for f in e.fins().filter_map(|f| body.face(f.face)) {
                let Some(Surface::Plane(p)) = nets.surface(body, f.id()) else {
                    continue;
                };
                if picked.contains(&f.id()) || out.contains(&f.id()) {
                    continue;
                }
                let n: Vec3 = p.frame().z().into();
                let solid = f.shell(scx_brep::FaceSide::Front).region().is_solid();
                let axis = if solid { -n } else { n };
                let far = fmath::atan2(rim.radius().mm(), (rim.frame().origin() - o).dot(axis));
                if between(own.axis, axis) - own.foot - far <= band {
                    out.push(f.id());
                }
            }
        }
    }
    Ok(out)
}

/// What lies between arc `last` of the circle on `plane` and the arc that follows it in the
/// loop with no edge between: a [`Gap::Touch`] where another plane face's circle touches it at
/// the vertex ([`rims_touch`]), else a [`Gap::Split`].
fn touch(body: &Brep, nets: &Nets, plane: FaceId, last: &Arc1, tol: f64) -> Gap {
    let found = || {
        let e = body.edge(last.edge)?;
        let vertex = if last.with { e.end() } else { e.start() }.id();
        let faces = rims_touch(body, nets, vertex, tol)?;
        let face = faces.into_iter().find(|f| *f != plane)?;
        faces
            .contains(&plane)
            .then_some(Gap::Touch { vertex, face })
    };
    found().unwrap_or(Gap::Split)
}

/// The two plane faces whose rim circles on a ball touch at `v`, where all the edges at `v` are
/// two arcs of each, or one closed edge with both its ends there, and the part is convex there:
/// each circle lies on the part's side of the other's plane. The rounds of those circles meet in
/// a sharp line (decision D97), so no ball is rolled between the planes at such a vertex
/// ([`crate::touching_faces`]). The ball's own seam or pole may end there too. `None` at any
/// other vertex.
pub(crate) fn rims_touch(body: &Brep, nets: &Nets, v: VertexId, tol: f64) -> Option<[FaceId; 2]> {
    let v = body.vertex(v)?;
    // per plane face: the unit normal out of the part, a circle's centre, the ends met there
    let mut rims: Vec<(FaceId, Vec3, Point3, usize)> = Vec::new();
    for e in v.edges() {
        let (mut flat, mut balls) = (None, Vec::new());
        for f in e.fins() {
            let x = body.face(f.face)?;
            match nets.surface(body, f.face)? {
                Surface::Plane(p) => {
                    let n: Vec3 = p.frame().z().into();
                    let solid = x.shell(scx_brep::FaceSide::Front).region().is_solid();
                    flat = Some((f.face, if solid { -n } else { n }));
                }
                Surface::Sphere(_) => balls.push(f.face),
                _ => return None,
            }
        }
        // the ball's own seam or pole at the touch, or a line across the ball: nothing bends there
        if flat.is_none()
            && let Some(first) = balls.first()
            && balls.iter().all(|b| one_ball(body, nets, *first, *b, tol))
        {
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = e.shape()
        else {
            return None;
        };
        let ((face, out), false) = (flat?, balls.is_empty()) else {
            return None;
        };
        // a whole circle is one edge from the vertex to itself (issue 2585)
        let ends = e.ends().into_iter().filter(|x| *x == v.id()).count();
        match rims.iter_mut().find(|r| r.0 == face) {
            Some(r) => r.3 += ends,
            None => rims.push((face, out, c.frame().origin(), ends)),
        }
    }
    let [(f, nf, cf, 2), (g, ng, cg, 2)] = rims[..] else {
        return None;
    };
    let inside = |c: Point3, n: Vec3| (c - v.point()).dot(n) < -tol;
    (inside(cf, ng) && inside(cg, nf)).then_some([f, g])
}

/// Edge `e` of `plane` as a [`Gap::Wall`] of the circle turning by `t`: a line to a plane square
/// to `plane` that goes down into the part (`down`'s sign along the axis), the axis inside.
#[allow(clippy::too_many_arguments)]
fn wall(
    body: &Brep,
    nets: &Nets,
    plane: FaceId,
    e: EdgeId,
    (t, down): (&Turned, f64),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Gap>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: curve @ Curve::Line(_),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let Some(face) = edge.fins().map(|f| f.face).find(|f| *f != plane) else {
        return Ok(None);
    };
    let Some(Surface::Plane(p)) = nets.surface(body, face) else {
        return Ok(None);
    };
    let n: Vec3 = p.frame().z().into();
    if n.dot(t.axis).abs() > 1e-9 {
        return Ok(None);
    }
    let far = (curve.point(interval.mid()) - t.centre).dot(n);
    let (out, far) = if far < 0.0 { (-n, -far) } else { (n, far) };
    if far <= tol {
        return Ok(None);
    }
    let reading = read(body, e, interval.mid(), budget, cx.stop)
        .map_err(|cause| InsertError::Plan(PlanError::trace(0, cause)))?;
    // the wall goes down into the part from the edge, and the plane face runs in to the axis
    let goes = |f: FaceId| {
        reading
            .faces
            .iter()
            .position(|x| *x == f)
            .and_then(|k| reading.into.get(k).copied())
    };
    let (Some(a), Some(b)) = (goes(face), goes(plane)) else {
        return Ok(None);
    };
    let convex = a.dot(t.axis) * down > 0.0 && b.dot(out) < 0.0;
    Ok(convex.then_some(Gap::Wall {
        edge: e,
        face,
        out,
        far,
    }))
}

/// The arcs a face runs beside ([`arcs_beside`]).
pub(super) struct ArcsBeside {
    /// Those it is made along.
    pub(super) beside: Vec<EdgeId>,
    /// The first arc for which rounding leaves the question open.
    pub(super) undecided: Option<EdgeId>,
}

/// The arcs of round `r` that its face `face` in `out` runs beside: those whose turn about the
/// axis the face reaches the middle of, or goes into by more than `zone` ([`Sector::entered`]).
/// Read on the face's edges: in every plane through the axis that meets the face, the face's
/// section ends on them. A round left whole runs beside every arc; at the size that leaves one
/// point of each straight edge the round narrows to nothing there, and each of its faces runs
/// beside one arc. An arc beside no face of the result was taken away by the other rounds, but
/// for a rest no more than `zone` into its turn that stops short of its middle.
pub(super) fn arcs_beside(
    body: &Brep,
    out: &Brep,
    r: &Round,
    face: FaceId,
    zone: Length,
    budget: &mut Budget,
) -> Result<ArcsBeside, InsertError> {
    let mut found = ArcsBeside {
        beside: Vec::new(),
        undecided: None,
    };
    let (Some(t), Some(face)) = (r.turned, out.face(face)) else {
        return Ok(found);
    };
    let edges: Vec<EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge).collect::<Vec<_>>())
        .collect();
    for (_, arc, _) in &r.arcs {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(*arc).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        let Some(x) = unit(curve.point(interval.mid()) - t.centre) else {
            continue;
        };
        let sector = Sector {
            centre: t.centre,
            x,
            y: t.axis.cross(x),
            half: interval.length() * 0.5,
        };
        let mut all = Entered::No;
        for e in &edges {
            let Some(EdgeShape::Curve { curve, interval }) =
                out.edge(*e).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            match sector.entered(curve, [interval.min(), interval.max()], zone.mm(), budget)? {
                Entered::Yes => {
                    all = Entered::Yes;
                    break;
                }
                Entered::Undecided => all = Entered::Undecided,
                Entered::No => {}
            }
        }
        match all {
            Entered::Yes => found.beside.push(*arc),
            Entered::Undecided => found.undecided = found.undecided.or(Some(*arc)),
            Entered::No => {}
        }
    }
    Ok(found)
}

/// Whether a curve comes into a [`Sector`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Entered {
    /// A point of it does.
    Yes,
    /// No point of it does.
    No,
    /// Within rounding of the limit.
    Undecided,
}

/// The turn of an arc about its axis: `half` either side of the direction `x`.
struct Sector {
    centre: Point3,
    x: Vec3,
    y: Vec3,
    half: f64,
}

impl Sector {
    /// Whether a point of `curve` over `over` reaches the sector's middle (the half plane from
    /// the axis through `x`, ends of the curve included), or lies more than `zone` into the
    /// sector, measured along the circle through the point. Asked of single points, so a curve
    /// cut in pieces enters exactly where one of its pieces does. Points within `zone` of the
    /// axis are at no turn's middle.
    ///
    /// Yes only on evidence: a point whose whole enclosure is in, or two points proved on
    /// either side of the middle. No only where the enclosures over a piece rule out every
    /// point. Else the piece is cut, down to the rounding of its points, where it stays
    /// undecided: rounding that reaches the middle or the zone is evidence of neither.
    fn entered(
        &self,
        curve: &Curve,
        over: [f64; 2],
        zone: f64,
        budget: &mut Budget,
    ) -> Result<Entered, InsertError> {
        let mut answer = Entered::No;
        let mut left = vec![over];
        while let Some([a, b]) = left.pop() {
            budget.charge(1)?;
            match self.piece(curve, [a, b], zone) {
                Asked::Told(Entered::Yes) => return Ok(Entered::Yes),
                Asked::Told(Entered::No) => {}
                Asked::Told(Entered::Undecided) => answer = Entered::Undecided,
                Asked::Cut(t) => left.extend([[a, t], [t, b]]),
            }
        }
        Ok(answer)
    }

    /// `v`, enclosed, along the middle and square to it.
    fn flat(&self, v: [Ivl; 3]) -> [Ivl; 2] {
        [self.x, self.y]
            .map(|d| v[0] * Ivl::from(d.x) + v[1] * Ivl::from(d.y) + v[2] * Ivl::from(d.z))
    }

    /// An enclosed point's place from the axis, as [`Self::flat`].
    fn place(&self, p: &Point3<Ivl>) -> [Ivl; 2] {
        let c = self.centre;
        self.flat([
            p.x - Ivl::from(c.x),
            p.y - Ivl::from(c.y),
            p.z - Ivl::from(c.z),
        ])
    }

    /// How far into the sector a place is, and its angle from the middle and distance from the
    /// axis, all enclosed.
    fn depth(&self, [x, y]: [Ivl; 2]) -> (Ivl, Ivl, Ivl) {
        let out = (x.square() + y.square()).sqrt();
        let angle = fmath::atan2(y.mid(), x.mid()).abs();
        // the directions within the box turn from its middle's by no more than this
        let off = fmath::hypot(from_mid(x), from_mid(y));
        let from = fmath::hypot(x.mid(), y.mid());
        let turn = if from > off {
            fmath::atan2(off, from - off)
        } else {
            std::f64::consts::PI
        };
        let turn = turn + 8.0 * f64::EPSILON * (angle + turn);
        let angle = Ivl::new((angle - turn).max(0.0), angle + turn);
        ((Ivl::from(self.half) - angle) * out, angle, out)
    }

    /// [`Self::entered`] for one piece, or where to cut it.
    fn piece(&self, curve: &Curve, [a, b]: [f64; 2], zone: f64) -> Asked {
        let at = |t: f64| self.place(&curve.point_over(Ivl::from(t)));
        let mid = a + (b - a) * 0.5;
        let middle = at(mid);
        let ends = [at(a), at(b)];
        for p in [ends[0], ends[1], middle] {
            let (deep, _, out) = self.depth(p);
            // on the middle: no part of the enclosure off it by more than `x`'s own rounding
            // is at that distance
            if deep.lo > zone || (p[0].lo > zone && p[1].mag() <= RAY * out.lo) {
                return Asked::Told(Entered::Yes);
            }
        }

        // the places over the piece: the box, and the middle's moved by the derivative
        let jet = curve.enclose_jet_over(a, b);
        let [d] = jet.d;
        let rate = self.flat([d.x, d.y, d.z]);
        let w = round_up((b - mid).max(mid - a));
        let boxed = self.place(&jet.point);
        let over = |from: Ivl, rate: Ivl, boxed: Ivl| {
            let moved = from + rate * Ivl::new(-w, w);
            Ivl::new(moved.lo.max(boxed.lo), moved.hi.min(boxed.hi))
        };
        let x = over(middle[0], rate[0], boxed[0]);
        let y = over(middle[1], rate[1], boxed[1]);
        let below = |p: [Ivl; 2]| p[1].hi < 0.0;
        let above = |p: [Ivl; 2]| p[1].lo > 0.0;
        if x.lo > zone && (below(ends[0]) && above(ends[1]) || above(ends[0]) && below(ends[1])) {
            return Asked::Told(Entered::Yes);
        }
        let (deep, angle, out) = self.depth(middle);
        if !deep.is_finite() {
            return Asked::Told(Entered::Undecided);
        }
        let speed = fmath::hypot(rate[0].mag(), rate[1].mag());
        let far = |piece: Ivl, from: Ivl| (piece.hi - from.mid()).max(from.mid() - piece.lo);
        let moved = (speed * w).min(fmath::hypot(far(x, middle[0]), far(y, middle[1])));
        let ray = RAY * (out.hi + moved);
        let off_middle = y.lo > ray || y.hi < -ray || x.hi <= zone;

        // the most any point is into the sector: its angle and its distance from the axis each
        // at their worst, or, second order in the piece's length, the depth at its middle and
        // the depth's own derivative
        let (mx, my) = (middle[0].mid(), middle[1].mid());
        let from = fmath::hypot(mx, my).max(f64::MIN_POSITIVE);
        let (ux, uy) = (Ivl::from(mx / from), Ivl::from(my / from));
        let away = rate[0] * ux + rate[1] * uy;
        let round = rate[1] * ux - rate[0] * uy;
        let turn = if out.lo > moved {
            fmath::atan2((round.mag() * w).min(moved), out.lo - moved)
        } else {
            std::f64::consts::PI
        };
        let inside = self.half - (angle.lo - turn).max(0.0);
        let mut deepest = if inside > 0.0 {
            inside * (out.hi + moved)
        } else {
            0.0
        };
        let mut change = f64::INFINITY;
        if inside > 0.0 && angle.hi + turn < std::f64::consts::PI {
            let side = if my < 0.0 { -1.0 } else { 1.0 };
            let g = Ivl::from(self.half) - angle;
            // half as much again on the second-order part covers the rounding of `turn`, of
            // the unit direction and of the sums
            change = ((away * g - round * Ivl::from(side)).mag()
                + 1.5 * speed * (turn + RAY) * (2.0 + g.mag()))
                * w;
            deepest = deepest.min(deep.hi + change);
        }
        let shallow = round_up(round_up(deepest)) <= zone;
        if off_middle && shallow {
            return Asked::Told(Entered::No);
        }

        // cutting tells no more once the piece is read as closely as a point of it is
        let told = |k: Ivl| 4.0 * (half_width(k) + ray);
        let side_told = off_middle || half_width(y) <= told(middle[1]);
        let depth_told = shallow || change <= told(deep);
        if side_told && depth_told || !(a < mid && mid < b) {
            return Asked::Told(Entered::Undecided);
        }
        // cut where the side is known, so that a crossing shows between two cuts
        let t = [0.5, 0.4375, 0.5625, 0.375, 0.625]
            .map(|k| a + (b - a) * k)
            .into_iter()
            .find(|t| a < *t && *t < b && (below(at(*t)) || above(at(*t))));
        Asked::Cut(t.unwrap_or(mid))
    }
}

/// The rounding of a unit direction, over its length: how wide the middle of a [`Sector`] is
/// held, a millimetre from the axis.
const RAY: f64 = 16.0 * f64::EPSILON;

/// What [`Sector::piece`] says of a piece of a curve.
enum Asked {
    Told(Entered),
    /// To be asked again either side of this parameter.
    Cut(f64),
}

/// Half the width of `v`.
fn half_width(v: Ivl) -> f64 {
    round_up((v.hi - v.lo) * 0.5)
}

/// The most any point of `v` is from [`Ivl::mid`] as it is stored: more than half the width
/// where the middle is rounded, all of it between two neighbouring numbers.
fn from_mid(v: Ivl) -> f64 {
    let mid = v.mid();
    round_up((v.hi - mid).max(mid - v.lo))
}

/// `r` read at the angle `from` past its own start, its turn `turn`.
fn turned_to(r: &Round, turn: Turned, from: f64) -> Round {
    Round {
        start: turn.centre + turn.turn(r.start - turn.centre, from),
        dir: turn.turn(r.dir, from),
        feet: r.feet.map(|f| turn.turn(f, from)),
        circle: r.circle.map(|(o, rad)| (turn.turn(o, from), rad)),
        walls: r.walls.map(|w| {
            w.map(|w| Wall {
                centre: turn.turn(w.centre, from),
                ..w
            })
        }),
        turned: Some(turn),
        ..r.clone()
    }
}

/// The runs of picked arcs of a circle, each one round: the whole circle where every arc is
/// picked, else each stretch between arcs that are not, turned from the one wall's direction
/// to the other's. `None` where a run ends at no wall. A whole circle's turn starts at the
/// arc read; its seam goes to a corner once the body is made ([`super::own_seam`]).
fn runs_of(c: Circle1) -> Option<Vec<RunOf>> {
    let n = c.arcs.len();
    let read = c.arcs.get(c.read_at)?;
    let t = c.round.turned?;
    let wall = |g: &Gap| match *g {
        Gap::Wall { face, .. } | Gap::Touch { face, .. } => Some(face),
        Gap::Split => None,
    };
    let carried = |arcs: &[Arc1]| -> Vec<(usize, EdgeId, usize)> {
        arcs.iter()
            .filter_map(|a| a.picked.map(|(chain, ask)| (chain, a.edge, ask)))
            .collect()
    };
    if c.arcs.iter().all(|a| a.picked.is_some()) {
        let mut walls: Vec<FaceId> = c.gaps.iter().filter_map(wall).collect();
        walls.extend(c.arcs.iter().map(|a| a.ball));
        let whole = Turned {
            sweep: std::f64::consts::TAU,
            whole: true,
            ..t
        };
        let arcs = carried(&c.arcs);
        let round = Round {
            turned: Some(whole),
            ..c.round
        };
        let round = Round { arcs, ..round };
        return Some(vec![RunOf { round, walls }]);
    }
    let x0 = unit(c.round.start - t.centre)?;
    let y0 = t.axis.cross(x0);
    // the wall direction of a gap, by its turn past the start of the arc read, in [0, tau)
    let turn = |g: &Gap| match *g {
        Gap::Wall { out, .. } => {
            let a = fmath::atan2(out.dot(y0), out.dot(x0));
            Some(if a < 0.0 {
                a + std::f64::consts::TAU
            } else {
                a
            })
        }
        Gap::Split | Gap::Touch { .. } => None,
    };
    let picked = |i: usize| c.arcs.get(i % n).is_some_and(|a| a.picked.is_some());
    let mut out = Vec::new();
    for first in (0..n).filter(|&i| picked(i) && !picked(i + n - 1)) {
        let len = (0..n).take_while(|k| picked(first + k)).count();
        let arcs: Vec<Arc1> = (0..len)
            .filter_map(|k| c.arcs.get((first + k) % n).copied())
            .collect();
        let gaps: Vec<Gap> = (0..=len)
            .filter_map(|k| c.gaps.get((first + n - 1 + k) % n).copied())
            .collect();
        // in the loop's order, then in the turn's
        let (a, b) = (turn(gaps.first()?)?, turn(gaps.last()?)?);
        let (from, to) = if read.with { (a, b) } else { (b, a) };
        let sweep = if to > from {
            to - from
        } else {
            to - from + std::f64::consts::TAU
        };
        let r = &c.round;
        let turn = Turned {
            sweep,
            whole: false,
            ..t
        };
        let round = Round {
            chain: arcs.first()?.picked?.0,
            edge: arcs.first()?.edge,
            ask: arcs.first()?.picked?.1,
            arcs: carried(&arcs),
            across: Vec::new(),
            blend: None,
            taper: None,
            ..turned_to(r, turn, from)
        };
        let mut walls: Vec<FaceId> = gaps.iter().filter_map(wall).collect();
        walls.extend(arcs.iter().map(|a| a.ball));
        out.push(RunOf { round, walls });
    }
    Some(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;

    fn plane(at: Point3, n: Vec3) -> Plane {
        let x = if n.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
        Plane::new(Frame::new(at, n, x).unwrap())
    }

    /// A circle whose axis is `lean` from z toward x, its angles in degrees.
    fn cap(lean: f64, rim: f64, foot: f64) -> Seen {
        Seen {
            axis: Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean)),
            rim: rim.to_radians(),
            foot: foot.to_radians(),
        }
    }

    /// The place where two rounds run together is a direction between the two circles that both
    /// rounds take, to the zone `BAND`, whether their feet cross, only touch or never meet, and
    /// however near the axes are to opposed.
    #[test]
    fn rounds_run_together_at_a_place_both_take() {
        const BAND: f64 = 1e-6;
        let pi = std::f64::consts::PI;
        let wide = 60.0 + (0.6_f64).to_degrees();
        // not quite opposed, the feet past each other by a tenth of a zone on the short way round
        // only: the other way they stop 1.5 zones short
        let near = pi - 0.8 * BAND;
        let just = (0.5 * near + 0.05 * BAND).to_degrees();
        // the axes' angle, the two feet over rims of 40 and 60, do they run together
        for (g, p, q, meets) in [
            // R 10, cut 5 from the centre, chamfer 6: together they cover the ball
            (175_f64.to_radians(), wide, wide, true),
            (pi - 1e-9, wide, wide, true),
            (pi - 1e-17, wide, wide, true),
            (pi, wide, wide, true),
            (near, just, just, true),
            // opposed: they meet all round, at one angle
            (pi, 90.0, 90.0, true),
            (pi, 80.0, 80.0, false),
            // a true crossing, and one zone more or less than none
            (2.0, 65.0, 70.0, true),
            (135_f64.to_radians() + 0.5 * BAND, 65.0, 70.0, true),
            (135_f64.to_radians() + 2.0 * BAND, 65.0, 70.0, false),
            (135_f64.to_radians() - 2.0 * BAND, 65.0, 70.0, true),
            // the one round reaches over the other's altogether
            (1.8, 170.0, 61.0, false),
        ] {
            let what = format!("axes {g} apart, feet {p} and {q}");
            let (a, b) = (cap(0.0, 40.0, p), cap(g, 60.0, q));
            for (a, b) in [(a, b), (b, a)] {
                let beside = a.axis.cross(Vec3::Y);
                let at = run_together(&a, &b, BAND, beside);
                assert_eq!(at.is_some(), meets, "{what}");
                if let Some(d) = at {
                    assert!((d.length() - 1.0).abs() < 1e-12, "{what}: {d:?}");
                    for x in [a, b] {
                        let from = between(d, x.axis);
                        assert!(from > x.rim && from <= x.foot + BAND, "{what}: {from}");
                    }
                }
            }
        }
    }

    /// The verdict for a ball `r` about the origin on the cube of half side `a`, the wall's
    /// normal leaning by `lean`.
    fn at(r: f64, a: f64, foot: Foot1, lean: f64) -> Reach {
        let radius = match foot {
            Foot1::Offsets {
                off_plane: p,
                off_ball: b,
            } => ((r - b) * (r - b) - (a - p) * (a - p)).sqrt(),
            Foot1::Back(s) => (r * r - a * a).sqrt() - s,
            Foot1::Read => a,
        };
        let rail = Rail1 {
            radius,
            up: Vec3::Z,
            depth: 0.25 * a,
            foot: radius,
        };
        let top = plane(Point3::new(0.0, 0.0, a), Vec3::Z);
        let wall = plane(Point3::new(a, 0.0, 0.0), Vec3::new(1.0, 0.0, lean));
        let ball = Sphere::new(
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        judged(foot, rail, (&top, &ball, &wall), 0.0, 1e-5, 1e-5)
    }

    fn round(s: f64) -> Foot1 {
        Foot1::Offsets {
            off_plane: s,
            off_ball: s,
        }
    }

    /// At R 15 on half side 10 a round `s` leaves a chord of `2 sqrt(25 - 10 s)`: one zone,
    /// 1e-5, at `2.5 - 2.5e-12`. A chamfer at R 14.5 leaves `2 sqrt((10.5 - s)^2 - 100)`: one
    /// zone at `0.5 - 1.25e-12`.
    #[test]
    fn one_zone_left_counts_as_used_up_and_no_more() {
        for (s, want) in [
            (2.499, Reach::Leaves),
            (2.5 - 3e-12, Reach::Leaves),
            (2.5 - 2e-12, Reach::UsesUp),
            (2.5, Reach::UsesUp),
            (2.501, Reach::UsesUp),
        ] {
            assert_eq!(at(15.0, 10.0, round(s), 0.0), want, "round {s}");
        }
        for (s, want) in [
            (0.499, Reach::Leaves),
            (0.5 - 1.5e-12, Reach::Leaves),
            (0.5 - 1e-12, Reach::UsesUp),
            (0.5, Reach::UsesUp),
            (0.501, Reach::UsesUp),
        ] {
            assert_eq!(at(14.5, 10.0, Foot1::Back(s), 0.0), want, "chamfer {s}");
        }
    }

    /// A thousand times larger the double below the touch leaves 1.35e-4 (13 zones) of the
    /// edge, where the rail's radius itself rounds to the wall's distance.
    #[test]
    fn the_double_below_the_touch_leaves_an_edge_on_a_large_part() {
        let s = 2_500.0_f64.next_down();
        let m = ((15_000.0 - s) * (15_000.0 - s) - (10_000.0 - s) * (10_000.0 - s)).sqrt();
        assert!((m - 10_000.0).abs() <= 2e-12);
        for (foot, want) in [
            (round(s), Reach::Leaves),
            (round(2_500.0), Reach::UsesUp),
            (round(2_500.0_f64.next_up()), Reach::UsesUp),
        ] {
            assert_eq!(at(15_000.0, 10_000.0, foot, 0.0), want);
        }
        for (s, want) in [
            (500.0_f64.next_down(), Reach::Leaves),
            (500.0, Reach::UsesUp),
            (500.0_f64.next_up(), Reach::UsesUp),
        ] {
            assert_eq!(at(14_500.0, 10_000.0, Foot1::Back(s), 0.0), want, "{s}");
        }
    }

    /// A wall leaning by 5e-10 moves by about 6e-9 over the heights the round reaches: at the
    /// touch that decides nothing, a micron of the size away it does not matter. A foot known
    /// only to the tolerance is undecided within it.
    #[test]
    fn a_lean_that_can_change_the_answer_leaves_it_undecided() {
        for (s, want) in [
            (2.499, Reach::Leaves),
            (2.5, Reach::Undecided),
            (2.501, Reach::UsesUp),
        ] {
            assert_eq!(at(15.0, 10.0, round(s), 5e-10), want, "round {s}");
        }
        assert_eq!(at(14.5, 10.0, Foot1::Back(0.5), 5e-10), Reach::Undecided);
        assert_eq!(at(15.0, 10.0, Foot1::Read, 0.0), Reach::Undecided);
    }

    const ZONE: f64 = 1e-5;

    /// The sector `len` long at the radius 10 about z, its middle at x.
    fn sector(len: f64) -> Sector {
        Sector {
            centre: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::X,
            y: Vec3::Y,
            half: 0.05 * len,
        }
    }

    fn enters(len: f64, curve: &Curve, over: [f64; 2]) -> Entered {
        enters_at(Vec3::new(0.0, 0.0, 0.0), len, curve, over)
    }

    /// [`enters`] with the sector moved by `by`.
    fn enters_at(by: Vec3, len: f64, curve: &Curve, over: [f64; 2]) -> Entered {
        // no more pieces than a face's edge may cost
        let mut budget = Budget::new(2_000);
        let mut s = sector(len);
        s.centre += by;
        s.entered(curve, over, ZONE, &mut budget).unwrap()
    }

    /// The circle of radius 10 from `a` to `b`, millimetres along it from the sector's middle,
    /// in the sector `len` long.
    fn turns_in(len: f64, a: f64, b: f64) -> Entered {
        let circle =
            scx_curve::Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        // the parameter in [0, 2 pi) or past it, never below
        let t = |x: f64| std::f64::consts::TAU + 0.1 * x;
        enters(len, &Curve::Circle(circle), [t(a), t(b)])
    }

    const LENGTHS: [f64; 8] = [1.1e-5, 1.8e-5, 2.0e-5, 2.2e-5, 3.0e-5, 1e-3, 5.0, 40.0];

    /// An arc of any length its whole turn runs beside is entered, alone, as a part of a
    /// longer edge, or cut at its middle, both halves ending there.
    #[test]
    fn a_whole_turn_enters_its_arc_however_short() {
        for len in LENGTHS {
            let h = 0.5 * len;
            for (a, b) in [(-h, h), (-h - 3.0, h + 2.0), (-h, 0.0), (0.0, h)] {
                assert_eq!(turns_in(len, a, b), Entered::Yes, "{len}: {a} to {b}");
            }
        }
    }

    /// An edge that ends where the arc does, or up to 0.99 of a zone over it, is not beside it:
    /// at either end, on an arc of any length whose middle it does not reach.
    #[test]
    fn a_shared_end_does_not_enter_the_arc() {
        for len in LENGTHS {
            let h = 0.5 * len;
            for over in [0.0, 1e-7, 0.99 * h.min(ZONE)] {
                assert_eq!(
                    turns_in(len, h - over, h + 3.0),
                    Entered::No,
                    "{len} {over}"
                );
                assert_eq!(
                    turns_in(len, -h - 3.0, over - h),
                    Entered::No,
                    "{len} {over}"
                );
            }
        }
    }

    /// Either side of a zone in, short of the middle: the same on every arc that has such a
    /// point, 2.2 and 3 zones long too. A generator a zone in, on a part so far off that its
    /// coordinates hold no more than 1.5e-8, is undecided.
    #[test]
    fn an_arc_is_entered_past_the_zone() {
        for len in [2.2e-5, 3.0e-5, 1.0] {
            for (deep, want) in [
                (0.5e-5, Entered::No),
                (0.99e-5, Entered::No),
                (1.01e-5, Entered::Yes),
            ] {
                assert_eq!(turns_in(len, 0.5 * len - deep, 3.0), want, "{len} {deep}");
            }
        }
        let by = Vec3::new(0.0, 1e8, 0.0);
        for (deep, want) in [
            (0.98e-5, Entered::No),
            (1e-5, Entered::Undecided),
            (1.02e-5, Entered::Yes),
        ] {
            let g = moved_generator(2.5 - deep, by);
            assert_eq!(enters_at(by, 5.0, &g, [0.0, 1e-4]), want, "far, {deep}");
        }
    }

    /// No number lies between the ends of `[1, 1.next_up()]`, so its stored middle is one of
    /// them and the other is the whole width away, not half.
    #[test]
    fn a_middle_rounded_to_an_end_is_a_whole_width_from_the_other() {
        let (one, next) = (1.0_f64, 1.0_f64.next_up());
        for v in [
            Ivl::new(one, next),
            Ivl::new(next, next.next_up()),
            Ivl::new(-next, -one),
        ] {
            assert!(v.mid() == v.lo || v.mid() == v.hi, "{v:?}");
            assert!(half_width(v) < v.hi - v.lo, "{v:?}");
            assert!(from_mid(v) >= v.hi - v.lo, "{v:?}");
        }
        assert!(from_mid(Ivl::new(1.0, 3.0)) >= 1.0);
        assert_eq!(from_mid(Ivl::new(0.0, f64::INFINITY)), f64::INFINITY);
    }

    /// The generator of the cone `r = 10 + z` at `aside` millimetres (at the radius 10) past
    /// the sector's middle.
    fn generator(aside: f64) -> Curve {
        moved_generator(aside, Vec3::new(0.0, 0.0, 0.0))
    }

    fn moved_generator(aside: f64, by: Vec3) -> Curve {
        let f = 0.1 * aside;
        let k = std::f64::consts::FRAC_1_SQRT_2;
        let dir = Vec3::new(fmath::cos(f) * k, fmath::sin(f) * k, k);
        let from = Point3::new(10.0 * fmath::cos(f), 10.0 * fmath::sin(f), 0.0);
        Curve::Line(scx_curve::Line::new(from + by, dir).unwrap())
    }

    /// A generator split anywhere enters the arc exactly where one of its pieces does. The
    /// 1.8-zone arc with the generator 0.796 of a zone in (t2's: whole it was not entered, its
    /// first piece was) is entered by none; a generator on the middle by all. On 3 zones, 0.9999
    /// of a zone in at the radius 10, the turn grows with the radius and is a zone in at 10.001:
    /// the pieces past there enter, and so does the whole.
    #[test]
    fn a_split_generator_enters_where_the_whole_one_does() {
        let deep = 0.875 * 0.9 * ZONE;
        let grown = 0.001 * std::f64::consts::SQRT_2;
        for (len, aside, end, first) in [
            (1.8e-5, 0.9e-5 - 0.91 * deep, 4.2 * deep, None),
            (1.8e-5, 0.9e-5 - 0.91 * deep, 5.0, None),
            (1.8e-5, 0.0, 12.0, Some(0.0)),
            (3.0e-5, 1.5e-5 - 0.9999 * ZONE, 4.2 * deep, None),
            (3.0e-5, 1.5e-5 - 0.9999 * ZONE, 0.01, Some(grown)),
            // along the arc's own end, and just past it
            (5.0, 2.5, 12.0, None),
            (5.0, 2.5 + 1e-7, 12.0, None),
        ] {
            let g = generator(aside);
            let want = |to: f64| match first {
                Some(at) if to > at => Entered::Yes,
                _ => Entered::No,
            };
            assert_eq!(
                enters(len, &g, [0.0, end]),
                want(end),
                "{len} {aside} whole"
            );
            for cut in [0.1, 1.6 / 4.2, 0.5, 0.9] {
                let cut = cut * end;
                let pieces = [[0.0, cut], [cut, end]].map(|o| enters(len, &g, o));
                assert_eq!(pieces, [want(cut), want(end)], "{len} {aside} cut at {cut}");
            }
        }
    }

    /// Rounding is evidence of nothing. The generator a tenth of a zone past the middle of the
    /// 1.8-zone arc stays on its side and under a zone in: it does not enter, whole or cut, and
    /// a move of 1e8 along the axis, which changes no direction about it, changes no answer
    /// (t2's case: an allowance taken from the largest coordinate reached the middle). One on
    /// the middle, or that only ends there, enters in both places. Moved by 1e8 across
    /// the middle, the coordinates hold 1.5e-8 and no more: 1e-6 past it is still told, on it is
    /// not, and that is undecided; a curve that crosses it is told by its two sides.
    #[test]
    fn a_far_body_s_rounding_is_no_reason_to_enter() {
        let len = 1.8e-5;
        let up = Vec3::new(0.0, 0.0, 1e8);
        for by in [Vec3::new(0.0, 0.0, 0.0), up] {
            let g = moved_generator(1e-6, by);
            for over in [[0.0, 0.01], [0.0, 0.004], [0.004, 0.01]] {
                assert_eq!(enters_at(by, len, &g, over), Entered::No, "{by:?} {over:?}");
            }
            let g = moved_generator(0.0, by);
            assert_eq!(enters_at(by, len, &g, [0.0, 0.01]), Entered::Yes, "{by:?}");
            // across the turn at the height of the centre, up to the middle and past it
            let to = Point3::new(10.0, 0.0, 0.0) + by;
            let across = Curve::Line(scx_curve::Line::new(to, Vec3::Y).unwrap());
            for (over, want) in [
                ([-3.0, 0.0], Entered::Yes),
                ([0.0, 3.0], Entered::Yes),
                ([-3.0, 3.0], Entered::Yes),
                ([-3.0, -1e-6], Entered::No),
                ([1e-6, 3.0], Entered::No),
            ] {
                let got = enters_at(by, len, &across, over);
                assert_eq!(got, want, "{by:?} {over:?}");
            }
        }
        let by = Vec3::new(0.0, 1e8, 0.0);
        for (aside, want) in [(1e-6, Entered::No), (0.0, Entered::Undecided)] {
            let g = moved_generator(aside, by);
            for over in [[0.0, 0.01], [0.0, 0.004], [0.004, 0.01]] {
                assert_eq!(enters_at(by, len, &g, over), want, "{aside} {over:?}");
            }
        }
        let to = Point3::new(10.0, 0.0, 0.0) + by;
        let across = Curve::Line(scx_curve::Line::new(to, Vec3::Y).unwrap());
        assert_eq!(enters_at(by, len, &across, [-3.0, 3.0]), Entered::Yes);
    }

    /// A line across the axis is at every turn's edge there and in none: only where it runs
    /// out along the middle does it enter.
    #[test]
    fn a_line_through_the_axis_enters_by_its_far_side_alone() {
        let line = |x: f64, y: f64| {
            let axis = Point3::new(0.0, 0.0, 0.0);
            Curve::Line(scx_curve::Line::new(axis, Vec3::new(x, y, 0.0)).unwrap())
        };
        assert_eq!(enters(5.0, &line(0.0, 1.0), [-9.0, 9.0]), Entered::No);
        assert_eq!(enters(5.0, &line(1.0, 0.0), [-9.0, 0.0]), Entered::No);
        assert_eq!(enters(5.0, &line(1.0, 0.0), [-9.0, 9.0]), Entered::Yes);
    }
}
