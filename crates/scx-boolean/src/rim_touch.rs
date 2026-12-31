// Written for solidcorex. Apache-2.0.
//! A seam's crossing of a cap past the rim where its wall's touch ends (PF7776).
//!
//! Two walls whose lens is thinner than the resolution are one touch, and every operation leaves the
//! lens out. Where a slanted cap ends one of them, the other wall meets that cap at the cap's own rim,
//! for the rim is where the touch ends (PF6397, `faceface::along_a_touch`). A seam of the other wall on
//! the line they touch along does the same: it runs along the capped wall, and leaves it at the rim. But it
//! crosses the cap's plane past the rim, by the lens's depth over the sine of the cap's angle to the wall:
//! two rods of radius 5 sunk 5e-6, one capped at 73 degrees, 1.7e-5 from the rim. Under the resolution
//! that crossing merges with the rim's point. Past it the two stood as two places, and the cap was cut open
//! between them: the two rods joined there into one solid, or no body closed at all.
//!
//! So such a crossing is no place of its own, however far along the seam it stands, and is taken out of
//! the merged points. The rim's point on the seam stays, and says where the seam leaves the wall.
//!
//! That holds where the cap closes the lens on its rim, and is asked of one shape alone ([`Rod`]): two
//! cylinders with parallel axes, each outside the other, and a flat cap whose whole boundary is the one
//! wall's edge. Such a cap lies inside its wall, so its section with the other wall lies in the lens and runs from rim to
//! rim. A flange that hangs over a post's side meets the post at a rim too, but lies outside the post: a rod
//! beside the post crosses it all the way round, and the crossing of the rod's seam is a corner of that cut.
//!
//! There the touch is what does not stand ([`beside_a_shelf`], PF8128): a rod a hair off the post, its seam on the
//! line nearest it. The seam's touch on the rim and its crossing of the slanted flange stand apart along the seam, by the gap over the
//! sine of the flange's angle to the wall, and the cut goes through the crossing alone. Held at both, the seam's piece between them hung in the
//! air. What is done depends on what the operation makes of the gap:
//!
//! - a union closes a crevice, a void with a solid on either side ([`between_solids`]). The cut ends where the closed
//!   crevice does, either side, and the crossing between lies inside it: the crossing is taken out, and kept in
//!   [`Interference::shut`], for the passes of stage 4 that would make it again. Where the seam meets the rim without
//!   touching it (both walls' seams a hair beside the line, to one side), it is taken out only once the crevice is closed;
//! - anywhere else the walls stay two that no face of the result joins, so the touch is taken out, and the seam's run
//!   along the wall with it: in a subtraction or an intersection, and in a union too where the gap is no void (a rod
//!   beside a groove, in the grooved block's own material).

use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{self, Contact, Intersection, ThinLens};
use scx_surface::{Aim, Closed, GapError, Short, Surface, curve_surface_gap};

use crate::boolean::Interference;
use crate::contact::On;
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::points::Point;

/// How the closed form reads two walls: how they touch, or not at all, or anything else.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Walls {
    /// They touch along the curves given, or at points alone where there are none, and cross nowhere.
    Touch(Vec<(Curve, Extent1d)>),
    /// They meet nowhere.
    Apart,
    /// They cross, or the closed form does not say.
    Other,
}

/// How the face `w` of `side` and the face `g` of the other meet over their boxes, by their closed form
/// under `lens`.
///
/// # Errors
///
/// The budget spent.
pub(crate) fn walls(
    ops: Operands<'_>,
    side: Side,
    (w, we): (Face<'_>, &Extent2d),
    (g, ge): (Face<'_>, &Extent2d),
    lens: ThinLens,
    budget: &mut Budget,
) -> Result<Walls, BooleanError> {
    budget.charge(1)?;
    let [(a, ae), (b, be)] = match side {
        Side::A => [(w, we), (g, ge)],
        Side::B => [(g, ge), (w, we)],
    };
    // A ring torus and a rod as their pair is read (PF5039): a union takes a dip that storing its
    // numbers can have made as the touch it was placed as.
    let ring = [a, b]
        .iter()
        .any(|f| matches!(f.surface(), Surface::Torus(_)));
    let places = if ring && lens == ThinLens::Cross {
        analytic::Places::Rounded {
            capture: ops.a.resolution().capture(),
        }
    } else {
        analytic::Places::AsStored
    };
    let met = ops.closed_form_lens(
        [a.surface(), b.surface()],
        [ae, be],
        a.accuracy(),
        b.accuracy(),
        // which way the walls face and no more: a plane's rims are not asked for here
        analytic::Rims {
            facing: crate::geom::facing([a, b]),
            ..analytic::Rims::default()
        },
        (lens, places),
        analytic::Beyond::default(),
    )?;
    Ok(match met {
        Closed::Solved(met) => read(met),
        _ => Walls::Other,
    })
}

/// What a closed form's answer says of two walls. A crossing shorter than the tolerance is given as a point,
/// `Transversal`, and is a crossing all the same.
fn read(met: Intersection) -> Walls {
    match met {
        Intersection::Empty => Walls::Apart,
        Intersection::Pieces { curves, points } => {
            let contacts =
                (curves.iter().map(|c| c.contact)).chain(points.iter().map(|p| p.contact));
            if curves.is_empty() && points.is_empty() {
                Walls::Apart
            } else if contacts.into_iter().all(|c| c == Contact::Tangent) {
                Walls::Touch(curves.into_iter().map(|c| (c.curve, c.span)).collect())
            } else {
                Walls::Other
            }
        }
        _ => Walls::Other,
    }
}

/// What `p` is on, on `side`.
fn on(p: &Point, side: Side) -> &[On] {
    let [a, b] = &p.on;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// Where the merged point `p` is on the edge `e` of `side`, by the edge's parameter.
fn along(p: &Point, side: Side, e: Edge<'_>) -> Option<f64> {
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return None;
    };
    let [v0, v1] = e.ends();
    on(p, side).iter().find_map(|o| match *o {
        On::Edge { edge, t } => (edge == e.id()).then_some(t),
        // a closed edge's one vertex is at both its ends
        On::Vertex(v) if v0 != v1 && v == v0 => Some(interval.min()),
        On::Vertex(v) if v0 != v1 && v == v1 => Some(interval.max()),
        On::Vertex(_) | On::Face { .. } => None,
    })
}

/// Takes out of `found`'s points each crossing of an edge with a cap that the rim's own point on that edge
/// stands for (module docs). Such a crossing `p` is of one edge `e` with one cap of a [`Rod`] or its rim, and
///
/// - another point `q` of `e`, a touch, is on the rim, no other point of `e` between them;
/// - `e` lies all the way from `q` to `p` on the capped wall `w`, read by stage 2 within its reach;
/// - `e` is a seam of one wall `g`, used once each way, and `w` and `g` are two rods side by side;
/// - `w` and `g` touch along a line that holds the whole piece, and cross nowhere, by the closed form;
/// - no other point of `g` is inside the cap: the section leaves it over the rim at both ends.
///
/// Where the face is a shelf round the wall and no cap, the touch goes in place of the crossing, or the crossing where
/// the operation closes the gap ([`beside_a_shelf`], [`between_solids`]).
///
/// # Errors
///
/// The budget spent or a stop asked.
// perf: one pass over the points for each point where one edge alone crosses a face or a rim; a closed form for each
// face at that edge only where the edge lies on the wall there and has a point on the rim.
pub(crate) fn fold(
    ops: Operands<'_>,
    found: &mut Interference,
    lens: ThinLens,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if found.spans.is_empty() {
        return Ok(());
    }
    let mut gone = Vec::with_capacity(found.points.len());
    let mut shut: Vec<(Point, [FaceId; 2])> = Vec::new();
    let mut off: Vec<(usize, Side, EdgeId, FaceId)> = Vec::new();
    for (i, p) in found.points.iter().enumerate() {
        stop.check()?;
        let mut stands = false;
        for side in Side::BOTH {
            let ([On::Edge { edge, t }], [far]) = (on(p, side), on(p, side.other())) else {
                continue;
            };
            if !p.tangent
                && stands_past_a_rim(ops, found, (i, side), (*edge, *t), *far, lens, budget)?
            {
                stands = true;
                break;
            }
            if !p.tangent
                && let Some((j, [w, g])) =
                    beside_a_shelf(ops, found, (i, side), (*edge, *t), *far, budget, stop)?
            {
                let walls = match side {
                    Side::A => [g, w],
                    Side::B => [w, g],
                };
                if lens == ThinLens::Cross
                    && between_solids(ops, found.pinch, walls, lens, budget, stop)?
                {
                    shut.push((p.clone(), walls));
                    // where the neighbour is no touch, as where both walls' seams meet beside the line, no other
                    // point cuts the section at the seam in the pass over the tangent answer: there the crossing
                    // stays until the crevice is closed (`shut`)
                    stands = found.points.get(j).is_some_and(|q| q.tangent);
                    break;
                }
                off.push((j, side, *edge, w));
            }
        }
        gone.push(stands);
    }
    // the touches a gap leaves, with the seam's run beside the wall (`beside_a_shelf`)
    for &(j, side, e, w) in &off {
        if let Some(gone) = gone.get_mut(j) {
            *gone = true;
        }
        found
            .spans
            .retain(|x| (x.side, x.edge, x.face) != (side, e, w));
    }
    found.shut = shut;
    let mut gone = gone.into_iter();
    found.points.retain(|_| !gone.next().unwrap_or(false));
    Ok(())
}

/// Whether the gap between the cylinders `walls` (`a`'s, then `b`'s) is a crevice the selection `pinch` closes: they
/// touch along a line, and the cell between them there is a void with a solid on either side ([`crate::mouth`]). A rod
/// beside a groove's wall has the groove's own material between them, and no crevice.
///
/// # Errors
///
/// The budget spent or a stop asked, and a foot's errors.
fn between_solids(
    ops: Operands<'_>,
    pinch: Option<crate::mouth::Pinch>,
    [a, b]: [FaceId; 2],
    lens: ThinLens,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(pinch), Some(a), Some(b)) = (pinch, ops.a.face(a), ops.b.face(b)) else {
        return Ok(false);
    };
    let (Some(ae), Some(be)) = (a.uv_box(), b.uv_box()) else {
        return Ok(false);
    };
    let Walls::Touch(along) = walls(ops, Side::A, (a, &ae), (b, &be), lens, budget)? else {
        return Ok(false);
    };
    let Some((line, t)) = along.first() else {
        return Ok(false);
    };
    crate::mouth::is_crevice(ops, pinch, [a, b], line.point(t.mid()), budget, stop)
}

/// Whether the point `i` of `found`, where the edge `e` of `side` at `t` crosses `far` of the other side alone,
/// is the end of a touch that a rim's point stands for ([`fold`]).
fn stands_past_a_rim(
    ops: Operands<'_>,
    found: &Interference,
    (i, side): (usize, Side),
    (e, t): (EdgeId, f64),
    far: On,
    lens: ThinLens,
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let (own, other) = (ops.of(side), ops.of(side.other()));
    let Some(ed) = own.edge(e) else {
        return Ok(false);
    };
    let Some(g) = seam_of(ed).and_then(|g| own.face(g)) else {
        return Ok(false);
    };
    // the caps the crossing is on: a face, or those a rim bounds
    let caps: Vec<FaceId> = match far {
        On::Face { face, .. } => vec![face],
        On::Edge { edge, .. } => (other.edge(edge).iter())
            .flat_map(|r| r.fins())
            .map(|fin| fin.face)
            .collect(),
        On::Vertex(_) => return Ok(false),
    };
    let rods: Vec<Rod<'_>> = (caps.iter().filter_map(|&f| other.face(f)))
        .filter_map(|cap| Rod::capped(ops, side.other(), cap))
        .filter(|rod| {
            side_by_side(
                rod.wall,
                g,
                ops.coincidence(rod.wall.accuracy(), g.accuracy()),
            )
        })
        .collect();
    if rods.is_empty() {
        return Ok(false);
    }
    let next = neighbours(found, (i, side), ed, t);
    let next = (next.into_iter().flatten()).filter_map(|(s, j)| Some((s, found.points.get(j)?)));
    for (s, q) in next.filter(|(_, q)| q.tangent) {
        for rod in &rods {
            let Some(rim) = rod.rim_at(ops, side.other(), q) else {
                continue;
            };
            let (lo, hi) = (s.min(t), s.max(t));
            let Some(span) = found.spans.iter().find(|x| {
                (x.side, x.edge, x.face) == (side, e, rod.wall.id())
                    && !x.ranged
                    && x.t.min() <= lo
                    && hi <= x.t.max()
            }) else {
                continue;
            };
            let closes = !(found.points.iter().enumerate())
                .any(|(j, x)| j != i && within(ops, x, side, g.id(), rod.cap.id()));
            if closes
                && touch_along(
                    ops,
                    side,
                    (ed, s, [lo, hi]),
                    g,
                    (rod.wall, rim, span.read),
                    lens,
                    budget,
                )?
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether `p` is one of the crossings `shut` holds, between two walls that `closed` says a union's crevice closes.
pub(crate) fn is_shut(
    shut: &[(Point, [FaceId; 2])],
    p: &Point,
    closed: impl Fn(&[FaceId; 2]) -> bool,
    zone: f64,
) -> bool {
    shut.iter().any(|(q, walls)| {
        closed(walls) && q.at.distance(p.at) <= zone + q.gap && crate::faceface::shares_edge(p, q)
    })
}

/// Takes the crossings of [`Interference::shut`] out of `found`'s points, where [`fold`] left them or a pass over the
/// tangent answer made them again ([`is_shut`]).
pub(crate) fn shut(found: &mut Interference, closed: impl Fn(&[FaceId; 2]) -> bool, zone: f64) {
    let crossings = &found.shut;
    (found.points).retain(|p| p.tangent || !is_shut(crossings, p, &closed, zone));
}

/// Whether the point `i` of `found`, where the edge `e` of `side` at `t` crosses the face `far` of the other alone, is a
/// corner of a shelf's cut (module docs): `e` is a rod's seam, the point next to it on `e` is a touch on a rim of that
/// face, the wall across the rim is a cylinder the rod stands beside and apart from, and `e` stays within the reach of
/// that wall's surface from the one point to the other, past the wall's end. The touch's index, the wall and the rod's.
///
/// # Errors
///
/// The budget spent or a stop asked.
fn beside_a_shelf(
    ops: Operands<'_>,
    found: &Interference,
    (i, side): (usize, Side),
    (e, t): (EdgeId, f64),
    far: On,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, [FaceId; 2])>, BooleanError> {
    let (own, other) = (ops.of(side), ops.of(side.other()));
    let On::Face { face: shelf, .. } = far else {
        return Ok(None);
    };
    let Some(ed) = own.edge(e) else {
        return Ok(None);
    };
    let Some(g) = seam_of(ed).and_then(|g| own.face(g)) else {
        return Ok(None);
    };
    if !matches!(g.surface(), Surface::Cylinder(_)) {
        return Ok(None);
    }
    for next in neighbours(found, (i, side), ed, t).into_iter().flatten() {
        let (s, j) = next;
        // a touch by the span asked for below, marked so or not: where both walls' seams meet it is not
        let Some(q) = found.points.get(j) else {
            continue;
        };
        // the seam alone, in its own inside
        if !matches!(on(q, side), [On::Edge { .. }]) {
            continue;
        }
        // the shelf's rims there: one, or those at a corner of it, as where the wall's own seam ends
        let rims = |o: &On| match *o {
            On::Edge { edge, .. } => other.edge(edge).into_iter().collect(),
            On::Vertex(v) => (other.face(shelf).iter())
                .flat_map(|f| f.uses())
                .map(scx_brep::Use::edge)
                .filter(|r| r.ends().contains(&v))
                .collect::<Vec<_>>(),
            On::Face { .. } => Vec::new(),
        };
        let walls = (on(q, side.other()).iter()).flat_map(rims).filter_map(|r| {
            match r.fins().collect::<Vec<_>>().as_slice() {
                [x, y] if x.face == shelf && y.face != shelf => Some(y.face),
                [x, y] if y.face == shelf && x.face != shelf => Some(x.face),
                _ => None,
            }
        });
        for w in walls {
            let Some(w) = other.face(w) else { continue };
            let (lo, hi) = (s.min(t), s.max(t));
            let lies = found.spans.iter().any(|x| {
                (x.side, x.edge, x.face) == (side, e, w.id())
                    && !x.ranged
                    && x.t.min() <= s
                    && s <= x.t.max()
            });
            if lies && apart(ed, g, w) && beside_all_along(ops, (ed, [lo, hi]), g, w, budget, stop)?
            {
                return Ok(Some((j, [w.id(), g.id()])));
            }
        }
    }
    Ok(None)
}

/// Whether the piece of `ed`, on `g`, over `[lo, hi]` is within the reach of the wall `w`'s surface, past the
/// wall's end too.
fn beside_all_along(
    ops: Operands<'_>,
    (ed, [lo, hi]): (Edge<'_>, [f64; 2]),
    g: Face<'_>,
    w: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (EdgeShape::Curve { curve, .. }, Some(t)) = (ed.shape(), Extent1d::new(lo, hi)) else {
        return Ok(false);
    };
    let reach = ops.coincidence(g.accuracy(), w.accuracy());
    match curve_surface_gap(curve, &t, w.surface(), Aim::Against(reach), budget, stop) {
        Ok(gap) => Ok(gap.exceeds(reach) == Some(false)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(BooleanError::Cancelled),
        Err(_) => Ok(false),
    }
}

/// The points of the edge `ed` next to the point `i` at `t`, below it and above, by parameter and index.
fn neighbours(
    found: &Interference,
    (i, side): (usize, Side),
    ed: Edge<'_>,
    t: f64,
) -> [Option<(f64, usize)>; 2] {
    let [mut below, mut above]: [Option<(f64, usize)>; 2] = [None, None];
    for (j, q) in found.points.iter().enumerate() {
        let Some(s) = (j != i).then(|| along(q, side, ed)).flatten() else {
            continue;
        };
        if s <= t && below.is_none_or(|(x, _)| s > x) {
            below = Some((s, j));
        } else if s > t && above.is_none_or(|(x, _)| s < x) {
            above = Some((s, j));
        }
    }
    [below, above]
}

/// Whether the cylinder `g`, whose seam is `ed`, stands beside the cylinder `w` and apart from it over the whole seam:
/// the least distance of its axis from `w`'s is past the radii's sum. The axis runs along with the seam, so its distance
/// from the other axis squared is a parabola in the seam's parameter, least at its vertex or at an end.
fn apart(ed: Edge<'_>, g: Face<'_>, w: Face<'_>) -> bool {
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (w.surface(), g.surface()) else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = ed.shape()
    else {
        return false;
    };
    let (z, along) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let axis = |t: f64| {
        let from = line.point(t) - b.frame().origin();
        (b.frame().origin() + along * from.dot(along) - a.frame().origin()).cross(z)
    };
    let (from, to) = (axis(interval.min()), axis(interval.max()));
    let run = to - from;
    let square = run.dot(run);
    let least = if square > 0.0 {
        (-from.dot(run) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (from + run * least).length() > a.radius().mm() + b.radius().mm()
}

/// The face `ed` is a seam of: its two uses are that face's, one each way. An open wall's free edge has one use,
/// and is where the wall ends.
pub(crate) fn seam_of(ed: Edge<'_>) -> Option<FaceId> {
    // perf: an edge with a third use is no seam, however many more it has
    match ed.fins().take(3).collect::<Vec<_>>().as_slice() {
        [x, y] if x.face == y.face && x.sense != y.sense => Some(x.face),
        _ => None,
    }
}

/// Whether the point `x` is on the face `g` of `side`, or its boundary, and inside the face `cap` of the other:
/// not on the cap's own boundary.
fn within(ops: Operands<'_>, x: &Point, side: Side, g: FaceId, cap: FaceId) -> bool {
    let own = ops.of(side);
    let bounds = |e: Edge<'_>| e.fins().any(|fin| fin.face == g);
    let of_g = on(x, side).iter().any(|o| match *o {
        On::Face { face, .. } => face == g,
        On::Edge { edge, .. } => own.edge(edge).is_some_and(bounds),
        On::Vertex(v) => {
            (own.face(g)).is_some_and(|f| f.uses().any(|u| u.edge().ends().contains(&v)))
        }
    });
    of_g && (on(x, side.other()).iter()).any(|o| matches!(*o, On::Face { face, .. } if face == cap))
}

/// A cylinder's wall and a flat cap that ends it: every edge of the cap's one loop has two uses, the cap's and that wall's, so the cap is the whole of its plane inside the wall.
#[derive(Clone, Copy)]
struct Rod<'a> {
    cap: Face<'a>,
    wall: Face<'a>,
}

impl<'a> Rod<'a> {
    /// The rod of `side` that `cap` ends.
    fn capped(ops: Operands<'a>, side: Side, cap: Face<'a>) -> Option<Self> {
        if !matches!(cap.surface(), Surface::Plane(_)) || cap.loops().count() != 1 {
            return None;
        }
        // each edge has two uses, the cap's and the one wall's: a free edge has no wall across it, and the cap
        // may go on past the wall there
        let mut wall = None;
        for r in cap.uses().map(scx_brep::Use::edge) {
            let across = match r.fins().collect::<Vec<_>>().as_slice() {
                [x, y] if x.face == cap.id() && y.face != cap.id() => y.face,
                [x, y] if y.face == cap.id() && x.face != cap.id() => x.face,
                _ => return None,
            };
            if *wall.get_or_insert(across) != across {
                return None;
            }
        }
        let wall = wall?;
        let wall = ops.of(side).face(wall)?;
        matches!(wall.surface(), Surface::Cylinder(_)).then_some(Self { cap, wall })
    }

    /// The rim's own point that `q` is, `None` where `q` is not on the rim.
    fn rim_at(&self, ops: Operands<'_>, side: Side, q: &Point) -> Option<Point3> {
        let rims = || self.cap.uses().map(scx_brep::Use::edge);
        on(q, side).iter().find_map(|o| match *o {
            On::Edge { edge, t } => match rims().find(|r| r.id() == edge)?.shape() {
                EdgeShape::Curve { curve, .. } => Some(curve.point(t)),
                EdgeShape::Collapsed => None,
            },
            On::Vertex(v) if rims().any(|r| r.ends().contains(&v)) => {
                ops.of(side).vertex(v).map(scx_brep::Vertex::point)
            }
            On::Vertex(_) | On::Face { .. } => None,
        })
    }
}

/// Whether the cylinders `w` and `g` lie outside one another: their axes stand about the sum of the radii apart,
/// not the difference, as a rod's in a bore do. Whether the axes are parallel is the closed form's to say.
fn side_by_side(w: Face<'_>, g: Face<'_>, reach: f64) -> bool {
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (w.surface(), g.surface()) else {
        return false;
    };
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let apart = b.frame().origin() - a.frame().origin();
    let off = apart.cross(a.frame().z().into()).length();
    // told from the difference by the smaller radius
    ra.min(rb) > 4.0 * reach && off > ra.max(rb)
}

/// Whether `g` of `side` and the other side's wall `w` touch along a line that holds the edge's whole piece over
/// `[lo, hi]`, and cross nowhere, over `w`'s box grown to hold the piece. `rim` is the rim's own point at the
/// piece's end `s`.
///
/// The merged point there may stand off both: the edge's point at `s` and the rim's are each within a
/// reach of it, `read` of the span and the pair's. Farther apart they are not shown to be one place, and nothing is
/// taken out. The rim's point is on `w`'s boundary, so every point of the piece is
/// within twice its distance from there, and the reach, of `w`'s box along `w` (`faceface::along_a_touch`).
fn touch_along(
    ops: Operands<'_>,
    side: Side,
    (ed, s, [lo, hi]): (Edge<'_>, f64, [f64; 2]),
    g: Face<'_>,
    (w, rim, read): (Face<'_>, Point3, f64),
    lens: ThinLens,
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(false);
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), w.accuracy());
    let off = curve.point(s).distance(rim);
    if off.is_nan() || off > reach + read {
        return Ok(false);
    }
    // from the rim's own point, so the offset between the two is counted
    let grown = Extent1d::new(lo, hi)
        .and_then(|t| crate::faceface::farthest(curve, t, rim))
        .zip(w.uv_box())
        .and_then(|(far, b)| scx_surface::grown_to_hold(w.surface(), b, 2.0 * far + reach));
    let (Some(we), Some(ge)) = (grown, g.uv_box()) else {
        return Ok(false);
    };
    let Walls::Touch(along) = walls(ops, side, (g, &ge), (w, &we), lens, budget)? else {
        return Ok(false);
    };
    let ends = [curve.point(lo), curve.point(hi)];
    Ok(along.iter().any(|(c, t)| {
        let Curve::Line(line) = c else {
            return false;
        };
        // the line's parameter is the length along it
        let (from, to) = (line.point(t.min()), line.point(t.max()));
        let long = from.distance(to);
        long > 0.0
            && ends.iter().all(|&p| {
                let x = (p - from).dot(to - from) / long;
                -reach <= x && x <= long + reach
            })
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line;
    use scx_num::vector3d::Vec3;
    use scx_ssi::analytic::{IntersectionCurve, IntersectionPoint};

    fn pieces(curves: &[Contact], points: &[Contact]) -> Walls {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let span = Extent1d::new(0.0, 1.0).unwrap();
        read(Intersection::Pieces {
            curves: (curves.iter())
                .map(|&c| IntersectionCurve::new(line.clone(), span, c))
                .collect(),
            points: (points.iter())
                .map(|&contact| IntersectionPoint {
                    point: Point3::ORIGIN,
                    contact,
                    narrow: false,
                })
                .collect(),
        })
    }

    /// A crossing shorter than the tolerance comes back as a point, and is no touch, alone or beside one.
    #[test]
    fn a_crossing_given_as_a_point_is_no_touch() {
        use Contact::{Tangent, Transversal};
        assert_eq!(pieces(&[], &[Transversal]), Walls::Other);
        assert_eq!(pieces(&[], &[Tangent, Transversal]), Walls::Other);
        assert_eq!(pieces(&[Tangent], &[Transversal]), Walls::Other);
        assert_eq!(pieces(&[Tangent, Transversal], &[]), Walls::Other);
        assert_eq!(pieces(&[], &[]), Walls::Apart);
        assert!(matches!(pieces(&[Tangent], &[Tangent]), Walls::Touch(c) if c.len() == 1));
        // points alone name no line that could hold an edge's piece
        assert!(matches!(pieces(&[], &[Tangent]), Walls::Touch(c) if c.is_empty()));
    }
}
