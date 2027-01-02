// Written for solidcorex. Apache-2.0.
//! An edge's touch on a face that rolls onto the edge's own wall along its rim (PF12252).
//!
//! An edge on that wall that crosses the rim touches the face there. The face leaves the wall so slowly
//! that the edge is within the reach of it for a stretch to either side (7e-3 mm for a round of radius 8
//! and a rim that leans 0.06 to the edge), and the touch is found somewhere on that stretch: the last
//! digits of the fitted net say where. Farther from the rim than the reach it was a point inside the face,
//! and the rim was cut nowhere. A post's seam under such a rim split its wall, the rim did not split with
//! it, and a loop of the wall was lost.
//!
//! The edge and the rim cross at an angle, so that place is well known. The two curves are searched for it
//! ([`Curve::meetings_under`], as the pin splits every pair of edges that meet, `split_proto_edge_pairs`),
//! and the touch becomes a contact of the two edges there. It stays where it was found unless all of this
//! holds ([`crossing_of`]):
//!
//! - **The crossing is the nearest one** to the touch, by distance and not by parameter, of all with the
//!   rims that lie on a wall of the edge, and nothing names it. A contact of the edge with a rim of the
//!   face, or a corner, that is as near says itself what is there. Two as near as each other are no answer.
//! - **The rim lies on a wall of the edge at that very place**, not somewhere along it ([`holds`]).
//! - **The way between the two is on the face.** The edge is proved within the reach of the surface over
//!   it, and that rim alone bounds the face about it ([`about_rim`]): no hole or other edge comes between.
//! - **No touch of its own shows on the way.** The edge's gap to the surface, with its sign, has one rate at
//!   each place, no corner ([`one_rate`]), and is proved to bend one way over the whole way. So nowhere on
//!   the way is it more than a 64th of the reach below the gap at the crossing ([`one_place`]). The 64th is
//!   chosen. A ridge that dips to the face past its rim, or an edge with a corner between two touches, has a
//!   touch of its own.
//!
//! Doubt is no proof: the touch then stays. The result owes what the sampled searches owe where a crossing
//! they found moves the touch or keeps it from moving; where they find none the touch is as it was found.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Edge, EdgeId, EdgeShape, Face};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, SurfaceError};

use crate::contact::{Contact, Found, Member, On, Parts, Sampling, Scanned, Touched};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::past_rim::{Lain, Places, about_rim, length, runs_on, square};

/// The entries read between two looks at the stop.
const BLOCK: usize = 64;

/// The most parts of a net one enclosure is read from.
const PARTS: usize = 16;

/// Puts each touch of an edge inside a face that is the edge's crossing of the face's rim (the module's
/// doc) there. Every touch is read against the contacts as they were found, and two that would name one
/// crossing both stay, so no order of the contacts or of a face's edges decides.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
// perf: nothing without an edge's touch inside a face; with one, a pass over the contacts and spans, and
// per touch a look at the spans of each edge of the face. Only for a rim on a wall of the edge a search of
// the two curves, and for the nearest crossing the proofs.
pub(crate) fn touches_at_rims(
    ops: Operands<'_>,
    touched: &Touched,
    found: &mut Found,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut scanned = Scanned::default();
    let mut places: Option<Places> = None;
    let mut moved: Vec<(usize, Contact)> = Vec::new();
    for (i, c) in found.contacts.iter().enumerate() {
        if i % BLOCK == 0 {
            stop.check()?;
        }
        scanned.pass(1, budget)?;
        let Some(touch) = Touch::of(c) else {
            continue;
        };
        let parts = match touch.theirs.on {
            On::Face { face, .. } => touched.parts(touch.side.other(), face),
            _ => None,
        };
        let Some(parts) = parts else {
            continue;
        };
        let places = match &mut places {
            Some(p) => p,
            none => none.insert(Places::of(
                &found.contacts,
                &found.spans,
                &mut scanned,
                budget,
                stop,
            )?),
        };
        if let Some(to) = crossing_of(
            ops,
            &touch,
            parts,
            (&found.contacts, places),
            sampling,
            &mut scanned,
            budget,
            stop,
        )? {
            moved.push((i, to));
        }
    }
    for (i, to) in apart_only(moved, &mut scanned, budget, stop)? {
        if let Some(c) = found.contacts.get_mut(i) {
            *c = to;
        }
    }
    Ok(())
}

/// `moved` less every one that names the crossing another names too: the same two edges, no farther apart
/// than their coincidence. Neither is taken, as nothing tells which of the two touches the crossing is.
fn apart_only(
    moved: Vec<(usize, Contact)>,
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, Contact)>, BooleanError> {
    let mut by_edges: BTreeMap<[Option<EdgeId>; 2], Vec<usize>> = BTreeMap::new();
    for (k, (_, c)) in moved.iter().enumerate() {
        let edges = c.members.map(|m| match m.on {
            On::Edge { edge, .. } => Some(edge),
            _ => None,
        });
        by_edges.entry(edges).or_default().push(k);
    }
    let mut doubled = BTreeSet::new();
    for same in by_edges.values().filter(|x| x.len() > 1) {
        for (n, &x) in same.iter().enumerate() {
            stop.check()?;
            scanned.pass(same.len(), budget)?;
            for &y in same.iter().skip(n + 1) {
                if let (Some((_, a)), Some((_, b))) = (moved.get(x), moved.get(y))
                    && a.mid().distance(b.mid()) <= a.reach.max(b.reach)
                {
                    doubled.extend([x, y]);
                }
            }
        }
    }
    let kept = moved.into_iter().enumerate();
    Ok(kept
        .filter(|(k, _)| !doubled.contains(k))
        .map(|(_, x)| x)
        .collect())
}

/// An edge's touch inside a face.
pub(crate) struct Touch<'c> {
    /// The contact.
    pub(crate) contact: &'c Contact,
    /// The edge's side.
    pub(crate) side: Side,
    /// The edge's member, then the face's.
    pub(crate) mine: Member,
    pub(crate) theirs: Member,
}

impl<'c> Touch<'c> {
    /// `contact` as one, where it is.
    pub(crate) fn of(contact: &'c Contact) -> Option<Self> {
        let [a, b] = contact.members;
        let (side, mine, theirs) = match (a.on, b.on) {
            (On::Edge { .. }, On::Face { .. }) => (Side::A, a, b),
            (On::Face { .. }, On::Edge { .. }) => (Side::B, b, a),
            _ => return None,
        };
        contact.tangent.then_some(Self {
            contact,
            side,
            mine,
            theirs,
        })
    }
}

/// A place where the edge comes to the face's rim: how far from the touch, and the crossing there where
/// nothing names it.
struct Place<'b> {
    far: f64,
    open: Option<Crossing<'b>>,
}

/// An edge's crossing of a rim: the edge's parameter, the rim, and its own.
struct Crossing<'b> {
    te: f64,
    rim: Edge<'b>,
    tg: f64,
}

/// The crossing of the touching edge with a rim of the face that `touch` is, as a contact of the two edges,
/// or `None` where the touch stays (the module's doc). `parts` are the face's own, in any order.
///
/// Where the searches find a crossing, what the sampled ones owe is owed whatever comes of it, as each may
/// have a say in which is nearest. Where every search misses, the touch stays as it was found and nothing
/// more is owed.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn crossing_of(
    ops: Operands<'_>,
    touch: &Touch<'_>,
    parts: &Parts,
    (contacts, places): (&[Contact], &Places),
    sampling: &mut Sampling,
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let (side, fside) = (touch.side, touch.side.other());
    let (On::Edge { edge, t }, On::Face { face, uv }) = (touch.mine.on, touch.theirs.on) else {
        return Ok(None);
    };
    let (Some(ed), Some(fc)) = (ops.of(side).edge(edge), ops.of(fside).face(face)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(None);
    };
    let at = curve.point(t);
    let mut all: Vec<Place<'_>> = Vec::new();
    // what the sampled searches owe, each with its rim
    let mut searched: Vec<(Owed, EdgeId)> = Vec::new();
    let mut along = false;
    for &g in &parts.edges {
        stop.check()?;
        scanned.pass(1, budget)?;
        let Some(rim) = ops.of(fside).edge(g) else {
            continue;
        };
        if !on_wall(
            ed,
            places.of_edge((fside, g)).0,
            |_| true,
            scanned,
            budget,
            stop,
        )? {
            continue;
        }
        let Some((met, owed)) = meetings(ops, ed, rim, sampling.proofs(), budget, stop)? else {
            return Ok(None);
        };
        searched.extend(owed.map(|owed| (owed, g)));
        let Some(met) = met else {
            along = true;
            break;
        };
        for (te, tg) in met {
            let p = curve.point(te);
            all.push(Place {
                far: p.distance(at),
                open: Some(Crossing { te, rim, tg }),
            });
        }
    }
    // searches that find nothing decide nothing: the touch stays as it was found, and owes no more for them
    if all.is_empty() && !along {
        return Ok(None);
    }
    // what they find moves the touch or keeps it from moving, and either rests on every one of them
    for (owed, g) in searched {
        sampling.owe(owed, [(side, edge), (fside, g)], ops);
    }
    if along {
        return Ok(None);
    }
    // what is named of the edge on the face's rims, and its corners
    let own = places.of_edge((side, edge)).1;
    for block in own.chunks(BLOCK) {
        stop.check()?;
        scanned.pass(
            block.len() * (parts.edges.len() + parts.vertices.len()),
            budget,
        )?;
        for c in block.iter().filter_map(|x| contacts.get(x.1)) {
            let theirs = match side {
                Side::A => c.members[1].on,
                Side::B => c.members[0].on,
            };
            let named = match theirs {
                On::Edge { edge, .. } => parts.edges.contains(&edge),
                On::Vertex(v) => parts.vertices.contains(&v),
                On::Face { .. } => false,
            };
            if named {
                all.push(Place {
                    far: c.mid().distance(at),
                    open: None,
                });
            }
        }
    }

    let Some(x) = nearest(ops, ed, all) else {
        return Ok(None);
    };
    let r = ops.coincidence(recorded(ed.accuracy()), recorded(x.rim.accuracy()));
    let (
        EdgeShape::Curve {
            curve: gc,
            interval: gi,
        },
        pe,
    ) = (x.rim.shape(), curve.point(x.te))
    else {
        return Ok(None);
    };
    let pg = gc.point(x.tg);
    let at_end = |c: &Curve, over: &Extent1d, p: Point3| {
        [over.min(), over.max()]
            .into_iter()
            .any(|x| c.point(x).distance(p) <= r)
    };
    let (reach, way) = (touch.contact.reach, [x.te, t]);
    if at_end(curve, interval, pe)
        || at_end(gc, gi, pg)
        || !on_wall(
            ed,
            places.of_edge((fside, x.rim.id())).0,
            |s| holds(gc, x.tg, r, s),
            scanned,
            budget,
            stop,
        )?
        || !runs_on(curve, way, fc.surface(), reach, budget, stop)?
    {
        return Ok(None);
    }
    let about = about_rim(
        ops,
        (fside, fc),
        (curve, way),
        (x.rim, x.tg),
        [r, reach],
        scanned,
        budget,
        stop,
    )?;
    if !about.is_some_and(|a| a.crosses())
        || !one_place(curve, way, fc, uv, [r, reach], budget, stop)?
    {
        return Ok(None);
    }

    let owed = matches!(gc, Curve::Nurbs(n) if n.degree() > 1).then_some(Owed::NurbsEdgeFoot);
    let on = |edge, t, point| Member {
        on: On::Edge { edge, t },
        point,
    };
    let to = Contact::of(side, on(edge, x.te, pe), on(x.rim.id(), x.tg, pg), r, true)
        .owing(owed, fside, x.rim.id())
        .resting_on(touch.contact);
    // a contact holds one foot a side: one the touch had, and this one has not, is owed by the call
    let kept: Vec<(Side, EdgeId)> = to.feet().collect();
    for foot in touch.contact.feet().filter(|f| !kept.contains(f)) {
        sampling.owe(Owed::NurbsEdgeFoot, [foot, (side, edge)], ops);
    }
    Ok(Some(to))
}

/// The one of `all` nearest to the touch, where nothing names it and no other place is as near, both to
/// the coincidence: a second one there is a corner or a crossing with a name, and elsewhere nothing says
/// which of the two the touch is.
fn nearest<'b>(ops: Operands<'_>, ed: Edge<'_>, all: Vec<Place<'b>>) -> Option<Crossing<'b>> {
    let least = all.iter().map(|x| x.far).min_by(f64::total_cmp)?;
    let slack = |x: &Place<'_>| {
        let rim = x.open.as_ref().and_then(|c| recorded(c.rim.accuracy()));
        ops.coincidence(recorded(ed.accuracy()), rim)
    };
    let mut near = all.into_iter().filter(|x| x.far <= least + slack(x));
    let one = near.next()?;
    near.next().is_none().then_some(one.open?)
}

/// Where an edge meets a rim, by their parameters (`None` where they run together), and the proof the
/// search for it owes.
type Met = (Option<Vec<(f64, f64)>>, Option<Owed>);

/// Where the edge `ed` meets `rim`. `None` where the search gives no answer.
fn meetings(
    ops: Operands<'_>,
    ed: Edge<'_>,
    rim: Edge<'_>,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Met>, BooleanError> {
    budget.charge(1)?;
    let (Some(eb), Some(gb)) = (ed.bounding_box(), rim.bounding_box()) else {
        return Ok(None);
    };
    let r = ops.coincidence(recorded(ed.accuracy()), recorded(rim.accuracy()));
    if eb.are_disjoint(&gb, r) {
        return Ok(Some((Some(Vec::new()), None)));
    }
    let (
        EdgeShape::Curve { curve, interval },
        EdgeShape::Curve {
            curve: gc,
            interval: gi,
        },
    ) = (ed.shape(), rim.shape())
    else {
        return Ok(None);
    };
    let met = match curve.meetings_under(proofs, *interval, gc, *gi, r, budget, stop) {
        Ok(met) => met,
        Err(CurveError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
        Err(_) => return Ok(None),
    };
    let owed = met.owed;
    let at = met
        .meets
        .into_iter()
        .map(|m| match m {
            Meeting::Point { t: [te, tg], .. } => Some((te, tg)),
            Meeting::Overlap { .. } => None,
        })
        .collect();
    Ok(Some((at, owed)))
}

/// Whether one of `spans`, a rim's, names a wall of `ed` and is as `of` asks. Each is paid for, and the stop
/// read every 64.
fn on_wall<'s>(
    ed: Edge<'_>,
    spans: impl IntoIterator<Item = &'s Lain>,
    of: impl Fn(&Lain) -> bool,
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (k, s) in spans.into_iter().enumerate() {
        if k % BLOCK == 0 {
            stop.check()?;
        }
        scanned.pass(1 + ed.fins().len(), budget)?;
        if ed.fins().any(|fin| fin.face == s.0) && of(s) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the span `s` of a rim along `curve`, not one only sampled, holds the rim's parameter `t`, or ends
/// within `r` of its point there. A span of a closed rim may be read whole periods away
/// ([`crate::contact::Span::t`]): a span is no longer than a period, so where it holds a copy of `t` it holds
/// the one nearest its middle.
fn holds(curve: &Curve, t: f64, r: f64, (_, s, ranged): &Lain) -> bool {
    let at = curve.point(t);
    let near = |x: f64| curve.point(x).distance(at) <= r;
    let copy = curve
        .domain()
        .period()
        .map_or(t, |period| t + period * ((s.mid() - t) / period).round());
    !ranged && ((s.min() <= copy && copy <= s.max()) || near(s.min()) || near(s.max()))
}

/// Whether an edge along `curve`, on its way from its parameter `end`, on the rim, to its touch at `t` (its
/// foot `uv`), is nowhere much nearer to the surface of `fc` than at the rim. The way is within `reach` of the
/// surface.
///
/// With `n` the surface's unit normal at the edge's foot, the gap's rate is `C'.n` and its second
/// `C''.n - a II w`, where `a` and `w` are the foot's rates by the surface's own metric and by the one at
/// the edge's distance. Both are read over a box of the surface that is proved to hold the foot all the
/// way: from the rim's foot on, it moves no farther than the box's own bounds on its rates let it. The gap
/// has its sign, taken so that the second rate is positive.
///
/// - The rate is continuous on the way and in that box ([`one_rate`]): the second rates of the spans say
///   nothing of a jump between two of them.
/// - The second rate is proved of one sign, at least `k`. So the gap falls no more than `f^2 / 2k` below the
///   one at the crossing, `f` the rate there, and that is held to a 64th of `reach`, a chosen measure.
/// - At the touch the gap grows away from the rim, or falls at no more than the rate `k` makes up over the
///   coincidence `r`: a chosen measure of a rate, which says nothing of the edge past `t`.
///
/// It isn't proved that the edge is nearest at one place alone: a gap that changes its sign on the way is
/// nought at two, and between them no deeper than the 64th.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
fn one_place(
    curve: &Curve,
    [end, t]: [f64; 2],
    fc: Face<'_>,
    uv: Point2,
    [r, reach]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    stop.check()?;
    // a blend's points are its placed net's
    let net = match fc.surface() {
        Surface::Procedural(p) => p.exact_shared_net().map(|n| Surface::Nurbs(n.clone())),
        _ => None,
    };
    let surface = net.as_ref().unwrap_or_else(|| fc.surface());
    let Some(over) = Extent1d::new(end.min(t), end.max(t)).filter(|x| x.min() < x.max()) else {
        return Ok(false);
    };
    let near = (uv, Length::from_mm(round_up(2.0 * reach)));
    let foot = match surface.foot_by(curve.point(end), near, budget, stop) {
        Ok(Some(foot)) => foot,
        Err(SurfaceError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
        Ok(None) | Err(_) => return Ok(false),
    };

    // the two feet and an eighth more, and what a parameter this size may be off
    let grown = |a: f64, b: f64| {
        let more = 0.125 * (a - b).abs() + 1e-9 * (1.0 + a.abs() + b.abs());
        Ivl::new(a.min(b) - more, a.max(b) + more)
    };
    let held = [grown(foot.x, uv.x), grown(foot.y, uv.y)];
    let [u, v] = held;
    let Some(about) = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi) else {
        return Ok(false);
    };
    let Some(count) = surface.jet_parts(about, PARTS) else {
        return Ok(false);
    };
    budget.charge(3 + count as u64)?;
    if !one_rate(curve, over, surface, about, budget, stop)? {
        return Ok(false);
    }
    let Some(s) = surface.jet_over(about) else {
        return Ok(false);
    };
    let c = curve.jet_over::<Ivl, 2>(Ivl::new(over.min(), over.max()), Approach::Above);
    let Some(n) = unit(s.normal()) else {
        return Ok(false);
    };
    let [c1, c2] = c.d;
    let first = [s.su.dot(s.su), s.su.dot(s.sv), s.sv.dot(s.sv)];
    let second = [s.suu.dot(n), s.suv.dot(n), s.svv.dot(n)];
    let pull = [c1.dot(s.su), c1.dot(s.sv)];
    let off = Ivl::new(-reach, reach);
    let [e, f, g] = first;
    let [l, m, q] = second;
    let shifted = [e - off * l, f - off * m, g - off * q];
    let (Some(a), Some(w)) = (solve(first, pull), solve(shifted, pull)) else {
        return Ok(false);
    };
    let ([a0, a1], [w0, w1]) = (a, w);
    let way = Ivl::from(t) - Ivl::from(end);
    let so_far = Ivl::new(way.lo.min(0.0), way.hi.max(0.0));
    let holds = |from: f64, rate: Ivl, held: Ivl| {
        let to = Ivl::from(from) + rate * so_far;
        held.lo < to.lo && to.hi < held.hi
    };
    if !(holds(foot.x, w0, u) && holds(foot.y, w1, v)) {
        return Ok(false);
    }
    let bend = c2.dot(n) - (a0 * (l * w0 + m * w1) + a1 * (m * w0 + q * w1));
    let least = bend.mig();
    let bends = least > 0.0;
    if !bends {
        return Ok(false);
    }

    // each end's from inside the way, where a corner of the edge may stand
    let rate = |x: f64, at: Point2| {
        let s = surface.jet_over(Extent2d::from_point(at)?)?;
        let inside = if x < over.max() {
            Approach::Above
        } else {
            Approach::Below
        };
        let [c1] = curve.jet_over::<Ivl, 1>(Ivl::from(x), inside).d;
        Some(c1.dot(unit(s.normal())?))
    };
    let (Some(first), Some(last)) = (rate(end, foot), rate(t, uv)) else {
        return Ok(false);
    };
    let deeper = first.square() / Ivl::from(least) * Ivl::from(0.5);
    // the rate at the touch, as the gap grows away from the rim
    let away = if (bend.lo > 0.0) == (end < t) {
        last
    } else {
        Ivl::from(0.0) - last
    };
    let past = Ivl::from(least) * Ivl::from(r) / length(c1);
    Ok(deeper.hi <= reach / 64.0 && away.lo >= -past.lo)
}

/// Whether the first derivatives of `curve` inside `over`, and of `surface` over `about`, are continuous by
/// their knots: none is held as often as the degree there, and neither runs over the cut of a period, whose
/// two sides are not compared. Every other kind of curve, and of surface with a jet, is smooth all over.
///
/// Two knots a hair apart are no jump: the span between them has its own second derivatives, which are read.
fn one_rate(
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    about: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut smooth = |knots: &KnotVector, [lo, hi]: [f64; 2], cut: bool| {
        let domain = knots.domain();
        if cut && (lo < domain.min() || domain.max() < hi) {
            return Ok(false);
        }
        for (k, held) in knots.breakpoints_from(lo) {
            if hi < k {
                break;
            }
            stop.check()?;
            budget.charge(1)?;
            let inner = domain.min() < k && k < domain.max();
            if inner && held >= knots.degree() {
                return Ok(false);
            }
        }
        Ok::<_, BooleanError>(true)
    };
    if let Curve::Nurbs(n) = curve {
        // a corner at an end of the way is not on it
        let (lo, hi) = (over.min().next_up(), over.max().next_down());
        if !smooth(n.knot_vector(), [lo, hi], curve.domain().period().is_some())? {
            return Ok(false);
        }
    }
    if let Surface::Nurbs(n) = surface {
        let (lo, hi) = (about.min(), about.max());
        for (axis, over) in [(ParamAxis::U, [lo.x, hi.x]), (ParamAxis::V, [lo.y, hi.y])] {
            if !smooth(n.knot_vector(axis), over, n.period(axis).is_some())? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The rates `x` with `[e f; f g] x = b`, where that has one answer.
fn solve([e, f, g]: [Ivl; 3], [p, q]: [Ivl; 2]) -> Option<[Ivl; 2]> {
    let det = e * g - f.square();
    (det.lo > 0.0).then(|| [(p * g - q * f) / det, (q * e - p * f) / det])
}

/// `v` over its length, where that is not zero.
fn unit(v: Vec3<Ivl>) -> Option<Vec3<Ivl>> {
    let long = square(v).sqrt();
    (long.lo > 0.0).then(|| Vec3::new(v.x / long, v.y / long, v.z / long))
}

#[cfg(test)]
#[path = "rolled_rim_tests.rs"]
mod tests;
