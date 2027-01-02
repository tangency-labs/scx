// Written for solidcorex. Apache-2.0.
//! The host's own seams kept in a slit's united parts (row `PF7095`; the seam ruling of 12-22: a
//! support's seam stays where it is, and no other cut stands in for it).
//!
//! Each wall's cut takes a slice right through the torus's tube, so in that part the face no
//! longer closes along the ring, and the circle round the tube that opened it there goes with the
//! cut's other needless edges. The union closes the ring again. Neither part has the circle by
//! then, so the union opens the face along what it does have: pieces of a bevel's rail, or of the
//! slab's section, that now run over plain torus.
//!
//! Where the united body has such a cut, the stretches of the part's own seams that are missing
//! are imprinted on the host's faces, and the cuts that stood in for them are taken out. Where
//! it has none, the face does not close that way any more (a bevel's rail that runs round is its
//! edge), nothing stands in for the seam, and the body is left as it is.
//!
//! A wall's chamfer may also have turned the host's frame about the ring's axis, to keep its
//! seam off the band. The united faces are first written on the part's own frame again
//! ([`seated`]), so that what is the host's is told by its surface here and after.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanRefusal, Cut, CutRefusal, NoItems, imprint_curves};
use scx_brep::op::{Cx, Done, Report, carried};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, FaceId, FitCause, Merge, Origin, Origins, PcurveWriteError,
    VertexId,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::{Surface, Torus};

use super::GrooveTipError;
use crate::balance::on_balance;
use crate::insert::Blended;

/// A seam of the part's host: its edge, and the curve over the stretch it has there.
struct Seam {
    edge: EdgeId,
    curve: Curve,
    over: Extent1d,
}

/// Whether `s` is the torus `t` with its frame turned about the ring's axis.
fn turned(s: &Surface, t: &Torus) -> bool {
    let Surface::Torus(o) = s else { return false };
    let (f, g) = (o.frame(), t.frame());
    f.origin() == g.origin()
        && f.z() == g.z()
        && f.x() != g.x()
        && (o.major(), o.minor(), o.sense(), o.pole())
            == (t.major(), t.minor(), t.sense(), t.pole())
}

/// `united` with each of its faces on the host's torus on the host's own frame; `None` where no
/// face's was turned.
///
/// # Errors
///
/// [`GrooveTipError::Seam`] where a face's curves are not written on that frame within what
/// their edges record.
fn seated(
    united: &Brep,
    host: &Surface,
    t: &Torus,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Done<NoItems>>, GrooveTipError> {
    let off: Vec<FaceId> = united
        .faces()
        .filter(|f| turned(f.surface(), t))
        .map(scx_brep::Face::id)
        .collect();
    if off.is_empty() {
        return Ok(None);
    }
    let mut draft = united.edit();
    for f in off {
        draft.edit_face(f, |r| r.surface = host.clone());
        let fitted = draft
            .write_pcurves_fitting(f, cx.doc, cx.settings.proofs, budget, cx.stop)
            .map_err(|e| cut_short(&e, budget, cx).unwrap_or(GrooveTipError::Seam))?;
        if fitted.iter().any(|u| u.raise.is_some()) {
            return Err(GrooveTipError::Seam);
        }
    }
    let (out, changes) = draft
        .finish_sides_carried(cx.doc, &[united])
        .map_err(|_| GrooveTipError::Seam)?;
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), 0);
    Ok(Some(Done::new(out, changes, report)))
}

/// The refusal of a curve not written on a surface because the budget or a stop ended it; `None`
/// where it cannot be written there.
pub(super) fn cut_short(
    e: &PcurveWriteError,
    budget: &Budget,
    cx: &Cx<'_>,
) -> Option<GrooveTipError> {
    match e {
        _ if cx.stop.is_set() => Some(GrooveTipError::Boolean(BooleanError::Cancelled)),
        PcurveWriteError::Fit {
            cause: FitCause::Exhausted(_),
            ..
        } => Some(GrooveTipError::Boolean(BooleanError::Exhausted {
            limit: budget.limit(),
        })),
        _ => None,
    }
}

/// Whether two curves are one circle, wherever each starts and whichever way it runs: to the
/// rounding of its place in the world, and never by more than a quarter of the `zone`. Farther
/// out than that rounding allows, two circles are not told to be one.
fn one_circle(a: &Curve, b: &Curve, zone: f64) -> bool {
    let (Curve::Circle(c), Curve::Circle(d)) = (a, b) else {
        return a == b;
    };
    let (r, z) = (c.radius().mm(), c.frame().z().as_vec());
    let near = (1e-14 * (r + c.frame().origin().to_vec().length())).min(0.25 * zone);
    (r - d.radius().mm()).abs() <= near
        && c.frame().origin().distance(d.frame().origin()) <= near
        && r * z.cross(d.frame().z().as_vec()).length() <= near
}

/// Whether both sides of `e` are the host's.
fn within(body: &Brep, e: Edge<'_>, host: &Surface) -> bool {
    let mut fins = e.fins();
    let on = |f: FaceId| body.face(f).is_some_and(|f| f.surface() == host);
    e.fins().count() == 2 && fins.all(|x| on(x.face))
}

/// The host's edges in `body` that have its own face on both sides.
fn cuts<'a>(body: &'a Brep, host: &'a Surface) -> impl Iterator<Item = Edge<'a>> + 'a {
    body.edges().filter(move |&e| within(body, e, host))
}

/// The host's seams in the part.
fn seams(part: &Brep, host: &Surface) -> Vec<Seam> {
    cuts(part, host)
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(Seam {
                edge: e.id(),
                curve: curve.clone(),
                over: *interval,
            }),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The edges of `body` that cut the host's face along no seam of the part's.
fn stand_ins(body: &Brep, host: &Surface, own: &[Seam]) -> Vec<EdgeId> {
    let zone = body.resolution().zone().mm();
    cuts(body, host)
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => {
                !own.iter().any(|s| one_circle(&s.curve, curve, zone))
            }
            EdgeShape::Collapsed => false,
        })
        .map(Edge::id)
        .collect()
}

/// The parameter of `c` nearest `p`.
fn angle(c: &Circle, p: Point3) -> f64 {
    let (f, w) = (c.frame(), p - c.frame().origin());
    let (x, y) = (w.dot(f.x().as_vec()), w.dot(f.y().as_vec()));
    let turn = fmath::atan2(y, x);
    if c.sense() == Sense::Reversed {
        -turn
    } else {
        turn
    }
}

/// The stretches an edge on `curve` over `interval` takes up in the angle of `seam`, a circle, the
/// two turns of it that can meet the stretch `seam` is written over; `None` where the edge is not
/// on that circle. The same whichever way the edge runs and wherever its own angle starts.
fn along(seam: &Seam, curve: &Curve, interval: &Extent1d, zone: f64) -> Option<[[f64; 2]; 2]> {
    let (Curve::Circle(c), true) = (&seam.curve, one_circle(&seam.curve, curve, zone)) else {
        return None;
    };
    let half = interval.length() / 2.0;
    let start = angle(c, curve.point(interval.min() + half)) - half;
    // as many turns on as the seam's stretch is written, and the turn before
    let start = start - ((start - seam.over.min()) / TAU).floor() * TAU;
    Some([start, start - TAU].map(|a| [a, a + 2.0 * half]))
}

/// How much of `seam` (in its circle's angle) an edge on `curve` over `interval` lies on.
fn shared(seam: &Seam, curve: &Curve, interval: &Extent1d, zone: f64) -> f64 {
    along(seam, curve, interval, zone).map_or(0.0, |turns| {
        turns
            .iter()
            .map(|[a, b]| (b.min(seam.over.max()) - a.max(seam.over.min())).max(0.0))
            .sum()
    })
}

/// The length in its curve's parameter that is within the `zone` on a seam; 0 where it is no circle.
fn short(s: &Seam, zone: f64) -> f64 {
    match &s.curve {
        Curve::Circle(c) => zone / c.radius().mm(),
        _ => 0.0,
    }
}

/// The stretches of `seam`, a circle, that no edge of `body` on it covers, each longer than `least`
/// (in the circle's angle).
fn missing(body: &Brep, seam: &Seam, least: f64) -> Vec<Extent1d> {
    let zone = body.resolution().zone().mm();
    let mut left = vec![[seam.over.min(), seam.over.max()]];
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for [a, b] in along(seam, curve, interval, zone).into_iter().flatten() {
            left = left
                .into_iter()
                .flat_map(|[lo, hi]| [[lo, hi.min(a)], [lo.max(b), hi]])
                .filter(|[lo, hi]| hi - lo > least)
                .collect();
        }
    }
    left.into_iter()
        .filter_map(|[lo, hi]| Extent1d::new(lo, hi))
        .collect()
}

/// `done` and then `next`, what `done` warned of told on what it became.
fn after(done: Option<Done<NoItems>>, next: Done<NoItems>) -> Done<NoItems> {
    let Some(mut done) = done else { return next };
    let said = core::mem::take(&mut done.report.warnings);
    done.report.warnings = carried(&said, None, &next.changes, &next.body);
    done.then(next)
}

/// What putting the host's seams back did to the united body, as one edit of it; `None` where
/// the host's frame is its own and nothing stands in for a seam of the `part`'s.
///
/// # Errors
///
/// [`GrooveTipError::Boolean`] for an imprint that does not finish, and [`GrooveTipError::Seam`]
/// where the host's frame is not put back, or a cut that stands in for a seam does not come out.
pub(super) fn put_back(
    part: &Brep,
    united: &Brep,
    host: &Surface,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, GrooveTipError> {
    let Surface::Torus(t) = host else {
        return Ok(None);
    };
    let own = seams(part, host);
    let rounds: Vec<Seam> = seams(part, host)
        .into_iter()
        .filter(|s| matches!(s.curve, Curve::Circle(_)))
        .collect();
    let done = seated(united, host, t, budget, cx)?;
    if stand_ins(done.as_ref().map_or(united, |d| &d.body), host, &own).is_empty() {
        return Ok(done);
    }
    let done = imprinted(done, united, host, &rounds, budget, cx)?;
    let body = done.as_ref().map_or(united, |d| &d.body);
    let out = taken_out(body, host, &own, budget, cx)?;
    Ok(Some(after(done, out)))
}

/// `united`, or `done` of it, with the stretches of `own` that it does not have imprinted on the
/// faces on `host`; what of them the bevels took stays away.
///
/// # Errors
///
/// [`GrooveTipError::Boolean`] for an imprint that does not finish.
fn imprinted(
    mut done: Option<Done<NoItems>>,
    united: &Brep,
    host: &Surface,
    own: &[Seam],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, GrooveTipError> {
    let zone = united.resolution().zone();
    let round = |s: &Seam, g: &Extent1d| {
        matches!(s.curve, Curve::Circle(_)) && g.length() >= TAU - short(s, zone.mm())
    };
    // the stretches of one circle that run on from one another are cut together: alone, one that
    // ends where the next begins would end inside the face
    let mut gaps: Vec<(bool, Vec<Cut>)> = Vec::new();
    let mut chains: Vec<Vec<(&Seam, Extent1d)>> = Vec::new();
    for s in own {
        for gap in missing(
            done.as_ref().map_or(united, |d| &d.body),
            s,
            short(s, zone.mm()),
        ) {
            // (an end at a vertex the body has needs no other stretch to meet)
            let open = |(s, g): &(&Seam, Extent1d)| {
                [g.min(), g.max()]
                    .map(|t| s.curve.point(t))
                    .into_iter()
                    .filter(|p| {
                        united
                            .vertices()
                            .all(|v| v.point().distance(*p) > zone.mm())
                    })
                    .collect::<Vec<_>>()
            };
            let mine = open(&(s, gap));
            let (joined, rest): (Vec<_>, Vec<_>) = chains.into_iter().partition(|c| {
                c.iter().any(|other| {
                    one_circle(&other.0.curve, &s.curve, zone.mm())
                        && open(other)
                            .iter()
                            .any(|p| mine.iter().any(|q| p.distance(*q) <= zone.mm()))
                })
            });
            chains = rest;
            chains.push(joined.into_iter().flatten().chain([(s, gap)]).collect());
        }
    }
    for chain in chains {
        let whole = chain.iter().any(|(s, g)| round(s, g));
        let cuts = chain.into_iter().map(|(s, gap)| {
            if round(s, &gap) {
                Cut::whole(s.curve.clone())
            } else {
                Cut::over(s.curve.clone(), gap)
            }
        });
        gaps.push((whole, cuts.collect()));
    }
    // the circles partly there first: their ends are the face's own vertices
    gaps.sort_by_key(|g| g.0);
    for (_, chain) in gaps {
        let on: Vec<FaceId> = {
            let body = done.as_ref().map_or(united, |d| &d.body);
            let hosts = body.faces().filter(|f| f.surface() == host);
            hosts.map(scx_brep::Face::id).collect()
        };
        for f in on {
            let mut cuts = chain.clone();
            while !cuts.is_empty() {
                let body = done.as_ref().map_or(united, |d| &d.body);
                let made = on_balance(
                    budget,
                    cx,
                    |cx| imprint_curves(body, f, &cuts, cx),
                    |r| r.as_ref().map_or(0, |i| i.done.report.work),
                )
                .map_err(|e| GrooveTipError::Boolean(BooleanError::Exhausted { limit: e.limit }))?;
                match made {
                    Ok(i) => {
                        done = Some(after(done.take(), i.done));
                        break;
                    }
                    // that stretch of the seam lies in what the bevels took, or on another face
                    Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(k))))
                        if k < cuts.len() =>
                    {
                        cuts.remove(k);
                    }
                    Err(e) => return Err(GrooveTipError::Boolean(e)),
                }
            }
        }
    }
    Ok(done)
}

/// `body` without the cuts that stand in for the host's seams, the lines they ended in joined.
///
/// # Errors
///
/// [`GrooveTipError::Seam`] where one does not come out, and [`GrooveTipError::Boolean`] where the
/// budget or a stop ends it.
fn taken_out(
    body: &Brep,
    host: &Surface,
    own: &[Seam],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Done<NoItems>, GrooveTipError> {
    let stand = stand_ins(body, host, own);
    let ends: BTreeSet<VertexId> = stand
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    let mut draft = body.edit();
    let none = BTreeSet::new();
    for &e in &stand {
        let sides: Vec<FaceId> = draft
            .edge(e)
            .map_or_else(Vec::new, |e| e.fins().map(|x| x.face).collect());
        // (an edge a merge before this one took is no edge any more)
        if let &[a, b] = sides.as_slice()
            && a != b
        {
            draft
                .merge_faces_across(e, &none, cx.doc)
                .map_err(|_| GrooveTipError::Seam)?;
        }
    }
    let zone = body.resolution().zone();
    let slits: Vec<EdgeId> = stand
        .iter()
        .copied()
        .filter(|&e| draft.edge(e).is_some())
        .collect();
    draft.take_out_slits(slits, zone);
    if stand.iter().any(|&e| draft.edge(e).is_some()) {
        return Err(GrooveTipError::Seam);
    }
    for v in ends {
        let at = draft
            .edges()
            .filter(|e| e.geometry().ends.contains(&v))
            .count();
        if at == 0 {
            draft.remove_vertex(v);
        } else if at == 2 {
            // two lines that are not one curve stay two: `v` is then a corner of the body
            let join = draft.join_curves_at_fitting(v, cx.doc, cx.settings.proofs, budget, cx.stop);
            if join.is_err() {
                // one the budget or a stop cut short was not refused
                budget
                    .charge(0)
                    .map_err(|e| GrooveTipError::Boolean(e.into()))?;
                cx.stop
                    .check()
                    .map_err(|e| GrooveTipError::Boolean(e.into()))?;
            }
        }
    }
    let (out, changes) = draft
        .finish_sides_carried(cx.doc, &[body])
        .map_err(|_| GrooveTipError::Seam)?;
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), 0);
    Ok(Done::new(out, changes, report))
}

/// A part whose host was cut in two through its groove, without those cuts (row `PF9081`): a cut
/// that ends on a rim is an edge between two faces of one surface, so the chamfer is the uncut
/// host's, and the cut is made again in what is left of the host.
pub(super) struct Uncrossed {
    pub(super) body: Brep,
    healed: Done<NoItems>,
    host: Surface,
    own: Vec<Seam>,
}

/// `part` without the cuts of the face that `edges` and `host` tell of, where one ends on one of
/// `edges`; `None` where none does, or none comes out.
///
/// # Errors
///
/// [`GrooveTipError::Seam`] where a cut that comes out is on no circle: only on one is it told
/// which stretch of the old cut an edge of the new one lies along ([`along`]), and so what it comes
/// of. A cut round a ring's tube that some other operation made may be stored as a spline.
// perf: topology only where no such cut ends on a rim
pub(super) fn uncrossed(
    part: &Brep,
    host: &Surface,
    edges: &[EdgeId],
    cx: &Cx<'_>,
) -> Result<Option<Uncrossed>, GrooveTipError> {
    let rims: BTreeSet<VertexId> = edges
        .iter()
        .filter_map(|&e| part.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    let crossing: Vec<EdgeId> = cuts(part, host)
        .filter(|e| {
            let [a, b] = [0, 1].map(|k| e.fins().nth(k).map(|x| x.face));
            a != b && (rims.contains(&e.start().id()) || rims.contains(&e.end().id()))
        })
        .map(Edge::id)
        .collect();
    if crossing.is_empty() {
        return Ok(None);
    }
    let ends: BTreeSet<VertexId> = crossing
        .iter()
        .filter_map(|&e| part.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .filter(|v| !rims.contains(v))
        .collect();
    let mut draft = part.edit();
    // (a cut that does not come out stays, as does one that went with another)
    let took =
        |d: &mut scx_brep::Draft, e| d.merge_faces_across(e, &BTreeSet::new(), cx.doc).is_ok();
    if crossing.iter().filter(|&&e| took(&mut draft, e)).count() == 0 {
        return Ok(None);
    }
    // the faces may meet along the cut's far side too: that went with it, or is now only the one
    // face's seam, which the chamfer leaves out where the face no longer closes
    let sides = |fins: Vec<FaceId>| matches!(fins.as_slice(), [a, b] if a != b);
    let parted = |b: &Brep, e: EdgeId| {
        b.edge(e)
            .is_some_and(|e| sides(e.fins().map(|x| x.face).collect()))
    };
    let gone = |d: &scx_brep::Draft, e: EdgeId| {
        d.edge(e)
            .is_none_or(|e| !sides(e.fins().map(|x| x.face).collect()))
    };
    let own: Vec<Seam> = seams(part, host)
        .into_iter()
        .filter(|s| parted(part, s.edge) && gone(&draft, s.edge))
        .collect();
    if own.is_empty() {
        return Ok(None);
    }
    if !own.iter().all(|s| matches!(s.curve, Curve::Circle(_))) {
        return Err(GrooveTipError::Seam);
    }
    // the host's seam runs on where only a cut ended on it; an asked rim's edges stay as asked
    for v in ends {
        // (a vertex that something else ends at too stays)
        let _joined = draft.join_edges_at(v, &BTreeSet::new(), cx.doc).is_ok();
    }
    let Ok((body, changes)) = draft.finish_sides_carried(cx.doc, &[part]) else {
        return Ok(None);
    };
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), 0);
    Ok(Some(Uncrossed {
        healed: Done::new(body.clone(), changes, report),
        body,
        host: host.clone(),
        own,
    }))
}

impl Uncrossed {
    /// `blended`, made on the uncut host, with the cuts made again: one edit of `part`.
    ///
    /// # Errors
    ///
    /// [`GrooveTipError::Boolean`] for a cut that is not made, and [`named`]'s.
    pub(super) fn back(
        self,
        part: &Brep,
        blended: Blended,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, GrooveTipError> {
        let mut budget = cx.budget();
        let made: Done<NoItems> = blended.done.kind();
        let cut = imprinted(None, &made.body, &self.host, &self.own, &mut budget, cx)?;
        let made = match cut {
            Some(cut) => after(Some(made), cut),
            None => made,
        };
        let mut done = self.healed.then(made);
        named(part, &self.own, &mut done)?;
        Ok(Blended::new(done.kind(), blended.made, blended.corners))
    }
}

/// Names the seams put back: each new edge of `done`, against the `part`, on a seam's circle comes
/// of every seam edge there it lies along, and each new vertex where one of the seams ended comes
/// of that end. An edge of the part that kept its id and now runs on over another one's stretch
/// took that one in.
///
/// # Errors
///
/// [`GrooveTipError::Seam`] where an edge that kept its id runs over only some of another one's
/// stretch: whether that one is gone or in pieces is not told by either.
pub(super) fn name(
    part: &Brep,
    host: &Surface,
    done: &mut Done<NoItems>,
) -> Result<(), GrooveTipError> {
    named(part, &seams(part, host), done)
}

/// [`name`] of the seams `own` alone.
///
/// # Errors
///
/// As [`name`].
fn named(part: &Brep, own: &[Seam], done: &mut Done<NoItems>) -> Result<(), GrooveTipError> {
    let zone = part.resolution().zone().mm();
    let least = |s: &Seam| short(s, zone);
    let add = |from: &mut Origins, o: Origin| {
        if !from.contains(o) {
            *from = Origins::new(from.iter().copied().chain([o]).collect());
        }
    };
    // the seams an edge of the result lies along
    let under = |e: Edge<'_>| -> Vec<&Seam> {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Vec::new();
        };
        own.iter()
            .filter(|s| shared(s, curve, interval, zone) > least(s))
            .collect()
    };
    let edges = &mut done.changes.edges;
    for (e, from) in &mut edges.created {
        for s in done.body.edge(*e).into_iter().flat_map(under) {
            add(from, Origin::Edge(s.edge));
        }
    }
    let made: BTreeSet<EdgeId> = edges.created.iter().map(|c| c.0).collect();
    for e in done.body.edges().filter(|e| !made.contains(&e.id())) {
        for s in under(e) {
            if s.edge == e.id() || !edges.removed.contains(&s.edge) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if shared(s, curve, interval, zone) < s.over.length() - least(s) {
                return Err(GrooveTipError::Seam);
            }
            edges.removed.retain(|&x| x != s.edge);
            match edges.merged.iter_mut().find(|m| m.survivor == e.id()) {
                Some(m) => {
                    m.absorbed.push(s.edge);
                    m.absorbed.sort_unstable();
                }
                None => edges.merged.push(Merge {
                    survivor: e.id(),
                    absorbed: vec![s.edge],
                    taken: Vec::new(),
                }),
            }
        }
    }
    edges.merged.sort_by_key(|m| m.survivor);
    let ends: BTreeSet<VertexId> = own
        .iter()
        .filter_map(|s| part.edge(s.edge))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    for (v, from) in &mut done.changes.vertices.created {
        let Some(p) = done.body.vertex(*v).map(scx_brep::Vertex::point) else {
            continue;
        };
        for w in ends.iter().filter_map(|&w| part.vertex(w)) {
            if w.point().distance(p) <= zone {
                add(from, Origin::Vertex(w.id()));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::PI;

    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    use super::*;

    fn circle(at: Point3, z: Vec3, x: Vec3, sense: Sense) -> Curve {
        let frame = Frame::new(at, z, x).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(10.0), sense).unwrap())
    }

    /// A circle in two seams, `[0, PI]` and `[PI, 2 PI]`: an arc is on the half it lies on, and on both
    /// where it crosses between them, whichever way its own circle runs and starts.
    #[test]
    fn an_arc_is_on_the_seams_it_lies_along() {
        let zone = 1e-5;
        let c = circle(Point3::ORIGIN, Vec3::Z, Vec3::X, Sense::Forward);
        let half = |lo, hi| Seam {
            edge: EdgeId::from_raw(0),
            curve: c.clone(),
            over: Extent1d::new(lo, hi).unwrap(),
        };
        let halves = [half(0.0, PI), half(PI, TAU)];
        let ways = [
            circle(Point3::ORIGIN, Vec3::Z, Vec3::X, Sense::Forward),
            circle(Point3::ORIGIN, Vec3::Z, Vec3::Y, Sense::Forward),
            circle(Point3::ORIGIN, Vec3::Z, Vec3::X, Sense::Reversed),
            circle(Point3::ORIGIN, -Vec3::Z, Vec3::Y, Sense::Forward),
        ];
        let Curve::Circle(first) = &c else {
            unreachable!()
        };
        for way in &ways {
            for (lo, hi, want) in [
                (0.5, 1.5, [1.0, 0.0]),
                (4.0, 5.0, [0.0, 1.0]),
                (3.0, 3.5, [PI - 3.0, 3.5 - PI]),
                (6.0, 7.0, [7.0 - TAU, TAU - 6.0]),
                (0.25, 0.25 + TAU, [PI, PI]),
            ] {
                let Curve::Circle(d) = way else {
                    unreachable!()
                };
                // the same arc in this circle's own angle
                let mid = angle(d, first.point(0.5 * (lo + hi)));
                let over = Extent1d::new(mid - 0.5 * (hi - lo), mid + 0.5 * (hi - lo)).unwrap();
                for (s, want) in halves.iter().zip(want) {
                    let got = shared(s, way, &over, zone);
                    assert!(
                        (got - want).abs() < 1e-12,
                        "{way:?} {lo} {hi}: {got} {want}"
                    );
                }
            }
        }
    }

    /// Two circles a zone apart are never one, however far out they lie.
    #[test]
    fn circles_a_zone_apart_are_two_anywhere() {
        let zone = 1e-5;
        for far in [0.0, 1e3, 1e9] {
            let at = |dz| circle(Point3::new(far, 0.0, dz), Vec3::Z, Vec3::X, Sense::Forward);
            assert!(one_circle(&at(0.0), &at(0.0), zone), "{far}");
            assert!(!one_circle(&at(0.0), &at(zone), zone), "{far}");
        }
    }
}
