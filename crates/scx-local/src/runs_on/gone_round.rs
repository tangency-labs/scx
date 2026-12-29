// Written for solidcorex. Apache-2.0.
//! The old edges that a moved flat face has gone round (rows PF11338, PF11339, Brett's D188).
//!
//! A lip over a face covers the edge that it came round. That edge lay on the surface of the old body. In the
//! finished one it lies strictly inside the solid, or, where the end went into the stock, strictly in the open. An
//! edge that is only met, that lies flush, or that a section stands on as it comes out of its mouth stays on the
//! boundary.
//!
//! - Read only where nothing is left ahead of the end of a wall that it drew back along.
//! - The edges are found from the end: the edges of the walls of its notch first, then those of the faces come to by a covered
//!   one, and of the end's other neighbours. An edge counts where it bends away from the end's way. So a post
//!   that the end takes in on its way is not come to: its foot does not bend away.
//! - A face across a covered edge of a wall is one that the end runs on past. A covered edge between such a face, or
//!   a neighbour that is no wall, and one more face is a second one gone round.
//! - An end answers for what its own moved face lies over: the foot on it, along the way of the end, of a point of the
//!   edge lies inside it. It answers too for a point that no other face moved has passed. With several faces
//!   moved, what another one covered may lead on to an edge, but it is not said of this end, nor is it refused for
//!   it. An end used up on its way lies over nothing.
//! - Another moved face has passed a point that lies between its plane before and after, off both by more than the
//!   resolution. A point on the plane that it started from it has passed where the point is on that face, and not where it is
//!   beside it: which side of the plane a last digit puts it on says nothing.
//! - What the end climbs is not gone round: the stretch of an edge that stands over a hole of the old end
//!   ([`super::over_holes`]).
//! - A face that went along with a moved one, as a round at its foot does, is no face gone past. That it did is measured: a
//!   point of its outline before stands square off its surface after, or the other way about. Where that is not told, and
//!   an edge of it is covered, the end is unread.
//! - Not read: an end that the back cuts short of the open side of a step and that spreads over that side level with
//!   the step's wall. No old edge is covered there.
//! - How coarse the coordinates are is read off the box and the feet of the edge asked about and off the corners of the
//!   finished body as they are paid for. No box of that body is built for it. Where they are too coarse, the edge is
//!   unread.
//! - Faces on one surface that share an edge are one face here, in how many pieces it may be.
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_bodyq::{BodyqError, PointClass};
use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, FaceId, Region, Use, Vertex};
use scx_curve::{Curve, CurveError};
use scx_num::Proofs;
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::same_surface;

use super::over_holes::{BORDER, Holes, corners, grain, walked};
use super::{End, Meter, Went, flat, star, straight};
use crate::error::LocalError;

/// How often a stretch that holds one crossing is halved: past a double's precision.
const HALVINGS: usize = 60;

/// What the covered edges say of an end.
#[derive(Debug, Default)]
pub(super) struct Round {
    /// The faces that it runs on past, one for each surface.
    pub(super) first: BTreeSet<FaceId>,
    /// A face gone past and the next one, gone past round the edge between them.
    pub(super) second: Option<[FaceId; 2]>,
    /// Whether some edge could not be told.
    pub(super) unread: bool,
}

/// Whether an edge is covered, and by which face.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Covered {
    No,
    /// By the end: its moved face lies over part of what is covered, or no other face moved has passed that part.
    Own,
    /// Not by the end, but by another face moved.
    Other,
    Unread,
}

/// The way of a moved face.
#[derive(Debug, Clone, Copy)]
pub(super) enum Sweep {
    /// Of a flat one: the face, a point on it, the unit normal along its way, and how far it goes.
    Flat(FaceId, Point3, Vec3, f64),
    /// Of any other, which may pass any point.
    Any,
}

impl Sweep {
    /// Whether it has passed the point of `curve` at `t` (module docs), `None` where that is not told.
    fn passed(
        &self,
        body: &Brep,
        (curve, t): (&Curve, f64),
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let Self::Flat(face, at, ahead, far) = *self else {
            return Ok(Some(true));
        };
        let zone = body.resolution().zone();
        let off = height(curve, t, at, ahead);
        if off.abs() > zone.mm() {
            return Ok(Some(off > 0. && off < far - zone.mm()));
        }
        meter.spend(1)?;
        match scx_bodyq::point_on_face(body, face, curve.point(t), zone, meter.budget, meter.stop) {
            Ok(on) => Ok(Some(on.is_some())),
            Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                Err(CurveError::Exhausted(Exhausted { limit }).into())
            }
            Err(_) => Ok(None),
        }
    }
}

/// The finished body, as the edges are asked against it.
struct Finished<'m> {
    body: &'m Brep,
    went: &'m Went<'m>,
    /// The body before.
    before: &'m Brep,
    /// The holes of the end before.
    holes: Holes<'m>,
    proofs: Proofs,
    /// The planes that bound what the end put in or took out: its own, moved, and those beside it.
    /// Each a point, the normal, and how far along it from there the plane stands.
    planes: Vec<(Point3, Vec3, f64)>,
    /// The way of the other faces moved.
    others: &'m [Sweep],
    /// Whether every face beside what the end became is flat.
    flat: bool,
    /// What the end became.
    ends: Vec<FaceId>,
    /// The planes along the way of the end through the straight edges of what it became. Between them an edge lies
    /// under the end or beside it.
    rims: Vec<(Point3, Vec3)>,
    /// What each edge was told to be, so that it is asked once.
    known: BTreeMap<scx_brep::EdgeId, Covered>,
    /// [`End::carried`], once asked for.
    along: BTreeMap<FaceId, Option<bool>>,
}

impl<'a> End<'a> {
    /// The edges that the end has gone round in the finished body `made` (module docs).
    pub(super) fn gone_round(
        &mut self,
        picks: &BTreeSet<FaceId>,
        made: &Brep,
        went: &Went<'_>,
        others: &[Sweep],
        proofs: Proofs,
        meter: &mut Meter<'_>,
    ) -> Result<Round, LocalError> {
        let mut out = Round::default();
        let (mut walls, mut bounds) = (BTreeSet::new(), BTreeSet::new());
        for u in self.face.uses() {
            let e = u.edge();
            meter.spend(1 + e.fins().len())?;
            let away = self.bends_away(e, meter)?;
            for f in e.fins().map(|x| x.face) {
                if f != self.face.id() && !picks.contains(&f) {
                    match away {
                        Some(false) => _ = walls.insert(f),
                        Some(true) => _ = bounds.insert(f),
                        None => {}
                    }
                }
            }
        }
        let mut spent = false;
        let mut held = BTreeSet::new();
        for w in walls {
            if held.contains(&w) {
                continue;
            }
            let whole = self.pieces(w, meter)?;
            let mut left = false;
            for &f in &whole {
                left = left || self.left_but(f, None, meter)?;
            }
            spent |= !left;
            held.extend(whole);
        }
        if !spent {
            return Ok(out);
        }
        let walls = self.notch(held, &bounds, picks, meter)?;
        let mut finished = Finished {
            body: made,
            went,
            before: self.body,
            holes: Holes::of(self.body, self.face, meter)?,
            proofs,
            planes: vec![(self.at, self.ahead, self.travel)],
            others,
            flat: true,
            ends: Vec::new(),
            rims: Vec::new(),
            known: BTreeMap::new(),
            along: BTreeMap::new(),
        };
        finished.beside(self.face.id(), self.ahead, went, meter)?;

        let mut said = BTreeSet::new();
        let mut from = bounds;
        for &w in walls.keys() {
            let wall = self.carried(w, &mut finished, meter)?;
            if wall == Some(true) {
                continue;
            }
            for (f, e) in self.across_edges(w, picks, meter)? {
                if walls.contains_key(&f) || self.bends_away(e, meter)? != Some(true) {
                    continue;
                }
                let face = self.carried(f, &mut finished, meter)?;
                if face == Some(true) {
                    continue;
                }
                match self.covered(e, &mut finished, meter)? {
                    Covered::Own if wall.is_none() || face.is_none() => out.unread = true,
                    told @ (Covered::Own | Covered::Other) => {
                        // Past a wall that the end stood along the face is beside it. Past one further round the
                        // notch it may be what stood in the way, taken in whole.
                        let beside =
                            walls.get(&w) == Some(&true) || went.pieces(f).next().is_some();
                        if told == Covered::Own && beside {
                            said.insert(f);
                        }
                        out.first.insert(f);
                    }
                    Covered::Unread => out.unread = true,
                    Covered::No => {}
                }
            }
        }
        // The first faces before the neighbours, so that a refusal names one that was come to first.
        let firsts: Vec<_> = out.first.iter().copied().collect();
        from.retain(|f| !out.first.contains(f));
        let mut read = BTreeSet::new();
        for a in firsts.into_iter().chain(from) {
            if walls.contains_key(&a) || read.contains(&a) {
                continue;
            }
            let whole = self.pieces(a, meter)?;
            read.extend(whole.iter().copied());
            // One surface is named once, by a piece that the end itself came round where there is one.
            let a = whole
                .iter()
                .copied()
                .find(|f| said.contains(f))
                .unwrap_or(a);
            for &f in &whole {
                if f != a {
                    out.first.remove(&f);
                }
                let face = self.carried(f, &mut finished, meter)?;
                if face == Some(true) {
                    continue;
                }
                for (b, e) in self.across_edges(f, picks, meter)? {
                    if whole.contains(&b)
                        || walls.contains_key(&b)
                        || self.bends_away(e, meter)? != Some(true)
                    {
                        continue;
                    }
                    let next = self.carried(b, &mut finished, meter)?;
                    if next == Some(true) {
                        continue;
                    }
                    match self.covered(e, &mut finished, meter)? {
                        Covered::Own if face.is_none() || next.is_none() => out.unread = true,
                        Covered::Own => {
                            out.second = Some([a, b]);
                            return Ok(out);
                        }
                        Covered::Unread => out.unread = true,
                        Covered::No | Covered::Other => {}
                    }
                }
            }
        }
        out.first.retain(|f| said.contains(f));
        Ok(out)
    }

    /// The walls of the notch that the end is one side of: those of `held`, `true`, and those that it stood short of.
    /// There one of `bounds`, as the block's side, cuts the end, and the wall comes next after it along
    /// the outline of a wall known, round an edge that does not bend away, or smoothly. What the end's walls lead to
    /// without such a face between, as the far end of a post, is no wall of its notch.
    fn notch(
        &mut self,
        held: BTreeSet<FaceId>,
        bounds: &BTreeSet<FaceId>,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<BTreeMap<FaceId, bool>, LocalError> {
        let end = self.face.id();
        let mut next: Vec<(FaceId, FaceId)> = held.iter().map(|&w| (w, end)).collect();
        let mut out: BTreeMap<FaceId, bool> = held.into_iter().map(|w| (w, true)).collect();
        while let Some((w, came)) = next.pop() {
            for l in self.body.face(w).into_iter().flat_map(Face::loops) {
                let mut sides: Vec<(FaceId, Edge<'a>, Use<'a>)> = Vec::new();
                for u in l.uses() {
                    let e = u.edge();
                    meter.spend(1 + e.fins().len())?;
                    let far = e.fins().map(|x| x.face).find(|&f| f != w);
                    sides.extend(far.map(|f| (f, e, u)));
                }
                let n = sides.len();
                for k in (0..n).filter(|&k| sides.get(k).is_some_and(|x| x.0 == came)) {
                    // On from there, and back.
                    for step in [1, n - 1] {
                        // The face between may stand there with its corner alone.
                        let Some(&(_, _, u)) = sides.get(k) else {
                            break;
                        };
                        let corner = if step == 1 { u.end() } else { u.start() };
                        let mut cut = false;
                        for e in star(corner, meter)? {
                            meter.spend(e.fins().len())?;
                            cut |= e.fins().any(|x| bounds.contains(&x.face));
                        }
                        for i in 1..n {
                            let Some(&(f, e, _)) = sides.get((k + i * step) % n) else {
                                break;
                            };
                            meter.spend(1)?;
                            if bounds.contains(&f) {
                                cut = true;
                                continue;
                            }
                            if cut
                                && f != end
                                && !picks.contains(&f)
                                && !out.contains_key(&f)
                                && self.bends_away(e, meter)? != Some(true)
                            {
                                for g in self.pieces(f, meter)? {
                                    if let Entry::Vacant(new) = out.entry(g) {
                                        new.insert(false);
                                        next.push((g, w));
                                    }
                                }
                            }
                            break;
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    /// Whether `f` went along with a moved face, as a round at its foot does: it is still there, and each piece of it is
    /// measured to lie off its old surface. Its old edges say nothing of what the end has gone round. `None` where that is
    /// not told.
    fn carried(
        &self,
        f: FaceId,
        finished: &mut Finished<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        if let Some(&told) = finished.along.get(&f) {
            return Ok(told);
        }
        let told = self.goes_along(f, finished.body, finished.went, meter)?;
        finished.along.insert(f, told);
        Ok(told)
    }

    fn goes_along(
        &self,
        f: FaceId,
        made: &Brep,
        went: &Went<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let Some((old, over)) = self.body.face(f).zip(self.body.bounding_box()) else {
            return Ok(Some(false));
        };
        let (mut there, mut told) = (false, true);
        for new in went.pieces(f).filter_map(|x| made.face(x)) {
            meter.spend(1)?;
            if same_surface(old.surface(), new.surface(), &over, self.body.resolution()) {
                return Ok(Some(false));
            }
            there = true;
            let mut off = false;
            for (from, on) in [
                ((self.body, f), (made, new.id())),
                ((made, new.id()), (self.body, f)),
            ] {
                match self.outline_on(from, on, meter)? {
                    Some(true) => return Ok(Some(false)),
                    Some(false) => off = true,
                    None => {}
                }
            }
            told &= off;
        }
        Ok(told.then_some(there))
    }

    /// Whether the outline of the first face lies on the surface of the second, by the start and the middle of each edge. A
    /// freeform wall that was only made longer is no equal record, but its old outline lies on it. `Some(false)` where
    /// a point stands square off that surface. `None` where no point does and some foot is not told or is the
    /// nearest one on the rim of a net, which the surface may go on past.
    pub(super) fn outline_on(
        &self,
        (body, f): (&Brep, FaceId),
        (on, g): (&Brep, FaceId),
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let halted = |e: BodyqError| match e {
            BodyqError::Cancelled => Err(LocalError::Stopped),
            BodyqError::Exhausted { limit } => {
                Err(CurveError::Exhausted(Exhausted { limit }).into())
            }
            _ => Ok(()),
        };
        let mut told = true;
        for u in body.face(f).into_iter().flat_map(Face::uses) {
            meter.spend(1)?;
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let middle = curve.point(0.5 * (interval.min() + interval.max()));
            // A point stands off by more than its coordinates are rounded by, or it says nothing.
            let grain = grain(&[e.start().point(), e.end().point(), middle]);
            for p in [e.start().point(), middle] {
                meter.spend(1)?;
                let foot = match scx_bodyq::face_uv(on, g, p, meter.budget, meter.stop) {
                    Ok(x) if x.gap.mm() <= self.zone => continue,
                    Ok(x) => x,
                    Err(e) => {
                        halted(e)?;
                        told = false;
                        continue;
                    }
                };
                if foot.gap.mm() <= self.zone + grain {
                    told = false;
                    continue;
                }
                let off = p - foot.point;
                let normal = scx_bodyq::outward_normal(on, g, foot.uv).ok().flatten();
                if normal.is_some_and(|n| (off - n * off.dot(n)).length() <= self.zone) {
                    return Ok(Some(false));
                }
                told = false;
            }
        }
        Ok(told.then_some(true))
    }

    /// The other faces across the edges of `f`, but the end and those picked.
    fn across_edges(
        &self,
        f: FaceId,
        picks: &BTreeSet<FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<(FaceId, Edge<'a>)>, LocalError> {
        let mut out = Vec::new();
        for u in self.body.face(f).into_iter().flat_map(Face::uses) {
            let e = u.edge();
            meter.spend(1 + e.fins().len())?;
            let other = |g: &FaceId| *g != f && *g != self.face.id() && !picks.contains(g);
            out.extend(e.fins().map(|x| x.face).filter(other).map(|g| (g, e)));
        }
        Ok(out)
    }

    /// `f` and the faces that go on from it on its surface.
    pub(super) fn pieces(
        &mut self,
        f: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<BTreeSet<FaceId>, LocalError> {
        let (body, none) = (self.body, BTreeSet::new());
        let mut out = BTreeSet::from([f]);
        let mut next = vec![f];
        while let Some(g) = next.pop() {
            for (h, _) in self.across_edges(g, &none, meter)? {
                if out.contains(&h) {
                    continue;
                }
                meter.spend(1)?;
                let one = body.face(f).zip(body.face(h)).is_some_and(|(a, b)| {
                    body.bounding_box().is_some_and(|over| {
                        same_surface(a.surface(), b.surface(), &over, body.resolution())
                    })
                });
                if one || self.level(f, h, meter)? {
                    out.insert(h);
                    next.push(h);
                }
            }
        }
        Ok(out)
    }

    /// Whether part of the old edge `e` is covered. It is cut where corners of the finished body lie on it and where
    /// it crosses a plane that bounds what the end put in. Where all of that is flat and every crossing is known,
    /// each piece lies in one place, and its middle tells it. Otherwise the pieces are asked at the quarters too: what
    /// is found covered there is, but a miss is no proof, and leaves the edge unread. On the boundary is not covered. A
    /// point that cannot be told leaves the edge unread as well, unless another one is covered.
    fn covered(
        &self,
        e: Edge<'a>,
        finished: &mut Finished<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<Covered, LocalError> {
        if let Some(&told) = finished.known.get(&e.id()) {
            return Ok(told);
        }
        let told = self.ask(e, finished, meter)?;
        finished.known.insert(e.id(), told);
        Ok(told)
    }

    fn ask(
        &self,
        e: Edge<'a>,
        finished: &Finished<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<Covered, LocalError> {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(Covered::No);
        };
        let made = finished.body;
        let ends = |e: Edge<'_>| [e.start().point(), e.end().point()];
        // An edge that is still there whole is on the boundary.
        if made.edge(e.id()).is_some_and(|x| ends(x) == ends(e)) {
            return Ok(Covered::No);
        }
        let (lo, hi) = (interval.min(), interval.max());
        // The points asked about below lie in the box round the edge, or are the feet of such on the end before and after.
        let asked: Vec<Point3> = corners(curve, [lo, hi], Point3::ORIGIN, meter)?
            .map(Vec3::to_point)
            .flat_map(|p| {
                let off = self.before(p);
                [0., -off, self.travel - off].map(|by| p + self.ahead * by)
            })
            .collect();
        let places = made.vertices().map(Vertex::point);
        let on = if coarse(&asked, self.zone) {
            None
        } else {
            corners_on(curve, *interval, places, self.zone, meter)?
        };
        let Some(on) = on else {
            return Ok(Covered::Unread);
        };
        let mut cuts = vec![lo, hi];
        cuts.extend(on);
        let line = straight(e);
        // A crossing with a plane reads a freeform curve through.
        let walk = walked(curve, [lo, hi]);
        let mut sure = finished.flat;
        for &plane in &finished.planes {
            meter.spend(walk)?;
            match crossings(curve, *interval, line, plane) {
                Some(ts) => cuts.extend(ts),
                None => sure = false,
            }
        }
        cuts.retain(|t| (lo..=hi).contains(t));
        cuts.sort_by(f64::total_cmp);
        let cuts = apart(curve, &cuts, self.zone, meter)?;
        let shares: &[f64] = if sure { &[0.5] } else { &[0.25, 0.5, 0.75] };
        let mut rims = None;
        let mut told = Covered::No;
        let mut stretches = Vec::new();
        for w in cuts.windows(2) {
            let &[a, b] = w else { continue };
            if a < b {
                let foot = |p: Point3| p - self.ahead * self.before(p);
                stretches.extend(finished.holes.beside(
                    curve,
                    [a, b],
                    self.ahead,
                    foot,
                    self.zone,
                    meter,
                )?);
            }
        }
        for ([a, b], doubt) in stretches {
            for s in shares {
                let at = a + s * (b - a);
                let p = curve.point(at);
                if height(curve, at, self.at, self.ahead) >= self.travel - self.zone {
                    continue;
                }
                match finished.solid_at(p, meter)? {
                    Some(At::In(solid)) if solid == (self.way > 0.) => {}
                    // Where the edge is still one there is a corner between it and what is covered.
                    Some(At::Edge) => continue,
                    Some(_) if sure => continue,
                    _ => {
                        told = Covered::Unread;
                        continue;
                    }
                }
                if doubt {
                    told = Covered::Unread;
                    continue;
                }
                // It is under the end or beside it from one rim to the next.
                let rims = if let Some(r) = &rims {
                    r
                } else {
                    let mut all = Vec::new();
                    for &(at, n) in &finished.rims {
                        meter.spend(walk)?;
                        all.extend(
                            crossings(curve, *interval, line, (at, n, 0.))
                                .into_iter()
                                .flatten(),
                        );
                    }
                    all.sort_by(f64::total_cmp);
                    &*rims.insert(all)
                };
                // Where the piece may not be covered whole, what is known is the point.
                let mut asked = vec![at];
                if sure {
                    // perf: two searches, and the crossings between are paid for before they are read.
                    let from = rims.partition_point(|&t| t <= a);
                    let to = rims.partition_point(|&t| t < b);
                    let inner = rims.get(from..to).unwrap_or_default();
                    meter.spend(2 + inner.len())?;
                    let inner = inner.iter().copied();
                    let stops: Vec<f64> = [a].into_iter().chain(inner).chain([b]).collect();
                    // A crossing at the cut itself bounds no piece: its middle would be that corner.
                    let stops = apart(curve, &stops, self.zone, meter)?;
                    asked = stops
                        .windows(2)
                        .map(|w| w.iter().sum::<f64>() * 0.5)
                        .collect();
                }
                for t in asked {
                    let p = curve.point(t);
                    let foot = p + self.ahead * (self.travel - self.before(p));
                    match finished.answers((curve, t), foot, meter)? {
                        Some(true) => return Ok(Covered::Own),
                        Some(false) if told == Covered::No => told = Covered::Other,
                        Some(false) => {}
                        None => told = Covered::Unread,
                    }
                }
            }
        }
        Ok(told)
    }
}

/// Whether coordinates like those of `points` are too coarse to place a point to the resolution.
fn coarse(points: &[Point3], zone: f64) -> bool {
    grain(points) > BORDER * zone
}

/// Where the corners at `places` lie on `curve` over `over`. `None` where one can't be told, or stands so far out that the
/// body it is of is too coarse to be asked. Each is paid for before it is read.
pub(super) fn corners_on(
    curve: &Curve,
    over: Extent1d,
    places: impl Iterator<Item = Point3>,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<f64>>, LocalError> {
    let mut out = Vec::new();
    for p in places {
        meter.spend(1)?;
        if coarse(&[p], zone) {
            return Ok(None);
        }
        match meter.walk(|budget, stop| curve.invert_within(p, Some(&over), budget, stop)) {
            Ok(x) if x.foot().distance <= zone => out.push(x.foot().at),
            Ok(_) => {}
            Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                return Err(e);
            }
            Err(_) => return Ok(None),
        }
    }
    Ok(Some(out))
}

/// `cuts`, in their order, without those that a stretch no longer than `zone` parts from the one before, all of it: two
/// readings of one corner are one cut. The first and the last stay, so that no length of the curve is left out: what
/// lay between two such cuts goes with the piece beside it.
pub(super) fn apart(
    curve: &Curve,
    cuts: &[f64],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Vec<f64>, LocalError> {
    let mut out: Vec<f64> = Vec::with_capacity(cuts.len());
    for &t in cuts {
        let Some(&from) = out.last() else {
            out.push(t);
            continue;
        };
        if from < t
            && corners(curve, [from, t], curve.point(from), meter)?.any(|c| c.length() > zone)
        {
            out.push(t);
        }
    }
    if let Some(&end) = cuts.last()
        && out.last() != Some(&end)
    {
        if out.len() > 1 {
            out.pop();
        }
        out.push(end);
    }
    Ok(out)
}

/// How far the point of `curve` at `t` stands along `n` from `at`, without the coordinates of that point: they are rounded
/// by where the body stands.
fn height(curve: &Curve, t: f64, at: Point3, n: Vec3) -> f64 {
    curve.point_about(t, at).dot(n)
}

/// Where `curve` over `over`, a line as `line` says, crosses the plane square to `n` that stands `up` along it from
/// `at`. `None` where that is not known.
fn crossings(
    curve: &Curve,
    over: Extent1d,
    line: bool,
    (at, n, up): (Point3, Vec3, f64),
) -> Option<Vec<f64>> {
    let (lo, hi) = (over.min(), over.max());
    let off = |t: f64| height(curve, t, at, n) - up;
    if line {
        let (a, b) = (off(lo), off(hi));
        return Some(if a * b < 0. {
            vec![lo + (hi - lo) * (a / (a - b))]
        } else {
            Vec::new()
        });
    }
    if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        // The height over the plane is k + a cos t + b sin t.
        let (p, q) = (off(0.), off(PI));
        let (k, a) = (0.5 * (p + q), 0.5 * (p - q));
        let b = off(FRAC_PI_2) - k;
        let far = fmath::hypot(a, b);
        if k.abs() >= far {
            return Some(Vec::new());
        }
        let (mid, half) = (fmath::atan2(b, a), fmath::acos(-k / far));
        let turned = |t: f64| t + ((lo - t) / TAU).ceil() * TAU;
        let mut out = vec![turned(mid - half), turned(mid + half)];
        out.retain(|t| *t <= hi);
        return Some(out);
    }
    match curve.plane_crossings(over, at + n * up, n)? {
        0 => Some(Vec::new()),
        1 => {
            // It runs one way there: halved to where the sign turns.
            let (mut a, mut b) = (lo, hi);
            let rises = off(b) > 0.;
            if (off(a) > 0.) == rises {
                return Some(Vec::new());
            }
            for _ in 0..HALVINGS {
                let t = 0.5 * (a + b);
                if (off(t) > 0.) == rises {
                    b = t;
                } else {
                    a = t;
                }
            }
            Some(vec![0.5 * (a + b)])
        }
        _ => None,
    }
}

/// Where a point lies against the finished body.
enum At {
    /// In a region, of material or not.
    In(bool),
    /// On an edge or a corner.
    Edge,
    Face,
}

impl Finished<'_> {
    /// Takes in what the end became, its rims along `ahead`, and the planes of the faces beside it.
    fn beside(
        &mut self,
        end: FaceId,
        ahead: Vec3,
        went: &Went<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<(), LocalError> {
        let mut known = BTreeMap::new();
        let mut read = BTreeSet::new();
        for piece in went.pieces(end).filter_map(|f| self.body.face(f)) {
            self.ends.push(piece.id());
            for u in piece.uses() {
                meter.spend(1 + u.edge().fins().len())?;
                if straight(u.edge()) {
                    let [p, q] = [u.start().point(), u.end().point()];
                    self.rims.push((p, ahead.cross(q - p)));
                }
                for f in u.edge().fins().map(|x| x.face) {
                    if read.insert(f) {
                        let plane = flat(self.body, f, &mut known, meter)?;
                        self.flat &= plane.is_some();
                        self.planes.extend(plane.map(|(at, n)| (at, n, 0.)));
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether the end answers for the covered point `p` of an edge, whose foot on it is `foot`; `None` where that is not told.
    fn answers(
        &self,
        p: (&Curve, f64),
        foot: Point3,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let mut passed = Some(false);
        for x in self.others {
            meter.spend(1)?;
            match x.passed(self.before, p, meter)? {
                Some(true) => {
                    passed = Some(true);
                    break;
                }
                Some(false) => {}
                None => passed = None,
            }
        }
        if passed == Some(false) {
            return Ok(Some(true));
        }
        // Where that is not told, only its own foot says that it answers.
        let own = self.ends_at(foot, meter)?;
        Ok(own.filter(|&own| own || passed.is_some()))
    }

    /// Whether `p` lies inside what the end became, off its edges, `None` where that is not told.
    fn ends_at(&self, p: Point3, meter: &mut Meter<'_>) -> Result<Option<bool>, LocalError> {
        let mut told = Some(false);
        for &f in &self.ends {
            meter.spend(1)?;
            match scx_bodyq::face_interior(self.body, f, p, meter.budget, meter.stop) {
                Ok(true) => return Ok(Some(true)),
                Ok(false) => {}
                Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(CurveError::Exhausted(Exhausted { limit }).into());
                }
                Err(_) => told = None,
            }
        }
        Ok(told)
    }

    fn solid_at(&self, p: Point3, meter: &mut Meter<'_>) -> Result<Option<At>, LocalError> {
        solid_at(self.body, p, self.proofs, meter)
    }
}

/// Where `p` lies against `body`, `None` where that is not told. A halt is an error.
fn solid_at(
    body: &Brep,
    p: Point3,
    proofs: Proofs,
    meter: &mut Meter<'_>,
) -> Result<Option<At>, LocalError> {
    meter.spend(1)?;
    match scx_bodyq::classify_witness_under(body, p, proofs, meter.budget, meter.stop) {
        Ok(PointClass::In(r)) => Ok(body.region(r).map(|r: Region<'_>| At::In(r.is_solid()))),
        Ok(PointClass::On(Entity::Face(_))) => Ok(Some(At::Face)),
        Ok(PointClass::On(_)) => Ok(Some(At::Edge)),
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(BodyqError::Exhausted { limit }) => {
            Err(CurveError::Exhausted(Exhausted { limit }).into())
        }
        Ok(_) | Err(_) => Ok(None),
    }
}
