// Written for solidcorex. Apache-2.0.
//! A chamfer round the whole rim of a cylinder whose faces are nets (row `PF12055`): the nets are put
//! on the plane and the cylinder they are proved to be, and the chamfer is made there.
//!
//! On the nets a held distance is an arc length along the wall's section, read again at every step of
//! every station, and the band is a net fitted to the march: some fifty times the work of the cone
//! between two circles that the exact faces give. The body is the same within what the operation
//! keeps, and the caller sees the difference: the faces of the rim that are left are a plane and a
//! cylinder, with their own parameters.
//!
//! **What is taken.** The picked edges are parted into runs that meet at their ends. A run is a rim where
//! every vertex of it joins two of its ends and every piece lies on one circle between a plane and a
//! cylinder, each the face's own surface or proved ([`Rim::forms`]): every piece is asked, and both its
//! faces, each face once.
//!
//! **What is proved of a net.** Over the whole of its face, the part the chamfer leaves with it: within
//! the approximation limit of the form, its normals on the net's own side and nothing owed, in Sample
//! as in Prove ([`Flats::plane`], [`Flats::wall`]). The face does not run on past the net's end, where
//! nothing is proved. Every edge of the face, at the rim, at the other end, round a hole and both uses of
//! the seam, stays on the form within half that limit and has a record that lets it
//! ([`crate::flat::edges_stay`]), so no edge or vertex moves.
//!
//! **What is left on its nets.** A chamfer that reaches, or may reach, another edge of its faces, or the
//! middle of a plane that is not proved to lie outside the rim ([`Rim::has_room`]). There the last thousandth of the resolution says which strip,
//! edge or face is left, and the faces were moved by more than that; past it the band would need the
//! nets where they were not proved. So nothing about such a size is changed here. A rim beside
//! another pick that is no such rim is left too.
//!
//! Where any of it is not proved the body is blended as it was given, with what is left of the budget. All
//! of the reading is paid for before it is done, a pick that has no net beside it too, and an edge by what
//! its curve holds.
//! With promotion off nothing is read.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Raise};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::edge_reach::{Found, Framed, Piece, poles};
use crate::flat::{Flats, OnPlanes};
use crate::insert::InsertError;
use crate::made_corner::{self, MadeCorner};
use crate::{BlendAsk, Chamfer, Size};

/// A closed run of picked edges, each with its two faces.
#[derive(Default)]
struct Rim {
    pieces: BTreeMap<EdgeId, [FaceId; 2]>,
}

/// The one circle a rim's pieces lie on.
struct Round {
    /// At its centre, z square to its plane.
    frame: Frame,
    radius: f64,
}

/// The faces of a rim by what they are.
#[derive(Default)]
struct Forms {
    planes: BTreeSet<FaceId>,
    walls: BTreeSet<FaceId>,
}

impl Forms {
    /// All of them.
    fn faces(&self) -> impl Iterator<Item = FaceId> + '_ {
        self.planes.iter().chain(&self.walls).copied()
    }
}

/// How far back from the edge the blend of `ask` may reach along a plane and a cylinder square to it, mm;
/// `None` for a size that is not one number.
fn reach(ask: &BlendAsk) -> Option<f64> {
    let far = match &ask.size {
        Size::Radius(r) | Size::ChordWidth(r) => r.mm(),
        Size::Chamfer(Chamfer::Equal(d)) => d.mm(),
        Size::Chamfer(
            Chamfer::Distances { first, second, .. } | Chamfer::Offsets { first, second, .. },
        ) => first.mm().max(second.mm()),
        Size::Chamfer(Chamfer::DistanceAngle {
            distance, angle, ..
        }) => {
            let across = distance.mm() * scx_num::fmath::tan(*angle);
            // at a right angle or more it does not come back to the other face
            if across > 0.0 {
                distance.mm().max(across)
            } else {
                return None;
            }
        }
        // a circle touched is read as its ball before a rim is looked at (`crate::touching`)
        Size::Law(_) | Size::Touches(_) => return None,
    };
    (far.is_finite() && far > 0.0).then_some(far)
}

/// The most knot spans of an edge that one enclosure reads, between two looks at the stop.
const SPANS: usize = 16;

/// How many asks, picked edges and faces beside them one unit pays for while no net is found beside a
/// chamfer: each is one look-up, as [`crate::touch_strip`] reads an edge's ends. A request of fewer pays
/// nothing.
const A_UNIT: u64 = 64;

/// Asks the stop, then pays `n` units.
fn pay(n: u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
    #[cfg(test)]
    tests::sets_the_stop(cx.stop);
    cx.stop.check().map_err(|_| InsertError::Stopped)?;
    Ok(budget.charge(n)?)
}

/// The nets beside the closed rims of cylinders that `asks` chamfer, each with the plane or cylinder to
/// put it on (module docs), and a vertex of the first such rim; `None` where there is none.
///
/// perf: PF12055: for every blend with promotion on, one pass over the asks, their edges and the faces beside
/// those, a unit for [`A_UNIT`] of them. For a chamfer with a net beside it only, the picks' ends too, and for a closed run one
/// recognition of each net, its edges held to the form and the other edges of its faces enclosed against the
/// rim.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn on_forms(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(VertexId, OnPlanes)>, InsertError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    // whether a net lies beside a chamfer: only then is there anything to do
    let mut any = false;
    let mut looked = 0;
    let mut look = |budget: &mut Budget| {
        looked += 1;
        if looked % A_UNIT == 0 {
            pay(1, budget, cx)?;
        }
        Ok::<_, InsertError>(())
    };
    // each pick with how far its blend reaches, the farther where it is picked twice
    let mut picks: BTreeMap<EdgeId, Option<f64>> = BTreeMap::new();
    let mut chamfered: BTreeSet<EdgeId> = BTreeSet::new();
    for ask in asks {
        look(budget)?;
        let far = reach(ask);
        for &e in &ask.edges {
            look(budget)?;
            picks
                .entry(e)
                .and_modify(|had| *had = had.zip(far).map(|(a, b)| a.max(b)))
                .or_insert(far);
            if ask.section == Section::Chord {
                chamfered.insert(e);
                for u in body.edge(e).into_iter().flat_map(Edge::fins) {
                    if any {
                        break;
                    }
                    look(budget)?;
                    any = net(u.face);
                }
            }
        }
    }
    if !any {
        return Ok(None);
    }
    // every closed rim among the picks, by what its faces are: a blend beside a chamfer's says how much
    // of a face the two leave
    let mut nets = Nets::default();
    let mut read = Vec::new();
    for rim in rims(body, &picks, budget, cx)? {
        let Some(round) = rim.round(body, budget, cx)? else {
            continue;
        };
        if let Some(forms) = rim.forms(body, &mut nets, budget, cx)? {
            read.push((rim, round, forms));
        }
    }
    let known: BTreeSet<EdgeId> = read
        .iter()
        .flat_map(|r| r.0.pieces.keys().copied())
        .collect();
    for (e, far) in &mut picks {
        *far = far.filter(|_| known.contains(e));
    }
    let mut on: BTreeMap<FaceId, Surface> = BTreeMap::new();
    let mut first = None;
    for (rim, round, forms) in &read {
        let put: Vec<(FaceId, Surface)> = forms
            .faces()
            .filter_map(|f| Some((f, nets.read.get(&f)?.clone()?)))
            .collect();
        if put.is_empty()
            || !rim.pieces.keys().any(|e| chamfered.contains(e))
            || !rim.has_room(body, round, forms, &picks, budget, cx)?
        {
            continue;
        }
        first = first.or_else(|| Some(body.edge(*rim.pieces.keys().next()?)?.start().id()));
        on.extend(put);
    }
    Ok(first.map(|v| (v, on.into_iter().collect())))
}

/// The nets read, each once, with the plane or cylinder it is proved to be.
#[derive(Default)]
struct Nets {
    flats: Flats,
    read: BTreeMap<FaceId, Option<Surface>>,
}

impl Nets {
    /// What the net of `face` is ([`Flats::form`]).
    fn form(
        &mut self,
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Surface>, InsertError> {
        if let Some(known) = self.read.get(&face) {
            return Ok(known.clone());
        }
        let form = self.flats.form(body, face, budget, cx)?;
        self.read.insert(face, form.clone());
        Ok(form)
    }
}

/// The runs of `picks` that meet end to end and close, each vertex of one an end of two of its pieces (a
/// whole circle's one vertex is both its ends), and each piece between two faces.
fn rims(
    body: &Brep,
    picks: &BTreeMap<EdgeId, Option<f64>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Rim>, InsertError> {
    let ends = |e: EdgeId| body.edge(e).into_iter().flat_map(Edge::ends);
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in picks.keys() {
        pay(1, budget, cx)?;
        for v in ends(e) {
            at.entry(v).or_default().push(e);
        }
    }
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for &from in picks.keys() {
        if !seen.insert(from) {
            continue;
        }
        let (mut rim, mut closed, mut next) = (Rim::default(), true, vec![from]);
        while let Some(e) = next.pop() {
            pay(1, budget, cx)?;
            let faces: Vec<FaceId> = body
                .edge(e)
                .into_iter()
                .flat_map(|e| e.fins().map(|f| f.face).take(3).collect::<Vec<_>>())
                .collect();
            match *faces.as_slice() {
                [a, b] if a != b => {
                    rim.pieces.insert(e, [a, b]);
                }
                _ => closed = false,
            }
            for v in ends(e) {
                let there = at.get(&v).map_or(&[][..], Vec::as_slice);
                closed &= there.len() == 2;
                for &o in there {
                    pay(1, budget, cx)?;
                    if seen.insert(o) {
                        next.push(o);
                    }
                }
            }
        }
        if closed {
            out.push(rim);
        }
    }
    Ok(out)
}

impl Rim {
    /// The circle all the pieces lie on, each other piece's within the approximation limit of the
    /// first's.
    fn round(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Round>, InsertError> {
        let tol = cx.doc.resolution().approx().mm();
        let mut found: Option<Round> = None;
        for e in self.pieces.keys() {
            pay(1, budget, cx)?;
            let Some(EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            }) = body.edge(*e).map(Edge::shape)
            else {
                return Ok(None);
            };
            let (f, r) = (c.frame(), c.radius().mm());
            let Some(one) = &found else {
                found = Some(Round {
                    frame: *f,
                    radius: r,
                });
                continue;
            };
            let (z, w): (Vec3, Vec3) = (one.frame.z().into(), f.z().into());
            let apart = (f.origin() - one.frame.origin()).length()
                + (r - one.radius).abs()
                + z.cross(w).length() * r;
            if apart > tol || apart.is_nan() {
                return Ok(None);
            }
        }
        Ok(found)
    }

    /// The rim's faces by what they are; `None` unless every piece is between a plane and a cylinder,
    /// as they are or proved.
    fn forms(
        &self,
        body: &Brep,
        nets: &mut Nets,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Forms>, InsertError> {
        let mut forms = Forms::default();
        let faces: BTreeSet<FaceId> = self.pieces.values().flatten().copied().collect();
        for face in faces {
            pay(1, budget, cx)?;
            let Some(f) = body.face(face) else {
                return Ok(None);
            };
            let s = match f.surface() {
                Surface::Nurbs(_) => match nets.form(body, face, budget, cx)? {
                    Some(s) => s,
                    None => return Ok(None),
                },
                s => s.clone(),
            };
            match s {
                Surface::Plane(_) => forms.planes.insert(face),
                Surface::Cylinder(_) => forms.walls.insert(face),
                _ => return Ok(None),
            };
        }
        let between = self
            .pieces
            .values()
            .all(|p| p.iter().filter(|f| forms.planes.contains(f)).count() == 1);
        Ok(between.then_some(forms))
    }

    /// Whether the blends of `picks` stay on the rim's faces short of every other edge of them and of
    /// the middle of the planes inside the rim, with a strip left between that the resolution keeps
    /// whichever way the faces moved.
    ///
    /// By enclosures of the edges against the rim's circle, and for a joint, which the band crosses, by the
    /// place it ends: in doubt there is no room.
    ///
    /// The pieces of the rim cover its circle, so a plane, which is one piece and has no edge within it, lies
    /// all inside the circle or all outside, each of the rim's for itself. One point of its outline
    /// farther out than the strip tells that it lies outside, where the band has no middle to reach; that
    /// point says nothing of how near any edge comes.
    fn has_room(
        &self,
        body: &Brep,
        round: &Round,
        forms: &Forms,
        picks: &BTreeMap<EdgeId, Option<f64>>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let mut far = 0.0_f64;
        for e in self.pieces.keys() {
            let Some(d) = picks.get(e).copied().flatten() else {
                return Ok(false);
            };
            far = far.max(d);
        }
        // a strip thinner than the zone goes; the form and the net, and an edge and the form, are each
        // apart by the approximation limit at most, at the rail and at the edge, and the pieces of the
        // rim by as much
        let limit = cx.doc.resolution().approx().mm();
        let left = body.resolution().zone().mm() + 4.0 * limit;
        let mut corners: BTreeSet<VertexId> = BTreeSet::new();
        for e in self.pieces.keys() {
            pay(1, budget, cx)?;
            corners.extend(body.edge(*e).into_iter().flat_map(Edge::ends));
        }
        for (faces, on_plane) in [(&forms.planes, true), (&forms.walls, false)] {
            for &face in faces {
                let mut outside = !on_plane;
                for u in body.face(face).into_iter().flat_map(Face::uses) {
                    pay(1, budget, cx)?;
                    let e = u.edge();
                    if self.pieces.contains_key(&e.id()) {
                        continue;
                    }
                    let EdgeShape::Curve { curve, .. } = e.shape() else {
                        // a point: no net proved a plane or a cylinder has one
                        return Ok(false);
                    };
                    // a seam, or the joint of two pieces of the plane or of the wall, that runs out from
                    // the rim: the band crosses it, and where it ends other edges begin
                    let joint = e.ends().iter().any(|v| corners.contains(v))
                        && e.fins().all(|x| faces.contains(&x.face));
                    let other = match picks.get(&e.id()) {
                        Some(Some(d)) => *d,
                        Some(None) => return Ok(false),
                        None => 0.0,
                    };
                    if joint && other > 0.0 {
                        return Ok(false);
                    }
                    if joint {
                        for v in [e.start(), e.end()] {
                            let end = round.frame.to_local(v.point());
                            if !corners.contains(&v.id()) && apart(end, round.radius) < far + left {
                                return Ok(false);
                            }
                        }
                        if outside {
                            continue;
                        }
                    }
                    // the whole curve is copied into the rim's frame
                    pay(poles(curve) as u64, budget, cx)?;
                    let Some(edge) = Framed::new(body, e.id(), &round.frame) else {
                        return Ok(false);
                    };
                    if !joint && near(&edge, round.radius, far + other + left, budget, cx)? {
                        return Ok(false);
                    }
                    let m = edge.middle();
                    outside |= length(m.x, m.y) > round.radius + left;
                }
                if !outside && far + left >= round.radius {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// Whether some of `edge`, seen from the middle of the rim's circle of radius `r`, may be nearer to
/// that circle than `reach`: a block of [`SPANS`] spans at a time, each enclosure paid by the spans it
/// reads.
fn near(
    edge: &Framed,
    r: f64,
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let read = |edge: &Framed, at: [f64; 2], p: &Piece| {
        let [x, y, z] = p.spans;
        let mid = Vec3::new(0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]), 0.0);
        let out = mid.length();
        // the spans toward the piece's middle and square to it bound its place from the axis best
        let toward = if out > 0.0 {
            mid * (1.0 / out)
        } else {
            Vec3::X
        };
        let ahead = edge.along(at, toward);
        let aside = edge.along(at, Vec3::new(-toward.y, toward.x, 0.0));
        let least = ahead[0].max(0.0);
        let most = length(
            ahead[0].abs().max(ahead[1].abs()),
            aside[0].abs().max(aside[1].abs()),
        );
        let across = (least - r).max(r - most).max(0.0);
        let up = z[0].max(-z[1]).max(0.0);
        if length(across, up) >= reach {
            Found::Clear
        } else if apart(p.mid, r) < reach {
            // one point so near settles it
            Found::At(0.0)
        } else {
            Found::Above(0.0)
        }
    };
    for block in edge.blocks(SPANS) {
        pay(0, budget, cx)?;
        let found = block.least_priced(tol, budget, cx.stop, |at| block.price(at), read)?;
        if found.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How far `p` is from the circle of radius `r` about the origin, square to z.
fn apart(p: Point3, r: f64) -> f64 {
    length(length(p.x, p.y) - r, p.z)
}

/// The length of (`a`, `b`).
fn length(a: f64, b: f64) -> f64 {
    scx_num::fmath::hypot(a, b)
}

/// The edges of `faces` whose accuracy grew from `before` to `after`, the same body with the faces put on
/// their forms.
pub(crate) fn raises(
    [before, after]: [&Brep; 2],
    on: &OnPlanes,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Raise>, InsertError> {
    let mut out: BTreeMap<EdgeId, Raise> = BTreeMap::new();
    for (face, _) in on {
        for u in before.face(*face).into_iter().flat_map(Face::uses) {
            pay(1, budget, cx)?;
            let e = u.edge();
            let stated = |b: &Brep| b.edge(e.id())?.accuracy()?.stated();
            if let (Some(was), Some(is)) = (stated(before), stated(after))
                && was < is
            {
                out.insert(
                    e.id(),
                    Raise {
                        entity: e.id().into(),
                        before: was,
                        after: is,
                    },
                );
            }
        }
    }
    Ok(out.into_values().collect())
}

/// `raised`, what a blend of the body on its forms raised, with `ours`, what putting it there did
/// ([`raises`]): an edge that both raised is told once, from what it was on the nets, and one that is gone
/// from `body`, the result, not at all. In the entities' order.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn raised_from(
    raised: &mut Vec<Raise>,
    ours: Vec<Raise>,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    // the first of each: one raised by several steps is told by them in turn
    let mut at: BTreeMap<Entity, usize> = BTreeMap::new();
    for (k, r) in raised.iter().enumerate() {
        pay(1, budget, cx)?;
        at.entry(r.entity).or_insert(k);
    }
    for r in ours {
        pay(1, budget, cx)?;
        let Entity::Edge(e) = r.entity else { continue };
        let Some(edge) = body.edge(e) else {
            continue;
        };
        if let Some(had) = at.get(&r.entity).and_then(|&k| raised.get_mut(k)) {
            had.before = r.before;
        } else {
            let after = edge.accuracy().and_then(Recorded::stated);
            let after = after.unwrap_or(r.after);
            raised.push(Raise { after, ..r });
        }
    }
    raised.sort_by_key(|r| r.entity);
    Ok(())
}

/// `then`, the changes that made `body`, told after `first`'s, with `corners`, the blend's, at the vertices
/// `first` was given. The composer is paid for each entry it reads and for the outline of each piece it puts in
/// order ([`Changes::then_by`]), and here each corner for its look-up and for those before it, all before
/// it is done.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn told(
    first: Changes,
    then: Changes,
    corners: Vec<MadeCorner>,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Changes, Vec<MadeCorner>), InsertError> {
    for k in 0..corners.len() {
        pay(1 + k as u64, budget, cx)?;
    }
    let corners = made_corner::traced(corners, &first);
    let changes = first.then_by(then, body, |o| o, |n| pay(n as u64, budget, cx))?;
    Ok((changes, corners))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use core::f64::consts::TAU;
    use std::sync::{Arc, Mutex};

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
    use scx_brep::{Document, Origin, Origins};
    use scx_num::budget::Stop;
    use scx_num::fmath;
    use scx_num::units::{Accuracy, Length};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;
    use crate::{BlendOptions, CornerShape, blend_with};

    /// By the address of a stop, how many looks at it go before the one it is set at.
    static LOOKS: Mutex<BTreeMap<usize, usize>> = Mutex::new(BTreeMap::new());

    /// The looks left at `stop`, now `left`.
    fn looks_left(stop: &Stop, left: Option<usize>) -> Option<usize> {
        let key = core::ptr::from_ref(stop).addr();
        let mut looks = LOOKS.lock().unwrap();
        let had = looks.remove(&key);
        if let Some(n) = left {
            looks.insert(key, n);
        }
        had
    }

    pub(super) fn sets_the_stop(stop: &Stop) {
        match looks_left(stop, None) {
            Some(0) => stop.set(),
            Some(n) => {
                looks_left(stop, Some(n - 1));
            }
            None => {}
        }
    }

    /// `f` on `limit` units, with the stop set at the look `stop_at`.
    fn run<T>(limit: u64, stop_at: Option<usize>, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        looks_left(&stop, stop_at);
        let got = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
        looks_left(&stop, None);
        got
    }

    /// How many looks at the stop `f` takes, each of which ends it.
    fn looks<T>(f: impl Fn(Option<usize>) -> Result<T, InsertError>) -> usize {
        for n in 0..100_000 {
            match f(Some(n)) {
                Ok(_) => return n,
                Err(InsertError::Stopped) => {}
                Err(e) => panic!("look {n}: {e:?}"),
            }
        }
        panic!("no end")
    }

    fn rod(x: f64, low: f64, [r, h]: [f64; 2]) -> Brep {
        let f = Frame::new(Point3::new(x, 0.0, low), Vec3::Z, Vec3::X).unwrap();
        let [r, h] = [r, h].map(Length::from_mm);
        run(u64::MAX, None, |cx| {
            scx_make::cylinder(&f, r, h, cx).unwrap().body
        })
    }

    /// The edge on the circle of radius `r` at the height `z`.
    fn circle_at(body: &Brep, r: f64, z: f64) -> EdgeId {
        let on = |e: &Edge<'_>| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.radius().mm() - r).abs() < 1e-9 && (c.frame().origin().z - z).abs() < 1e-9)
        };
        body.edges().find(on).unwrap().id()
    }

    fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        }
    }

    /// `body` with its whole circle `e` written as a spline of `n` spans.
    fn with_spline(body: &Brep, e: EdgeId, n: u32) -> Brep {
        let Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        }) = body.edge(e).map(|e| e.shape().clone())
        else {
            panic!("no circle");
        };
        let (f, r, half) = (c.frame(), c.radius().mm(), TAU / f64::from(2 * n));
        let (x, y): (Vec3, Vec3) = (f.x().into(), f.y().into());
        let at = |k: u32| interval.min() + interval.length() * f64::from(k) / f64::from(n);
        let (mut knots, mut poles, mut weights) = (vec![at(0)], Vec::new(), Vec::new());
        for k in 0..=2 * n {
            let w = if k % 2 == 0 { 1.0 } else { fmath::cos(half) };
            let (s, c) = fmath::sin_cos(interval.min() + half * f64::from(k % (2 * n)));
            let p = f.origin() + (x * c + y * s) * (r / w);
            poles.push([p.x, p.y, p.z]);
            weights.push(w);
            if k % 2 == 0 {
                knots.extend([at(k / 2); 2]);
            }
        }
        knots.push(at(n));
        let knots = KnotVector::new(2, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, poles, Some(weights)).unwrap(),
        ));
        let doc = Document::default();
        let mut d = body.edit();
        d.edge_mut(e).unwrap().shape = EdgeShape::Curve { curve, interval };
        for u in body.edge(e).unwrap().fins() {
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            d.write_pcurves_fitting(u.face, &doc, Proofs::Prove, &mut all, &stop)
                .unwrap();
        }
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// A disc of radius 40 with a far hole whose rim is a spline of `n` spans: the poles are paid for
    /// before the curve is copied, every span before it is enclosed, and the stop is looked at every
    /// [`SPANS`] of them. Each grant short of the whole ends in the budget, and a stop at any look is heard.
    #[test]
    fn a_far_hole_of_a_long_spline_is_paid_for_by_its_spans() {
        let plate = rod(0.0, 0.0, [40.0, 9.0]);
        let hole = rod(15.0, -1.0, [4.0, 11.0]);
        let bored = run(u64::MAX, None, |cx| {
            boolean(&plate, &hole, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let mut works = Vec::new();
        for n in [64, 128, 256] {
            let body = with_spline(&bored, circle_at(&bored, 4.0, 9.0), n);
            let top = circle_at(&body, 40.0, 9.0);
            let read = |limit: u64, stop_at: Option<usize>| {
                run(limit, stop_at, |cx| {
                    let mut all = Budget::unlimited();
                    let picks = BTreeMap::from([(top, Some(2.5))]);
                    // the rim is read first, and none of the looks is spent on it
                    let looks = looks_left(cx.stop, None);
                    let rim = rims(&body, &picks, &mut all, cx).unwrap().remove(0);
                    let round = rim.round(&body, &mut all, cx).unwrap().unwrap();
                    let mut nets = Nets::default();
                    let forms = rim.forms(&body, &mut nets, &mut all, cx).unwrap().unwrap();
                    looks_left(cx.stop, looks);
                    let mut budget = Budget::new(limit);
                    let got = rim.has_room(&body, &round, &forms, &picks, &mut budget, cx);
                    (got, budget.used())
                })
            };
            let (room, work) = read(u64::MAX, None);
            assert!(room.unwrap());
            let (poles, spans) = (u64::from(2 * n + 1), u64::from(n));
            assert!(work >= poles + spans, "{work} units for {n} spans");
            for grant in (0..work).step_by(7).chain([work - 1]) {
                let (short, _) = read(grant, None);
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{grant} of {work}"
                );
            }
            // too little for the poles: over by them alone, no span of it read
            let (_, used) = read(poles, None);
            assert!(used < 2 * poles + 16, "{used} units on {poles}");
            let looks = looks(|at| read(u64::MAX, at).0);
            assert!(looks >= n as usize / SPANS, "{looks} looks for {n} spans");
            works.push(work);
        }
        let [a, b, c] = works[..] else { panic!() };
        let (one, two) = (b - a, c - b);
        assert!(one.abs_diff(two / 2) <= one / 16, "{works:?}");
    }

    /// Asks with no edge, and picks with no net beside them, are counted all the same, a unit for each
    /// [`A_UNIT`] of them: a request of many is on the budget and hears a stop to its end, and one of a few
    /// pays nothing.
    #[test]
    fn a_miss_is_paid_for_and_stopped() {
        let body = rod(0.0, 0.0, [12.0, 9.0]);
        let rim = circle_at(&body, 12.0, 9.0);
        let read = |empty: usize, limit: u64, stop_at: Option<usize>| {
            // the rim is an ask, its edge and the two faces there
            let mut asks = vec![chamfer(Vec::new(), 1.0); empty];
            asks.push(chamfer(vec![rim], 1.0));
            run(limit, stop_at, |cx| {
                let mut budget = Budget::new(limit);
                let found = on_forms(&body, &asks, &mut budget, cx);
                (found.map(|f| f.is_some()), budget.used())
            })
        };
        for (empty, units) in [(0, 0), (59, 0), (60, 1), (1020, 16)] {
            let (found, work) = read(empty, u64::MAX, None);
            assert_eq!((found.unwrap(), work), (false, units), "{empty}");
            for grant in 0..work {
                let (short, used) = read(empty, grant, None);
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{grant}");
                assert_eq!(used, grant + 1);
            }
            assert_eq!(looks(|at| read(empty, u64::MAX, at).0) as u64, units);
        }
    }

    /// The whole chamfer of a rod of nets: a stop at any look of this route is heard, the last, at the
    /// telling of the history, too.
    #[test]
    fn a_stop_is_heard_to_the_end_of_the_history() {
        let exact = rod(0.0, 0.0, [12.0, 9.0]);
        let body = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
        let asks = [chamfer(vec![circle_at(&body, 12.0, 9.0)], 2.5)];
        let blended = |at: Option<usize>| {
            run(1 << 24, at, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx)
            })
        };
        assert!(looks(blended) > 10);
    }

    /// A rod whose foot rim is in `n` pieces: its wall has that many edges besides the rim's and the seam's.
    fn rod_on_pieces(n: u32) -> (Brep, FaceId) {
        let rod = rod(0.0, 0.0, [12.0, 9.0]);
        let mut d = rod.edit();
        let mut at = circle_at(&rod, 12.0, 0.0);
        let Some(EdgeShape::Curve { interval, .. }) = rod.edge(at).map(|e| e.shape().clone())
        else {
            panic!("no curve");
        };
        let cuts: Vec<f64> = (1..n)
            .map(|k| interval.min() + interval.length() * f64::from(k) / f64::from(n))
            .collect();
        d.split_edge_at(at, &cuts).unwrap();
        let body = d.finish(&Document::default()).unwrap().0;
        at = circle_at(&body, 12.0, 9.0);
        let beside = body.edge(at).unwrap().fins().map(|u| u.face);
        let round = |f: &FaceId| matches!(body.face(*f).unwrap().surface(), Surface::Cylinder(_));
        let wall = beside.into_iter().find(round).unwrap();
        (body, wall)
    }

    /// The wall of a rim, cut in two by the blend and still there: the history puts the two pieces in order by
    /// their outlines, and pays for every use of them. A grant one short is spent, and a stop is heard at every
    /// payment.
    #[test]
    fn a_history_is_paid_for_by_the_outlines_it_reads() {
        let mut works = Vec::new();
        for n in [8, 64, 256] {
            let (body, wall) = rod_on_pieces(n);
            let uses = body.face(wall).unwrap().uses().count() as u64;
            assert!(uses >= u64::from(n));
            let piece = body.faces().map(Face::id).find(|&f| f != wall).unwrap();
            let from = Origins::new(vec![Origin::Face(wall)]);
            let mut then = Changes::default();
            then.faces.created.push((piece, from));
            let tell = |limit: u64, at: Option<usize>| {
                run(limit, at, |cx| {
                    let mut budget = Budget::new(limit);
                    let first = Changes::default();
                    let got = told(first, then.clone(), Vec::new(), &body, &mut budget, cx);
                    (got.map(|(c, _)| c), budget.used())
                })
            };
            let (changes, work) = tell(u64::MAX, None);
            let changes = changes.unwrap();
            assert_eq!(changes, Changes::default().then(then.clone(), &body, |o| o));
            let split = &changes.faces.split;
            assert_eq!(split.len(), 1);
            assert_eq!((split[0].from, split[0].pieces.len()), (wall, 2));
            assert!(work >= uses, "{work} units for {uses} uses");
            for grant in [0, work / 2, work - 1] {
                let (short, _) = tell(grant, None);
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{grant}");
            }
            assert!(tell(work, None).0.is_ok());
            assert!(looks(|at| tell(u64::MAX, at).0) > 0);
            works.push(work);
        }
        let [a, b, c] = works[..] else { panic!() };
        assert!(b >= a + 56 && c >= b + 192, "{works:?}");
    }

    /// Corners are paid for by their pairs, as each is looked for among those before it.
    #[test]
    fn corners_are_paid_for_by_their_pairs() {
        let (body, _) = rod_on_pieces(8);
        let corners: Vec<MadeCorner> = body
            .vertices()
            .filter_map(|v| MadeCorner::new(&body, v.id(), CornerShape::Other, Vec::new()))
            .collect();
        let n = corners.len() as u64;
        assert!(n > 4);
        let tell = |limit: u64, at: Option<usize>| {
            run(limit, at, |cx| {
                let mut budget = Budget::new(limit);
                let none = Changes::default();
                let got = told(none.clone(), none, corners.clone(), &body, &mut budget, cx);
                (got.map(|(_, c)| c.len() as u64), budget.used())
            })
        };
        let (told, work) = tell(u64::MAX, None);
        assert_eq!((told.unwrap(), work), (n, n * (n + 1) / 2));
        assert!(matches!(
            tell(work - 1, None).0,
            Err(InsertError::Exhausted(_))
        ));
        assert_eq!(looks(|at| tell(u64::MAX, at).0) as u64, n);
    }

    /// An edge raised by the forms and twice more by the chamfer keeps its last lengths and is told from
    /// what it was on the nets; one the chamfer did not raise is told as it is on the result; one that is
    /// gone is not told. Each entry is paid for, and a grant one short ends there.
    #[test]
    fn a_repeated_raise_is_told_from_the_first_length() {
        let body = rod(0.0, 0.0, [12.0, 9.0]);
        let [top, foot] = [9.0, 0.0].map(|z| circle_at(&body, 12.0, z));
        let seam = body.edges().map(Edge::id).find(|&e| e != top && e != foot);
        let gone = {
            let more = rod(0.0, 0.0, [12.0, 9.0]);
            let bored = run(u64::MAX, None, |cx| {
                let tool = rod(0.0, -1.0, [4.0, 11.0]);
                boolean(&more, &tool, BooleanOp::Subtract, cx).unwrap().body
            });
            let ids: Vec<EdgeId> = bored.edges().map(Edge::id).collect();
            ids.into_iter().find(|&e| body.edge(e).is_none()).unwrap()
        };
        let raise = |e: EdgeId, [before, after]: [f64; 2]| {
            let [before, after] =
                [before, after].map(|a| Accuracy::new(Length::from_mm(a)).unwrap());
            Raise {
                entity: e.into(),
                before,
                after,
            }
        };
        let seam = seam.unwrap();
        let had = vec![
            raise(foot, [2e-6, 3e-6]),
            raise(foot, [3e-6, 4e-6]),
            raise(top, [1e-6, 2e-6]),
        ];
        let ours = vec![
            raise(foot, [1e-6, 2e-6]),
            raise(seam, [1e-6, 5e-6]),
            raise(gone, [1e-6, 5e-6]),
        ];
        let told = |limit: u64, at: Option<usize>| {
            run(limit, at, |cx| {
                let (mut raised, mut budget) = (had.clone(), Budget::new(limit));
                raised_from(&mut raised, ours.clone(), &body, &mut budget, cx)
                    .map(|()| (raised, budget.used()))
            })
        };
        let (raised, work) = told(u64::MAX, None).unwrap();
        assert_eq!(work, 6);
        let mut want = vec![
            raise(foot, [1e-6, 3e-6]),
            raise(foot, [3e-6, 4e-6]),
            raise(top, [1e-6, 2e-6]),
            raise(seam, [1e-6, 5e-6]),
        ];
        want.sort_by_key(|r| r.entity);
        assert_eq!(raised, want);
        assert!(matches!(told(5, None), Err(InsertError::Exhausted(_))));
        assert_eq!(looks(|at| told(u64::MAX, at)), 6);
    }
}
