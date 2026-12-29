// Written for solidcorex. Apache-2.0.
//! The pieces of a flat floor held as nets, read as one floor (rows `PF10769`, `PF10854`;
//! [`super::floor`]).
//!
//! A line drawn on a floor that is a NURBS surface parts it into faces of one net, or, where each
//! piece was written over its own part of the parameters, into faces of several: a sketch line's
//! two sides, each with the net of its own trim. No two of those are equal, and the merge that
//! takes the line out asks for one surface.
//!
//! **One surface** is proved from the nets' stored numbers, never from samples. Every piece's net is
//! compared, control point by control point, with the first piece's run on over all of them, and lies
//! within a thousandth of the resolution of it at the same parameters ([`OneNet`]). So the pieces are
//! one net's, and the pcurves they have stand on it.
//!
//! **One plane** is proved of that net over the whole cover of the pieces ([`cover`]): its own domain,
//! every other piece's, and all that a trim runs past them. There a net goes on as its last span's
//! polynomial, which leaves the plane as fast as that span is thin, so a net flat on its domain says
//! nothing of it. The end spans are lengthened over the cover with no joint
//! ([`NurbsSurface::lengthened`]), and the control points of what that gives, and its normals, are held
//! to one plane as closely ([`plane_of`]). Pieces on equal nets are asked the same.
//!
//! **Left as they are**: pieces on nets that are one but bend, whose blend's reach is read for a flat
//! floor only; a continuation that is not held to the plane, or not told to a thousandth of the
//! resolution, by its numbers; pieces whose nets take too long to compare, as one with a great many knots
//! along u beside one with as many along v ([`apart_paid`]); and pieces of one plane whose parameters
//! differ.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, Edge, EdgeId, Face, FaceId, Fin, UseGeom};
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::floor::Meter;
use crate::InsertError;
use crate::flat_end::plane_of;
use crate::made_merge::{OneNet, apart_paid, one_net, pcurve_points};

/// The flat floors held as nets.
#[derive(Default)]
pub(super) struct Floors {
    /// Those whose pieces go onto one net.
    on: Vec<OneNet>,
    /// Each piece's floor, by a number of its own.
    of: BTreeMap<FaceId, usize>,
}

impl Floors {
    /// Those in pieces beside the edges `picks` of `body` (module docs), with the body that has the
    /// pieces of each on one net, its ids `body`'s; no body where they all are already.
    ///
    /// # Errors
    ///
    /// A spent budget, a unit for each face beside a pick and each use of a floor's pieces, for each two
    /// nets their comparison ([`apart_paid`]), and for a copy the edges of the body; and a stop.
    // perf: PF10769, PF10854: only beside a pick on a net, each floor once
    pub(super) fn beside(
        body: &Brep,
        picks: impl Iterator<Item = EdgeId>,
        m: &mut Meter<'_>,
        cx: &Cx<'_>,
    ) -> Result<(Option<Brep>, Self), InsertError> {
        let mut seen: BTreeSet<FaceId> = BTreeSet::new();
        let mut floors = Self::default();
        let mut count = 0;
        for a in picks {
            for fin in body.edge(a).into_iter().flat_map(Edge::fins) {
                m.pay(1)?;
                if net_of(body, fin.face).is_none() || !seen.insert(fin.face) {
                    continue;
                }
                let pieces = pieces_from(body, fin.face, m)?;
                seen.extend(pieces.iter().map(|(f, _)| f));
                match one_floor(body, &pieces, m)? {
                    Told::Left => continue,
                    Told::OnOne => {}
                    Told::Onto(net) => floors.on.push(net),
                }
                floors.of.extend(pieces.iter().map(|&(f, _)| (f, count)));
                count += 1;
            }
        }
        if floors.on.is_empty() {
            return Ok((None, floors));
        }
        whole(body, m)?;
        let mut draft = body.edit();
        let put = floors.put(&mut draft, |_| true, m)?;
        m.stop.check()?;
        Ok(match put.and_then(|()| draft.finish(cx.doc).ok()) {
            Some((one, _)) => (Some(one), floors),
            None => (None, Self::default()),
        })
    }

    /// The faces `which` holds of put on their floors' nets in `draft`, a copy to be dropped where that
    /// is `None` or an error.
    ///
    /// # Errors
    ///
    /// A spent budget, a unit for each face, use and edge gone over, and a stop.
    pub(super) fn put(
        &self,
        draft: &mut Draft,
        which: impl Fn(FaceId) -> bool,
        m: &mut Meter<'_>,
    ) -> Result<Option<()>, InsertError> {
        for n in &self.on {
            if n.put_in_place(draft, &which, &mut |n| m.pay(n))?.is_none() {
                return Ok(None);
            }
        }
        Ok(Some(()))
    }

    /// Whether the face `f` is a piece of one of them.
    pub(super) fn holds(&self, f: FaceId) -> bool {
        self.of.contains_key(&f)
    }

    /// Whether the faces `f` and `g` of the body with these floors on their nets are on one surface: two
    /// nets where they are pieces of one floor, any other two where their records are equal.
    pub(super) fn one_surface(&self, body: &Brep, f: FaceId, g: FaceId) -> bool {
        let on = |f: FaceId| body.face(f).map(Face::surface);
        match (on(f), on(g)) {
            (Some(Surface::Nurbs(_)), Some(Surface::Nurbs(_))) => {
                self.of.get(&f).is_some_and(|x| self.of.get(&g) == Some(x))
            }
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

/// How many edges `body` has, a unit paid for each: what a copy or a merge of it goes through.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn whole(body: &Brep, m: &mut Meter<'_>) -> Result<u64, InsertError> {
    let mut edges = 0;
    for _ in body.edges() {
        m.pay(1)?;
        edges += 1;
    }
    Ok(edges)
}

/// The two faces the edge `e` lies between, with opposite senses; `None` for any other edge.
pub(super) fn between(e: Edge<'_>) -> Option<[FaceId; 2]> {
    let mut fins = e.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let across = |a: &Fin, b: &Fin| a.face != b.face && a.sense != b.sense;
    across(&a, &b).then_some([a.face, b.face])
}

/// `f` and the pieces of its net's surface joined to it across edges that part two of them, each proved
/// to be on the net of `f` at the same parameters, with its [`cover`].
///
/// # Errors
///
/// Those of [`Floors::beside`].
fn pieces_from(
    body: &Brep,
    f: FaceId,
    m: &mut Meter<'_>,
) -> Result<Vec<(FaceId, Extent2d)>, InsertError> {
    // one that repeats closes on itself, and is no plane
    let open = |n: &&Arc<NurbsSurface<3>>| {
        n.period(ParamAxis::U).is_none() && n.period(ParamAxis::V).is_none()
    };
    let Some(first) = net_of(body, f).filter(open) else {
        return Ok(Vec::new());
    };
    let Some(over) = cover(body, f, m)? else {
        return Ok(Vec::new());
    };
    let mut pieces = vec![(f, over)];
    let within = one_net(body.resolution().zone().mm());
    let mut told: BTreeSet<FaceId> = BTreeSet::from([f]);
    let mut next = 0;
    while let Some(&(g, _)) = pieces.get(next) {
        next += 1;
        for u in body.face(g).into_iter().flat_map(Face::uses) {
            m.pay(1)?;
            let Some([a, b]) = between(u.edge()) else {
                continue;
            };
            let to = if a == g { b } else { a };
            // a neighbour on no net is not read
            let Some(own) = net_of(body, to).filter(|_| told.insert(to)) else {
                continue;
            };
            let Some(over) = cover(body, to, m)? else {
                continue;
            };
            let by = if Arc::ptr_eq(first, own) {
                Some(0.0)
            } else {
                apart_paid([first, own], over, m.budget, m.stop)?
            };
            // a stop set as that was paid for
            m.pay(0)?;
            if by.is_some_and(|by| by <= within) {
                pieces.push((to, over));
            }
        }
    }
    Ok(pieces)
}

/// A box that holds the face `f`, on a net, all of its uses' images and the net's own domain: the region
/// is inside its loops, or all of the domain but holes. `None` where a use is not enclosed.
///
/// # Errors
///
/// A spent budget, for each use a unit and the points of its pcurve, paid before they are read, and a
/// stop.
// perf: one enclosure a use; the face's own box, which may refine its loops to tell their turn, is not read
fn cover(body: &Brep, f: FaceId, m: &mut Meter<'_>) -> Result<Option<Extent2d>, InsertError> {
    let Some((face, net)) = body.face(f).zip(net_of(body, f)) else {
        return Ok(None);
    };
    let mut all = net.domain();
    for u in face.uses() {
        m.pay(1 + pcurve_points(u.geom()))?;
        let image = match u.geom() {
            UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y),
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
            }
        };
        let Some(image) = image else {
            return Ok(None);
        };
        all = all.union(image);
    }
    Ok(Some(all))
}

/// What pieces of one net's surface are.
enum Told {
    /// Not proved one flat floor, or one face alone, which has no line to lose.
    Left,
    /// One, on one net that covers them.
    OnOne,
    /// One, once they are on this net.
    Onto(OneNet),
}

/// Whether `pieces`, each with its cover, are one flat floor (module docs).
///
/// # Errors
///
/// Those of [`Floors::beside`].
fn one_floor(
    body: &Brep,
    pieces: &[(FaceId, Extent2d)],
    m: &mut Meter<'_>,
) -> Result<Told, InsertError> {
    let &[(first, over), ref rest @ ..] = pieces else {
        return Ok(Told::Left);
    };
    let Some(own) = net_of(body, first).filter(|_| !rest.is_empty()) else {
        return Ok(Told::Left);
    };
    let within = one_net(body.resolution().zone().mm());
    let to = rest.iter().fold(over, |to, (_, over)| to.union(*over));
    let mut alike = own.domain().union(to) == own.domain();
    for &(f, _) in rest {
        if alike {
            m.pay(points(own))?;
            alike = net_of(body, f) == Some(own);
        }
    }
    m.pay(points(own))?;
    if alike {
        let flat = plane_of(&Surface::Nurbs(Arc::clone(own)), within);
        return Ok(flat.map_or(Told::Left, |_| Told::OnOne));
    }
    let Ok(net) = own.lengthened(to) else {
        return Ok(Told::Left);
    };
    let net = Arc::new(net);
    m.pay(points(&net))?;
    if plane_of(&Surface::Nurbs(Arc::clone(&net)), within).is_none() {
        return Ok(Told::Left);
    }
    let on = OneNet::on_over(body, &net, pieces, m.budget, m.stop)?;
    // a stop set as that was paid for
    m.pay(0)?;
    Ok(on.map_or(Told::Left, Told::Onto))
}

/// How many control points `net` has.
fn points(net: &NurbsSurface<3>) -> u64 {
    net.points().points().len() as u64
}

/// The net the face `f` is on.
fn net_of(body: &Brep, f: FaceId) -> Option<&Arc<NurbsSurface<3>>> {
    match body.face(f)?.surface() {
        Surface::Nurbs(n) => Some(n),
        _ => None,
    }
}
