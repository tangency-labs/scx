// Written for solidcorex. Apache-2.0.
//! A round in two pieces where it runs over a division of a wall (issue 2829).
//!
//! A wall can be several faces that go smoothly on into each other: the quarters of an oval, the two
//! arcs an egg's profile is made of. A foot round that runs over the line between two of them is a face
//! for each. The user picked one run of edges and cannot turn the wall away from it, so the two are one
//! round and no chain of several: they share one support, and the edge between them runs from it to the
//! line between the two others.
//!
//! - Where the pieces are made again ([`pieces`]), they come off together and go back in one ask.
//! - Where they move in place ([`run_on`]), each keeps its walls, and they still go smoothly on into
//!   each other afterwards: the ball touches both walls at one point of their line, with one normal.

use std::collections::BTreeMap;

use scx_blend::Size as AskSize;
use scx_brep::{Brep, Edge, Face, FaceId, Use, UseGeom};
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

use super::{Carried, Route, normal_at};
use crate::error::OffsetError;

/// Whether `c` is a round of one radius stored as rolled.
pub(super) fn stored(body: &Brep, c: &Carried) -> bool {
    c.section == Section::Circle
        && matches!(c.size, AskSize::Radius(_))
        && body.face(c.face).is_some_and(|f| {
            matches!(f.surface(), Surface::Procedural(p)
                if matches!(p.definition(), Definition::Blend(_)))
        })
}

/// A unit of work: a poll and a charge ([`super::feet::pay`]).
type Step<'s> = dyn FnMut() -> Result<(), OffsetError> + 's;

/// Whether `c` and `o`, both made again by a blend at one size, are two pieces of one round (module docs).
///
/// # Errors
///
/// `step`'s: a unit for each use of the two and each edge read at a vertex.
pub(super) fn pieces(
    body: &Brep,
    c: &Carried,
    o: &Carried,
    step: &mut Step<'_>,
) -> Result<bool, OffsetError> {
    Ok(matches!(c.route, Route::Reblend | Route::Exact(_))
        && c.route == o.route
        && one_round(body, c, o, step)?.is_some())
}

/// Whether `c` and `o`, both moved in place by one distance, are two pieces of one round (module docs)
/// that still run smoothly on into each other afterwards.
///
/// # Errors
///
/// As [`pieces`].
pub(super) fn run_on(
    body: &Brep,
    c: &Carried,
    o: &Carried,
    step: &mut Step<'_>,
) -> Result<bool, OffsetError> {
    let (Route::Moved(d), Route::Moved(by)) = (&c.route, &o.route) else {
        return Ok(false);
    };
    if d != by {
        return Ok(false);
    }
    let (Some(face), Some(next), Some(shared)) = (
        body.face(c.face),
        body.face(o.face),
        one_round(body, c, o, step)?,
    ) else {
        return Ok(false);
    };
    Ok(shared
        .into_iter()
        .all(|(u, v)| smooth(body, [(face, u), (next, v)], *d)))
}

/// Where `c` and `o`, both [`stored`] at one size, have one support in common, and every edge the two
/// share ends on the edge between their two others: the use each has of every such edge.
fn one_round<'b>(
    body: &'b Brep,
    c: &Carried,
    o: &Carried,
    step: &mut Step<'_>,
) -> Result<Option<Vec<(Use<'b>, Use<'b>)>>, OffsetError> {
    if c.size != o.size || !stored(body, c) || !stored(body, o) {
        return Ok(None);
    }
    let lone = |x: &Carried, y: &Carried| {
        let mut own = x.supports.into_iter().filter(|s| !y.supports.contains(s));
        own.next().filter(|_| own.next().is_none())
    };
    let (Some(a), Some(b), Some(face), Some(next)) =
        (lone(c, o), lone(o, c), body.face(c.face), body.face(o.face))
    else {
        return Ok(None);
    };
    let mut of_next = BTreeMap::new();
    for v in next.uses() {
        step()?;
        of_next.entry(v.edge().id()).or_insert(v);
    }
    let divides = |e: Edge<'_>| {
        let on = |f: FaceId| e.fins().any(|n| n.face == f);
        on(a) && on(b)
    };
    let mut out = Vec::new();
    for u in face.uses() {
        step()?;
        let Some(&v) = of_next.get(&u.edge().id()) else {
            continue;
        };
        let mut ends = false;
        for e in (u.edge().ends().into_iter())
            .filter_map(|v| body.vertex(v))
            .flat_map(scx_brep::Vertex::edges)
        {
            step()?;
            ends |= divides(e);
        }
        if !ends {
            return Ok(None);
        }
        out.push((u, v));
    }
    Ok(Some(out))
}

/// Whether the two uses of one edge, each with its face, have one normal at its ends and its middle: they
/// part by no more than a move by `d` takes a point of the edge a tenth of the zone apart.
fn smooth(body: &Brep, uses: [(Face<'_>, Use<'_>); 2], d: Length) -> bool {
    let within = 0.1 * body.resolution().zone().mm();
    [0.0, 0.5, 1.0].into_iter().all(|part| {
        let normals = uses.map(|(face, u)| match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                normal_at(face, curve.point(interval.min() + part * interval.length()))
            }
            UseGeom::Point(_) => None,
        });
        // (two surfaces of one run may face either way)
        matches!(normals, [Some(m), Some(n)] if m.cross(n).length() * d.mm().abs() <= within)
    })
}
