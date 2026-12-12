// Written for solidcorex. Apache-2.0.
//! The faces an inward shell or solid offset drops: the pin's executive collapsed-face drop
//! (WR-346, WR-464, WR-567: `offset_collapses` of a cylinder, sphere, torus, round or surface of revolution,
//! the face put in `collapsed_faces` and its neighbours mated across it), decided up front
//! from the faces' closed forms, never by catching a failed join.
//!
//! A face is dropped when its offset collapses whole: a cylinder's or sphere's radius, a
//! torus's tube, a constant circular round's radius reaching zero or less
//! ([`Part::Radius`](crate::Part::Radius), [`Part::Tube`](crate::Part::Tube),
//! [`Part::Round`](crate::Part::Round)), or a surface of revolution whose offset passes the
//! radius of curvature of every piece of its meridian
//! ([`Part::Everywhere`](crate::Part::Everywhere), [`scx_surface::collapses_everywhere`]).
//! A cone past its apex and a fold over part of a face are not whole collapses and are not
//! dropped. Every edge of a dropped face to a face that stays must be proved tangent all along
//! (two fins, within [`TANGENT_ANGLE`]), or, where it is not tangent, concave all along (an
//! end of the round where it runs into a face it meets inside the material: a lobe's top round
//! ending on the wall the lobe stands against, the pin's #25686 lobes, which the pin's
//! executive mates across as it mates every edge of a collapsed face), or, at an end of a
//! cylinder or torus round with a tangent rail (not along a ruling), convex all along (a
//! round running out onto a face it meets at an angle, such as a block's top round ending on
//! a slanted or curved wall, row `PF1960`); an edge between two
//! dropped faces (the mitre of two rounds meeting at a corner) goes with both (row `PF1404`).
//! A rail of a round by its stored blend definition (an edge to one of its supports,
//! [`scx_local::blend::stored_supports`], BL19's first route) is tangent by that definition:
//! the rolling ball touches the support all along its foot. It is read, not proved (row
//! `PF3022`): the face carries the blend's certified net, whose own normal is off the
//! definition's by its fit (2.7e-8 rad across the holed block's round 27, past
//! [`TANGENT_ANGLE`]), and the argument below rests on the round the net stands for.
//! The face is then a rolling-ball round of radius at most the wall, whose balls at a concave
//! end lie in the material past the face it ends on, so the body is the opening of the body
//! without it, `delete(body, C)`, and both erode alike: a ball of the wall's radius `t >= r`
//! inside the body is a union of balls of radius `r` inside it.
//! The cavity is the offset of that body, and the shell the body less it (the Boolean). A
//! solid offset inward with every face asked at one distance is that cavity itself
//! ([`offset_dropped`]; the pin's `offset_solid` extended, which drops alike).
//! At a convex end the body is no longer that opening (the opening would round the end's
//! edges too), but it still holds the opening of the body without it, `open_r(B') ⊆ B ⊆ B'`:
//! the round's own material lies in its supports' corner beyond its ball's centre line,
//! which no ball of radius `r` inside `B'` reaches. Eroding by `t >= r` gives one cavity for
//! all three, since the erosion of `open_r(B')` by `t` is that of `B'`. This needs the supports to
//! meet in a corner: a face with fewer than two rails (a thin boss's wall, whose rulings meet
//! no neighbour tangent) or with rails of opposite normals (a flange's half-round end) is not
//! dropped.
//! A set with an edge not proved tangent drops nothing, and a face with no neighbour (a
//! whole ball) is no round and is not dropped.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, Tangency, convex_along, tangent_all_along};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_local::TANGENT_ANGLE;
use scx_local::blend::stored_supports;
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface, collapses_everywhere};

use crate::blends::{PIN_TANGENCY_DEG, rail_normal, round_radius, rules};
use crate::error::{OffsetError, OffsetSurfaceError, Part};
use crate::faces::offsets_by;
use crate::join::{Join, Offset, offset_body_by};
use crate::shell::{Shelled, by_boolean, wall};
use crate::surface::offset_over;

/// The faces of `asks` whose offsets collapse whole, each edge of each proved tangent (module
/// docs): empty where none does or an edge is not proved.
///
/// # Errors
///
/// [`OffsetError::Faces`] for an ask the body refuses (no face, repeated, interior);
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn collapsing(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let tol = body.resolution().xsect().mm();
    let mut budget = cx.budget();
    let stop = cx.stop;
    let made = offsets_by(body, asks, stop, |face, along| {
        whole(face.surface(), along, tol, &mut budget, stop)
    })
    .map_err(|e| match e {
        crate::error::OffsetFacesError::Stopped => OffsetError::Stopped,
        e => OffsetError::Faces(e),
    })?;
    // A face with no neighbour (a whole ball) bridges nothing: it is no round to drop.
    let bridges = |f: FaceId| {
        body.face(f)
            .is_some_and(|face| face.uses().any(|u| u.edge().fins().any(|n| n.face != f)))
    };
    let dropped: BTreeSet<FaceId> = made
        .into_iter()
        .filter_map(|(f, _, _, whole)| (whole && bridges(f)).then_some(f))
        .collect();
    // perf: each face's stored-blend read once per call (it re-reads the blend's supports and
    // places them), not once per edge and neighbour.
    let mut tangent: BTreeMap<FaceId, Option<BTreeSet<FaceId>>> = BTreeMap::new();
    let mut lists = |g: FaceId, f: FaceId| {
        tangent
            .entry(g)
            .or_insert_with(|| tangent_supports(body, g))
            .as_ref()
            .is_some_and(|s| s.contains(&f))
    };
    for &f in &dropped {
        let Some(face) = body.face(f) else {
            continue;
        };
        // An edge between two dropped faces (a mitre of two rounds) goes with both: only the
        // edges to faces that stay must be tangent.
        let edges: BTreeSet<_> = face
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed))
            .filter(|e| !e.fins().all(|n| dropped.contains(&n.face)))
            .map(|e| (e.id(), e.fins().len()))
            .collect();
        // The faces a rail (a ruling to a face that stays) is proved tangent to, and whether
        // an end runs out convex onto a face (row PF1960): such an end is taken only on a
        // round of a corner, with two rails whose normals are not opposite, so a small boss's
        // wall (no rulings to its neighbours) and a flange's half-round end (its supports
        // parallel, meeting in no corner) are never dropped.
        let mut rails: Vec<FaceId> = Vec::new();
        let mut convex_end = false;
        // A round by its stored definition, or a face across that is one, is tangent along its
        // rails by that definition (module docs, row PF3022): decided up front, no proof runs.
        // `f` itself is a circular round (`whole`); a face across is read only when its section
        // is tangent to its supports (`tangent_supports`: a chamfer's foot is a crease).
        let own = tangent_supports(body, f);
        for (e, fins) in edges {
            if fins != 2 {
                return Ok(BTreeSet::new());
            }
            let by_definition = body.edge(e).is_some_and(|x| {
                x.fins()
                    .map(|n| n.face)
                    .filter(|&g| g != f)
                    .any(|g| own.as_ref().is_some_and(|s| s.contains(&g)) || lists(g, f))
            });
            if by_definition {
                // a stored round is procedural, never a ruling (`rules`), so it names no rail
                continue;
            }
            let ruling = body
                .edge(e)
                .is_some_and(|x| rules(face.surface(), x.shape()));
            match tangent_all_along(body, e, TANGENT_ANGLE, &mut budget, stop) {
                Ok(Tangency::Tangent { .. }) => {
                    let to = body
                        .edge(e)
                        .into_iter()
                        .flat_map(|x| x.fins().map(|n| n.face));
                    for n in to.filter(|&n| ruling && n != f) {
                        if !rails.contains(&n) {
                            rails.push(n);
                        }
                    }
                    continue;
                }
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Ok(Tangency::NotTangent { .. }) => {}
                Ok(_) | Err(_) => return Ok(BTreeSet::new()),
            }
            // An end where the round runs into a face it meets concave all along (a lobe's
            // top round ending on the wall the lobe stands against): the rolling balls there
            // lie in the material past that face too, so the round is still the opening of
            // the body without it (module docs). An end where it runs out convex onto a face
            // (row PF1960; the pin's executive drops it alike): the round's own material lies
            // in its supports' corner, outside every ball of its radius inside the body
            // without it, so the cavity is that body's offset too (module docs).
            match convex_along(body, e, TANGENT_ANGLE, &mut budget, stop) {
                Ok(ConvexAlong::Concave) => {}
                Ok(ConvexAlong::Convex) if !ruling => convex_end = true,
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Ok(_) | Err(_) => return Ok(BTreeSet::new()),
            }
        }
        if convex_end && !in_a_corner(body, f, &rails, cx) {
            return Ok(BTreeSet::new());
        }
    }
    Ok(dropped)
}

/// The supports of `f` when it is a blend by its stored definition
/// ([`scx_local::blend::stored_supports`]) whose section meets them tangent: a circle, conic or
/// smooth section, of any size. `None` for a [`Section::Chord`] (a chamfer, whose foot on its
/// support is a crease, not a tangent edge) and for every face not a stored blend.
fn tangent_supports(body: &Brep, f: FaceId) -> Option<BTreeSet<FaceId>> {
    let Surface::Procedural(p) = body.face(f)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    match b.base().blend().section() {
        Section::Circle | Section::Conic(_) | Section::Smooth { .. } => stored_supports(body, f),
        // a chord, and any section not known tangent: the edge is proved
        _ => None,
    }
}

/// Whether the round `f`'s first two rails (to `rails`) have normals within the pin's rail
/// tangency of opposite: a round of a corner, whose supports meet (a half round's are
/// parallel). A rail whose normal cannot be read counts as not.
fn in_a_corner(body: &Brep, f: FaceId, rails: &[FaceId], cx: &Cx<'_>) -> bool {
    let [s1, s2, ..] = rails else {
        return false;
    };
    let (Ok(n1), Ok(n2)) = (rail_normal(body, f, *s1, cx), rail_normal(body, f, *s2, cx)) else {
        return false;
    };
    n1.dot(n2) > -scx_num::fmath::cos(PIN_TANGENCY_DEG.to_radians())
}

/// Whether `surface` offset by `along` (along its natural normal) collapses whole.
fn whole(
    surface: &Surface,
    along: Length,
    tol: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetSurfaceError> {
    match surface {
        Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            // O(1): the box is never read for these kinds.
            match offset_over(surface, along, || None, tol, budget, stop) {
                Err(OffsetSurfaceError::Collapses {
                    part: Part::Radius | Part::Tube,
                    ..
                }) => Ok(true),
                Err(OffsetSurfaceError::Stopped) => Err(OffsetSurfaceError::Stopped),
                Ok(_) | Err(_) => Ok(false),
            }
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => {
                let blend = b.base().blend();
                Ok(matches!(blend.section(), Section::Circle)
                    && round_radius(blend, along.mm()).is_some_and(|r| r <= 0.0))
            }
            Definition::Revolution(_) => everywhere(surface, along, tol, budget, stop),
            _ => Ok(false),
        },
        Surface::Nurbs(_) => everywhere(surface, along, tol, budget, stop),
        _ => Ok(false),
    }
}

fn everywhere(
    surface: &Surface,
    along: Length,
    tol: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetSurfaceError> {
    match collapses_everywhere(surface, along.mm(), tol, budget, stop) {
        Ok(found) => Ok(found.is_some()),
        Err(scx_surface::RevolvedError::Stopped) => Err(OffsetSurfaceError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The faces an inward [`Join::Extend`] offset of every face of `asks` drops: those whose
/// offsets collapse whole ([`collapsing`]) and the plane strips whose inset closes between
/// their rails (the pin's `eliminated_strip`, PF1869: `crate::strip`). The one decision for
/// the shell's cavity and the solid offset alike.
///
/// # Errors
///
/// Those of [`collapsing`].
pub(crate) fn dropped(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut dropped = collapsing(body, asks, cx)?;
    dropped.extend(crate::strip::eliminated(body, asks));
    Ok(dropped)
}

/// The inward [`Join::Extend`] offset of `body` by `distance`, every face asked but `opened`,
/// with `dropped` deleted first (module docs): the offset of `delete(body, dropped)`, its
/// cone apexes balled as on the direct route. The changes run from `body` through the
/// deletion. A refusal of the deletion or of that offset is the offset's; there is no other
/// route for this geometry.
///
/// # Errors
///
/// [`OffsetError::Local`] where the gap does not close; the offset's.
pub(crate) fn offset_dropped(
    body: &Brep,
    dropped: &BTreeSet<FaceId>,
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let (deleted, other) = source_offset(body, &BTreeSet::new(), dropped, distance, cx)?;
    let changes = deleted.then(other.changes, &other.body, |o| o);
    Ok(Done::new(other.body, changes, other.report))
}

/// The offset of `delete(body, dropped)` by `distance`, every face asked but `opened`, apexes
/// balled; with the deletion's changes beside it (the offset's own run from the source, whose
/// kept faces are `body`'s), and the deletion's work added to the offset's.
fn source_offset(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    dropped: &BTreeSet<FaceId>,
    distance: Length,
    cx: &mut Cx<'_>,
) -> Result<(scx_brep::Changes, Done<Offset>), OffsetError> {
    let faces: Vec<FaceId> = dropped.iter().copied().collect();
    let source = scx_local::delete_faces(body, &faces, cx).map_err(OffsetError::Local)?;
    let deleted = source.report.work;
    let asks: Vec<(FaceId, Length)> = source
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, distance))
        .collect();
    let other = offset_body_by(&source.body, &asks, Join::Extend, cx)?;
    // The source's cone apexes take the ball about them, as on the shell's direct route (the
    // pin's extended offset caps every apex, whichever faces collapse: `crate::apex`).
    let other = crate::apex::capped(&source.body, &asks, Join::Extend, other, cx)?;
    let work = other.report.work.saturating_add(deleted);
    Ok((
        source.changes,
        Done::new(other.body, other.changes, Report::empty(work)),
    ))
}

/// The inward shell of `body` by `thickness` with `dropped` deleted from the cavity's source
/// (module docs): the body less the offset of `delete(body, dropped)`. A refusal of the deletion or of that
/// offset is the shell's; there is no other route for this geometry.
///
/// # Errors
///
/// [`OffsetError::Local`] where the gap does not close; the offset's and the Boolean's.
pub(crate) fn hollow_dropped(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    dropped: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let (_, other) =
        source_offset(body, opened, dropped, thickness, cx).map_err(|e| wall(e, thickness))?;
    let work = other.report.work;
    by_boolean(body, &other, opened, thickness.mm(), work, cx)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::collections::BTreeSet;

    use scx_blend::{BlendAsk, Chamfer, Size, blend};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, EdgeId, FaceId};
    use scx_local::blend::stored_supports;
    use scx_make::Span;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    fn at(o: [f64; 3]) -> Frame {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// A cylinder boss of radius 1 on a plate, every face asked 2 inward: the boss wall's
    /// offset collapses whole, and its top rim is convex, but no ruling of it meets a
    /// neighbour (it is no round), so that rim is no end a round runs out at and nothing is
    /// dropped (row PF1960's guard).
    #[test]
    fn a_thin_boss_wall_is_not_dropped_as_a_round() {
        let mm = Length::from_mm;
        let plate = with_cx(|cx| scx_make::block(&at([0.0; 3]), [20.0, 20.0, 10.0].map(mm), cx))
            .unwrap()
            .body;
        let boss = with_cx(|cx| scx_make::cylinder(&at([10.0, 10.0, 10.0]), mm(1.0), mm(5.0), cx))
            .unwrap()
            .body;
        let b = with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-2.0))).collect();
        let dropped = with_cx(|cx| super::collapsing(&b, &asks, cx)).unwrap();
        assert!(dropped.is_empty(), "{dropped:?}");
    }

    /// The block 30 x 20 x 10 whose back wall is the cubic from (30, 20) over (20, 26) and
    /// (10, 26) to (0, 20), its back top rim rounded by 1 (face 6, a circular round on the
    /// top 2 and the cubic wall 4), then the round's end on the wall x = 30 (edge 14) and edge
    /// 4 chamfered 0.1 (drop-review-1's repro).
    fn cubic_back_chamfered() -> Brep {
        let mm = Length::from_mm;
        let p = |x: f64, y: f64| Point2::new(x, y);
        let doc = Document::default();
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
            Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
            Segment::Cubic {
                start: p(30.0, 20.0),
                c1: p(20.0, 26.0),
                c2: p(10.0, 26.0),
                end: p(0.0, 20.0),
            },
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ];
        let region = Region::new(outer, vec![], doc.resolution()).unwrap();
        let b = with_cx(|cx| {
            scx_make::extrude(&region, &at([0.0; 3]), Span::new(mm(0.0), mm(10.0)), cx)
        })
        .unwrap()
        .body;
        for e in b.edges() {
            let faces: Vec<u32> = e.fins().map(|n| n.face.raw()).collect();
            eprintln!("base edge {} faces {faces:?}", e.id().raw());
        }
        let rim = edge(&b, RIM);
        let round = BlendAsk {
            edges: vec![rim],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let b = with_cx(|cx| blend(&b, &[round], cx)).unwrap().done.body;
        for e in b.edges() {
            let faces: Vec<u32> = e.fins().map(|n| n.face.raw()).collect();
            eprintln!("round edge {} faces {faces:?}", e.id().raw());
        }
        let chamfer = BlendAsk {
            edges: vec![edge(&b, 14), edge(&b, 4)],
            size: Size::Chamfer(Chamfer::Equal(mm(0.1))),
            section: Section::Chord,
        };
        with_cx(|cx| blend(&b, &[chamfer], cx)).unwrap().done.body
    }

    const RIM: u32 = 7;

    fn edge(b: &Brep, raw: u32) -> EdgeId {
        b.edges().find(|e| e.id().raw() == raw).unwrap().id()
    }

    fn face(b: &Brep, raw: u32) -> FaceId {
        b.faces().find(|f| f.id().raw() == raw).unwrap().id()
    }

    fn raws(s: Option<BTreeSet<FaceId>>) -> Option<Vec<u32>> {
        s.map(|s| s.into_iter().map(FaceId::raw).collect())
    }

    /// A chamfer's foot on its support is a crease, not a tangent edge, so the drop does not
    /// read it tangent by the chamfer's stored definition (drop-review-1): the chamfer 9 lists
    /// the round 6 as a support, but only the round's own (circular) definition is read.
    #[test]
    fn a_chamfer_on_a_collapsing_round_is_not_read_tangent_by_definition() {
        let b = cubic_back_chamfered();
        for f in b.faces() {
            eprintln!(
                "face {} stored {:?}",
                f.id().raw(),
                raws(stored_supports(&b, f.id()))
            );
        }
        let (round, chamfer) = (face(&b, 6), face(&b, 9));
        assert_eq!(raws(stored_supports(&b, chamfer)), Some(vec![1, 6]));
        assert_eq!(raws(super::tangent_supports(&b, chamfer)), None);
        assert_eq!(
            raws(super::tangent_supports(&b, round)),
            raws(stored_supports(&b, round))
        );
    }
}
