// Written for solidcorex. Apache-2.0.
//! Rounds of one radius that meet in mitres, one of them on a curved wall (rows PF9009 and
//! PF9058): the end of a coil or of a bent bar rounded all round.
//!
//! Each round's offset is the ball of the offset radius rolled on the moved walls, and two
//! of them still meet in a mitre. That mitre ends where both rounds touch the wall they share,
//! tangent there to each other as well: the two surfaces cross in two branches through one
//! point. Moved in place each round is a fitted net, a little off the surface it stands for,
//! and two such nets have no crossing there but a near miss, so the mitre has no sure end.
//! The rounds come off together instead, the sharp body is offset, and they are made again in
//! one ask at the offset radius (or left sharp where that is not above zero), which
//! builds the mitre as the first blend did.
//!
//! The pin offsets each round as itself and meets the two
//! (`surface::procedural_blend::offset::procedural_offset`, then `mate_edges`); the volumes of
//! the two agree where both build.
//!
//! Read up front from the faces alone. The group is made again in one ask, at one radius, so its
//! rounds must have that radius each: the same recorded radius, to the last bit, and the same
//! radius once offset, or all of them none. Radii a few steps apart are other rounds, and one
//! size for them would change the shape of some. A group is left to the other routes where they
//! differ, where a round of it runs smoothly into anything at an end (the next round, or a
//! corner's patch, whatever its surface), or where a round has a reason of its own to move in
//! place ([`super::crosses_crease`], [`super::On::Kin`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::Size as AskSize;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeShape, FaceId};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::blend::{Section, Size};
use scx_surface::{Definition, Surface};

use super::{
    Carried, On, PIN_TANGENCY_DEG, Route, at_an_angle, beside, crosses_crease, exact_radius,
    one_each, pieces, rail_normal, rules, stored_on,
};
use crate::error::OffsetError;
use crate::read_nets::OwnSurfaces;

/// A round as its faces show it.
struct Seen {
    supports: [FaceId; 2],
    radius: Length,
    /// On a stored blend: a round with no closed form.
    stored: bool,
    /// The rounds it meets across its ends, and any other face it runs smoothly into there.
    beside: BTreeSet<FaceId>,
}

/// The asked rounds that come off together and go back mitred (module docs), by face.
pub(super) fn groups(
    body: &Brep,
    own: &OwnSurfaces,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<FaceId, Carried>, OffsetError> {
    let mut out = BTreeMap::new();
    // perf: a body with no stored round reads its faces' kinds and no more.
    if !asked.keys().any(|&f| is_stored(body, f)) {
        return Ok(out);
    }
    let mut seen: BTreeMap<FaceId, Seen> = BTreeMap::new();
    for (&f, &d) in asked {
        if d.mm() != 0.0
            && let Some(s) = read(body, own, f, asked, cx)?
        {
            seen.insert(f, s);
        }
    }
    let mut left: BTreeSet<FaceId> = seen.keys().copied().collect();
    while let Some(first) = left.pop_first() {
        let mut group = vec![first];
        let mut i = 0;
        while let Some(s) = group.get(i).and_then(|f| seen.get(f)) {
            group.extend(s.beside.iter().copied().filter(|g| left.remove(g)));
            i += 1;
        }
        if group.len() < 2
            || !group.iter().any(|f| seen.get(f).is_some_and(|s| s.stored))
            || !mitred(body, &group, &seen, asked, cx)?
        {
            continue;
        }
        let Some(route) = one_route(body, &group, asked, cx)? else {
            continue;
        };
        for f in group {
            let Some(s) = seen.get(&f) else { continue };
            out.insert(
                f,
                Carried {
                    face: f,
                    supports: s.supports,
                    size: AskSize::Radius(s.radius),
                    section: Section::Circle,
                    route,
                    linked: true,
                    picked: false,
                    stretches: None,
                },
            );
        }
    }
    Ok(out)
}

/// Whether `f` lies on a stored circular blend of one radius.
fn is_stored(body: &Brep, f: FaceId) -> bool {
    matches!(
        body.face(f).map(scx_brep::Face::surface),
        Some(Surface::Procedural(p)) if matches!(
            p.definition(),
            Definition::Blend(b) if b.base().blend().section() == Section::Circle
                && matches!(b.base().blend().size(), Size::Constant(_))
        )
    )
}

/// The round `f`, both its supports asked at its own distance; `None` for any other face.
fn read(
    body: &Brep,
    own: &OwnSurfaces,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    cx: &Cx<'_>,
) -> Result<Option<Seen>, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let (supports, radius, on_blend) = match face.surface() {
        Surface::Procedural(p) => {
            let (Definition::Blend(b), true) = (p.definition(), is_stored(body, f)) else {
                return Ok(None);
            };
            let Some(walls) = beside(body, own, (f, b), &mut |_| Ok(()))? else {
                return Ok(None);
            };
            // one with a wall in pieces moves by itself, or is refused by itself
            if pieces::walls(b, &walls).is_some() {
                return Ok(None);
            }
            let Some(walls) = one_each(f, &walls)? else {
                return Ok(None);
            };
            if (walls.iter()).any(|&(g, on)| on == On::Kin || crosses_crease(body, f, g)) {
                return Ok(None);
            }
            let Some((supports, AskSize::Radius(r), _)) = stored_on(f, b, walls.map(|(g, _)| g))?
            else {
                return Ok(None);
            };
            (supports, r, true)
        }
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let sides: BTreeSet<FaceId> = face
                .uses()
                .filter(|u| rules(face.surface(), u.edge().shape()))
                .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|&g| g != f)
                .collect();
            let mut two = sides.into_iter();
            let (Some(a), Some(b), None) = (two.next(), two.next(), two.next()) else {
                return Ok(None);
            };
            for g in [a, b] {
                // Tangent to each side along its contact, or it is a wall and no round.
                if at_an_angle([rail_normal(body, f, g, cx)?, rail_normal(body, g, f, cx)?])
                    || crosses_crease(body, f, g)
                {
                    return Ok(None);
                }
            }
            let r = match face.surface() {
                Surface::Cylinder(c) => c.radius(),
                Surface::Torus(t) => t.minor(),
                _ => return Ok(None),
            };
            ([a, b], r, false)
        }
        _ => return Ok(None),
    };
    let own = asked.get(&f).map(|d| d.mm());
    if supports.iter().any(|g| asked.get(g).map(|d| d.mm()) != own) {
        return Ok(None);
    }
    let mut beside = BTreeSet::new();
    for u in face.uses() {
        for g in u.edge().fins().map(|n| n.face) {
            if g != f
                && !supports.contains(&g)
                && !beside.contains(&g)
                && (roundish(body, g) || runs_into(body, u.edge(), [f, g], cx)?)
            {
                beside.insert(g);
            }
        }
    }
    Ok(Some(Seen {
        supports,
        radius,
        stored: on_blend,
        beside,
    }))
}

/// Whether `g` may be a round or a corner's patch, by its surface's kind.
fn roundish(body: &Brep, g: FaceId) -> bool {
    body.face(g).is_some_and(|n| match n.surface() {
        Surface::Cylinder(_) | Surface::Torus(_) | Surface::Sphere(_) => true,
        Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
        _ => false,
    })
}

/// Whether the two faces run smoothly into each other across `edge`: their normals within the
/// pin's tangency of parallel at one of three places along it. Yes too where they cannot be
/// read, as the group is then not known to end there. A no excludes a smooth run at those three
/// places alone; it certifies nothing between them.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], which say nothing of the faces.
fn runs_into(
    body: &Brep,
    edge: Edge<'_>,
    faces: [FaceId; 2],
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(true);
    };
    for t in [0.25, 0.5, 0.75] {
        let p = curve.point(interval.min() + t * interval.length());
        let normal = |f: FaceId| -> Result<Option<Vec3>, OffsetError> {
            let Some(surface) = body.face(f).map(scx_brep::Face::surface) else {
                return Ok(None);
            };
            match surface.invert(p, None, None, &mut cx.budget(), cx.stop) {
                Ok(foot) => Ok(surface
                    .normal(foot.foot().at, [Approach::Above; 2])
                    .map(scx_num::math::UnitVec3::as_vec)),
                Err(e) => match e.kind() {
                    ErrorKind::Cancelled => Err(OffsetError::Stopped),
                    ErrorKind::Exhausted => Err(OffsetError::Exhausted),
                    _ => Ok(None),
                },
            }
        };
        let [a, b] = faces;
        let (Some(a), Some(b)) = (normal(a)?, normal(b)?) else {
            return Ok(true);
        };
        if !at_an_angle([a, b]) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How every round of `group` goes back: at the one radius they all have once offset, each by its
/// own distance, or not at all where they all collapse. `None` where two of them differ in any
/// bit, or where one has no radius to read: the other routes judge that round.
///
/// # Errors
///
/// A stop or a spent budget on the way, which is no word on the round.
fn one_route(
    body: &Brep,
    group: &[FaceId],
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Option<Route>, OffsetError> {
    let mut one = None;
    for f in group {
        let Some(&d) = asked.get(f) else {
            return Ok(None);
        };
        let made = match exact_radius(body, *f, d, cx) {
            Ok(r) => Route::Exact(r),
            Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                return Err(e);
            }
            Err(_) => return Ok(None),
        };
        if one.is_some_and(|o| o != made) {
            return Ok(None);
        }
        one = Some(made);
    }
    Ok(one)
}

/// Whether the rounds of `group` are of one recorded radius and one distance and meet each other
/// in mitres alone: across an edge between two rounds with one support in common, at an angle.
fn mitred(
    body: &Brep,
    group: &[FaceId],
    seen: &BTreeMap<FaceId, Seen>,
    asked: &BTreeMap<FaceId, Length>,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    let along = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let one = |f: &FaceId| Some((seen.get(f)?.radius.mm(), asked.get(f)?.mm()));
    let first = group.first().and_then(one);
    for f in group {
        let Some(s) = seen.get(f) else {
            return Ok(false);
        };
        if first.is_none() || one(f) != first {
            return Ok(false);
        }
        for g in &s.beside {
            let Some(o) = seen.get(g) else {
                return Ok(false);
            };
            let common = s.supports.iter().filter(|x| o.supports.contains(x)).count();
            if common != 1
                || rail_normal(body, *f, *g, cx)?
                    .dot(rail_normal(body, *g, *f, cx)?)
                    .abs()
                    >= along
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_blend::BlendAsk;
    use scx_brep::op::{Proofs, Scratch, Settings};
    use scx_brep::{Document, EdgeId};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    fn with_cx<T>(run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let trace = scx_brep::op::NoTrace;
        run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &trace))
    }

    /// A bar 6 wide and 6 deep, 40 long, bent aside by 4 at its middle: two of its walls flat and
    /// two bent, as the bar swept along a spline has (`scx-paths` `ended_sweep_shell`).
    fn bar(cx: &mut Cx<'_>) -> Brep {
        let bent = |x: f64, [y0, y1, y2, y3]: [f64; 4]| {
            let aside = x + 16.0 / 3.0;
            Segment::Cubic {
                start: Point2::new(x, y0),
                c1: Point2::new(aside, y1),
                c2: Point2::new(aside, y2),
                end: Point2::new(x, y3),
            }
        };
        let up = [0.0, 40.0 / 3.0, 80.0 / 3.0, 40.0];
        let down = [40.0, 80.0 / 3.0, 40.0 / 3.0, 0.0];
        let outline = vec![
            Segment::line(Point2::new(-3.0, 0.0), Point2::new(3.0, 0.0)),
            bent(3.0, up),
            Segment::line(Point2::new(3.0, 40.0), Point2::new(-3.0, 40.0)),
            bent(-3.0, down),
        ];
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(6.0));
        let made = scx_make::extrude(&region, &Frame::WORLD, span, cx);
        made.unwrap().body
    }

    /// The edges round the bar's far end, in the order the end has them.
    fn far(b: &Brep) -> Vec<EdgeId> {
        let ends = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)));
        let mut ends = ends.filter(|f| f.uses().all(|u| u.edge().start().point().y > 39.0));
        let cap = ends.next().unwrap();
        cap.uses().map(|u| u.edge().id()).collect()
    }

    fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: AskSize::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }
    }

    /// The faces [`groups`] takes when the whole body is offset by `d`, with the radius each is
    /// made again at.
    fn taken(b: &Brep, d: f64, cx: &mut Cx<'_>) -> Vec<Option<f64>> {
        let asked = b.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
        let made = groups(b, &OwnSurfaces::new(), &asked, cx).unwrap();
        made.values()
            .map(|c| match c.route {
                Route::Exact(r) => r.map(Length::mm),
                other => panic!("{other:?}"),
            })
            .collect()
    }

    /// One size goes on a whole group, so rounds whose radii are steps apart are no group: at a
    /// wall of 0.3 the four below would all have been made 1.200009, one of them 1.8e-5 off its
    /// own, and at 1.5 all left sharp. The first edge is each of the four in turn, so no order
    /// hides it. Four of one radius are taken, at their own radius less the wall.
    #[test]
    fn rounds_of_radii_steps_apart_are_no_group() {
        with_cx(|cx| {
            let b = bar(cx);
            let edges = far(&b);
            assert_eq!(edges.len(), 4);
            let sizes = [
                [1.5, 1.500_009, 1.5, 1.499_991],
                [1.500_009, 1.5, 1.500_009, 1.5],
                [1.5, 1.5, 1.5, 1.5_f64.next_up()],
            ];
            for radii in sizes {
                for first in 0..4 {
                    let asks: Vec<BlendAsk> = (0..4)
                        .map(|i| round(vec![edges[(first + i) % 4]], radii[i]))
                        .collect();
                    let made = scx_blend::blend(&b, &asks, cx).unwrap().done.body;
                    assert_eq!(made.faces().len(), 10);
                    for d in [-0.3, -1.5] {
                        let got = taken(&made, d, cx);
                        assert!(got.is_empty(), "{radii:?} from {first}, {d}: {got:?}");
                    }
                }
            }
            let asks: Vec<BlendAsk> = edges.iter().map(|&e| round(vec![e], 1.5)).collect();
            let made = scx_blend::blend(&b, &asks, cx).unwrap().done.body;
            assert_eq!(taken(&made, -0.3, cx), [Some(1.5 - 0.3); 4]);
            assert_eq!(taken(&made, -1.5, cx), [None; 4]);
        });
    }

    /// One of the bar's long edges rounded as well: at its corner the four rounds of the end run
    /// smoothly into a ball, and into the same ball written as a net, so three mitres are all they
    /// have. Known by its kind alone, the net was no neighbour and the four were taken.
    #[test]
    fn rounds_that_run_into_a_corners_patch_are_no_group() {
        with_cx(|cx| {
            let b = bar(cx);
            let mut edges = far(&b);
            let corner = b.edge(edges[0]).unwrap().start().id();
            let mut there = b.vertex(corner).unwrap().edges().map(Edge::id);
            edges.push(there.find(|e| !edges.contains(e)).unwrap());
            let made = scx_blend::blend(&b, &[round(edges, 1.5)], cx).unwrap();
            let made = made.done.body;
            let ball = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
            let balls: Vec<FaceId> = made.faces().filter(ball).map(scx_brep::Face::id).collect();
            assert_eq!((made.faces().len(), balls.len()), (12, 1));
            let net = scx_bodyq::nurbs_twin_of(&made, &balls).unwrap().body;
            assert!(!net.faces().any(|f| ball(&f)), "the ball is a net");
            for body in [&made, &net] {
                let got = taken(body, -0.3, cx);
                assert!(got.is_empty(), "{got:?}");
            }
        });
    }
}
