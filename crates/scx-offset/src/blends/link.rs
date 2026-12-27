// Written for solidcorex. Apache-2.0.
//! The round ends of a link, which blend no edge (solidcore's #37343, row `PF8061`), and rounds linked at
//! one point ([`parted`], row `PF9234`).
//!
//! A link's sides run from a large round end to a small one. The large end turns through more than
//! half a circle: the faces it touches meet behind it, so there is no sharp corner it rounds. The
//! small end is the round of the sides' corner, and would follow a side that moves; but the large
//! end stays, and the small one stays with it. Both are ordinary faces of the move.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::BlendAsk;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Use, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Plane, Surface};

use super::{PIN_TANGENCY_DEG, rules};
use crate::error::{BlendWhy, OffsetError};
use crate::features::{full_round, hollow_round};

/// Under this the sum of the unit directions to the two contacts is rounding: a half round
/// between parallel faces, which blends no edge either way (`at_an_angle`).
const PARALLEL: f64 = 1e-6;

/// The asked edges at a vertex, each with the rounds it may be of and whether it is told.
type Here = BTreeMap<EdgeId, (bool, Vec<FaceId>)>;

/// A round that meets two others or more at one point of `body`, no other face there, where three edges asked
/// of `sharp`, of three of those rounds, meet in one vertex again. Two rims mitred over an upright edge's
/// round are such a point: the rims and the upright were made one after the other, either first. One blend of
/// all three gives the corner of three rounds, another shape, so the edit is refused by this round before it is
/// made ([`BlendWhy::Chain`]). Told from the part and the asks alone. Chamfers meet in a point by themselves
/// and are left out.
///
/// `whose` gives the blends an asked edge may be the edge of. Where it gives several, and three edges are of
/// three rounds only by one choice of them, that is refused too, by its own name ([`BlendWhy::WhichEdge`]).
///
/// One unit of `budget` for each asked edge and each owner of it, each use of a round's face, each edge at a
/// point of three rounds, and each place in the one index of which edges come to a vertex for which point,
/// as it is made and as it is read. Nothing for fewer than three asked edges.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
pub(super) fn parted<'a>(
    body: &Brep,
    sharp: &Brep,
    asks: &[BlendAsk],
    whose: impl Fn(EdgeId) -> Option<&'a Vec<FaceId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, BlendWhy)>, OffsetError> {
    let mut pay = |n: usize| {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(n as u64).map_err(|_| OffsetError::Exhausted)
    };
    let round = |a: &&BlendAsk| a.section != Section::Chord;
    // three rounds take three edges
    if asks
        .iter()
        .filter(round)
        .map(|a| a.edges.len())
        .sum::<usize>()
        < 3
    {
        return Ok(None);
    }
    // each asked edge of a round, with the rounds it may be of, and all of those rounds
    let mut edges: Vec<(EdgeId, &[FaceId])> = Vec::new();
    let mut rounds: BTreeSet<FaceId> = BTreeSet::new();
    for &e in asks.iter().filter(round).flat_map(|a| &a.edges) {
        pay(1)?;
        let Some(of) = whose(e) else { continue };
        for &f in of {
            pay(1)?;
            rounds.insert(f);
        }
        edges.push((e, of));
    }
    if edges.len() < 3 || rounds.len() < 3 {
        return Ok(None);
    }
    let mut met: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
    for f in rounds.iter().filter_map(|&f| body.face(f)) {
        for u in f.uses() {
            pay(1)?;
            for v in u.edge().ends() {
                met.entry(v).or_default().insert(f.id());
            }
        }
    }
    // the points where three meet and nothing else does, and those of each round
    let mut bare: Vec<Option<FaceId>> = Vec::new();
    let mut points: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (v, rounds) in met.into_iter().filter(|(_, r)| r.len() > 2) {
        let mut alone = true;
        for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            pay(1)?;
            alone &= e.fins().all(|n| rounds.contains(&n.face));
        }
        if alone {
            for &f in &rounds {
                pay(1)?;
                points.entry(f).or_default().push(bare.len());
            }
            bare.push(rounds.first().copied());
        }
    }
    if bare.is_empty() {
        return Ok(None);
    }
    // at each such point, by the vertices of `sharp` its rounds' edges come to: the edges there, each with
    // those of the point's rounds it may be of, and whether it is told. Made from the owner lists in one
    // reading of them, so a list many edges share is not read again for every point
    let mut meet: BTreeMap<(usize, VertexId), Here> = BTreeMap::new();
    for (e, of) in edges {
        let ends = sharp.edge(e).map(Edge::ends);
        for &f in of {
            pay(1)?;
            for &at in points.get(&f).into_iter().flatten() {
                for v in ends.into_iter().flatten() {
                    pay(1)?;
                    let here = meet.entry((at, v)).or_default().entry(e);
                    here.or_insert((of.len() == 1, Vec::new())).1.push(f);
                }
            }
        }
    }
    let mut untold = None;
    for ((at, _), here) in meet {
        let mut sure: BTreeSet<FaceId> = BTreeSet::new();
        let mut may: Vec<Vec<FaceId>> = Vec::new();
        for (told, of) in here.into_values() {
            pay(of.len())?;
            sure.extend(of.iter().filter(|_| told));
            may.push(of);
        }
        let first = bare.get(at).copied().flatten();
        if sure.len() > 2 {
            return Ok(first.map(|f| (f, BlendWhy::Chain)));
        }
        if untold.is_none() && three_apart(&may) {
            untold = first.map(|f| (f, BlendWhy::WhichEdge));
        }
    }
    Ok(untold)
}

/// Whether three edges can be given three different rounds, each one of those it may be of (`may`).
fn three_apart(may: &[Vec<FaceId>]) -> bool {
    // the edge that has each round so far; an edge gives its round up where it can have another
    fn give(
        i: usize,
        may: &[Vec<FaceId>],
        has: &mut BTreeMap<FaceId, usize>,
        tried: &mut BTreeSet<FaceId>,
    ) -> bool {
        for &f in may.get(i).into_iter().flatten() {
            if !tried.insert(f) {
                continue;
            }
            let free = match has.get(&f).copied() {
                None => true,
                Some(j) => give(j, may, has, tried),
            };
            if free {
                has.insert(f, i);
                return true;
            }
        }
        false
    }
    let mut has = BTreeMap::new();
    (0..may.len()).any(|i| {
        give(i, may, &mut has, &mut BTreeSet::new());
        has.len() > 2
    })
}

/// Whether the cylinder face `f` is a round end of a link: it turns through more than half a
/// circle between the two faces it touches, or a larger cylinder does so of the same two planes.
pub(super) fn end_of_link(body: &Brep, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let Surface::Cylinder(c) = face.surface() else {
        return false;
    };
    let mut contacts: Vec<(FaceId, Vec3)> = Vec::new();
    for u in face
        .uses()
        .filter(|u| rules(face.surface(), u.edge().shape()))
    {
        for n in u.edge().fins().filter(|n| n.face != f) {
            let other = body
                .face(n.face)
                .is_some_and(|g| g.surface() != face.surface());
            if other && contacts.iter().all(|k| k.0 != n.face) {
                contacts.push((
                    n.face,
                    outward(c, u.edge().start().point() - c.frame().origin()),
                ));
            }
        }
    }
    let &[(s1, r1), (s2, r2)] = contacts.as_slice() else {
        return false;
    };
    let middle = r1 + r2;
    if middle.length() <= PARALLEL {
        return false;
    }
    turns_past_half(face, c, middle) || larger_end(body, f, c, [s1, s2], [r1, r2])
}

/// Whether the cylinder face `face` of `c`, touched at the directions whose sum is `middle`, turns
/// through more than half a circle. An arc of under half a turn keeps every point on the contacts'
/// side of the axis; one of more, in however many edges, has the middle or an end of one of them
/// on the other.
fn turns_past_half(face: Face<'_>, c: &Cylinder, middle: Vec3) -> bool {
    face.uses().any(|u| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0].iter().any(|s| {
            let p = curve.point(interval.min() + s * interval.length());
            outward(c, p - c.frame().origin()).dot(middle) < 0.0
        }),
        EdgeShape::Collapsed => false,
    })
}

/// The unit direction from `c`'s axis to the point `from` its origin; zero on the axis.
fn outward(c: &Cylinder, from: Vec3) -> Vec3 {
    let axis = c.frame().z().as_vec();
    let off = from - axis * axis.dot(from);
    let l = off.length();
    if l > 0.0 { off * (1.0 / l) } else { off }
}

fn plane_of(body: &Brep, f: FaceId) -> Option<&Plane> {
    match body.face(f)?.surface() {
        Surface::Plane(p) => Some(p),
        _ => None,
    }
}

/// Whether another cylinder of `body`, larger than `c` and on an axis beside its own, facing out
/// as it does and turning past half a circle, is the large end of a link of which `f` is the small
/// one (the pin's `small_end_of_cut_link`): it touches both `sides` from the side `c` touches them
/// from (`contacts`), and both run to it ([`runs_to`]) in one section, at heights they share with
/// `f`, in however many edges. A boss near a corner is neither joined to its sides nor parted from them by an opening.
/// Two faces within the pin's tangency of tangent leave `R (1 - cos)` between them.
fn larger_end(
    body: &Brep,
    f: FaceId,
    c: &Cylinder,
    sides: [FaceId; 2],
    contacts: [Vec3; 2],
) -> bool {
    if !body.face(f).is_some_and(full_round) {
        return false;
    }
    let tol = body.resolution().zone().mm();
    let slack = 1.0 - fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let axis = c.frame().z().as_vec();
    // the heights at which each side touches `f`
    let own = sides.map(|s| meeting(body, s, |g| g.id() == f, axis, tol));
    body.faces().filter(|g| g.id() != f).any(|g| {
        let Surface::Cylinder(o) = g.surface() else {
            return false;
        };
        let (at, big) = (o.frame().origin(), o.radius().mm());
        let apart = at - c.frame().origin();
        if !full_round(g)
            || big <= c.radius().mm() + tol
            || !turns_past_half(g, o, contacts[0] + contacts[1])
            || axis.cross(o.frame().z().as_vec()).length() > slack
            || (apart - axis * axis.dot(apart)).length() <= tol
        {
            return false;
        }
        let reach = |side: FaceId, to: Vec3| {
            let Some(p) = plane_of(body, side) else {
                return Vec::new();
            };
            let n = p.frame().z().as_vec();
            let n = n * n.dot(to).signum();
            if ((p.frame().origin() - at).dot(n) - big).abs() > tol + big * slack {
                return Vec::new();
            }
            runs_to(body, side, g, at + n * big, axis, tol)
        };
        let [s1, s2] = sides;
        let ends = shared(&reach(s1, contacts[0]), &reach(s2, contacts[1]));
        shared(&shared(&own[0], &own[1]), &ends)
            .iter()
            .any(|[lo, hi]| hi - lo > tol)
    })
}

/// The heights along `axis` at which the face `side` runs to the cylinder of `end`: along the edges
/// they share, and up to each opening, a hole along the axis that holds the place `touch` where the
/// two would touch, over the heights at which it meets both.
fn runs_to(
    body: &Brep,
    side: FaceId,
    end: Face<'_>,
    touch: Point3,
    axis: Vec3,
    tol: f64,
) -> Vec<[f64; 2]> {
    let onto = |g: Face<'_>| g.surface() == end.surface();
    let slack = 1.0 - fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let holds = |h: Face<'_>| match h.surface() {
        Surface::Cylinder(w) => {
            let off = touch - w.frame().origin();
            hollow_round(h)
                && axis.cross(w.frame().z().as_vec()).length() <= slack
                && (off - axis * axis.dot(off)).length() < w.radius().mm()
        }
        _ => false,
    };
    let beside: BTreeSet<FaceId> = body
        .face(side)
        .into_iter()
        .flat_map(Face::uses)
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .collect();
    let mut all = meeting(body, side, onto, axis, tol);
    for h in beside.into_iter().filter_map(|h| body.face(h)) {
        if holds(h) {
            all.extend(shared(
                &meeting(body, side, |g| g.id() == h.id(), axis, tol),
                &meeting(body, h.id(), onto, axis, tol),
            ));
        }
    }
    joined(all, tol)
}

/// The heights along `axis` of the edges along it that the face `f` shares with a face `with`
/// takes, those that follow each other as one.
fn meeting(
    body: &Brep,
    f: FaceId,
    with: impl Fn(Face<'_>) -> bool,
    axis: Vec3,
    tol: f64,
) -> Vec<[f64; 2]> {
    let slack = 1.0 - fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let Some(face) = body.face(f) else {
        return Vec::new();
    };
    let edges = face.uses().map(Use::edge).filter(|e| {
        e.fins()
            .any(|n| n.face != f && body.face(n.face).is_some_and(&with))
    });
    let heights = edges.filter_map(|e| {
        let ends = [e.start().point(), e.end().point()];
        let along = ends[1] - ends[0];
        let straight = along.length() > 0.0
            && along.length() - along.dot(axis).abs() <= slack * along.length();
        let [a, b] = ends.map(|p| (p - Point3::new(0.0, 0.0, 0.0)).dot(axis));
        straight.then(|| [a.min(b), a.max(b)])
    });
    joined(heights.collect(), tol)
}

/// The stretches `all` in order, those that overlap or lie no more than `tol` apart as one: where
/// an edge ends is nothing to the sides, a gap between two is.
fn joined(mut all: Vec<[f64; 2]>, tol: f64) -> Vec<[f64; 2]> {
    all.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(all.len());
    for [lo, hi] in all {
        match out.last_mut() {
            Some(last) if lo - last[1] <= tol => last[1] = last[1].max(hi),
            _ => out.push([lo, hi]),
        }
    }
    out
}

/// The stretches that lie in one of `a` and in one of `b`.
fn shared(a: &[[f64; 2]], b: &[[f64; 2]]) -> Vec<[f64; 2]> {
    a.iter()
        .flat_map(|p| b.iter().map(move |q| [p[0].max(q[0]), p[1].min(q[1])]))
        .filter(|[lo, hi]| lo < hi)
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, Edge, EdgeShape, FaceId, Use};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Surface;

    use scx_blend::{BlendAsk, Size};
    use scx_brep::EdgeId;
    use scx_num::budget::{Budget, Stop};
    use scx_surface::blend::Section;

    use super::{end_of_link, parted};
    use crate::error::{BlendWhy, OffsetError};

    fn prism(outline: Vec<Segment>, from: f64, to: f64) -> Brep {
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(from), Length::from_mm(to));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn disc(at: [f64; 2], r: f64, from: f64, to: f64) -> Brep {
        let c = Point2::new(at[0], at[1]);
        prism(vec![Segment::circle(c, r, Sense::Forward)], from, to)
    }

    fn with(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        let doc = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The face on the cylinder of radius `r` facing out about the upright through `at`.
    fn round(b: &Brep, r: f64, at: [f64; 2]) -> FaceId {
        b.faces()
            .find(|f| match f.surface() {
                Surface::Cylinder(c) => {
                    let off = c.frame().origin() - Point3::new(at[0], at[1], 0.0);
                    (c.radius().mm() - r).abs() < 1e-9
                        && (off - Vec3::Z * off.dot(Vec3::Z)).length() < 1e-9
                }
                _ => false,
            })
            .unwrap()
            .id()
    }

    /// A link 8 high from the round 12 about the origin to the round 5 about (30, 0).
    fn link() -> Brep {
        let (a, b, l) = (12.0_f64, 5.0_f64, 30.0_f64);
        let s = (a - b) / l;
        let c = (1.0 - s * s).sqrt();
        let (p, q) = ([a * s, a * c], [l + b * s, b * c]);
        let at = |x: f64, y: f64| Point2::new(x, y);
        let arc = |o: f64, from: [f64; 2], to: [f64; 2]| {
            Segment::arc(
                at(o, 0.0),
                at(from[0], from[1]),
                at(to[0], to[1]),
                Sense::Forward,
            )
        };
        let outline = vec![
            Segment::line(at(q[0], q[1]), at(p[0], p[1])),
            arc(0.0, p, [p[0], -p[1]]),
            Segment::line(at(p[0], -p[1]), at(q[0], -q[1])),
            arc(l, [q[0], -q[1]], q),
        ];
        prism(outline, 0.0, 8.0)
    }

    #[test]
    fn both_ends_of_a_link_are_told_drilled_or_not() {
        let whole = link();
        let drilled = with(
            &whole,
            &disc([0.0, 12.0], 4.0, -1.0, 9.0),
            BooleanOp::Subtract,
        );
        assert!(end_of_link(&whole, round(&whole, 12.0, [0.0, 0.0])));
        // drilled, the large end runs into the hole, tangent to it nowhere: it is no round there
        for b in [whole, drilled] {
            assert!(end_of_link(&b, round(&b, 5.0, [30.0, 0.0])));
        }
    }

    /// A 40 x 30 x 10 plate with one corner rounded 5, and a boss of 8 near its two sides: on top,
    /// or in the plate's own section but in a pocket, joined to neither side.
    #[test]
    fn a_corner_s_round_is_no_link_s_end_beside_a_boss() {
        let at = |x: f64, y: f64| Point2::new(x, y);
        let outline = vec![
            Segment::line(at(0.0, 0.0), at(40.0, 0.0)),
            Segment::line(at(40.0, 0.0), at(40.0, 25.0)),
            Segment::arc(
                at(35.0, 25.0),
                at(40.0, 25.0),
                at(35.0, 30.0),
                Sense::Forward,
            ),
            Segment::line(at(35.0, 30.0), at(0.0, 30.0)),
            Segment::line(at(0.0, 30.0), at(0.0, 0.0)),
        ];
        let plate = prism(outline, 0.0, 10.0);
        for gap in [0.0001, 0.004, 0.006, 1.0] {
            let boss = disc([32.0 - gap, 22.0 - gap], 8.0, 10.0, 15.0);
            let b = with(&plate, &boss, BooleanOp::Union);
            assert!(!end_of_link(&b, round(&b, 5.0, [35.0, 25.0])), "{gap}");
        }
    }

    /// A box over `x` and `y` between the heights `z`.
    fn slab(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
        let at = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
        let at = at.map(|p| Point2::new(p[0], p[1]));
        let outline = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4]));
        prism(outline.collect(), z[0], z[1])
    }

    /// The side face of a link above the x axis, or below it.
    fn side(b: &Brep, up: bool) -> FaceId {
        let facing = |s: &Surface| match s {
            Surface::Plane(p) => p.frame().z().as_vec(),
            _ => Vec3::Z,
        };
        b.faces()
            .find(|f| {
                let n = facing(f.surface());
                n.dot(Vec3::Z).abs() < 0.5
                    && f.uses().all(|u| (u.edge().start().point().y > 0.0) == up)
            })
            .unwrap()
            .id()
    }

    /// `b` with the upright edge between each two faces cut in two half way up, and the loop of the
    /// first of them started at the upper piece or the lower one.
    fn halved(b: &Brep, pairs: &[([FaceId; 2], bool)]) -> Brep {
        let rises = |e: Edge<'_>| e.end().point().z - e.start().point().z;
        let mut d = b.edit();
        for &([f, g], upper) in pairs {
            let e = b
                .face(f)
                .unwrap()
                .uses()
                .map(Use::edge)
                .find(|e| rises(*e).abs() > 1.0 && e.fins().any(|n| n.face == g))
                .unwrap();
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!("a curve");
            };
            let (_, rest) = d.split_edge(e.id(), interval.mid()).unwrap();
            let first = if (rises(e) > 0.0) == upper {
                rest
            } else {
                e.id()
            };
            d.edit_face(f, |r| {
                for l in &mut r.loops {
                    if let Some(i) = l.uses.iter().position(|u| u.edge == first) {
                        l.uses.rotate_left(i);
                    }
                }
            })
            .unwrap();
        }
        d.finish(&Document::default()).unwrap().0
    }

    /// The sides reach both ends of the link along all its height, in however many edges, and
    /// whichever of them their loops begin with.
    #[test]
    fn a_link_s_ends_do_not_hang_on_how_its_edges_are_cut() {
        let whole = link();
        let hole = disc([0.0, 12.0], 4.0, -1.0, 9.0);
        let drilled = with(&whole, &hole, BooleanOp::Subtract);
        let mut bad = Vec::new();
        for order in 0..8 {
            let [p, q, r] = [1, 2, 4].map(|bit| order & bit != 0);
            let big = round(&whole, 12.0, [0.0, 0.0]);
            let pairs = [
                ([side(&whole, true), big], p),
                ([side(&whole, false), big], q),
            ];
            let b = halved(&whole, &pairs);
            if !end_of_link(&b, round(&b, 5.0, [30.0, 0.0])) {
                bad.push(format!("whole {p} {q}"));
            }
            let big = round(&drilled, 12.0, [0.0, 0.0]);
            let wall = round(&drilled, 4.0, [0.0, 12.0]);
            let pairs = [
                ([side(&drilled, true), wall], p),
                ([wall, big], r),
                ([side(&drilled, false), big], q),
            ];
            let b = halved(&drilled, &pairs);
            if !end_of_link(&b, round(&b, 5.0, [30.0, 0.0])) {
                bad.push(format!("drilled {p} {q} {r}"));
            }
        }
        assert!(bad.is_empty(), "{bad:?}");
    }

    /// Pockets part the sides from the large end over some heights. The upper side is left touching
    /// it from 0 to 2 and from 6 to 8: a stretch the lower side touches between them is shared by
    /// neither, one that reaches into either is.
    #[test]
    fn the_sides_of_a_link_must_reach_its_large_end_at_one_height() {
        let pocket = |b: &Brep, up: bool, z: [f64; 2]| {
            let y = if up { [10.5, 13.0] } else { [-13.0, -10.5] };
            with(b, &slab([0.0, 6.0], y, z), BooleanOp::Subtract)
        };
        let small = |b: &Brep| end_of_link(b, round(b, 5.0, [30.0, 0.0]));
        let upper = pocket(&link(), true, [2.0, 6.0]);
        for (lower, one) in [([2.5, 5.5], false), ([1.0, 5.5], true), ([2.5, 7.0], true)] {
            let b = pocket(&upper, false, [-1.0, lower[0]]);
            let b = pocket(&b, false, [lower[1], 9.0]);
            assert_eq!(small(&b), one, "{lower:?}");
        }
        // half way down the upper side runs into a hole, under it into the round itself
        let hole = disc([0.0, 12.0], 4.0, 4.0, 9.0);
        let half = with(&link(), &hole, BooleanOp::Subtract);
        for lower in [[1.0, 3.0], [5.0, 7.0]] {
            let b = pocket(&half, false, [-1.0, lower[0]]);
            let b = pocket(&b, false, [lower[1], 9.0]);
            assert!(small(&b), "{lower:?}");
        }
    }

    /// `n` cubes of 20 in a row, the same with an upright of 2 and two rims of 1.25 mitred over it on each, and
    /// for each cube its rounds, one along each axis, each with the sharp edge it is of.
    #[allow(clippy::type_complexity)]
    fn mitred(n: u32) -> (Brep, Brep, Vec<[(FaceId, EdgeId); 3]>) {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let at = |k: u32| 40.0 * f64::from(k);
        let cube = |k: u32| {
            let p = |x: f64, y: f64| Point2::new(at(k) + x, y);
            let corners = [p(0.0, 0.0), p(20.0, 0.0), p(20.0, 20.0), p(0.0, 20.0)];
            let sides = corners.iter().zip(corners.iter().cycle().skip(1));
            prism(
                sides.map(|(a, b)| Segment::line(*a, *b)).collect(),
                0.0,
                20.0,
            )
        };
        let sharp = (1..n).fold(cube(0), |b, k| with(&b, &cube(k), BooleanOp::Union));
        let edge = |b: &Brep, k: u32, axis: Vec3| {
            let corner = Point3::new(at(k), 0.0, 20.0);
            let middle = corner + axis * 10.0;
            b.edges()
                .find(|e| {
                    let [p, q] = [e.start().point(), e.end().point()];
                    (p + (q - p) * 0.5).distance(middle) < 1.5
                        && (q - p).dot(axis).abs() > 0.99 * (q - p).length()
                })
                .unwrap()
                .id()
        };
        let round = |b: &Brep, axes: &[Vec3], r: f64, own: &mut PlainCx| {
            let edges = (0..n).flat_map(|k| axes.iter().map(move |a| (k, *a)));
            let ask = BlendAsk {
                edges: edges.map(|(k, a)| edge(b, k, a)).collect(),
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            scx_blend::blend(b, &[ask], &mut own.cx(&doc))
                .unwrap()
                .done
                .body
        };
        let b = round(&sharp, &[-Vec3::Z], 2.0, &mut own);
        let b = round(&b, &[Vec3::X, Vec3::Y], 1.25, &mut own);
        let of = (0..n)
            .map(|k| {
                [Vec3::X, Vec3::Y, -Vec3::Z].map(|axis| {
                    let on = |f: &scx_brep::Face<'_>| {
                        matches!(f.surface(), Surface::Cylinder(c) if c.frame().z().as_vec().dot(axis).abs() > 0.99
                                && f.bounding_box().is_some_and(|x| {
                                    x.min().x > at(k) - 1.0 && x.max().x < at(k) + 21.0
                                }))
                    };
                    (b.faces().find(on).unwrap().id(), edge(&sharp, k, axis))
                })
            })
            .collect();
        (sharp, b, of)
    }

    fn asked(edges: &[EdgeId], section: Section) -> BlendAsk {
        BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(1.0)),
            section,
        }
    }

    type Owned = std::collections::BTreeMap<EdgeId, Vec<FaceId>>;

    fn told(sharp: &Brep, b: &Brep, asks: &[BlendAsk], owners: &Owned) -> Option<BlendWhy> {
        let mut budget = Budget::unlimited();
        parted(
            b,
            sharp,
            asks,
            |e| owners.get(&e),
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
        .map(|(_, why)| why)
    }

    /// Three edges of three rounds that met at a point are refused. Two edges are not, however many rounds each
    /// may be of; three whose rounds are not told apart are refused by their own name.
    #[test]
    fn rounds_that_met_at_a_point_are_told_by_three_edges() {
        let (sharp, b, of) = mitred(1);
        let [(x, ex), (y, ey), (z, ez)] = of[0];
        let all = [asked(&[ex, ey, ez], Section::Circle)];
        let own = |lists: &[(EdgeId, &[FaceId])]| -> Owned {
            lists.iter().map(|(e, f)| (*e, f.to_vec())).collect()
        };
        let one = own(&[(ex, &[x]), (ey, &[y]), (ez, &[z])]);
        assert_eq!(told(&sharp, &b, &all, &one), Some(BlendWhy::Chain));
        // two edges of three possible rounds
        let two = [asked(&[ex, ey], Section::Circle)];
        let lists = own(&[(ex, &[x, y]), (ey, &[z])]);
        assert_eq!(told(&sharp, &b, &two, &lists), None);
        let lists = own(&[(ex, &[x, y, z]), (ey, &[x, y, z])]);
        assert_eq!(told(&sharp, &b, &two, &lists), None);
        // three edges of two rounds
        let lists = own(&[(ex, &[x, y]), (ey, &[x, y]), (ez, &[x])]);
        assert_eq!(told(&sharp, &b, &all, &lists), None);
        // three that may be of three
        let lists = own(&[(ex, &[x, y]), (ey, &[x, y]), (ez, &[z])]);
        assert_eq!(told(&sharp, &b, &all, &lists), Some(BlendWhy::WhichEdge));
        // the third is a chamfer, or no blend's
        let chord = [
            asked(&[ex, ey], Section::Circle),
            asked(&[ez], Section::Chord),
        ];
        assert_eq!(told(&sharp, &b, &chord, &one), None);
        let lists = own(&[(ex, &[x]), (ey, &[y])]);
        assert_eq!(told(&sharp, &b, &all, &lists), None);
        // an edge of a blend that does not meet the others at their point
        let side = b
            .faces()
            .find(|f| f.uses().all(|u| u.edge().start().point().z.abs() < 1e-9));
        let lists = own(&[(ex, &[x]), (ey, &[y]), (ez, &[side.unwrap().id()])]);
        assert_eq!(told(&sharp, &b, &all, &lists), None);
    }

    /// Many points of three rounds whose edges meet no more: read in work that grows as what is read, the
    /// owners told or not, on the caller's balance, and stopped when asked.
    #[test]
    fn many_points_of_three_rounds_are_read_once_each() {
        type Many = (Brep, Brep, [BlendAsk; 1], Owned);
        // each round's edge is on another cube than the two it met; where `untold`, an edge along x may be
        // of every such round
        let read = |n: u32, untold: bool| -> Many {
            let (sharp, b, of) = mitred(n);
            let along: Vec<FaceId> = of.iter().map(|rounds| rounds[0].0).collect();
            let mut owners = Owned::new();
            let m = of.len();
            for (k, rounds) in of.iter().enumerate() {
                for (i, (f, _)) in rounds.iter().enumerate() {
                    let own = if untold && i == 0 {
                        along.clone()
                    } else {
                        vec![*f]
                    };
                    owners.insert(of[(k + i) % m][i].1, own);
                }
            }
            let edges: Vec<EdgeId> = owners.keys().copied().collect();
            (sharp, b, [asked(&edges, Section::Circle)], owners)
        };
        let run = |(sharp, b, asks, owners): &Many, budget: &mut Budget, stop: &Stop| {
            parted(b, sharp, asks, |e| owners.get(&e), budget, stop)
        };
        for untold in [false, true] {
            let mut last = None;
            for n in [4, 16, 64] {
                let many = read(n, untold);
                let mut whole = Budget::unlimited();
                assert_eq!(run(&many, &mut whole, &Stop::new()).unwrap(), None);
                let w = whole.used();
                // no more work for each owner named than on fewer cubes
                let named = many.3.values().map(Vec::len).sum::<usize>() as u64;
                assert!(w > named);
                if let Some((fewer, by)) = last {
                    assert!(w * by <= fewer * named, "{n}, {untold}: {w}");
                }
                last = Some((w, named));
                assert!(run(&many, &mut Budget::new(w), &Stop::new()).is_ok());
                for less in [w - 1, w / 2, 10, 1] {
                    let mut budget = Budget::new(less);
                    let got = run(&many, &mut budget, &Stop::new());
                    assert!(
                        matches!(got, Err(OffsetError::Exhausted)),
                        "{less}: {got:?}"
                    );
                    // no list is read past the balance
                    assert!(budget.used() <= less + 3, "{less}: {}", budget.used());
                }
                let stop = Stop::new();
                stop.set();
                let got = run(&many, &mut Budget::unlimited(), &stop);
                assert!(matches!(got, Err(OffsetError::Stopped)), "{got:?}");
            }
        }
    }

    /// Points no three rounds meet at bare: what was read to tell so is paid for, and three edges at least
    /// are asked for before anything is.
    #[test]
    fn owners_are_paid_for_where_no_three_rounds_meet() {
        let (sharp, b, of) = mitred(1);
        let [(x, ex), (y, ey), (_, ez)] = of[0];
        let owners: Owned = [(ex, vec![x, y]), (ey, vec![x, y]), (ez, vec![x])].into();
        let read = |edges: &[EdgeId], budget: &mut Budget| {
            let asks = [asked(edges, Section::Circle)];
            let own = |e| owners.get(&e);
            parted(&b, &sharp, &asks, own, budget, &Stop::new())
        };
        let mut two = Budget::new(0);
        assert_eq!(read(&[ex, ey], &mut two).unwrap(), None);
        let mut three = Budget::unlimited();
        assert_eq!(read(&[ex, ey, ez], &mut three).unwrap(), None);
        assert_eq!(three.used(), 3 + 5);
        assert!(read(&[ex, ey, ez], &mut Budget::new(7)).is_err());
    }
}
