// Written for solidcorex. Apache-2.0.
//! The way between two terms whose moved sides no longer meet at a concave edge.
//!
//! Two parts of a body meet in a concave edge: two rings stacked about one axis, a ball on a
//! plate, two posts side by side. Moved by the wall, their sides meet in a sharp edge as long as
//! they cross. Once the wall has pulled them apart the union of the moved terms is two cavities
//! with material between them that is thicker than the wall. What is missing there is the
//! space at least the wall away from the old edge.
//!
//! **The region.** In a section square to the edge the sides are circles, or a circle and a line,
//! and the edge is a point `P`. The two normals at `P` run to the circles' centres (from a
//! line, straight down). Between the normals the nearest point of either side's surface lies past
//! `P`, in the other part, so the nearest point of the boundary is `P` itself. The region there is the
//! polygon of `P` and the two centres less the disc of the wall about `P`, and its round ends
//! on the moved sides where the normals meet them, tangent to both.
//!
//! **What has such a section**: sides of revolution about one axis (rings, balls, a plane across
//! it), and cylinders along one direction with each other or with a plane along it. The region
//! is turned or drawn, and held to the other sides of each term as they stand moved, so it
//! ends flat where the cavity does.
//!
//! **Any other pair** that parts (crossing cylinders, a ball on a post's side) has an edge that is no
//! circle and no line. It is told from how many pieces the two sides have in common before the move
//! and after ([`lost`]), and the reading is given up: the shell is refused.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, RegionOp, Segment};
use scx_surface::Surface;

use super::{Piece, Purse, Reading, Side, along, empty, frame_along, rounding, side_solid, term};
use crate::error::OffsetError;
use crate::regions::{planar_err, ring, unpinched};

/// A side in the section.
#[derive(Debug, Clone, Copy)]
enum Cut {
    /// The inside of the circle.
    Disc { c: [f64; 2], r: f64 },
    /// At or under the height `y` for `up`, else at or above it.
    Half { y: f64, up: bool },
}

/// Two sides of a concave edge in the plane `frame`'s `x, y`, turned about its `y` axis or
/// drawn along its `z`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Section {
    frame: Frame,
    turned: bool,
    cuts: [Cut; 2],
}

impl Section {
    /// The section of `a` and `b`; `None` where they have none (module docs). `fine` is how far the
    /// coordinates' rounding may put a centre off the axis.
    pub(super) fn of(a: &Side, b: &Side, fine: f64) -> Option<Self> {
        Self::turned(a, b, fine).or_else(|| Self::drawn(a, b))
    }

    fn turned(a: &Side, b: &Side, fine: f64) -> Option<Self> {
        let (o, z) = match (*a, *b) {
            (Side::Ring { o, z, .. }, _) | (_, Side::Ring { o, z, .. }) => (o, z),
            (Side::Ball { o, .. }, Side::Ball { o: q, .. }) => {
                let d = q - o;
                let l = d.length();
                (o, (l > fine).then(|| d * (1.0 / l))?)
            }
            (Side::Ball { o, .. }, Side::Plane { n, .. })
            | (Side::Plane { n, .. }, Side::Ball { o, .. }) => (o, n),
            _ => return None,
        };
        let on_axis = |q: Point3| {
            let d = q - o;
            let h = d.dot(z);
            ((d - z * h).length() <= fine).then_some(h)
        };
        let cut = |s: &Side| match *s {
            Side::Ball {
                o: q,
                r,
                inside: true,
                ..
            } => Some(Cut::Disc {
                c: [0.0, on_axis(q)?],
                r,
            }),
            Side::Ring {
                o: q,
                z: y,
                major,
                minor,
                inside: true,
                ..
            } if along(y, z) => Some(Cut::Disc {
                c: [major, on_axis(q)?],
                r: minor,
            }),
            Side::Plane { p, n } if along(n, z) => Some(Cut::Half {
                y: (p - o).dot(z),
                up: n.dot(z) > 0.0,
            }),
            _ => None,
        };
        let cuts = [cut(a)?, cut(b)?];
        let x = frame_along(o, z)?.x().as_vec();
        Some(Self {
            frame: Frame::new(o, x.cross(z), x)?,
            turned: true,
            cuts,
        })
    }

    fn drawn(a: &Side, b: &Side) -> Option<Self> {
        let post = |s: &Side| match *s {
            Side::Round {
                o,
                z,
                r0,
                k: 0.0,
                inside: true,
                ..
            } => Some((o, z, r0)),
            _ => None,
        };
        let (frame, cuts) = match (post(a), post(b)) {
            (Some((o, z, r)), Some((q, y, s))) if along(z, y) => {
                let d = q - o;
                let d = d - z * d.dot(z);
                let l = d.length();
                let frame = Frame::new(o, z, (l > 0.0).then(|| d * (1.0 / l))?)?;
                let disc = |x, r| Cut::Disc { c: [x, 0.0], r };
                (frame, [disc(0.0, r), disc(l, s)])
            }
            (Some((o, z, r)), None) | (None, Some((o, z, r))) => {
                let ((Side::Plane { p, n }, _) | (_, Side::Plane { p, n })) = (*a, *b) else {
                    return None;
                };
                if n.dot(z).abs() > 1e-12 {
                    return None;
                }
                let frame = Frame::new(o, z, n.cross(z))?;
                let half = Cut::Half {
                    y: (p - o).dot(frame.y().as_vec()),
                    up: n.dot(frame.y().as_vec()) > 0.0,
                };
                let disc = Cut::Disc { c: [0.0, 0.0], r };
                (
                    frame,
                    if post(a).is_some() {
                        [disc, half]
                    } else {
                        [half, disc]
                    },
                )
            }
            _ => return None,
        };
        Some(Self {
            frame,
            turned: false,
            cuts,
        })
    }

    /// Whether the sides moved by `w` have less than `least` in common, each still there.
    pub(super) fn parts(&self, w: f64, least: f64) -> bool {
        match self.cuts {
            [Cut::Disc { c, r }, Cut::Disc { c: d, r: s }] => {
                r > w && s > w && (r - w) + (s - w) - hypot(c[0] - d[0], c[1] - d[1]) < least
            }
            [Cut::Disc { c, r }, Cut::Half { y, up }]
            | [Cut::Half { y, up }, Cut::Disc { c, r }] => {
                let over = if up { c[1] - y } else { y - c[1] };
                r > w && (r - w) - (over + w) < least
            }
            _ => false,
        }
    }

    /// Each edge point `P` with the polygon between its normals, the depth under a line being past
    /// the wall `w` and the circle's centre.
    fn polygons(&self, w: f64) -> Vec<([f64; 2], Vec<[f64; 2]>)> {
        let mut out = Vec::new();
        match self.cuts {
            [Cut::Disc { c, r }, Cut::Disc { c: d, r: s }] => {
                let v = [d[0] - c[0], d[1] - c[1]];
                let l = hypot(v[0], v[1]);
                let u = [v[0] / l, v[1] / l];
                let m = 0.5 * (l + (r - s) * (r + s) / l);
                let h = ((r - m) * (r + m)).max(0.0).sqrt();
                for h in [h, -h] {
                    let p = [c[0] + u[0] * m - u[1] * h, c[1] + u[1] * m + u[0] * h];
                    out.push((p, vec![p, c, d]));
                }
            }
            [Cut::Disc { c, r }, Cut::Half { y, up }]
            | [Cut::Half { y, up }, Cut::Disc { c, r }] => {
                let over = c[1] - y;
                let h = ((r - over) * (r + over)).max(0.0).sqrt();
                let deep = w + w.max(over.abs());
                let low = if up { y - deep } else { y + deep };
                for x in [c[0] - h, c[0] + h] {
                    let p = [x, y];
                    out.push((p, vec![p, c, [c[0], low], [x, low]]));
                }
            }
            _ => {}
        }
        if self.turned {
            out.retain(|(p, _)| p[0] > 0.0);
        }
        out
    }

    /// Where the space point `q` lies in the section.
    fn place(&self, q: Point3) -> [f64; 2] {
        let f = &self.frame;
        let d = q - f.origin();
        let (x, y) = (d.dot(f.x().as_vec()), d.dot(f.y().as_vec()));
        let x = if self.turned {
            hypot(x, d.dot(f.z().as_vec()))
        } else {
            x
        };
        [x, y]
    }

    /// The solid of `region`, drawn past the box `bx`.
    fn solid(
        &self,
        region: &Region,
        bx: &Extent3d,
        big: f64,
        purse: &mut Purse<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Brep, OffsetError> {
        let f = self.frame;
        if self.turned {
            return purse.make(cx, |cx| revolve(region, &f, Turn::Full, cx).map(|m| m.body));
        }
        let mid = bx.min() + (bx.max() - bx.min()) * 0.5;
        let h = (mid - f.origin()).dot(f.z().as_vec());
        let span = Span::new(Length::from_mm(h - big), Length::from_mm(h + big));
        purse.make(cx, |cx| extrude(region, &f, span, cx).map(|m| m.body))
    }
}

/// The disc of radius `r` about `c`.
fn disc(c: [f64; 2], r: f64, res: Resolution) -> Option<Region> {
    let circle = Segment::Circle {
        centre: Point2::new(c[0], c[1]),
        radius: r,
        seam: scx_num::vector2d::UnitVec2::X,
        sense: Sense::Forward,
    };
    Region::new(vec![circle], Vec::new(), res).ok()
}

/// `a` with `b` by `op`; `None` where the planar Boolean has no answer.
fn planar(
    a: &[Region],
    b: &Region,
    op: RegionOp,
    res: Resolution,
    purse: &mut Purse<'_>,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Region>>, OffsetError> {
    let a: Vec<&Region> = a.iter().collect();
    match unpinched(&a, &[b], op, res, purse.budget, cx.stop) {
        Ok(made) => Ok(Some(made.into_iter().map(|p| p.region).collect())),
        Err(e) => planar_err(e).map_or(Ok(None), Err),
    }
}

/// How many pieces the sides `a` and `b` have in common in the box; `None` where one of them is not there.
fn in_common(
    a: Side,
    b: Side,
    bx: &Extent3d,
    big: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<usize>, OffsetError> {
    for s in [a, b] {
        if matches!(side_solid(s, bx, big, purse, cx)?, Piece::Empty) {
            return Ok(None);
        }
    }
    let both = term(&[a, b], bx, big, purse, cx)?;
    Ok(Some(both.map_or(0, |b| b.shells().len())))
}

/// Whether the sides `a` and `b`, which have no [`Section`], lose a piece of what they have in
/// common when both are moved by `w`: an edge they meet in is then gone. Each piece only
/// shrinks, so none can join another.
///
/// # Errors
///
/// As [`term`].
// perf: up to six Booleans of two sides each for such a pair of curved sides.
pub(super) fn lost(
    a: Side,
    b: Side,
    w: f64,
    bx: &Extent3d,
    big: f64,
    purse: &mut Purse<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    // a post standing square on a plane keeps its foot
    if let (Side::Plane { n, .. }, Side::Round { z, .. })
    | (Side::Round { z, .. }, Side::Plane { n, .. }) = (a, b)
        && along(n, z)
    {
        return Ok(false);
    }
    let Some(after) = in_common(a.moved(w), b.moved(w), bx, big, purse, cx)? else {
        return Ok(false);
    };
    let before = in_common(a, b, bx, big, purse, cx)?;
    Ok(before.is_some_and(|n| after < n))
}

/// The sides, which of them each face lies on, and the concave pairs.
type Read<'a> = (
    &'a [Side],
    &'a BTreeMap<FaceId, usize>,
    &'a [(usize, usize)],
);

/// The concave pairs of a reading's closed sides that have a [`Section`].
#[derive(Debug, Default)]
pub(super) struct Found {
    /// Those whose moved sides part: the cavity needs the way between them.
    pub(super) necks: Vec<(usize, usize, Section)>,
    /// All of them.
    pub(super) sections: BTreeSet<(usize, usize)>,
}

/// What [`Found`] tells of the concave `pairs` of `sides`, the faces' sides by `of_face`, for the wall
/// `w > 0` with `opened` open. Where no face is open a half ball on a flat face keeps a hollow of its
/// own ([`crate::thin::own_hollows`]), so its pair is none of the necks.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
pub(super) fn find(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    (sides, of_face, pairs): Read<'_>,
    w: f64,
    purse: &mut Purse<'_>,
    cx: &Cx<'_>,
) -> Result<Found, OffsetError> {
    let least = body.resolution().zone().mm();
    let fine = rounding(body);
    purse.pay(cx.stop, opened.len())?;
    let open: BTreeSet<usize> = (opened.iter())
        .filter_map(|f| of_face.get(f).copied())
        .collect();
    let mut found = Found::default();
    for &(a, b) in pairs {
        purse.pay(cx.stop, 1)?;
        let (Some(p), Some(q)) = (sides.get(a), sides.get(b)) else {
            continue;
        };
        if open.contains(&a) || open.contains(&b) {
            continue;
        }
        if let Some(section) = Section::of(p, q, fine) {
            found.sections.insert((a, b));
            if section.parts(w, least - fine) {
                found.necks.push((a, b, section));
            }
        }
    }
    let ball = |i: &usize| matches!(sides.get(*i), Some(Side::Ball { .. }));
    if opened.is_empty() && found.necks.iter().any(|(a, b, _)| ball(a) || ball(b)) {
        let each = body.faces().len() + body.edges().len();
        purse.pay(cx.stop, body.faces().len())?;
        let balls = (body.faces()).filter(|f| matches!(f.surface(), Surface::Sphere(_)));
        purse.pay(cx.stop, balls.count().saturating_mul(each))?;
        let own: BTreeSet<usize> = (crate::thin::own_hollows(body, w).iter())
            .filter_map(|f| of_face.get(f).copied())
            .collect();
        (found.necks).retain(|(a, b, _)| !own.contains(a) && !own.contains(b));
    }
    Ok(found)
}

impl Reading {
    /// The sides `at` with each ball that has a way about an axis turned to have its poles on it, as the way
    /// has: the two then meet in the same curves however the body lies.
    fn on_their_axes(&self, at: &[Option<Side>]) -> Vec<Option<Side>> {
        let mut at = at.to_vec();
        for &(a, b, section) in self.necks.iter().rev() {
            let f = section.frame;
            for i in [a, b] {
                if let Some(Some(Side::Ball { o, own, .. })) = at.get_mut(i)
                    && section.turned
                {
                    *own = Frame::new(*o, f.y().as_vec(), f.x().as_vec());
                }
            }
        }
        at
    }

    /// The union of the kept terms, their sides standing as `at` has them, with the ways of [`Self::ways`]. These come before the later
    /// terms: two terms that only touch meet inside one.
    ///
    /// # Errors
    ///
    /// As [`Self::ways`].
    pub(super) fn with_necks(
        &self,
        body: &Brep,
        at: &[Option<Side>],
        purse: &mut Purse<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, OffsetError> {
        let mut acc: Option<Brep> = None;
        purse.pay(cx.stop, at.len().saturating_add(self.necks.len()))?;
        let at = self.on_their_axes(at);
        let mut joined = false;
        for ids in &self.kept {
            let Some(solid) = term(&self.drawn(ids, &at), &self.bx, self.big, purse, cx)? else {
                continue;
            };
            let mut all = match acc {
                None => solid,
                Some(prev) => purse.boolean(&prev, &solid, BooleanOp::Union, cx)?.0,
            };
            if !joined {
                let Some(with) = self.ways(all, body, &at, purse, cx)? else {
                    return Ok(None);
                };
                all = with;
                joined = true;
            }
            acc = Some(all);
        }
        Ok(acc)
    }

    /// `cavity` with the way round each concave edge in `necks`, where the moved sides part. `None`
    /// where one is not built: an edge point that no edge of the body holds, a region that is not
    /// inside `body`, or a planar Boolean without an answer.
    ///
    /// # Errors
    ///
    /// As [`term`] and the Booleans'.
    fn ways(
        &self,
        mut cavity: Brep,
        body: &Brep,
        at: &[Option<Side>],
        purse: &mut Purse<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, OffsetError> {
        let w = self.wall;
        let res = body.resolution();
        let tol = res.zone().mm();
        for &(p, q, section) in &self.necks {
            // the middles of the body's own edges between the two sides, in the section
            let mut edges = Vec::new();
            for e in body.edges() {
                purse.pay(cx.stop, 1)?;
                let on = (body.edge_face_pair(e.id()))
                    .map(|two| two.map(|f| self.of_face.get(&f).copied()));
                if on != Some([Some(p), Some(q)]) && on != Some([Some(q), Some(p)]) {
                    continue;
                }
                if let EdgeShape::Curve { curve, interval } = e.shape() {
                    edges.push(section.place(curve.point(interval.mid())));
                }
            }
            let (mut whole, mut discs) = (Vec::<Region>::new(), Vec::new());
            for (edge, mut polygon) in section.polygons(w) {
                purse.pay(cx.stop, edges.len())?;
                let held = |q: &[f64; 2]| hypot(q[0] - edge[0], q[1] - edge[1]) <= tol;
                if !edges.iter().any(held) {
                    return Ok(None);
                }
                let area: f64 = (polygon.iter().zip(polygon.iter().cycle().skip(1)))
                    .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
                    .sum();
                if area < 0.0 {
                    polygon.reverse();
                }
                let Ok(one) = Region::new(ring(&polygon), Vec::new(), res) else {
                    return Ok(None);
                };
                whole = if whole.is_empty() {
                    vec![one]
                } else {
                    let Some(both) = planar(&whole, &one, RegionOp::Union, res, purse, cx)? else {
                        return Ok(None);
                    };
                    both
                };
                let Some(round) = disc(edge, w, res) else {
                    return Ok(None);
                };
                discs.push(round);
            }
            let mut left = whole.clone();
            for round in &discs {
                let Some(less) = planar(&left, round, RegionOp::Subtract, res, purse, cx)? else {
                    return Ok(None);
                };
                left = less;
            }
            for ids in &self.kept {
                if ids.contains(&p) == ids.contains(&q) {
                    continue;
                }
                let rest: Vec<usize> = (ids.iter().copied())
                    .filter(|i| ![p, q].contains(i))
                    .collect();
                let stand: Vec<Side> = (rest.iter())
                    .filter_map(|&i| self.sides.get(i).copied())
                    .collect();
                let Some(held) = term(&stand, &self.bx, self.big, purse, cx)? else {
                    continue;
                };
                for region in &whole {
                    let solid = section.solid(region, &self.bx, self.big, purse, cx)?;
                    let (part, _) = purse.boolean(&solid, &held, BooleanOp::Intersect, cx)?;
                    if empty(&part) {
                        continue;
                    }
                    let (out, _) = purse.boolean(&part, body, BooleanOp::Subtract, cx)?;
                    if !empty(&out) {
                        return Ok(None);
                    }
                }
                let Some(held) = term(&self.drawn(&rest, at), &self.bx, self.big, purse, cx)?
                else {
                    continue;
                };
                for region in &left {
                    let solid = section.solid(region, &self.bx, self.big, purse, cx)?;
                    let (part, _) = purse.boolean(&solid, &held, BooleanOp::Intersect, cx)?;
                    if !empty(&part) {
                        cavity = purse.boolean(&cavity, &part, BooleanOp::Union, cx)?.0;
                    }
                }
            }
        }
        Ok(Some(cavity))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::super::{Reach, Samples, payments, read};
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Budget, Stop};

    /// What `f` needs on one budget: with one unit less it is `Exhausted`, and a stop set at its first
    /// payment or half way through them is seen.
    fn on_exactly_its_need(
        name: &str,
        f: &dyn Fn(&mut Purse<'_>, &mut Cx<'_>) -> Result<bool, OffsetError>,
    ) {
        let doc = Document::default();
        let run = |grant: u64, stop: &Stop| {
            let mut p = PlainCx::new();
            let mut budget = Budget::new(grant);
            let made = f(
                &mut Purse::new(&mut budget, true),
                &mut p.cx_stopping(&doc, stop),
            );
            (made, budget.used())
        };
        let (made, need) = run(u64::MAX, &Stop::new());
        assert!(made.unwrap(), "{name}");
        assert!(run(need, &Stop::new()).0.unwrap(), "{name}: {need}");
        for grant in [need - 1, need / 2, 0] {
            let short = run(grant, &Stop::new()).0;
            assert!(
                matches!(short, Err(OffsetError::Exhausted)),
                "{name}: {grant} of {need}: {short:?}"
            );
        }
        // the payments of this module and of the terms, by trying
        let halts = |left: u64| payments::stopped_after(left, |stop| run(u64::MAX, stop).0);
        let mut last = 0;
        while matches!(halts(last), Err(OffsetError::Stopped)) {
            last += 1;
        }
        assert!(last > 3, "{name}: {last}");
        assert!(halts(last).unwrap(), "{name}");
    }

    /// Two balls whose moved sides part, on the steps of this module one by one.
    #[test]
    fn the_steps_are_paid_to_the_unit_and_stop_on_the_way() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let mut ball = |z: f64| {
            let f = Frame::new(
                Point3::new(0.0, 0.0, z),
                scx_num::vector3d::Vec3::Z,
                scx_num::vector3d::Vec3::X,
            );
            scx_make::sphere(&f.unwrap(), Length::from_mm(10.0), &mut cx)
                .unwrap()
                .body
        };
        let (a, b) = (ball(0.0), ball(14.0));
        let body = scx_boolean::boolean(&a, &b, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let none = BTreeSet::new();
        let wall = 3.5;
        let mut budget = Budget::unlimited();
        let mut purse = Purse::new(&mut budget, true);
        let reading = read(
            &body,
            &none,
            (-wall, Reach::Few),
            Samples::of,
            &mut purse,
            &mut cx,
        )
        .unwrap()
        .unwrap();
        assert_eq!(reading.necks.len(), 1);
        on_exactly_its_need("find", &|purse, cx| {
            let of = (
                reading.sides.as_slice(),
                &reading.of_face,
                reading.pairs.as_slice(),
            );
            find(&body, &none, of, wall, purse, cx).map(|f| f.necks.len() == 1)
        });
        let at = reading.standing(-wall);
        // one piece, as a ball is
        let one = a.shells().len();
        on_exactly_its_need("with_necks", &|purse, cx| {
            let made = reading.with_necks(&body, &at, purse, cx)?;
            Ok(made.is_some_and(|b| b.shells().len() == one))
        });
        let [p, q] = [reading.sides[0], reading.sides[1]];
        on_exactly_its_need("lost", &|purse, cx| {
            lost(p, q, wall, &reading.bx, reading.big, purse, cx)
        });
    }
}
