// Written for solidcorex. Apache-2.0.
//! A corner face its rounds use up whole (row `PF8547`; beyond the pin, which refuses it as
//! `NoRoom` or fails).
//!
//! **The case.** The corner of a block cut off by a small face `P` (a ball's patch, a cone's, a
//! plane chamfer's triangle), all its edges and the three edges that run out of it rounded at
//! one radius `r`. While the ball of radius `r` that rests on two of the sides and on `P` stands
//! apart at `P`'s three vertices, some of `P` is left. Where the three balls become one, `P` is
//! a point and the corner is one ball; past that size no ball rests on `P` at all.
//!
//! **The rule.** Rounding every convex edge of a corner at `r` leaves what a ball of radius `r`
//! inside the part can reach. Let `H` be the part with `P` taken off, its three sides `N_i`
//! closed to their sharp vertex `K`. Every ball of `H` that also lies inside `P` is a ball of
//! the part, so where all of them do, the part and `H` have the same rounded body, exactly.
//! The balls' centres near `K` fill the cone from `c`, the centre of the ball that rests on all
//! three sides, along the three edges into the body. `P` bounds the part on a convex side
//! (a plane, or a sphere, cylinder or cone round the material), so the centres at least `r`
//! deep inside `P` are a convex set: with `c` in it and the centre at each edge's middle in it,
//! the hull of those four points is. That hull is what is shown, and no more of the cone: past
//! the middles the edges are their other ends' to answer for. So `P` is used up where the depth
//! of `c` and of the three middles under `P` is at least `r`. Nothing is read off the kind of
//! face but its depth.
//!
//! **Shown, not near.** The planes, `c` and the depths are enclosures ([`Ivl`]) from the face's
//! first vertex, so a part far from the origin costs them nothing, and a net read as the surface
//! it is has its proved deviation taken off the depth. The face is used up exactly (a record of
//! no volume) only where the least depth of all four points is at least `r`. At the very size
//! where the three balls become one no enclosure tells the sides of it apart, and the case below
//! answers, with a bound of its own width.
//!
//! **Below that size** the three balls stand apart, and `P` keeps a patch between their feet.
//! The rule is on the balls' centres: where no two are farther apart than two vertices need be to
//! be told apart (each a point within the resolution, so twice that), the patch is left out with
//! a warning, as a feature below the resolution is, with a record bounding the volume moved. The
//! patch's own corners are the feet, farther apart than the centres on a rounded `P` (by
//! `R / (R - r)` on a ball of `R`).
//!
//! **Built.** `P` is deleted (`scx_local::delete_faces`), the sides closing to `K`, and the blend
//! goes on with the three edges alone: the picks of `P`'s edges go with it. Decided from closed
//! forms before anything is built. A narrow flat with two picked sides is the same rule along
//! an edge ([`crate::flat_corner`]).
//!
//! **Not taken** (the blend answers as before): a face of other than three edges, a side that is
//! not a plane, a face the material lies outside of (a scoop), radii that differ, chamfers (a
//! chamfer is set back along each face, no ball's reach: `P`'s own chamfers take more than the
//! sharp corner's), a corner style, setback or turn rule, or another face standing in the space
//! between `P` and `K`.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Surface, SurfaceError, recognize};

use crate::flat::Flats;
use crate::flat_corner::{Lines, Sliver, line, two_faces};
use crate::{BlendAsk, InsertError, Size};

/// Halvings of the way along an edge in which the ball's centre is sought: a double's digits.
const HALVINGS: usize = 60;

/// A corner face its rounds use up whole.
#[derive(Debug, Clone)]
pub(crate) struct CornerFace {
    /// The face.
    pub face: FaceId,
    /// Its three edges, whose picks go with it.
    pub edges: [EdgeId; 3],
    /// The record of its removal.
    pub removed: Removed,
    /// Its three sides.
    sides: [FaceId; 3],
}

/// The vector from `from` to `p`, enclosed.
fn off(p: Point3, from: Point3) -> Vec3<Ivl> {
    lift(p - Point3::ORIGIN) - lift(from - Point3::ORIGIN)
}

/// `v` itself, as an enclosure.
fn lift(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The middle of an enclosure.
fn mid(v: Vec3<Ivl>) -> Vec3 {
    v.map(Ivl::mid)
}

/// The convex side of a surface, as a depth under it. Its places are taken from a base point.
#[derive(Debug, Clone, Copy)]
struct Inside {
    side: Side,
    /// How far the face may lie from the surface.
    apart: f64,
}

#[derive(Debug, Clone, Copy)]
enum Side {
    /// `n . (p - o) <= 0`.
    Plane { o: Vec3<Ivl>, n: Vec3<Ivl> },
    /// Within `r` of `o`.
    Ball { o: Vec3<Ivl>, r: f64 },
    /// The side of a cylinder or cone its axis lies on: within `r + slope v` of the axis at
    /// height `v`, `cos` the half-angle's cosine.
    Round {
        o: Vec3<Ivl>,
        z: Vec3<Ivl>,
        r: f64,
        slope: f64,
        cos: Ivl,
    },
}

impl Inside {
    /// The convex side of `s`, the face within `apart` of it, from `base`; of a plane, the side
    /// `k` does not lie on.
    fn of(s: &Surface, apart: f64, base: Point3, k: Vec3<Ivl>) -> Option<Self> {
        let side = match s {
            Surface::Plane(p) => {
                let (o, z) = (off(p.frame().origin(), base), Vec3::from(p.frame().z()));
                let n = if mid(k - o).dot(z) < 0.0 { -z } else { z };
                Side::Plane {
                    o,
                    n: lift(n).unit()?,
                }
            }
            Surface::Sphere(s) => Side::Ball {
                o: off(s.frame().origin(), base),
                r: s.radius().mm(),
            },
            Surface::Cylinder(c) => Side::Round {
                o: off(c.frame().origin(), base),
                z: lift(Vec3::from(c.frame().z())).unit()?,
                r: c.radius().mm(),
                slope: 0.0,
                cos: Ivl::from(1.0),
            },
            Surface::Cone(c) => {
                let one = Ivl::from(1.0);
                Side::Round {
                    o: off(c.frame().origin(), base),
                    z: lift(Vec3::from(c.frame().z())).unit()?,
                    r: c.radius().mm(),
                    slope: c.slope(),
                    cos: one / (one + Ivl::from(c.slope()).square()).sqrt(),
                }
            }
            _ => return None,
        };
        Some(Self { side, apart })
    }

    /// How deep `p` lies under the face (below zero outside), enclosed.
    fn depth(&self, p: Vec3<Ivl>) -> Ivl {
        let d = match self.side {
            Side::Plane { o, n } => n.dot(o - p),
            Side::Ball { o, r } => Ivl::from(r) - (p - o).norm(),
            Side::Round {
                o,
                z,
                r,
                slope,
                cos,
            } => {
                let v = z.dot(p - o);
                let l = ((p - o) - z * v).norm();
                (Ivl::from(r) + Ivl::from(slope) * v - l) * cos
            }
        };
        d + Ivl::new(-self.apart, self.apart)
    }

    /// The unit direction out of the surface at `p`, rounded; `None` on a centre or an axis,
    /// where there is no one direction.
    fn out(&self, p: Vec3) -> Option<Vec3> {
        let unit = |d: Vec3| {
            let l = d.length();
            (l > 0.0).then(|| d / l)
        };
        match self.side {
            Side::Plane { n, .. } => Some(mid(n)),
            Side::Ball { o, .. } => unit(p - mid(o)),
            Side::Round { o, z, slope, .. } => {
                let (d, z) = (p - mid(o), mid(z));
                unit(unit(d - z * z.dot(d))? - z * slope)
            }
        }
    }
}

/// Three planes that meet in a point, enclosed, their places from a base point.
#[derive(Debug, Clone, Copy)]
struct Three {
    /// Their unit normals out of the material.
    n: [Vec3<Ivl>; 3],
    /// Their heights along them.
    h: [Ivl; 3],
}

impl Three {
    /// The planes through `o` of outward normals `n`, from `base`.
    fn of(o: [Point3; 3], n: [Vec3; 3], base: Point3) -> Option<Self> {
        let n = [lift(n[0]).unit()?, lift(n[1]).unit()?, lift(n[2]).unit()?];
        let h = [
            n[0].dot(off(o[0], base)),
            n[1].dot(off(o[1], base)),
            n[2].dot(off(o[2], base)),
        ];
        Some(Self { n, h })
    }

    /// The point `r` deep under all three: the centre of the ball of radius `r` that rests on
    /// them, their own meeting point at 0. The whole line in each coordinate where they are not
    /// shown to meet in one.
    fn under(&self, r: f64) -> Vec3<Ivl> {
        let ([a, b, c], r) = (self.n, Ivl::from(r));
        let [p, q, s] = self.h.map(|h| h - r);
        let (bc, ca, ab) = (b.cross(c), c.cross(a), a.cross(b));
        (bc * p + ca * q + ab * s) / a.dot(bc)
    }
}

/// The corner faces of `body` that `asks` use up whole, and the nets among their sides, to be put
/// on the planes they are before anything is deleted.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF8547: the edge count of each face beside an asked edge; past that only for a face
// of three edges, all asked
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<(Vec<CornerFace>, crate::flat::OnPlanes), InsertError> {
    let mut budget = cx.budget();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in asks.iter().flat_map(|a| &a.edges) {
        if let Some(edge) = body.edge(*e) {
            faces.extend(edge.fins().map(|f| f.face));
        }
    }
    let mut flats = Flats::default();
    let mut found: Vec<CornerFace> = Vec::new();
    for f in faces {
        budget.charge(1)?;
        let Some(corner) = Corner::read(body, asks, f) else {
            continue;
        };
        if let Some(taken) = corner.taken(body, &mut flats, &mut budget, cx)?
            // a side that is itself used up is no side to close
            && !found
                .iter()
                .any(|x| taken.sides.contains(&x.face) || x.sides.contains(&taken.face))
        {
            found.push(taken);
        }
    }
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    if !found.iter().flat_map(|c| &c.sides).any(net) {
        return Ok((found, Vec::new()));
    }
    let all = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let nets = flats.round_edges(body, &all, &mut budget, cx)?;
    Ok((found, nets))
}

/// A face of three edges, each asked at one radius with the edge that runs out of the corner
/// between it and the next.
struct Corner {
    face: FaceId,
    /// Its edges, `edges[i]` with side `sides[i]`.
    edges: [EdgeId; 3],
    sides: [FaceId; 3],
    /// Its vertices: `at[i]` where `edges[i]` ends and `edges[i + 1]` starts.
    at: [VertexId; 3],
    /// The edges that run out of them.
    out: [EdgeId; 3],
    radius: f64,
}

impl Corner {
    /// The corner at `face`, off the topology and the asks alone.
    fn read(body: &Brep, asks: &[BlendAsk], face: FaceId) -> Option<Self> {
        let f = body.face(face)?;
        let mut loops = f.loops();
        let (l, None) = (loops.next()?, loops.next()) else {
            return None;
        };
        let uses: Vec<(EdgeId, VertexId)> = l
            .uses()
            .take(4)
            .map(|u| (u.edge().id(), u.start().id()))
            .collect();
        let &[(a, va), (b, vb), (c, vc)] = uses.as_slice() else {
            return None;
        };
        let (edges, at) = ([a, b, c], [vb, vc, va]);
        let across = |e: EdgeId| {
            let [x, y] = two_faces(body, e)?;
            if x == face {
                Some(y)
            } else {
                (y == face).then_some(x)
            }
        };
        let sides = [across(a)?, across(b)?, across(c)?];
        let radius = radius_of(asks, a)?;
        let out_of = |v: VertexId| {
            let three: BTreeSet<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
            let mut out = three.iter().copied().filter(|e| !edges.contains(e));
            let one = out.next()?;
            (three.len() == 3 && out.next().is_none()).then_some(one)
        };
        let out = [out_of(vb)?, out_of(vc)?, out_of(va)?];
        // three edges out of three vertices, each between its two sides
        for (i, &e) in out.iter().enumerate() {
            let [x, y] = two_faces(body, e)?;
            let (s, t) = (*sides.get(i)?, *sides.get((i + 1) % 3)?);
            if s == t || !((x, y) == (s, t) || (x, y) == (t, s)) {
                return None;
            }
        }
        #[allow(clippy::float_cmp)] // one radius asked, not two that are near
        let one = edges
            .iter()
            .chain(&out)
            .all(|&e| radius_of(asks, e) == Some(radius));
        (one && out[0] != out[1] && out[1] != out[2] && out[2] != out[0]).then_some(Self {
            face,
            edges,
            sides,
            at,
            out,
            radius,
        })
    }

    /// The face as used up, where it is (module docs).
    fn taken(
        &self,
        body: &Brep,
        flats: &mut Flats,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<CornerFace>, InsertError> {
        let res = cx.doc.resolution();
        let (tol, zone, reach) = (res.approx().mm(), res.zone().mm(), res.xsect().mm());
        let r = self.radius;
        let (mut n, mut o) = ([Vec3::ZERO; 3], [Point3::ORIGIN; 3]);
        for ((n, o), &side) in n.iter_mut().zip(&mut o).zip(&self.sides) {
            let Some(up) = flats.outward(body, side, budget, cx)? else {
                return Ok(None);
            };
            let Some(plane) = flats.plane(body, side, 0, budget, cx)? else {
                return Ok(None);
            };
            (*n, *o) = (up, plane.frame().origin());
        }
        let Some((surface, apart)) = self.surface(body, tol, budget, cx)? else {
            return Ok(None);
        };
        let Some(read) = self.sharp(body, (o, n), tol) else {
            return Ok(None);
        };
        let Some(at) = read.reached(&surface, apart, r) else {
            return Ok(None);
        };
        if !at.exact && at.apart > reach {
            return Ok(None);
        }
        for &e in self.edges.iter().chain(&self.out) {
            match crate::plan::convex(body, e, r, budget, cx.stop) {
                Ok(true) => {}
                Err(crate::PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(crate::PlanError::Stopped) => return Err(InsertError::Stopped),
                Ok(false) | Err(_) => return Ok(None),
            }
        }
        // the space between the face and `K` is clear of the rest of the body; one no larger
        // than the deletion's own tolerance holds nothing
        let k = read.k;
        if read.at.iter().any(|p| (*p - k).length() > reach) {
            let skip = [self.face, self.sides[0], self.sides[1], self.sides[2]];
            let clear = Sliver::of_corner(k, n, read.at, (zone, reach))
                .and_then(|s| s.met(&mut Lines::free(body, tol), &skip));
            if clear != Some(false) {
                return Ok(None);
            }
        }
        let removed = if at.exact {
            // the face bounds a convex body inside the space it cuts off, whose three
            // triangles on the sides are then the larger
            let [a, b, c] = read.at.map(|p| p - k);
            let area = (a.cross(b).length() + b.cross(c).length() + c.cross(a).length()) / 2.0;
            Removed {
                how: Removal::Rounded,
                area,
                bound: 0.0,
                owed: None,
            }
        } else {
            // the patch between the feet; the balls stand within `moved` of the one that takes
            // their place, whose face on the corner is less than half a sphere
            Removed {
                how: Removal::Collapsed,
                area: across(at.feet) * across(at.feet),
                bound: (Ivl::from(std::f64::consts::TAU)
                    * Ivl::from(r).square()
                    * Ivl::from(at.moved))
                .hi,
                owed: None,
            }
        };
        Ok(Some(CornerFace {
            face: self.face,
            edges: self.edges,
            sides: self.sides,
            removed,
        }))
    }

    /// The face's surface and how far the face may lie from it: a net proved within `tol` of one
    /// is read as that where the operation promotes nets.
    fn surface(
        &self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Surface, f64)>, InsertError> {
        let Some(f) = body.face(self.face) else {
            return Ok(None);
        };
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            return Ok(Some((f.surface().clone(), 0.0)));
        }
        let (true, Some(over), Some(acc)) = (
            cx.promotes(),
            crate::flat::patch(f),
            Accuracy::new(scx_num::units::Length::from_mm(tol)),
        ) else {
            return Ok(None);
        };
        match recognize(f.surface(), &over, acc, budget, cx.stop) {
            Ok(found) => Ok(found
                .filter(|r| r.owed.is_empty())
                .map(|r| (r.surface, r.deviation.mm()))),
            Err(SurfaceError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
            Err(SurfaceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// The sharp corner the sides, planes through `o` of outward normals `n`, close to; `None`
    /// where they do not, or where the face does not stand between it and the body.
    fn sharp(&self, body: &Brep, (o, n): ([Point3; 3], [Vec3; 3]), tol: f64) -> Option<Sharp> {
        let point = |v: VertexId| Some(body.vertex(v)?.point());
        let at = [point(self.at[0])?, point(self.at[1])?, point(self.at[2])?];
        let base = at[0];
        let sides = Three::of(o, n, base)?;
        // sides so near one line that the corner is not placed within the tolerance
        let tip = sides.under(0.0);
        let placed = |x: Ivl| x.is_finite() && x.hi - x.lo <= tol;
        (placed(tip.x) && placed(tip.y) && placed(tip.z)).then_some(())?;
        let k = base + mid(tip);
        let (mut along, mut middle) = ([lift(Vec3::ZERO); 3], [0.0; 3]);
        for (i, &e) in self.out.iter().enumerate() {
            line(body, e, tol)?;
            let edge = body.edge(e)?;
            let (p, q) = (edge.start(), edge.end());
            let v = *self.at.get(i)?;
            let far = if p.id() == v { q } else { p };
            if far.id() == v || self.at.contains(&far.id()) {
                return None;
            }
            let near = *at.get(i)?;
            let d = far.point() - near;
            let l = d.length();
            // (not a number is no length)
            (l > tol).then_some(())?;
            let d = d / l;
            let from = d.dot(near - k);
            if from < 0.0 {
                return None;
            }
            // the edge's own direction: the sides' `i` and `i + 1`, the way `d` points
            let way = sides.n.get(i)?.cross(*sides.n.get((i + 1) % 3)?).unit()?;
            let back = mid(way).dot(d) < 0.0;
            *along.get_mut(i)? = way * Ivl::from(if back { -1.0 } else { 1.0 });
            *middle.get_mut(i)? = from + l / 2.0;
        }
        Some(Sharp {
            k,
            base,
            sides,
            at,
            along,
            middle,
        })
    }
}

/// The radius `e` is asked at, a circular round of one radius.
fn radius_of(asks: &[BlendAsk], e: EdgeId) -> Option<f64> {
    let ask = asks.iter().find(|a| a.edges.contains(&e))?;
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
        _ => None,
    }
}

/// The sharp corner a face cuts off.
struct Sharp {
    /// Where it is, rounded.
    k: Point3,
    /// The point the enclosures are taken from: a vertex of the face.
    base: Point3,
    /// Its three sides.
    sides: Three,
    /// The face's vertices.
    at: [Point3; 3],
    /// The unit directions of its edges into the body.
    along: [Vec3<Ivl>; 3],
    /// Each edge's middle, as a distance from `k`: a place on the edge, not a figure of it.
    middle: [f64; 3],
}

/// The farthest two of three points stand apart.
fn across([a, b, c]: [Vec3; 3]) -> f64 {
    (b - a).length().max((c - b).length()).max((a - c).length())
}

/// How the balls at a face's vertices stand to the one on its sides.
#[derive(Debug)]
struct Reached {
    /// No two of their centres are farther apart.
    apart: f64,
    /// Their feet on the face, rounded.
    feet: [Vec3; 3],
    /// No centre is farther from the one ball's.
    moved: f64,
    /// Whether the one ball is shown to lie inside the face.
    exact: bool,
}

impl Sharp {
    /// The balls of radius `r` at the vertices of a face within `apart` of `surface`; `None`
    /// where the surface is not read, `k` is not shown to be on its far side, or the ball at an
    /// edge's middle is not shown to be inside.
    fn reached(&self, surface: &Surface, apart: f64, r: f64) -> Option<Reached> {
        let tip = self.sides.under(0.0);
        let under = Inside::of(surface, apart, self.base, tip)?;
        (under.depth(tip).hi <= 0.0).then_some(())?;
        let c = self.sides.under(r);
        let inside = |p: Vec3<Ivl>| under.depth(p).lo >= r;
        let exact = inside(c);
        let (mut gone, mut feet) = ([0.0f64; 3], [Vec3::ZERO; 3]);
        for (i, (&d, &middle)) in self.along.iter().zip(&self.middle).enumerate() {
            // an edge the one ball takes to its middle is the corners' to refuse
            // (`taken_whole::corners_take`)
            let most = (middle - mid(c - tip).dot(mid(d))).max(0.0);
            let on = |t: f64| c + d * Ivl::from(t);
            inside(on(most)).then_some(())?;
            // the depth is concave along the edge: from where `hi` stands to the middle the
            // centres are inside
            let (mut lo, mut hi) = (0.0, if exact { 0.0 } else { most });
            for _ in 0..HALVINGS {
                let mid = f64::midpoint(lo, hi);
                if inside(on(mid)) {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            *gone.get_mut(i)? = hi;
            let at = mid(on(hi));
            *feet.get_mut(i)? = at + under.out(at)? * r;
        }
        let [a, b, c] = self.along;
        let [a, b, c] = [(a, gone[0]), (b, gone[1]), (c, gone[2])].map(|(d, t)| d * Ivl::from(t));
        let between = |a: Vec3<Ivl>, b: Vec3<Ivl>| (a - b).norm().hi;
        let moved = gone[0].max(gone[1]).max(gone[2]);
        // each centre stands somewhere from 0 to its `gone`, and on edges at an acute angle one
        // short of it can be the farther from the other: the distance is convex in the two
        // shifts, so it is greatest where each is 0 or its `gone`
        Some(Reached {
            apart: moved
                .max(between(a, b))
                .max(between(b, c))
                .max(between(c, a)),
            feet,
            moved,
            exact,
        })
    }
}

/// `asks` without the picks of `found`'s edges, and each ask's place among them: one left with no
/// edge goes.
pub(crate) fn asks_on(asks: &[BlendAsk], found: &[CornerFace]) -> (Vec<BlendAsk>, Vec<usize>) {
    let gone: BTreeSet<EdgeId> = found.iter().flat_map(|c| c.edges).collect();
    asks.iter()
        .enumerate()
        .filter_map(|(place, a)| {
            let edges: Vec<EdgeId> = a
                .edges
                .iter()
                .copied()
                .filter(|e| !gone.contains(e))
                .collect();
            (!edges.is_empty()).then(|| {
                (
                    BlendAsk {
                        edges,
                        size: a.size.clone(),
                        section: a.section,
                    },
                    place,
                )
            })
        })
        .unzip()
}

/// The warnings of `found`: each face gone, taken by the rounds or below the resolution.
pub(crate) fn warnings(found: &[CornerFace]) -> impl Iterator<Item = Warning> + '_ {
    found.iter().map(|c| Warning {
        entity: Entity::Face(c.face),
        kind: WarningKind::FeatureRemoved { how: c.removed.how },
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::*;

    /// A ball's patches on a cube's corners are used up while the centres of the balls at their
    /// vertices, `sqrt(6) d` apart at `d` short of the size where they are one, are no farther
    /// apart than twice the resolution.
    #[test]
    fn a_patch_is_kept_from_where_its_balls_stand_two_vertices_apart() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at = |x: f64| Frame::new(Point3::new(x, x, x), Vec3::Z, Vec3::X).unwrap();
        let one = 2.0 * doc.resolution().zone().mm() / 6f64.sqrt();
        for (d, used_up) in [(-0.1, 8), (0.0, 8), (one * 0.999, 8), (one * 1.001, 0)] {
            let r = 1.0 + 9.0 * 3f64.sqrt() - d;
            let cube = scx_make::block(&at(-10.0), [mm(20.0); 3], cx).unwrap().body;
            let ball = scx_make::sphere(&at(0.0), mm(r), cx).unwrap().body;
            let b = boolean(&cube, &ball, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            let ask = BlendAsk {
                edges: b.edges().map(scx_brep::Edge::id).collect(),
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            };
            let (found, nets) = find(&b, &[ask], cx).unwrap();
            assert_eq!((found.len(), nets.len()), (used_up, 0), "{d}");
            for c in &found {
                // a centre moves `sqrt(3) d` along its edge
                let (bound, moved) = (c.removed.bound, std::f64::consts::TAU * 3f64.sqrt() * d);
                if d < 0.0 {
                    assert_eq!((c.removed.how, bound), (Removal::Rounded, 0.0));
                } else {
                    assert_eq!(c.removed.how, Removal::Collapsed);
                    assert!((bound - moved).abs() < 1e-10 && bound > 0.0, "{d}: {bound}");
                }
            }
        }
    }

    /// The corner at (10, 10, 10) of the cube of 20 about (`x`, 0, 0), its edges' middles
    /// `middle` from it, under the ball of radius `ball` about the cube's middle, its rounds 1.
    fn corner_at(x: f64, ball: f64, middle: f64, apart: f64) -> Option<Reached> {
        let k = Point3::new(x + 10.0, 10.0, 10.0);
        // where the ball meets the edges
        let a = (ball * ball - 200.0).sqrt();
        let at = [
            Point3::new(x + 10.0, 10.0, a),
            Point3::new(x + a, 10.0, 10.0),
            Point3::new(x + 10.0, a, 10.0),
        ];
        let sharp = Sharp {
            k,
            base: at[0],
            sides: Three::of([k; 3], [Vec3::X, Vec3::Y, Vec3::Z], at[0])?,
            at,
            along: [-Vec3::Z, -Vec3::X, -Vec3::Y].map(lift),
            middle: [middle; 3],
        };
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X)?;
        let s = scx_surface::Sphere::new(f, Length::from_mm(ball), Sense::Forward).ok()?;
        sharp.reached(&Surface::Sphere(s), apart, 1.0)
    }

    /// A ball that falls short by less than a far origin's rounding is not inside (t2 1275V): it
    /// is short by as much there as at the origin, at the tip and at a middle, and by a net's
    /// deviation.
    #[test]
    fn a_short_ball_far_from_the_origin_is_not_inside() {
        let one = 1.0 + 9.0 * 3f64.sqrt();
        for x in [0.0, 1_073_741_824.0] {
            let short = corner_at(x, one - 3e-6, 10.0, 0.0).unwrap();
            let moved = 3e-6 * 3f64.sqrt();
            assert!(!short.exact, "{x}");
            assert!(
                (moved..moved + 1e-9).contains(&short.moved),
                "{x}: {short:?}"
            );
            let past = corner_at(x, one + 3e-6, 10.0, 0.0).unwrap();
            assert!(past.exact && past.moved == 0.0, "{x}: {past:?}");
            // the face may lie 4e-6 within the surface read
            let net = corner_at(x, one + 3e-6, 10.0, 4e-6).unwrap();
            assert!(!net.exact && net.moved > 1e-6 * 3f64.sqrt(), "{x}: {net:?}");
            // the tip inside and the middle outside, past the ball's far side by less than 3e-6
            assert!(corner_at(x, one + 3e-6, 19.0, 0.0).unwrap().exact, "{x}");
            assert!(corner_at(x, one + 3e-6, 19.00001, 0.0).is_none(), "{x}");
        }
    }

    /// On edges at acute angles the upper bounds of the balls' shifts stand nearer each other
    /// than the balls do (t2 1277W): edges so long that the search ends at 2.5e-5 on each, the
    /// true shifts 2.4e-5 and twice 1.64e-6. The balls are 2.278e-5 apart, the bounds 1.732e-5.
    #[test]
    fn balls_on_acute_edges_are_no_nearer_than_they_stand() {
        let (up, side) = (0.84f64.sqrt(), 0.12f64.sqrt());
        let rays = [
            Vec3::new(0.4, 0.0, up),
            Vec3::new(-0.2, side, up),
            Vec3::new(-0.2, -side, up),
        ];
        let o = Point3::ORIGIN;
        // side `i` holds rays `i - 1` and `i`, its normal away from the other
        let out = [
            rays[0].cross(rays[2]),
            rays[1].cross(rays[0]),
            rays[2].cross(rays[1]),
        ];
        let sides = Three::of([o; 3], out, o).unwrap();
        let c = mid(sides.under(1.0));
        let n = Vec3::new(-0.9, 0.0, 0.19f64.sqrt());
        let short = 2.4e-5 * n.dot(rays[0]);
        let cut = Frame::new(o + n * (n.dot(c) - 1.0 + short), n, Vec3::Y).unwrap();
        let far = 2.5e-5 * (1u64 << 60) as f64;
        let sharp = Sharp {
            k: o,
            base: o,
            sides,
            at: [o; 3],
            along: rays.map(lift),
            middle: rays.map(|d| far + c.dot(d)),
        };
        let plane = Surface::Plane(scx_surface::Plane::new(cut));
        let got = sharp.reached(&plane, 0.0, 1.0).unwrap();
        let at = rays.map(|d| d * (short / n.dot(d)));
        let stand = across(at);
        assert!((stand - 2.278e-5).abs() < 1e-8, "{stand}");
        assert!(across(rays.map(|d| d * 2.5e-5)) < 1.7321e-5);
        assert!((got.moved - 2.5e-5).abs() < 1e-12, "{got:?}");
        assert!(!got.exact && got.apart >= stand, "{got:?}");
        assert!(got.apart > Document::default().resolution().xsect().mm());
    }
}
