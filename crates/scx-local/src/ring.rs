// Written for solidcorex. Apache-2.0.
//! A whole cylinder wall between two planes square to its axis, moved along its outward
//! normal by one Boolean with the ring between its old and new radii (the pin's
//! `local_operation::offset_complete_cylinder` with `wall_heights`, #27064).
//!
//! Moving such a wall changes no connection of the body in itself: its two rims stay circles
//! on the same planes, and its loop is its two rims and its seam. So the result is the body
//! with the ring added (the move adds material) or taken away (it removes material), which the
//! Boolean builds exactly, imprinting the ring on any face it meets, without the general
//! move's intersections over the whole body. Where the ring reaches another feature (a second
//! pin the grown one now overlaps, #25285), the Boolean joins them as the move asks.
//!
//! The route is chosen by geometry before anything is built ([`choose`]): `None` sends the
//! face to the general move. It is taken where
//!
//! 1. the face is a cylinder, its one loop made of seam uses and one whole-turn circle at each
//!    of two heights on its axis (centre on the axis, square to it, of the wall's radius,
//!    within the tolerance), and every face across a rim is a plane;
//! 2. the face has solid on one side, which says whether it bounds a boss (outward normal
//!    away from the axis) or a hole;
//! 3. the new radius is past the tolerance, and differs from the old by more than it (a move
//!    within the tolerance leaves no ring to build).
//!
//! The pin proves each rim's plane square to the axis bit for bit on its stored numbers
//! (`fixed_rim_plane`), because its tool's caps are built from those numbers; scx's Boolean
//! meets coplanar faces within the resolution, so the rims are read within the tolerance, as
//! the draft's contraction reads them ([`crate::draft`]).
//!
//! **A wall that holes cut into arcs** ([`choose_cut`], the pin's `cut_cylinder_wall`, #38370:
//! screw holes on a bore's rim). While the moved wall still crosses the holes, the general move
//! trims each arc to them. Past a hole it meets that hole nowhere, and the edges between them
//! vanish. The result is still the ring's: taken away, or added less the holes, which go on
//! through what is added. The pin asks this only after its general move refused; here it is
//! chosen by where the holes stand. Every arc of the wall must move: at each end the arcs asked and
//! the holes' own spans, each where it lies, have to cover the whole turn ([`Span::cover`]; holes may
//! overlap, so their lengths say nothing). Material added is less every hole that goes on through
//! it, so where holes overlap their own walls must meet nothing but each other, the arcs and the two end planes.

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin};
use scx_curve::Curve;
use scx_make::Turn;
use scx_num::fmath::{acos, atan2};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

use crate::NoItems;
use crate::draft::contract::{Round, outward};
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::wedge::operand_as;

/// The ring route for one wall, chosen ([`choose`]).
#[derive(Debug, Clone)]
pub struct Ring {
    /// The wall's faces: one, or the arcs holes cut it into.
    faces: Vec<FaceId>,
    axis: Round,
    /// The wall's end heights on its axis, low first.
    heights: [f64; 2],
    /// The wall's rims at each end height.
    rims: [Vec<EdgeId>; 2],
    /// The holes along the wall that the ring is cut by where it is added.
    holes: Vec<Cylinder>,
    /// The old and the new radius.
    radii: [f64; 2],
    /// The wall's surface at the new radius: the old cylinder's offset.
    surface: Surface,
    /// The ring's meridian, (radius, height) between the two radii, and the frame it turns in.
    meridian: Region,
    frame: Frame,
    /// Whether the move adds material (the ring is united with the body) rather than taking
    /// it away: the distance's sign.
    adds: bool,
}

/// The ring route for moving `face` of `body` by `distance` along its outward normal
/// (negative: into the material), or `None` where it is not taken (module docs).
///
/// # Errors
///
/// [`LocalRefusal::NoFace`] for a face the body does not have.
pub fn choose(body: &Brep, face: FaceId, distance: Length) -> Result<Option<Ring>, LocalError> {
    let d = distance.mm();
    if !d.is_finite() || d == 0.0 {
        return Ok(None);
    }
    let tol = body.resolution().xsect().mm();
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    let Surface::Cylinder(cyl) = f.surface() else {
        return Ok(None);
    };
    let Some(axis) = Round::of(f.surface()) else {
        return Ok(None);
    };
    if f.loops().len() != 1 {
        return Ok(None);
    }
    // 1. Seams and one whole rim at each of two heights (the pin's `wall_heights`).
    let r_old = cyl.radius().mm();
    let mut rims: Vec<(f64, EdgeId)> = Vec::new();
    let mut seam = false;
    for u in f.uses() {
        let e = u.edge();
        if e.fins().all(|fin| fin.face == face) {
            seam = true;
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        else {
            return Ok(None);
        };
        let centre = c.frame().origin();
        let h = (centre - axis.o).dot(axis.z);
        let off = ((centre - axis.o) - axis.z * h).length();
        let tilt = c.frame().z().as_vec().cross(axis.z).length();
        let r = c.radius().mm();
        let Some(period) = c.domain().period() else {
            return Ok(None);
        };
        let whole = ((interval.max() - interval.min()) / period - 1.0).abs() * TAU * r <= tol;
        let planes = e.fins().all(|fin| {
            fin.face == face
                || body
                    .face(fin.face)
                    .is_some_and(|g| matches!(g.surface(), Surface::Plane(_)))
        });
        if !(off <= tol && tilt * r <= tol && (r - r_old).abs() <= tol && whole && planes) {
            return Ok(None);
        }
        rims.push((h, e.id()));
    }
    rims.sort_by(|a, b| a.0.total_cmp(&b.0));
    // One rim edge at each end, so each old rim's lineage goes to the one new rim that
    // replaces it; a rim split into arcs moves the general way (the pin's `old_rims` check).
    let [(lo, low_rim), (hi, high_rim)] = rims.as_slice() else {
        return Ok(None);
    };
    if !(seam && hi - lo > tol) {
        return Ok(None);
    }
    // 2. The side the material is on: a boss's outward normal points away from the axis.
    let Some(out) = out_side(body, face)? else {
        return Ok(None);
    };
    let boss = out * outward(f.surface(), axis) > 0.0;
    // 3. The new radius.
    let r_new = if boss { r_old + d } else { r_old - d };
    if !(r_new > tol && (r_new - r_old).abs() > tol) {
        return Ok(None);
    }
    Ok(ring(
        body,
        (*cyl, axis),
        vec![face],
        [(*lo, vec![*low_rim]), (*hi, vec![*high_rim])],
        [r_old, r_new],
        d > 0.0,
    ))
}

/// The ring between `radii` (the old and the new) of the wall `wall`, or `None` where its
/// meridian is no region.
fn ring(
    body: &Brep,
    (cyl, axis): (Cylinder, Round),
    faces: Vec<FaceId>,
    [(lo, low), (hi, high)]: [(f64, Vec<EdgeId>); 2],
    radii: [f64; 2],
    adds: bool,
) -> Option<Ring> {
    let [r_old, r_new] = radii;
    let new = Cylinder::new(*cyl.frame(), Length::from_mm(r_new), cyl.sense()).ok()?;
    // The ring's meridian, in the plane of the axis and the wall's frame x: (radius, height).
    // The revolve turns it about its frame's y axis: y along the wall's axis.
    let (inner, outer) = (r_old.min(r_new), r_old.max(r_new));
    let corners = [
        Point2::new(inner, lo),
        Point2::new(outer, lo),
        Point2::new(outer, hi),
        Point2::new(inner, hi),
    ];
    let segments: Vec<Segment> = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&p, &q)| Segment::line(p, q))
        .collect();
    let meridian = Region::new(segments, Vec::new(), body.resolution()).ok()?;
    let x = cyl.frame().x().as_vec();
    let frame = Frame::new(axis.o, x.cross(axis.z), x)?;
    Some(Ring {
        faces,
        axis,
        heights: [lo, hi],
        rims: [low, high],
        holes: Vec::new(),
        radii,
        surface: Surface::Cylinder(new),
        meridian,
        frame,
        adds,
    })
}

/// The ring route for moving `faces`, all the arcs that holes along a cylinder wall cut it into,
/// by `distance` along their outward normal, where the moved wall is past one of the holes
/// (module docs); `None` where it is not taken: a face that is no such arc, an arc of the wall
/// not among `faces`, a moved wall that crosses every hole, which the general move trims, or one
/// that only touches a hole, which would leave a hair between them.
///
/// # Errors
///
/// [`LocalRefusal::NoFace`] for a face the body does not have.
pub fn choose_cut(
    body: &Brep,
    faces: &[FaceId],
    distance: Length,
) -> Result<Option<Ring>, LocalError> {
    let d = distance.mm();
    let tol = body.resolution().xsect().mm();
    let Some(&first) = faces.first() else {
        return Ok(None);
    };
    let Surface::Cylinder(cyl) = body
        .face(first)
        .ok_or(LocalRefusal::NoFace(first))?
        .surface()
    else {
        return Ok(None);
    };
    let Some(axis) = Round::of(&Surface::Cylinder(*cyl)) else {
        return Ok(None);
    };
    let r_old = cyl.radius().mm();
    let mut boss = None;
    let (x, y) = (cyl.frame().x().as_vec(), cyl.frame().y().as_vec());
    let turn = |v: Vec3| atan2(v.dot(y), v.dot(x));
    let mut rims: Vec<(f64, EdgeId, Span)> = Vec::new();
    let mut sides: Vec<[f64; 2]> = Vec::new();
    let mut arc_walls: Vec<Cylinder> = Vec::new();
    let mut hole_walls: Vec<(FaceId, Cylinder)> = Vec::new();
    for &f in faces {
        let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        let Surface::Cylinder(c) = face.surface() else {
            return Ok(None);
        };
        if face.loops().len() != 1 {
            return Ok(None);
        }
        arc_walls.push(*c);
        let Some(out) = out_side(body, f)? else {
            return Ok(None);
        };
        let away = out * outward(face.surface(), axis) > 0.0;
        if *boss.get_or_insert(away) != away {
            return Ok(None);
        }
        for u in face.uses() {
            let e = u.edge();
            let mut others = e.fins().map(|fin| fin.face).filter(|&g| g != f);
            let (Some(g), None) = (others.next(), others.next()) else {
                return Ok(None);
            };
            let Some(g) = body.face(g) else {
                return Ok(None);
            };
            let height = |p: Point3| (p - axis.o).dot(axis.z);
            let ends = [height(e.start().point()), height(e.end().point())];
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(None);
            };
            match (curve, g.surface()) {
                (Curve::Circle(c), Surface::Plane(_)) => {
                    let tilt = c.frame().z().as_vec().cross(axis.z).length();
                    let Some(period) = c.domain().period() else {
                        return Ok(None);
                    };
                    if tilt * r_old > tol {
                        return Ok(None);
                    }
                    let middle = c.point(0.5 * (interval.min() + interval.max()));
                    let span = Span {
                        middle: turn(middle - axis.o),
                        half: (interval.max() - interval.min()) / period * PI,
                    };
                    rims.push((0.5 * (ends[0] + ends[1]), e.id(), span));
                }
                (Curve::Line(_), Surface::Cylinder(hole)) => {
                    sides.push([ends[0].min(ends[1]), ends[0].max(ends[1])]);
                    if faces.contains(&g.id()) {
                        continue;
                    }
                    // The hole's own wall: parallel, its material outside it. The bore's own wall
                    // going on in a face not asked leaves the turn uncovered below.
                    let (Some(there), Some(round)) =
                        (out_side(body, g.id())?, Round::of(g.surface()))
                    else {
                        return Ok(None);
                    };
                    if there * outward(g.surface(), round) > 0.0 {
                        return Ok(None);
                    }
                    if hole_walls.iter().all(|h| h.0 != g.id()) {
                        hole_walls.push((g.id(), *hole));
                    }
                }
                _ => return Ok(None),
            }
        }
    }
    // Every rim at one of two heights, every side from one to the other.
    let lo = rims.iter().fold(f64::INFINITY, |a, r| a.min(r.0));
    let hi = rims.iter().fold(f64::NEG_INFINITY, |a, r| a.max(r.0));
    let whole = |[a, b]: &[f64; 2]| (a - lo).abs() <= tol && (b - hi).abs() <= tol;
    if hole_walls.is_empty() || hi - lo <= tol || !sides.iter().all(whole) {
        return Ok(None);
    }
    // The arcs are one wall and each hole runs along it, read where the wall is; the holes' walls
    // that are pieces of one hole count once.
    let slab = Slab {
        axis,
        ends: [lo, hi],
    };
    if !arc_walls
        .iter()
        .all(|c| slab.same(c, cyl, tol) == Some(true))
    {
        return Ok(None);
    }
    let mut holes: Vec<Cylinder> = Vec::new();
    for (_, wall) in &hole_walls {
        if !slab.upright(wall, tol) {
            return Ok(None);
        }
        let mut known = false;
        for hole in &holes {
            match slab.same(hole, wall, tol) {
                Some(same) => known |= same,
                None => return Ok(None),
            }
        }
        if !known {
            holes.push(*wall);
        }
    }
    let (mut low, mut high) = (Vec::new(), Vec::new());
    let mut arcs = [Vec::new(), Vec::new()];
    for (h, e, span) in rims {
        let [at_low, at_high] = &mut arcs;
        if (h - lo).abs() <= tol {
            low.push(e);
            at_low.push(span);
        } else if (h - hi).abs() <= tol {
            high.push(e);
            at_high.push(span);
        } else {
            return Ok(None);
        }
    }
    let r_new = if boss == Some(true) {
        r_old + d
    } else {
        r_old - d
    };
    if !(r_new > tol && (r_new - r_old).abs() > tol) {
        return Ok(None);
    }
    let mut passed = false;
    let mut cuts = Vec::new();
    for hole in &holes {
        let away = slab.middle(hole);
        let c = (away - axis.z * away.dot(axis.z)).length();
        let r = hole.radius().mm();
        // The part of the wall's turn in this hole, at either end.
        let cosine = (r_old * r_old + c * c - r * r) / (2.0 * r_old * c);
        if cosine.is_nan() || cosine.abs() >= 1.0 {
            return Ok(None);
        }
        cuts.push(Span {
            middle: turn(away),
            half: acos(cosine),
        });
        let (near, far) = ((c - r).abs(), c + r);
        if (near - r_new).abs() <= tol || (far - r_new).abs() <= tol {
            return Ok(None);
        }
        passed |= r_new < near || r_new > far;
    }
    let covered = arcs.iter().all(|a| Span::cover(a, &cuts, tol / r_old));
    // Of a hole or slot that opens into one hole alone, no part lies in the wall's old round and out
    // of that hole; where two holes overlap, a third can show past them and reach in between them.
    let hidden = d > 0.0
        && Span::any_overlap(&cuts, tol / r_old)
        && !only_these(body, &hole_walls, faces, &holes, &slab, tol);
    if !passed || !covered || hidden {
        return Ok(None);
    }
    let mut made = ring(
        body,
        (*cyl, axis),
        faces.to_vec(),
        [(lo, low), (hi, high)],
        [r_old, r_new],
        d > 0.0,
    );
    if let Some(ring) = &mut made
        && ring.adds
    {
        ring.holes = holes;
    }
    Ok(made)
}

/// A stretch of a wall's turn: the angle of its middle and half its length, rad.
#[derive(Debug, Clone, Copy)]
struct Span {
    middle: f64,
    half: f64,
}

impl Span {
    /// How far apart the middles of the two are round the turn, less half their lengths: below
    /// zero where they overlap.
    fn gap(&self, o: &Self) -> f64 {
        let apart = (self.middle - o.middle).rem_euclid(TAU);
        apart.min(TAU - apart) - self.half - o.half
    }

    /// Whether two of `spans` overlap by more than `slack`.
    fn any_overlap(spans: &[Self], slack: f64) -> bool {
        let mut rest = spans;
        while let [a, others @ ..] = rest {
            if others.iter().any(|b| a.gap(b) < -slack) {
                return true;
            }
            rest = others;
        }
        false
    }

    /// Whether `arcs` and `cuts` cover the whole turn, no gap wider than `slack`, with no arc in a
    /// cut by more than it.
    fn cover(arcs: &[Self], cuts: &[Self], slack: f64) -> bool {
        if !arcs.iter().all(|a| cuts.iter().all(|c| a.gap(c) >= -slack)) {
            return false;
        }
        let mut runs: Vec<_> = arcs
            .iter()
            .chain(cuts)
            .map(|s| ((s.middle - s.half).rem_euclid(TAU), 2.0 * s.half))
            .collect();
        runs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let Some(&(from, _)) = runs.first() else {
            return false;
        };
        let mut reach = from;
        for (start, long) in runs {
            if start > reach + slack {
                return false;
            }
            reach = reach.max(start + long);
        }
        reach >= from + TAU - slack
    }
}

/// Whether nothing opens into the holes `holes`, whose walls beside the arcs `arcs` are `walls`.
/// Every edge of those walls, whatever its curve, is told by the face across it: a plane square to
/// the axis at one of the wall's `ends`, an arc, or a wall of one of the holes, whose own edges are
/// then asked too. Any other face, or an edge without exactly two uses, may be an opening.
fn only_these(
    body: &Brep,
    walls: &[(FaceId, Cylinder)],
    arcs: &[FaceId],
    holes: &[Cylinder],
    slab: &Slab,
    tol: f64,
) -> bool {
    let (axis, ends) = (slab.axis, slab.ends);
    let of_a_hole = |c: &Cylinder| holes.iter().any(|h| slab.same(h, c, tol) == Some(true));
    let mut walls: Vec<FaceId> = walls.iter().map(|w| w.0).collect();
    let mut next = 0;
    while let Some(&w) = walls.get(next) {
        next += 1;
        let Some(wall) = body.face(w) else {
            return false;
        };
        for u in wall.uses() {
            let e = u.edge();
            let fins: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
            let across = match fins[..] {
                [a, b] if a == w => b,
                [a, b] if b == w => a,
                _ => return false,
            };
            if walls.contains(&across) || arcs.contains(&across) {
                continue;
            }
            match body.face(across).map(scx_brep::Face::surface) {
                Some(Surface::Plane(p)) => {
                    let tilt = p.frame().z().as_vec().cross(axis.z).length();
                    let at = |q: Point3| {
                        let h = (q - axis.o).dot(axis.z);
                        ends.iter().position(|end| (h - end).abs() <= tol)
                    };
                    let [a, b] = [at(e.start().point()), at(e.end().point())];
                    let reach = holes.iter().fold(0.0_f64, |m, h| m.max(h.radius().mm()));
                    if !(tilt * 2.0 * reach <= tol && a.is_some() && a == b) {
                        return false;
                    }
                }
                Some(Surface::Cylinder(c)) if of_a_hole(c) => walls.push(across),
                _ => return false,
            }
        }
    }
    true
}

/// The part of space between two heights over a wall's axis, square to it. Cylinders are compared in
/// it alone: an origin may lie far off along its axis, where another cylinder's axis can cross it and
/// still run a radius away where the wall is (review 1296Z).
#[derive(Debug, Clone, Copy)]
struct Slab {
    axis: Round,
    ends: [f64; 2],
}

impl Slab {
    /// Where the axis of `c` meets the two end planes, from the wall's axis origin, enclosed.
    fn meets(&self, c: &Cylinder) -> [[Ivl; 3]; 2] {
        let of = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
        let dot = |a: [Ivl; 3], b: [Ivl; 3]| {
            let [x, y, z] = pairs(a, b, |p, q| p * q);
            x + y + z
        };
        let (z, d) = (of(self.axis.z), of(c.frame().z().as_vec()));
        let (o, a) = (c.frame().origin(), self.axis.o);
        let from = pairs([o.x, o.y, o.z], [a.x, a.y, a.z], |p, q| {
            Ivl::from(p) - Ivl::from(q)
        });
        self.ends.map(|h| {
            let along = (Ivl::from(h) - dot(from, z)) / dot(d, z);
            pairs(from, d, |p, q| p + q * along)
        })
    }

    /// The middle of what the slab holds of the axis of `c`, from the wall's axis origin.
    fn middle(&self, c: &Cylinder) -> Vec3 {
        let [a, b] = self.meets(c).map(|p| p.map(Ivl::mid));
        let [x, y, z] = pairs(a, b, |p, q| 0.5 * (p + q));
        Vec3::new(x, y, z)
    }

    /// How far the axis of `c` moves sideways from one end to the other.
    fn lean(&self, c: &Cylinder) -> Ivl {
        let [a, b] = self.meets(c);
        let [p, q] = [a, b].map(|p| self.flat(p));
        length(pairs(p, q, |p, q| p - q))
    }

    /// `v` less what of it runs along the wall's axis.
    fn flat(&self, v: [Ivl; 3]) -> [Ivl; 3] {
        let z = [self.axis.z.x, self.axis.z.y, self.axis.z.z].map(Ivl::from);
        let [x, y, w] = pairs(v, z, |p, q| p * q);
        let up = x + y + w;
        pairs(v, z, |p, q| p - q * up)
    }

    /// The slope of the axis of `c` against the wall's: sideways per height.
    fn slope(&self, c: &Cylinder) -> Ivl {
        let [lo, hi] = self.ends.map(Ivl::from);
        self.lean(c) / (hi - lo)
    }

    /// At most how much longer than round a section of `c` square to the wall's axis is:
    /// `r (1 / cos - 1)`, no more than `r tan^2 / 2`.
    fn longer(&self, c: &Cylinder) -> Ivl {
        Ivl::from(0.5) * Ivl::from(c.radius().mm()) * self.slope(c).square()
    }

    /// Whether `c` runs along the wall's axis: over the slab its lean and what its section is
    /// longer than round are together surely within `tol`, so one circle stands for it there.
    fn upright(&self, c: &Cylinder, tol: f64) -> bool {
        (self.lean(c) + self.longer(c)).hi <= tol
    }

    /// The stretch of the axis of `c`, from its origin, square to which every point of `c` in the
    /// slab lies: a point of its section at a height is at most `r / cos` from the axis there, so
    /// at most `r tan` along it.
    fn stretch(&self, c: &Cylinder) -> [f64; 2] {
        let f = c.frame();
        let (z, from) = (f.z().as_vec(), self.axis.o - f.origin());
        let [a, b] = self.meets(c).map(|p| {
            let [x, y, w] = p.map(Ivl::mid);
            (Vec3::new(x, y, w) + from).dot(z)
        });
        let past = (Ivl::from(c.radius().mm()) * self.slope(c)).hi;
        [a.min(b) - past, a.max(b) + past]
    }

    /// Whether `a` and `b` are one cylinder within `tol` over the slab: the difference of their radii,
    /// the distance of their axes (straight, so most at an end) and what a leaning section is longer
    /// than round, together. `Some(false)` where the radii or the axes alone are surely further apart,
    /// `None` between.
    fn same(&self, a: &Cylinder, b: &Cylinder, tol: f64) -> Option<bool> {
        let [r, q] = [a, b].map(|c| Ivl::from(c.radius().mm()));
        let radii = (r - q).square().sqrt();
        let ([a0, a1], [b0, b1]) = (self.meets(a), self.meets(b));
        let [low, high] =
            [(a0, b0), (a1, b1)].map(|(p, q)| length(self.flat(pairs(p, q, |p, q| p - q))));
        let axes = Ivl::new(low.lo.max(high.lo), low.hi.max(high.hi));
        let most = radii + axes + self.longer(a) + self.longer(b);
        if most.hi <= tol {
            Some(true)
        } else if radii.lo > tol || axes.lo > tol {
            Some(false)
        } else {
            None
        }
    }
}

/// `f` of each coordinate of `a` and `b`.
fn pairs<T: Copy, U>([a, b, c]: [T; 3], [x, y, z]: [T; 3], f: impl Fn(T, T) -> U) -> [U; 3] {
    [f(a, x), f(b, y), f(c, z)]
}

fn length([x, y, z]: [Ivl; 3]) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

/// The body with `ring`'s ring added or taken away (module docs). The ring's wall at the new
/// radius is the moved face in the result's lineage, and its rims the old rims, as the pin
/// copies the wall's and the rims' marks onto the ring (`copy_local_sweep_attributes`).
///
/// # Errors
///
/// The Boolean's own error ([`LocalError::Boolean`], a cancelled one
/// [`LocalError::Stopped`]); [`LocalDefect::Make`] where the ring, whose meridian the choice
/// made, cannot be revolved, or a hole's cylinder made.
pub fn build(body: &Brep, ring: &Ring, cx: &mut Cx<'_>) -> Result<Done<NoItems>, LocalError> {
    let tol = body.resolution().xsect().mm();
    let first = *ring.faces.first().ok_or(LocalRefusal::NoFaces)?;
    let made = scx_make::revolve(&ring.meridian, &ring.frame, Turn::Full, cx)
        .map_err(LocalDefect::Make)?;
    let [r_old, r_new] = ring.radii;
    let at_radius = |want: f64| {
        made.body
            .faces()
            .find(|g| matches!(g.surface(), Surface::Cylinder(c) if (c.radius().mm() - want).abs() <= tol))
            .map(scx_brep::Face::id)
    };
    let (wall, other) = (at_radius(r_new), at_radius(r_old));
    // Each wall of the ring takes its surface exactly, run the other way in `u` where its
    // normal faces against the revolve's: the new wall the old cylinder's offset (so the
    // result's wall is the move's surface to the bit), the other the old wall's own (so the
    // Boolean meets the body's wall on one surface).
    let doc = cx.doc;
    let old = body
        .face(first)
        .ok_or(LocalRefusal::NoFace(first))?
        .surface()
        .clone();
    let mut tool = made.body.edit();
    for (g, s) in [(wall, &ring.surface), (other, &old)] {
        let Some(g) = g else {
            continue;
        };
        let built = made.body.face(g).ok_or(LocalRefusal::NoFace(g))?.surface();
        let turned = outward(built, ring.axis) * outward(s, ring.axis) < 0.0;
        let rec = tool.face_mut(g).ok_or(LocalRefusal::NoFace(g))?;
        rec.surface = if turned {
            s.reversed(ParamAxis::U).0
        } else {
            s.clone()
        };
        tool.write_pcurves(g, doc).map_err(LocalDefect::Pcurves)?;
    }
    let (mut tool, _) = tool.finish(doc).map_err(|u| LocalDefect::Finish(u.cause))?;
    let joined = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| match scx_boolean::boolean(a, b, op, cx)
    {
        Err(BooleanError::Cancelled) => Err(LocalError::Stopped),
        done => done.map_err(LocalError::Boolean),
    };
    // The holes go on through what is added: each on the hole's own axis and past both ends of all
    // it takes of the ring. The ring's height more at each end is a margin for the construction, so
    // that no end of a drill lies in a plane of the ring; nothing is bounded by it.
    let mut walls: Vec<FaceId> = wall.into_iter().collect();
    let mut work = 0;
    let [lo, hi] = ring.heights;
    let slab = Slab {
        axis: ring.axis,
        ends: ring.heights,
    };
    for hole in &ring.holes {
        let f = hole.frame();
        let z = f.z().as_vec();
        let [low, high] = slab.stretch(hole);
        let low = low - (hi - lo);
        let on = Frame::new(f.origin() + z * low, z, f.x().as_vec())
            .ok_or(LocalRefusal::NoFace(first))?;
        let long = Length::from_mm(high + (hi - lo) - low);
        let drill = scx_make::cylinder(&on, hole.radius(), long, cx).map_err(LocalDefect::Make)?;
        let less = joined(&tool, &drill.body, BooleanOp::Subtract, cx)?;
        walls = walls
            .iter()
            .flat_map(|&g| less.changes.faces.kept(g))
            .collect();
        work += less.report.work;
        tool = less.body;
    }
    let op = if ring.adds {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let done = joined(body, &tool, op, cx)?;
    // The lineage: the ring's wall at the new radius is the moved face, and its rim at each
    // end the old rim there.
    let rim_of = |t: EdgeId| -> Vec<Origin> {
        let Some(e) = tool.edge(t) else {
            return Vec::new();
        };
        let on_wall = |fin: scx_brep::Fin| walls.contains(&fin.face);
        if !e.fins().any(on_wall) || e.fins().all(on_wall) {
            return Vec::new();
        }
        // on that end's plane: where a hole still cuts the wall, its side runs from end to end
        let at = |p: Point3, h: f64| ((p - ring.axis.o).dot(ring.axis.z) - h).abs() <= tol;
        let rims = ring.heights.iter().zip(&ring.rims);
        rims.filter(|&(&h, _)| at(e.start().point(), h) && at(e.end().point(), h))
            .flat_map(|(_, r)| r.iter().map(|&r| Origin::Edge(r)))
            .collect()
    };
    let mut changes = done.changes;
    let operand = Operand::from_raw(1);
    operand_as(&mut changes, |op, x| match x {
        _ if op != operand => Vec::new(),
        Entity::Face(g) if walls.contains(&g) => {
            ring.faces.iter().map(|&f| Origin::Face(f)).collect()
        }
        Entity::Edge(t) => rim_of(t),
        _ => Vec::new(),
    });
    Ok(Done::new(
        done.body,
        changes,
        Report::empty(done.report.work + work),
    ))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::frame::Sense;

    /// Over a slab 0.002 high a slope of 0.001 moves an axis by 2e-6. A section of radius `r` is
    /// `5e-7 r` longer than round: with 1e-5 allowed one circle stands for radius 1, 2.5e-6 in all,
    /// and not for radius 20, 1.2e-5.
    #[test]
    fn a_leaning_section_counts_with_the_lean_of_its_axis() {
        let of = |r: f64, slope: f64| {
            let z = Vec3::new(slope, 0.0, 1.0);
            let f = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
            Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let axis = Round::of(&Surface::Cylinder(of(1600.0, 0.0))).unwrap();
        let slab = Slab {
            axis,
            ends: [0.0, 0.002],
        };
        for (r, slope, fits) in [(1.0, 1e-3, true), (20.0, 1e-3, false), (20.0, 0.0, true)] {
            assert_eq!(slab.upright(&of(r, slope), 1e-5), fits, "{r} {slope}");
        }
        assert!(slab.lean(&of(20.0, 1e-3)).hi < 1e-5);
    }

    /// The ring of a block's through hole made smaller, asked with the stop set: the ring's own
    /// maker sees it first, and its error is still a stop.
    #[test]
    fn a_stopped_ring_says_it_was_stopped() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
        use scx_num::budget::Stop;
        use scx_num::error::ErrorKind;
        let doc = Document::default();
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let post = scx_make::cylinder(&at(0.0), mm(5.0), mm(10.0), cx).unwrap();
        let bore = scx_make::cylinder(&at(-1.0), mm(2.0), mm(12.0), cx).unwrap();
        let pipe = scx_boolean::boolean(&post.body, &bore.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let wall = pipe
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 3.0))
            .unwrap()
            .id();
        let ring = choose(&pipe, wall, mm(0.5)).unwrap().unwrap();
        assert!(build(&pipe, &ring, cx).is_ok());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        stop.set();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = build(&pipe, &ring, &mut cx).unwrap_err();
        assert!(
            matches!(e, LocalError::Defect(LocalDefect::Make(_))),
            "{e:?}"
        );
        assert_eq!(e.kind(), ErrorKind::Cancelled);
    }
}
