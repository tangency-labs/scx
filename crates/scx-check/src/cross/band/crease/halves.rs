// Written for solidcorex. Apache-2.0.
//! Two nets on either side of a plane that holds the edges they share (issue 610).
//!
//! A round cut off along its middle plane, against its mirror image: the two meet along a
//! ridge, and where the ridge dies out in a point the faces close to one tangent plane and the
//! joint runs on smooth. Beside that point no band can be proved (across the smooth joint one
//! face's partial turns through the ridge's direction), and the search refuses the pair there.
//! Or one round parted along one of its arcs, a smooth joint in the arc's own plane, whose bands
//! are not proved where a part is narrow. Yet each face stays on its own side of the plane, and
//! the crease proof ([`super`]) reads only a direction and an enclosure of the heights the faces'
//! common points can have along it.
//!
//! **Heights.** Let `n` be the plane's normal (any vector: a choice of method), `A` and `B` the
//! hulls of `n . P` over the two nets' control points. The weights are positive, so `n . S(x)`
//! lies in `A` and `n . S'(y)` in `B`, and a common point `S(x) = S'(y)` has its height in
//! `R`, the part `A` and `B` share. Two nets on either side of the plane leave an `R` as narrow
//! as the rounding of their control points. Where the one runs past the plane farther on (a part
//! of its net outside its face), `R` still ends at the plane on the other's side.
//!
//! **The proof** is the crease's on the one net, each cell apart from `R`, at an end, outside the
//! face or beside an edge. Five things are read otherwise:
//!
//! - **Aside** is a cell whose image is clear of the hull of the other net's control points, by a
//!   plane between the two ([`clear_of`]): where the shared edge is a part of a side of the net,
//!   the side runs on in the plane, and there no height tells the cells from the other face.
//! - `h(p(t))` is enclosed on the net itself, over the box of the edge's pcurve `p` (along a side
//!   of the net from the control points of that side, [`beside_a_side`]): the edge's recorded
//!   accuracy says how far the image is from the edge in space, and is far more than the image
//!   leaves the plane by.
//! - What bounds `s (n . J d)`, the crease's `e`. For a common point `x = p(t) + s d` it is
//!   `h(x) - h(p(t))` and lies in `R - h(p)`; and `s` lies in the cell's box less the pcurve's
//!   along `d`, so it lies in that times the climb. `e` is the most in both. Along a side of the
//!   net `s` has one sign: where the heights fall away from the plane into the net, `e` is a
//!   rounding, however far past the plane `R` reaches.
//! - The direction `d` is the chart's own axis across the pcurve, so that a cell in the corner
//!   of the box is bracketed by an edge along the box's side to the last bit.
//! - The range `T` is found by halving, not by widening about the nearest node: the ridge's
//!   pcurve leaves its end with a speed of any size.
//!
//! Either net may take the cells, and the second is tried where the first leaves one undecided. A
//! net that `R` reaches into by the allowance or more both ways from an edge is not tried: no cell
//! beside that edge would be decided.
//!
//! Past either end of `T` a cell may run by the rounding of the box ("Past an end"); the argument
//! there reads only that `l(p(ta))` and `l(p(tb))` bracket the cell but for `m`.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{AlongKept, Surface};

use super::{Crease, Kept, MAX_CELLS, cells, held, image_of, net_of};

/// How many even points of each shared edge the plane is read from.
const POINTS: u32 = 8;

/// The most steps toward the other net's hull before a cell is left as not aside.
const STEPS: u32 = 16;

/// How often the edge's range is halved to find the parameters that bracket a cell: past the
/// digits of a parameter, so that the last step is a rounding wide.
const HALVINGS: u32 = 80;

/// Whether `faces`, two nets which share the edges `shared`, lie on either side of a plane
/// through those edges and are proved to meet along them alone, within `allowed` (module doc);
/// false for any other pair and wherever a cell is left undecided. `budget` is charged the work
/// whether the pair is decided or not.
pub(in crate::cross) fn halves_clean<'a>(
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
) -> bool {
    if shared.is_empty() || allowed.is_nan() || allowed <= 0.0 {
        return false;
    }
    let [a, b] = faces;
    clean_on([a, b], shared, allowed, zone, kept, budget)
        || clean_on([b, a], shared, allowed, zone, kept, budget)
}

/// [`halves_clean`] with the cells on the first face.
fn clean_on<'a>(
    [face, other]: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
) -> bool {
    let (Some(net), Some(far)) = (net_of(face.surface()), net_of(other.surface())) else {
        return false;
    };
    let Some(n) = plane_of([face, other], shared) else {
        return false;
    };
    let (Some(a), Some(b), Some(uv)) = (heights(net, n), heights(far, n), face.uv_box()) else {
        return false;
    };
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo.is_nan() || hi.is_nan() || lo > hi {
        return false;
    }
    let r = Ivl::new(lo, hi);
    // a blend is read as the net it is exactly
    let own;
    let surface = match face.surface() {
        Surface::Procedural(p) => {
            let Some(n) = p.exact_shared_net() else {
                return false;
            };
            own = Surface::Nurbs(n.clone());
            &own
        }
        s => s,
    };
    let creases: Option<Vec<Crease<'_>>> = shared
        .iter()
        .map(|&e| {
            let image = image_of(face, e, zone, budget)?;
            let (t0, t1) = image.span;
            let p = image.pcurve.enclose_over(t0, t1);
            let over = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
            let on = surface.along(n, over)?;
            let on = beside_a_side(net, n, over, [on.du, on.dv]).unwrap_or(on.range);
            let rise = r - on;
            // Past the allowance both ways, no cell beside the edge is decided.
            (rise.is_finite() && (-rise.lo).min(rise.hi) < allowed).then(|| Crease {
                pcurve: image.pcurve,
                span: image.span,
                acc: image.acc,
                rise,
                ends: [t0, t1].map(|t| image.curve.enclose_over(t, t)),
                nodes: Vec::new(),
            })
        })
        .collect();
    let Some(creases) = creases else {
        return false;
    };
    let mut decide = |along: &mut AlongKept<'_>| {
        cells(
            face,
            surface,
            along,
            uv,
            (n, r),
            |image| clear_of(far, image),
            &creases,
            beside,
            allowed,
            MAX_CELLS,
            budget,
        )
    };
    if matches!(face.surface(), Surface::Procedural(_)) {
        decide(&mut AlongKept::new(surface))
    } else {
        let kept = kept.entry(face.id());
        decide(&mut kept.or_insert_with(|| Kept::new(face.surface())).along)
    }
}

/// Whether the box `image` is proved clear of the hull of the net's control points, which holds the
/// net (its weights are positive, [`heights`]): some direction reads every control point below the
/// whole box. The direction is the one from the hull's point nearest the box's middle, found by
/// Gilbert's steps (E. G. Gilbert, *SIAM J. Control* 4 (1966): the farthest control point along
/// the direction, then the nearest point of the segment to it). A choice of method, the proof
/// reads any direction; a box left unproved is only not aside.
fn clear_of(net: &NurbsSurface<3>, image: &[Ivl; 3]) -> bool {
    let points = net.points().points();
    let mid = Point3::from(image.map(Ivl::mid));
    let Some(mut near) = points.first().copied().map(Point3::from) else {
        return false;
    };
    for _ in 0..STEPS {
        let a = mid - near;
        let over = |p: [Ivl; 3]| {
            let [x, y, z] = p;
            Ivl::from(a.x) * x + Ivl::from(a.y) * y + Ivl::from(a.z) * z
        };
        let Some((most, far)) = points
            .iter()
            .map(|&p| (over(p.map(Ivl::from)).hi, Point3::from(p)))
            .max_by(|p, q| p.0.total_cmp(&q.0))
        else {
            return false;
        };
        if most < over(*image).lo {
            return true;
        }
        let step = far - near;
        let along = a.dot(step) / step.dot(step);
        if along.is_nan() || along <= 0.0 {
            return false;
        }
        near += step * along.min(1.0);
    }
    false
}

/// The hull of `n . P` over the net's control points `P`; `None` where a weight is not positive.
fn heights(net: &NurbsSurface<3>, n: Vec3) -> Option<Ivl> {
    let positive = |w: &f64| *w > 0.0;
    if net
        .weights()
        .is_some_and(|w| !w.points().iter().all(positive))
    {
        return None;
    }
    let [x, y, z] = [n.x, n.y, n.z].map(Ivl::from);
    let at = |p: &[f64; 3]| x * Ivl::from(p[0]) + y * Ivl::from(p[1]) + z * Ivl::from(p[2]);
    let all = net.points().points().iter().map(at).reduce(Ivl::hull)?;
    all.is_finite().then_some(all)
}

/// An enclosure of the heights over the box `over` of a pcurve that runs along a side of the net's
/// domain, `slopes` those of the heights over that box: the hull of the heights of the control
/// points along the side, on which the surface is the curve of those points, and as far again as
/// the heights change over the way from the side. `None` for a net that does not end on its
/// control points.
///
/// The box itself says little here: its image leans across the world's axes, and an enclosure
/// axis by axis is as wide as the edge is long.
fn beside_a_side(net: &NurbsSurface<3>, n: Vec3, over: Extent2d, slopes: [Ivl; 2]) -> Option<Ivl> {
    let [du, dv] = slopes;
    let domain = net.domain();
    let along_v = over.x_length() < over.y_length();
    let (axis, slope, [lo, hi], [from, to]) = if along_v {
        (
            ParamAxis::U,
            du,
            [over.x_min(), over.x_max()],
            [domain.x_min(), domain.x_max()],
        )
    } else {
        (
            ParamAxis::V,
            dv,
            [over.y_min(), over.y_max()],
            [domain.y_min(), domain.y_max()],
        )
    };
    if !net.knot_vector(axis).is_clamped() {
        return None;
    }
    let first = lo - from < to - hi;
    let side = Ivl::from(if first { from } else { to });
    let points = net.points();
    let last = if along_v {
        points.nrows()
    } else {
        points.ncols()
    }
    .checked_sub(1)?;
    let k = if first { 0 } else { last };
    let [x, y, z] = [n.x, n.y, n.z].map(Ivl::from);
    let at = |p: &[f64; 3]| x * Ivl::from(p[0]) + y * Ivl::from(p[1]) + z * Ivl::from(p[2]);
    let row = if along_v {
        points.row(k)?.iter().map(at).reduce(Ivl::hull)?
    } else {
        points.column(k)?.map(at).reduce(Ivl::hull)?
    };
    Some(row + (Ivl::new(lo, hi) - side) * slope)
}

/// A unit normal of the plane through points of the shared edges: one end, the point farthest
/// from it, and the point farthest from the line through both (choices of method). Many planes
/// hold edges that run along one line: of those the one square to the way across it from the
/// corners of the one face to those of the other, on the mean. `None` where that way runs along
/// the line too.
fn plane_of([face, other]: [Face<'_>; 2], shared: &[EdgeId]) -> Option<Vec3> {
    let mut points: Vec<Point3> = Vec::new();
    for u in face.uses().filter(|u| shared.contains(&u.edge().id())) {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (t0, t1) = (interval.min(), interval.max());
        points.extend((0..=POINTS).map(|k| {
            let s = f64::from(k) / f64::from(POINTS);
            curve.point(t0 + (t1 - t0) * s)
        }));
    }
    let farthest = |by: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .copied()
            .max_by(|&p, &q| by(p).total_cmp(&by(q)))
    };
    let from = *points.first()?;
    let line = farthest(&|p| (p - from).length())? - from;
    let unit = |n: Vec3, scale: f64| {
        let len = n.length();
        (len.is_finite() && len > f64::EPSILON.sqrt() * scale).then(|| n / len)
    };
    let off = (farthest(&|p| (p - from).cross(line).length())? - from).cross(line);
    unit(off, line.dot(line)).or_else(|| {
        let along = unit(line, 0.0)?;
        let way = middle(other, from)? - middle(face, from)?;
        unit(way - along * way.dot(along), way.length())
    })
}

/// The mean of the starts of the face's edges, from `origin`; `None` for a face without edges.
fn middle(face: Face<'_>, origin: Point3) -> Option<Vec3> {
    let (sum, count) = face
        .uses()
        .map(|u| u.edge().start().point() - origin)
        .fold((Vec3::new(0.0, 0.0, 0.0), 0.0), |(sum, n), p| {
            (sum + p, n + 1.0)
        });
    (count > 0.0).then(|| sum / count)
}

/// [`super::beside`] with the direction, the range and the rise of the module doc.
fn beside(surface: &Surface, c: &Crease<'_>, cell: Extent2d, n: Vec3, allowed: f64) -> bool {
    let (t0, t1) = c.span;
    let whole = c.pcurve.enclose_over(t0, t1);
    let across_u = whole.x.hi - whole.x.lo < whole.y.hi - whole.y.lo;
    let [u, v] = [
        Ivl::new(cell.x_min(), cell.x_max()),
        Ivl::new(cell.y_min(), cell.y_max()),
    ];
    let (d, Ivl { lo, hi }) = if across_u {
        (Vec2::new(1.0, 0.0), v)
    } else {
        (Vec2::new(0.0, 1.0), u)
    };
    let at = |t: f64| {
        let p = c.pcurve.enclose_over(t, t);
        if across_u { p.y } else { p.x }
    };
    let rising = at(t0).mid() <= at(t1).mid();
    // The last parameter from the edge's low side proved at or below `lo`, and the last from its
    // high side proved at or above `hi`; the end itself where none is.
    let (low_end, high_end) = if rising { (t0, t1) } else { (t1, t0) };
    let last = |from: f64, to: f64, holds: &dyn Fn(f64) -> bool| {
        let (mut yes, mut no) = (from, to);
        for _ in 0..HALVINGS {
            let mid = f64::midpoint(yes, no);
            if holds(mid) {
                yes = mid;
            } else {
                no = mid;
            }
        }
        yes
    };
    let ta = last(low_end, high_end, &|t| at(t).hi <= lo);
    let tb = last(high_end, low_end, &|t| at(t).lo >= hi);
    let past = (Ivl::from(at(ta).hi) - Ivl::from(lo))
        .hi
        .max((Ivl::from(hi) - Ivl::from(at(tb).lo)).hi)
        .max(0.0);
    let (ta, tb) = (ta.min(tb), ta.max(tb));
    if !past.is_finite() || ta >= tb {
        return false;
    }
    let p = c.pcurve.enclose_over(ta, tb);
    let s = if across_u { u - p.x } else { v - p.y };
    let rise = |climb: Ivl, beyond: Option<Ivl>| {
        let room = beyond.map_or(c.rise, |b| c.rise + Ivl::new(-b.hi, b.hi));
        let by = s * climb;
        // None of the heights left: no common point is in the cell.
        let (lo, hi) = (room.lo.max(by.lo), room.hi.min(by.hi));
        Ivl::from(if lo > hi { 0.0 } else { lo.abs().max(hi.abs()) })
    };
    let decided = |known| {
        held(
            surface,
            c,
            cell,
            (ta, tb),
            (n, known),
            (d, past),
            rise,
            allowed,
        )
    };
    // perf: the heights' own form only where the jet's axis by axis leaves the cell undecided
    decided(None) || climb_of(surface, cell, p, n, across_u).is_some_and(|k| decided(Some(k)))
}

/// An enclosure of the climb `n . J d` over the hull of `cell` and the edge's range `p`, `d` the
/// chart's axis across the edge, from the Bernstein form of the heights `n . S` themselves.
///
/// The jet's three coordinates, each enclosed for itself, lose what they have in common: in a
/// plane that leans across the world's axes their sum is as wide as the partial turns within the
/// plane, and beside the point where a ridge dies out, where the climb goes to zero with the
/// distance, it then keeps no sign however small the cell. `None` for a surface that is no net.
///
/// Along a side of the net the edge's range is outside the net's domain by a rounding, and the
/// form over a strip that narrow says nothing. The box is taken on past such an end by its own
/// width, where the net's end piece runs on: a larger box holds the smaller one's climbs.
fn climb_of(
    surface: &Surface,
    cell: Extent2d,
    p: Point2<Ivl>,
    n: Vec3,
    across_u: bool,
) -> Option<Ivl> {
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    let domain = net.domain();
    let past = |cell: [f64; 2], p: Ivl, [from, to]: [f64; 2]| {
        let (lo, hi) = (cell[0].min(p.lo), cell[1].max(p.hi));
        let width = hi - lo;
        let narrow = |by: f64| by > 0.0 && by <= f64::EPSILON * width;
        let lo = if narrow(from - lo) { lo - width } else { lo };
        let hi = if narrow(hi - to) { hi + width } else { hi };
        [lo, hi]
    };
    let [u0, u1] = past(
        [cell.x_min(), cell.x_max()],
        p.x,
        [domain.x_min(), domain.x_max()],
    );
    let [v0, v1] = past(
        [cell.y_min(), cell.y_max()],
        p.y,
        [domain.y_min(), domain.y_max()],
    );
    let hull = Extent2d::from_bounds(u0, v0, u1, v1)?;
    let heights = [[n.x, n.y, n.z], [0.0; 3], [0.0; 3]];
    let jet = surface.jet_over_mapped(hull, &heights)?;
    Some(if across_u { jet.su.x } else { jet.sv.x })
}

#[cfg(test)]
mod tests {
    //! Closed forms: the sheet `(10 u, 5 v, -4 u v)`, flat at `u = 0` and ever steeper from there,
    //! and its mirror image in the plane `y = 0`. They meet along the x axis alone, in a ridge that
    //! runs out in a point at the origin, where the two have one tangent plane.
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use super::*;
    use crate::Finding;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// A bilinear sheet's corners at `(u, v)` = `(0, 0)`, `(0, 1)`, `(1, 0)`, `(1, 1)`.
    type Sheet = [[f64; 3]; 4];

    const HALF: Sheet = [
        [0.0; 3],
        [0.0, 5.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 5.0, -4.0],
    ];
    const MIRRORED: Sheet = [
        [0.0; 3],
        [0.0, -5.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, -5.0, -4.0],
    ];

    /// The two sheets joined along their sides `v = 0`, the x axis from 0 to 10. The net of the
    /// second starts at `from`, not above zero, its face at zero.
    fn joined(sheets: [Sheet; 2], from: f64) -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let point = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
        let ends = [sheets[0][0], sheets[0][2]].map(point);
        let v = ends.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let line = |d: &mut Draft, [p, q]: [Point3; 2], ends| {
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: unit,
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let shared = line(&mut d, ends, v);
        for (sheet, from) in sheets.into_iter().zip([0.0, from]) {
            let far = [sheet[3], sheet[1]].map(point);
            let w = far.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
            let edges = [
                shared,
                line(&mut d, [ends[1], far[0]], [v[1], w[0]]),
                line(&mut d, far, w),
                line(&mut d, [far[1], ends[0]], [w[1], v[0]]),
            ];
            let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
            let uses = edges.into_iter().zip(corners.windows(2)).map(|(e, c)| {
                let way = Vec2::new(c[1][0] - c[0][0], c[1][1] - c[0][1]);
                let trim = Line2::new(Point2::new(c[0][0], c[0][1]), way).unwrap();
                let geom = UseGeom::Pcurve {
                    curve: Curve2::Line(trim),
                    interval: unit,
                };
                EdgeUse::new(e, Sense::Forward, geom)
            });
            let loops = vec![LoopRecord::new(uses.collect())];
            let start = |a: [f64; 3], b: [f64; 3]| {
                let at = |i: usize| a[i] + (b[i] - a[i]) * from;
                [at(0), at(1), at(2)]
            };
            let points = vec![
                start(sheet[0], sheet[1]),
                sheet[1],
                start(sheet[2], sheet[3]),
                sheet[3],
            ];
            let net = NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![from, from, 1.0, 1.0]).unwrap(),
                Net::new(2, 2, points).unwrap(),
                None,
            );
            let surface = Surface::Nurbs(Arc::new(net.unwrap()));
            d.add_face(FaceRecord::new(surface, [shell, shell], loops))
                .unwrap();
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, shared)
    }

    fn decided(b: &Brep, edge: EdgeId, budget: &mut Budget) -> bool {
        let faces: Vec<Face<'_>> = b.faces().collect();
        let zone = b.resolution().zone().mm();
        let faces = [faces[0], faces[1]];
        halves_clean(faces, &[edge], zone, zone, &mut BTreeMap::new(), budget)
    }

    fn crossings(b: &Brep) -> crate::Findings {
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crate::faces_cross(b, &mut cx).unwrap()
    }

    #[test]
    fn a_ridge_that_runs_out_in_a_point_is_proved() {
        let (b, edge) = joined([HALF, MIRRORED], 0.0);
        assert!(decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
        // the first charge is past this one
        assert!(!decided(&b, edge, &mut Budget::new(0)));
    }

    /// The second sheet's net runs on 2 mm past the plane, outside its face: the first sheet's
    /// cells are told from it by the side their heights lie on.
    #[test]
    fn a_net_that_runs_past_the_plane_outside_its_face_is_proved() {
        let (b, edge) = joined([HALF, MIRRORED], -0.4);
        assert!(decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    /// `(10 u + 4 v, 5 v, -v (0.8 + 4 u))` leaves the axis below the first sheet and comes up
    /// through it at `v = 1/2`: they cross in the line `(x, 5/2, -x/5)`, at a slope of 0.16.
    #[test]
    fn a_sheet_that_comes_up_through_the_other_is_found() {
        let through = [
            [0.0; 3],
            [4.0, 5.0, -0.8],
            [10.0, 0.0, 0.0],
            [14.0, 5.0, -4.8],
        ];
        let (b, edge) = joined([HALF, through], 0.0);
        assert!(!decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        let cross = |x: &Finding| matches!(x, Finding::FacesCross { .. });
        assert!(f.list.iter().any(cross), "{f:?}");
    }

    /// `(10 u, 5 v (2 u - 1), -3 v (1 - u))` hangs steeply through the plane at its middle and
    /// lies above the first sheet at `u = 1`: it crosses it on the way, where `8 u^2 = u + 3`, in
    /// a line up from the axis. At its foot the two have one tangent plane, and the walk along the
    /// axis may stall there: the crossing is found or the pair is left open, never clean.
    #[test]
    fn a_sheet_that_crosses_the_other_is_not_proved() {
        let through = [
            [0.0; 3],
            [0.0, -5.0, -3.0],
            [10.0, 0.0, 0.0],
            [10.0, 5.0, 0.0],
        ];
        let (b, edge) = joined([HALF, through], 0.0);
        assert!(!decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        assert!(!f.list.is_empty() || !f.undecided.is_empty(), "{f:?}");
    }
}
