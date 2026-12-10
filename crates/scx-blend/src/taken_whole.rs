// Written for solidcorex. Apache-2.0.
//! A plane face whose every edge is blended, taken whole by its blends (pin #2401: the
//! pin's `fit_size::polygon_fit`, the fork's one face of
//! `SmFilletExecutive::NoteFitOfPolygonsTakenWhole`, and `refuse_polygons_taken_whole`).
//!
//! A convex polygon face each of whose straight edges is blended with a constant ball (a
//! round of one radius, or a chamfer of equal offsets) keeps some of itself only while the
//! balls stay short of its deepest point in their terms. Near edge `i` the ball touching the
//! face at inward depth `d` has radius `t_i d` (`t_i` 1 between square faces); so the largest
//! radius that leaves some of the face is the largest `rho` with `rho <= t_i (a_i . q + b_i)`
//! for every edge's line `a_i . q + b_i = 0` (inward unit normal `a_i`) at some point `q`: a
//! linear programme, at its best a vertex where three of the constraints are tight. Once the
//! least of the face's balls reaches it, to within the edge's accuracy, the face is taken
//! whole: its blends have no length on it, and the blend is refused as too large, naming that
//! bound less the pin's fit margin (open: at it the face is a point or a segment).
//!
//! Decided before the blend, from the face's geometry ([`taken_whole`]): the pin judges it
//! before its corners and the trace, whose rails of no length would fail first (scx refused
//! these as [`InsertError::CornerSolve`], naming no size).
//!
//! An edge whose corners take its whole length is refused the same way ([`corners_take`]:
//! the fork's `sm_CornerTakesPerRadius`, the pin's `corner_takes_per_radius`).
//!
//! **Differs from the pin.** The pin reads any plane face whose edges are all blended; here
//! only a convex face of one loop is read. Of a face with a hole or a reflex corner the half
//! planes of its edges do not bound the face (the pin's "toward the middle" normal can point
//! out of it), so the programme's answer is not the face's deepest point; those keep the
//! blend as it was. A chamfer's fit is named in its own size (its setback), the pin's in its
//! ball's radius; the two agree between square faces. The pin takes an edge's corners only
//! between three planes; here also a corner beside a curved face where the face across the
//! edge is a plane square to it (row `PF2602`: the #851 knife-edge plate's upright at its
//! arc, rounded with the arc's and the front's top edges at its height, 10, which the pin
//! fails inside its build, its code 4, and scx failed at the corner as a defect).

// the pin's NaN-safe tests (`!(a > b)`) are kept as written
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

use crate::fit::{Ball, ball_through};
use crate::flat::line_of;
use crate::insert::edge_ball;
use crate::plan::FIT_MARGIN;
use crate::{BlendAsk, Chamfer, InsertError, Size};

/// The pin's inward step from an edge's middle at which its ball is read, as a share of the
/// edge's length (`polygon_fit`: `d_in = 1e-3 length`).
const STEP_IN: f64 = 1.0e-3;

/// The pin's slack of a constraint at a vertex of the programme (`polygon_fit`:
/// `rho > t (a . q + b) (1 + 1e-12) + 1e-12` is infeasible), its `EFF_ZERO`.
const SLACK: f64 = 1.0e-12;

/// One asked edge's ball: its ask, the ball's radius (offset) and the ask's size per unit of
/// that radius.
#[derive(Clone, Copy)]
struct Rolled {
    radius: f64,
    per_radius: f64,
}

/// The refusal of `asks` on `body` where they take a convex polygon face whole (module
/// docs): [`InsertError::TooLarge`] on the face's first asked edge, naming the least bound
/// over the faces sized, less the fit margin. `None` where no face is taken whole.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn taken_whole(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let mut budget = cx.budget();
    let sized = sized_edges(asks);
    if sized.len() < 3 {
        return Ok(None);
    }
    let of = |e: EdgeId| sized.get(&e).copied();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for &e in sized.keys() {
        if let Some(edge) = body.edge(e) {
            faces.extend(edge.fins().map(|f| f.face));
        }
    }
    let mut taken = false;
    let mut least: Option<(f64, EdgeId)> = None;
    for f in faces {
        budget.charge(1)?;
        let Some(face) = body.face(f) else { continue };
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        let mut loops = face.loops();
        let (Some(l), None) = (loops.next(), loops.next()) else {
            continue;
        };
        let edges: Vec<EdgeId> = l.uses().map(|u| u.edge().id()).collect();
        if edges.len() < 3 || edges.iter().any(|&e| of(e).is_none()) {
            continue;
        }
        let frame = plane.frame();
        let (x, y): (Vec3, Vec3) = (*frame.x(), *frame.y());
        let o = frame.origin();
        let local = |p: Point3| [(p - o).dot(x), (p - o).dot(y)];
        // the loop's corners in order, and the loop convex
        let corners: Vec<[f64; 2]> = l.uses().map(|u| local(u.start().point())).collect();
        if !convex(&corners) {
            continue;
        }
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = corners.len() as f64;
        let middle = corners
            .iter()
            .fold([0.0, 0.0], |m, c| [m[0] + c[0] / n, m[1] + c[1] / n]);
        let mut lines: Vec<[f64; 4]> = Vec::with_capacity(edges.len());
        let mut rolled: Vec<(EdgeId, Rolled, f64)> = Vec::with_capacity(edges.len());
        let mut fits = true;
        for &e in &edges {
            let (Some(edge), Some(ask)) = (body.edge(e), of(e)) else {
                fits = false;
                break;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                fits = false;
                break;
            };
            let accuracy = crate::chain::accuracy(body, edge);
            if line_of(curve, *interval, accuracy).is_none() {
                fits = false;
                break;
            }
            let (pa, pb) = (curve.point(interval.min()), curve.point(interval.max()));
            let half = curve.point(interval.mid());
            let length = (pb - pa).length();
            if !(length > accuracy) {
                fits = false;
                break;
            }
            let Some((ball, roll)) = roll_of(body, e, ask, &mut budget, cx.stop)? else {
                fits = false;
                break;
            };
            let Some(k) = ball.faces.iter().position(|&g| g == f) else {
                fits = false;
                break;
            };
            // the edge's line in the face's plane, its unit normal toward the face's middle
            let [ux, uy] = local(pa);
            let [vx, vy] = local(pb);
            let (dx, dy) = ((vx - ux) / length, (vy - uy) / length);
            let (mut ax, mut ay) = (-dy, dx);
            let mut b = -(ax * ux + ay * uy);
            if ax * middle[0] + ay * middle[1] + b < 0.0 {
                (ax, ay, b) = (-ax, -ay, -b);
            }
            let d_in = STEP_IN * length;
            let q = half + (x * ax + y * ay) * d_in;
            let Some(through) =
                ball_through(&ball, k, q, roll.radius, [1.0, 1.0], &mut budget, cx.stop)?
            else {
                fits = false;
                break;
            };
            lines.push([ax, ay, b, through.rho / d_in]);
            rolled.push((e, roll, accuracy));
        }
        if !fits {
            continue;
        }
        let Some((best, spread)) = deepest(&lines) else {
            continue;
        };
        let Some(&(first, roll, accuracy)) = rolled.first() else {
            continue;
        };
        let smallest = rolled
            .iter()
            .map(|(_, r, _)| r.radius)
            .fold(f64::INFINITY, f64::min);
        // at the bound itself, a face whose deepest points run along a segment closes to a
        // line where its opposite balls meet: a full round, which builds (the pin's #25477);
        // one deepest point is taken there (the pin's #2401 square top)
        taken |= if spread > accuracy {
            best - smallest < -accuracy
        } else {
            best - smallest <= accuracy
        };
        // open: less the pin's fit margin, in the ask's own size
        let named = (best * roll.per_radius - FIT_MARGIN * accuracy).max(0.0);
        if least.is_none_or(|(l, _)| named < l) {
            least = Some((named, first));
        }
    }
    Ok(taken
        .then_some(least)
        .flatten()
        .map(|(fits, edge)| InsertError::too_large(edge, fits)))
}

/// The ball asked edge `e` rolls under `ask` (the pin's `rolls_a_ball`): a round's, or a
/// chamfer's of equal offsets, with the ask's size per unit of its radius; `None` where the
/// edge does not read or the chamfer's offsets differ.
fn roll_of<'b>(
    body: &'b Brep,
    e: EdgeId,
    ask: &BlendAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Ball<'b>, Rolled)>, InsertError> {
    let own = ask.size.scale().mm();
    let Some((ball, m)) = edge_ball(body, e, own, budget, stop)? else {
        return Ok(None);
    };
    let roll = if let Size::Radius(_) = &ask.size {
        Rolled {
            radius: own,
            per_radius: 1.0,
        }
    } else {
        let Some(wedge) = m.wedge else {
            return Ok(None);
        };
        let Ok(at) = ask.size.at_wedge(e, ball.faces, wedge, ask.section) else {
            return Ok(None);
        };
        let [a, b] = at.offsets;
        // the pin's ball: both offsets one (`rolls_a_ball`)
        if !(a > 0.0) || (a - b).abs() > SLACK * (1.0 + a) {
            return Ok(None);
        }
        Rolled {
            radius: a,
            per_radius: own / a,
        }
    };
    Ok(Some((ball, roll)))
}

/// The asked edges of a ball's size (module docs): a round of one radius or a chamfer of
/// equal setbacks.
fn sized_edges(asks: &[BlendAsk]) -> BTreeMap<EdgeId, &BlendAsk> {
    let mut sized = BTreeMap::new();
    for ask in asks {
        if matches!(ask.size, Size::Radius(_) | Size::Chamfer(Chamfer::Equal(_))) {
            for &e in &ask.edges {
                sized.entry(e).or_insert(ask);
            }
        }
    }
    sized
}

/// The refusal of `asks` on `body` where the corners at a straight edge's ends take its
/// whole length (the fork's a3d6d81: the session's `note_fit_of_corners_taking_the_edge`
/// over `fit_size::corner_takes_per_radius`, `sm_CornerTakesPerRadius`).
///
/// A convex or concave corner of three planes whose three edges are all asked at one ball
/// ends their rounds on the plane through its ball's centre `c = V + r u` (`<n_f, u> = -1`
/// for the faces' outward normals) square to each edge, so the edge `e` loses `r <u, e>`
/// there ([`corner_of`]); beside a curved face, one radius where the face across the edge is
/// a plane square to it ([`square_across`], row `PF2602`); 0 at any other vertex. Once its ends take, at the edge's ball, its
/// whole length to within its accuracy (past it where both ends take: there the two corners
/// meet as one ball, a full round that builds), the blend is refused as too large
/// on that edge, naming the length over what its ends take per radius, less the pin's fit
/// margin (open: at it the edge has no length left), in the ask's own size; the least over
/// the edges so taken.
///
/// Decided before the blend, as [`taken_whole`]: scx refused these at the corner
/// ([`InsertError::CornerSolve`] or an unrolled overflow), naming no size.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn corners_take(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let sized = sized_edges(asks);
    // a corner that takes needs three asked edges
    if sized.len() < 3 {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut least: Option<(f64, EdgeId)> = None;
    for (&e, &ask) in &sized {
        budget.charge(1)?;
        let Some(edge) = body.edge(e) else { continue };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let accuracy = crate::chain::accuracy(body, edge);
        if line_of(curve, *interval, accuracy).is_none() {
            continue;
        }
        let (pa, pb) = (curve.point(interval.min()), curve.point(interval.max()));
        let length = (pb - pa).length();
        if !(length > accuracy) {
            continue;
        }
        // the corners first, by topology and the edges' lines; the balls only where one takes
        let ends = [(edge.start().id(), pa, pb), (edge.end().id(), pb, pa)];
        let mut corners = Vec::new();
        for (v, at, to) in ends {
            let Some(along) = (to - at).normalized().map(UnitVec3::as_vec) else {
                continue;
            };
            let per = match corner_of(body, v, &sized) {
                Some(u) => u.dot(along).max(0.0),
                // row PF2602: a corner beside a curved face, across a plane square to the edge
                None if square_across(body, v, e, along, &sized) => 1.0,
                None => continue,
            };
            if per > 0.0 {
                corners.push((v, per));
            }
        }
        if corners.is_empty() {
            continue;
        }
        let Some((_, roll)) = roll_of(body, e, ask, &mut budget, cx.stop)? else {
            continue;
        };
        // each corner's three edges at the one ball (the pin: offsets within `EFF_ZERO`)
        let (mut per, mut taking) = (0.0, 0);
        for (v, p) in corners {
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            let mut one = true;
            for other in vertex.edges() {
                let o = other.id();
                if o == e {
                    continue;
                }
                let Some(&oask) = sized.get(&o) else {
                    one = false;
                    break;
                };
                let Some((_, r)) = roll_of(body, o, oask, &mut budget, cx.stop)? else {
                    one = false;
                    break;
                };
                if (r.radius - roll.radius).abs() > SLACK * (1.0 + roll.radius) {
                    one = false;
                    break;
                }
            }
            if one {
                per += p;
                taking += 1;
            }
        }
        // at the length itself, two corners taking from both ends meet as one ball: the
        // edge closes to a point of a full round, which builds (the pin's #25477); one
        // corner alone runs onto the far vertex, which has no corner to take it
        let reach = roll.radius * per;
        let past = if taking > 1 {
            reach > length + accuracy
        } else {
            reach >= length - accuracy
        };
        if !(per > 0.0) || !past {
            continue;
        }
        // open: less the pin's fit margin, in the ask's own size
        let named = (length / per * roll.per_radius - FIT_MARGIN * accuracy).max(0.0);
        if least.is_none_or(|(l, _)| named < l) {
            least = Some((named, e));
        }
    }
    Ok(least.map(|(fits, edge)| InsertError::too_large(edge, fits)))
}

/// The direction `u` of a corner's ball centre from vertex `v` per unit radius (the pin's
/// `corner_takes_per_radius`): `v` ends exactly three edges, all asked and straight, between
/// exactly three planes; `<n_f, u> = -1` for each face's normal turned away from the edge
/// it does not hold (Cramer's rule). `None` at any other vertex or a degenerate corner.
fn corner_of(body: &Brep, v: VertexId, sized: &BTreeMap<EdgeId, &BlendAsk>) -> Option<Vec3> {
    let vertex = body.vertex(v)?;
    let at = vertex.point();
    let mut dir = [Vec3::ZERO; 3];
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut n = 0;
    for edge in vertex.edges() {
        let slot = dir.get_mut(n)?;
        if !sized.contains_key(&edge.id()) {
            return None;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        line_of(curve, *interval, crate::chain::accuracy(body, edge))?;
        let (a, b) = (edge.start(), edge.end());
        let to = if a.id() == v { b.point() } else { a.point() };
        *slot = (to - at).normalized().map(UnitVec3::as_vec)?;
        faces.extend(edge.fins().map(|f| f.face));
        n += 1;
    }
    if n != 3 || faces.len() != 3 {
        return None;
    }
    for f in faces {
        if !matches!(body.face(f)?.surface(), Surface::Plane(_)) {
            return None;
        }
    }
    // each face between two of the edges: its plane's normal, away from the third
    let [d0, d1, d2] = dir;
    let mut normal = [Vec3::ZERO; 3];
    for (slot, (a, b, c)) in normal
        .iter_mut()
        .zip([(d1, d2, d0), (d2, d0, d1), (d0, d1, d2)])
    {
        let s = a.cross(b);
        if !(s.length() > SLACK) {
            return None;
        }
        let s = s.normalized()?.as_vec();
        *slot = if s.dot(c) > 0.0 { -s } else { s };
    }
    let [a, b, c] = normal;
    let det = a.dot(b.cross(c));
    if !(det.abs() > SLACK) {
        return None;
    }
    Some((b.cross(c) + c.cross(a) + a.cross(b)) * (-1.0 / det))
}

/// Row `PF2602`: whether the corner at `v` takes straight edge `e` (running from `v` along
/// the unit `along`) one radius per radius where [`corner_of`] does not read it because a
/// face beside `e` is curved: `v` ends exactly three edges, all asked, between exactly three
/// faces, and the face that does not hold `e` is a plane square to `e` (to the pin's slack).
/// The corner's ball touches that plane, so its centre lies one radius from it along `e`,
/// whatever the other two faces are: `<u, along> = 1`. Any other corner beside a curved face
/// gives no limit (its centre needs the ball solved), never a guess.
fn square_across(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    along: Vec3,
    sized: &BTreeMap<EdgeId, &BlendAsk>,
) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut held: BTreeSet<FaceId> = BTreeSet::new();
    let mut n = 0;
    for edge in vertex.edges() {
        if !sized.contains_key(&edge.id()) {
            return false;
        }
        faces.extend(edge.fins().map(|f| f.face));
        if edge.id() == e {
            held.extend(edge.fins().map(|f| f.face));
        }
        n += 1;
    }
    if n != 3 || faces.len() != 3 || held.len() != 2 {
        return false;
    }
    let mut across = faces.difference(&held);
    let (Some(&p), None) = (across.next(), across.next()) else {
        return false;
    };
    let Some(face) = body.face(p) else {
        return false;
    };
    let Surface::Plane(plane) = face.surface() else {
        return false;
    };
    plane.frame().z().as_vec().dot(along).abs() >= 1.0 - SLACK
}

/// Whether the polygon of `corners` (in order) is convex: every turn the same way, none
/// straight back.
fn convex(corners: &[[f64; 2]]) -> bool {
    let n = corners.len();
    let mut sign = 0.0_f64;
    for i in 0..n {
        let (Some(a), Some(b), Some(c)) = (
            corners.get(i),
            corners.get((i + 1) % n),
            corners.get((i + 2) % n),
        ) else {
            return false;
        };
        let turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
        if turn == 0.0 {
            continue;
        }
        if sign == 0.0 {
            sign = turn.signum();
        } else if turn.signum() != sign {
            return false;
        }
    }
    sign != 0.0
}

/// The programme's best: the largest `rho > 0` with `rho <= t (a . q + b)` for every line
/// `[ax, ay, b, t]`, at a vertex where three are tight (the pin's Cramer's rule over each
/// triple), and how far apart the vertices at that best lie (a rectangle's two ends of its
/// middle line; 0 at a single point); `None` where no vertex is feasible.
fn deepest(lines: &[[f64; 4]]) -> Option<(f64, f64)> {
    let det3 = |m: &[[f64; 3]; 3]| -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    let n = lines.len();
    for i in 0..n {
        for j in i + 1..n {
            for l in j + 1..n {
                let (Some(li), Some(lj), Some(ll)) = (lines.get(i), lines.get(j), lines.get(l))
                else {
                    continue;
                };
                let mut m = [[0.0_f64; 3]; 3];
                let mut r = [0.0_f64; 3];
                for (row, (mr, rr)) in [li, lj, ll].iter().zip(m.iter_mut().zip(r.iter_mut())) {
                    let [ax, ay, b, t] = **row;
                    *mr = [t * ax, t * ay, -1.0];
                    *rr = -t * b;
                }
                let det = det3(&m);
                // the pin's `EFF_ZERO` test (the same 1e-12): no single vertex
                if !(det.abs() > SLACK) {
                    continue;
                }
                let mut sol = [0.0_f64; 3];
                for (c, s) in sol.iter_mut().enumerate() {
                    let mut cm = m;
                    for (row, rr) in cm.iter_mut().zip(r) {
                        if let Some(cell) = row.get_mut(c) {
                            *cell = rr;
                        }
                    }
                    *s = det3(&cm) / det;
                }
                let [qx, qy, rho] = sol;
                let feasible = rho > 0.0
                    && lines.iter().all(|&[ax, ay, b, t]| {
                        rho <= t * (ax * qx + ay * qy + b) * (1.0 + SLACK) + SLACK
                    });
                if feasible {
                    vertices.push([qx, qy, rho]);
                }
            }
        }
    }
    let best = vertices
        .iter()
        .map(|v| v[2])
        .fold(f64::NEG_INFINITY, f64::max);
    if !(best > 0.0) {
        return None;
    }
    // the vertices at the best, to the programme's slack
    let at: Vec<[f64; 3]> = vertices
        .into_iter()
        .filter(|v| v[2] >= best * (1.0 - SLACK) - SLACK)
        .collect();
    let mut spread = 0.0_f64;
    for (i, a) in at.iter().enumerate() {
        for b in at.iter().skip(i + 1) {
            spread = spread.max(fmath::hypot(a[0] - b[0], a[1] - b[1]));
        }
    }
    Some((best, spread))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_square_s_deepest_point_is_its_centre() {
        // the square [0, 10]^2, t = 1 on each edge
        let lines = [
            [0.0, 1.0, 0.0, 1.0],
            [-1.0, 0.0, 10.0, 1.0],
            [0.0, -1.0, 10.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
        ];
        let (best, spread) = deepest(&lines).unwrap();
        assert!((best - 5.0).abs() < 1e-12, "{best}");
        assert!(spread < 1e-12, "{spread}");
    }

    #[test]
    fn a_rectangle_s_deepest_point_is_half_its_width() {
        let lines = [
            [0.0, 1.0, 0.0, 1.0],
            [-1.0, 0.0, 10.0, 1.0],
            [0.0, -1.0, 6.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
        ];
        let (best, spread) = deepest(&lines).unwrap();
        assert!((best - 3.0).abs() < 1e-12, "{best}");
        assert!((spread - 4.0).abs() < 1e-12, "{spread}");
    }

    #[test]
    fn a_reflex_corner_is_not_convex() {
        assert!(convex(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]));
        assert!(!convex(&[
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0]
        ]));
    }
}
