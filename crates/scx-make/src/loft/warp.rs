// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (its `warp`
// submodule: `warp_station`, `tangent_anchors`, `solve`, `refine_column`) at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: a station is one curve on `u` in `[0, n]` (the loft's matched form), not a list
// of curves, so the joints between curves are its knots of full multiplicity and the end
// where it closes; the refinement elevates a section of lines (degree 1) by two and inserts
// the even knots in every segment `[j, j + 1]`, the same for every section so they stay
// compatible. Errors are typed.

//! The warp of a station guided by three or more rails (research 75 §4.1; task MK10b): the
//! pin's `warp_station`, `solve` and `refine`.
//!
//! With three or more guided points, one affine move across the station's plane fits the
//! rails best (exact for three), and what is left is taken up by a smooth field of inverse
//! multiquadrics about the guided points. The field is solved through the curve, not its
//! control points: a curve's point is linear in its control points for fixed weights, so the
//! field moves every point of the station the same way wherever it is. A section has few
//! control points (a line segment has two), so [`refine`] first gives every segment
//! [`WARP_SPANS`] spans or one per rail, whichever is more, the curve's points and parameters
//! unchanged.

use core::cmp::Ordering;

use scx_num::predicates::orient2d;
use scx_num::value_cmp;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::rules::LoftRules;

/// The spans each segment of a loft of three or more rails is given before its stations are
/// warped (the pin's `WARP_SPANS`).
pub(super) const WARP_SPANS: usize = 8;

/// The point of `c` at `u`, the last span taken at the domain's end.
pub(super) fn point_at(c: &NurbsCurve<3>, u: f64) -> Result<Point3, LoftError> {
    let side = if u >= c.domain().max() {
        Approach::Below
    } else {
        Approach::Above
    };
    Ok(Point3::from_array(c.point(u, side)?))
}

/// The control points of `c`.
pub(super) fn points_of(c: &NurbsCurve<3>) -> Vec<Point3> {
    c.points().iter().map(|p| Point3::from_array(*p)).collect()
}

/// `c` with the control points `points`, its knots and weights kept.
pub(super) fn with_points(
    c: &NurbsCurve<3>,
    points: &[Point3],
) -> Result<NurbsCurve<3>, LoftError> {
    Ok(NurbsCurve::new(
        c.knot_vector().clone(),
        points.iter().map(|p| p.to_array()).collect(),
        c.weights().map(<[f64]>::to_vec),
    )?)
}

/// `station` (a curve on `u`) moved so that its points at `us` land on the rails' points
/// `targets`, three or more; `normal` is the station's plane's unit normal, `size` the
/// loft's size, `span` the span it is in (the [module](self)'s warp).
///
/// # Errors
///
/// [`LoftRefusal::RailsInLine`] when the guided points lie along one line,
/// [`LoftRefusal::StationFolds`] when the rails' points, taken in the guided points' order,
/// fold the station ([`folded`]; `at` is the station's place across `span`), and
/// [`LoftRefusal::RailsTooClose`] when the field's solve is singular; the curve's defects.
pub(super) fn warp_station(
    station: &NurbsCurve<3>,
    us: &[f64],
    targets: &[Point3],
    normal: Vec3,
    size: f64,
    (span, at): (usize, f64),
    rules: LoftRules,
) -> Result<NurbsCurve<3>, LoftError> {
    let guided: Vec<Point3> = us
        .iter()
        .map(|&u| point_at(station, u))
        .collect::<Result<_, _>>()?;
    let n = guided.len() as f64;
    let mean = |ps: &[Point3]| {
        let s = ps.iter().fold(Vec3::ZERO, |s, p| s + p.to_vec());
        (s * (1.0 / n)).to_point()
    };
    let (a_mid, q_mid) = (mean(&guided), mean(targets));
    // Two directions across the station's plane.
    let seed = if normal.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let e1 = (seed - normal * seed.dot(normal))
        .normalized()
        .ok_or(LoftError::Refused(LoftRefusal::RailsInLine { span }))?
        .as_vec();
    let e2 = normal.cross(e1);
    // Decided before the warp: rails that cross fold the station whatever the field does.
    if let Some(rails) = folded(&guided, targets, us, e1, e2) {
        return Err(LoftError::Refused(LoftRefusal::StationFolds {
            span,
            at,
            rails,
        }));
    }
    // Least squares for the images U, V of e1, e2: q - q_mid - normal (d . normal) ~ s U + t V.
    // `affine` keeps each point's part along the normal, so the fit leaves it out: fitted too,
    // it counts twice where the guided points lean across the normal (a section in space takes
    // the loft's direction for its normal), and the station leans off its section.
    // `LoftRules::leaning_stations` fits it all the same.
    let (mut ss, mut st, mut tt) = (0.0, 0.0, 0.0);
    let (mut bs, mut bt) = (Vec3::ZERO, Vec3::ZERO);
    for (p, q) in guided.iter().zip(targets) {
        let d = *p - a_mid;
        let (s, t) = (d.dot(e1), d.dot(e2));
        ss += s * s;
        st += s * t;
        tt += t * t;
        let across = if rules.leaning_stations {
            *q - q_mid
        } else {
            *q - q_mid - normal * d.dot(normal)
        };
        bs += across * s;
        bt += across * t;
    }
    let det = ss * tt - st * st;
    if det.is_nan() || det <= 1e-10 * ((ss + tt) * (ss + tt)).max(1e-300) {
        return Err(LoftError::Refused(LoftRefusal::RailsInLine { span }));
    }
    let u = (bs * tt - bt * st) * (1.0 / det);
    let v = (bt * ss - bs * st) * (1.0 / det);
    let affine = |x: Point3| {
        let d = x - a_mid;
        q_mid + u * d.dot(e1) + v * d.dot(e2) + normal * d.dot(normal)
    };
    let mut moved: Vec<Point3> = points_of(station).into_iter().map(affine).collect();
    // What the affine move leaves: each guided point's way still to its rail.
    let shaped = with_points(station, &moved)?;
    let at: Vec<Point3> = us
        .iter()
        .map(|&u| point_at(&shaped, u))
        .collect::<Result<_, _>>()?;
    let rest: Vec<Vec3> = targets.iter().zip(&at).map(|(q, p)| *q - *p).collect();
    let tiny = 1e-9 * size.max(1e-9);
    if rest.iter().all(|r| r.length() <= tiny) {
        return Ok(shaped);
    }
    // The field's width: the mean distance from each guided point to its nearest other.
    let width = at
        .iter()
        .enumerate()
        .map(|(i, p)| {
            at.iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .map(|(_, q)| p.distance(*q))
                .fold(f64::INFINITY, f64::min)
        })
        .sum::<f64>()
        / n;
    let c2 = width.max(tiny) * width.max(tiny);
    // A point beside a smooth joint takes the field's first-order part about the joint, a
    // linear map, so the joint's three points stay in line and the station stays tangent
    // there: the field itself would bend them and crease the loft.
    let anchors = tangent_anchors(station, &moved, tiny);
    let phi = |x: Point3, centre: Point3, anchor: Option<Point3>| match anchor {
        None => 1.0 / (x.distance(centre) * x.distance(centre) + c2).sqrt(),
        Some(a) => {
            let r2 = a.distance(centre) * a.distance(centre) + c2;
            (1.0 - (a - centre).dot(x - a) / r2) / r2.sqrt()
        }
    };
    // Column k: how far each guided point moves for a unit weight on centre k (the field at
    // the control points, through the curve).
    let mut m: Vec<Vec<f64>> = vec![Vec::with_capacity(at.len()); at.len()];
    for centre in &at {
        let field: Vec<Point3> = moved
            .iter()
            .zip(&anchors)
            .map(|(p, a)| Point3::new(phi(*p, *centre, *a), 0.0, 0.0))
            .collect();
        let field = with_points(station, &field)?;
        for (row, &u) in m.iter_mut().zip(us) {
            row.push(point_at(&field, u)?.x);
        }
    }
    let w = solve(m, rest).ok_or(LoftError::Refused(LoftRefusal::RailsTooClose { span }))?;
    for (p, a) in moved.iter_mut().zip(&anchors) {
        let d = at
            .iter()
            .zip(&w)
            .fold(Vec3::ZERO, |d, (centre, wk)| d + *wk * phi(*p, *centre, *a));
        *p += d;
    }
    with_points(station, &moved)
}

/// Whether the rails' points `targets` fold the station: taken in the order of their guided
/// points `guided` round the station (by `us`, the guided `u`), and seen in the station's plane
/// (the directions `e1`, `e2`), they must make a polygon of the guided polygon's shape: the
/// same pairs of its sides meet (none, for a simple guided polygon: so the targets' polygon is
/// simple too) and it turns the same way. Rails that cross between sections break this (PF3317):
/// two that swap places turn the station inside out, two neighbours that swap cross its sides
/// into a bowtie, and the warp, which moves the station through the targets whatever their
/// order, would build a wrong body that passes the body check.
///
/// `Some(rails)` when it folds: the rails leading the first two sides that meet in one polygon
/// and not the other, or the rail at the targets' turning corner where they turn the other way
/// (or not at all) (both entries that rail). `None` when it keeps its shape, and also when the
/// guided polygon itself has no turn to keep (its corner collinear), which the warp's own
/// [`LoftRefusal::RailsInLine`] and [`LoftRefusal::RailsTooClose`] meet.
///
/// Every side is read by [`orient2d`], exact on the points as projected; the turn is the one
/// at the lowest (then leftmost) corner, where a simple polygon turns its own way, so no sign
/// hangs on a rounded area. At most [`MAX_RAILS`](super::MAX_RAILS) rails: `O(n^2)` pairs.
fn folded(
    guided: &[Point3],
    targets: &[Point3],
    us: &[f64],
    e1: Vec3,
    e2: Vec3,
) -> Option<[usize; 2]> {
    let mut order: Vec<usize> = (0..us.len().min(guided.len()).min(targets.len())).collect();
    order.sort_by(|&i, &j| {
        let (a, b) = (us.get(i).copied(), us.get(j).copied());
        a.zip(b).map_or(Ordering::Equal, |(a, b)| a.total_cmp(&b))
    });
    let flat = |ps: &[Point3]| -> Vec<Point2> {
        let o = ps.first().copied().unwrap_or(Point3::ORIGIN);
        order
            .iter()
            .filter_map(|&i| ps.get(i))
            .map(|p| {
                let d = *p - o;
                Point2::new(d.dot(e1), d.dot(e2))
            })
            .collect()
    };
    let (g, t) = (flat(guided), flat(targets));
    let rail = |k: usize| order.get(k).copied().unwrap_or(k);
    let turn_g = turn(&g)?;
    let (meet_g, meet_t) = (meetings(&g), meetings(&t));
    if let Some(&(a, b)) = meet_t
        .iter()
        .find(|m| !meet_g.contains(m))
        .or_else(|| meet_g.iter().find(|m| !meet_t.contains(m)))
    {
        return Some([rail(a), rail(b)]);
    }
    match turn(&t) {
        Some((_, s)) if s == turn_g.1 => None,
        Some((k, _)) => Some([rail(k), rail(k)]),
        None => {
            let k = rail(lowest(&t));
            Some([k, k])
        }
    }
}

/// The index of the lowest (then leftmost) point of `ps`.
fn lowest(ps: &[Point2]) -> usize {
    (0..ps.len())
        .min_by(|&i, &j| {
            let (a, b) = (ps.get(i), ps.get(j));
            a.zip(b).map_or(Ordering::Equal, |(a, b)| {
                value_cmp(a.y, b.y).then_with(|| value_cmp(a.x, b.x))
            })
        })
        .unwrap_or(0)
}

/// The polygon `ps`'s turn at its lowest corner ([`lowest`]): the corner and the sign of
/// [`orient2d`] there, `None` where the corner is collinear with its neighbours (or there are
/// under three points).
fn turn(ps: &[Point2]) -> Option<(usize, Ordering)> {
    let n = ps.len();
    if n < 3 {
        return None;
    }
    let k = lowest(ps);
    let (a, b, c) = (ps.get((k + n - 1) % n)?, ps.get(k)?, ps.get((k + 1) % n)?);
    match orient2d(*a, *b, *c) {
        Ordering::Equal => None,
        s => Some((k, s)),
    }
}

/// The pairs `(i, j)`, `i < j`, of the closed polygon `ps`'s sides (side `i` from point `i` to
/// the next) that meet: two not neighbours that share a point, and two neighbours that lie
/// back along each other.
fn meetings(ps: &[Point2]) -> Vec<(usize, usize)> {
    let n = ps.len();
    let side = |i: usize| Some((*ps.get(i)?, *ps.get((i + 1) % n)?));
    let mut out = Vec::new();
    for i in 0..n {
        let Some((a, b)) = side(i) else { continue };
        for j in i + 1..n {
            let Some((c, d)) = side(j) else { continue };
            let neighbours = j == i + 1 || (i == 0 && j + 1 == n);
            let meet = if neighbours {
                // the shared point and the two far ends
                let (p, q, r) = if j == i + 1 { (a, b, d) } else { (c, a, b) };
                orient2d(p, q, r) == Ordering::Equal && (r - q).dot(q - p) <= 0.0
            } else {
                segments_meet(a, b, c, d)
            };
            if meet {
                out.push((i, j));
            }
        }
    }
    out
}

/// Whether the segments `ab` and `cd` share a point (exact on the points, [`orient2d`]).
fn segments_meet(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let (o1, o2) = (orient2d(a, b, c), orient2d(a, b, d));
    let (o3, o4) = (orient2d(c, d, a), orient2d(c, d, b));
    let within = |p: Point2, q: Point2, r: Point2| {
        q.x >= p.x.min(r.x) && q.x <= p.x.max(r.x) && q.y >= p.y.min(r.y) && q.y <= p.y.max(r.y)
    };
    let zero = Ordering::Equal;
    (o1 != o2 && o3 != o4 && o1 != zero && o2 != zero && o3 != zero && o4 != zero)
        || (o1 == zero && within(a, c, b))
        || (o2 == zero && within(a, d, b))
        || (o3 == zero && within(c, a, d))
        || (o4 == zero && within(c, b, d))
}

/// For each control point of the station (`points`, on `station`'s knots), the smooth joint
/// it stands beside, if any: a point where the curve is tangent but its parametrization is
/// not smooth, a knot of multiplicity equal to the degree inside it or the end where it
/// closes. A point beside two joints, or itself a joint or the curve's end, has none.
fn tangent_anchors(station: &NurbsCurve<3>, points: &[Point3], tiny: f64) -> Vec<Option<Point3>> {
    let len = points.len();
    let mut anchors: Vec<Option<Point3>> = vec![None; len];
    let mut fixed: Vec<bool> = (0..len).map(|i| i == 0 || i + 1 == len).collect();
    // the indices of a joint's point and of the points either side of it
    let mut joints: Vec<[usize; 3]> = Vec::new();
    let knots = station.knots();
    let p = station.degree();
    let mut j = p + 1;
    while j < knots.len().saturating_sub(p + 1) {
        let Some(&u) = knots.get(j) else { break };
        let m = knots.iter().skip(j).take_while(|k| **k == u).count();
        if m == p && j >= 2 && j < len {
            joints.push([j - 2, j - 1, j]);
        }
        j += m.max(1);
    }
    if len >= 3
        && let (Some(end), Some(start)) = (points.last(), points.first())
        && end.distance(*start) <= tiny
    {
        joints.push([len - 2, len - 1, 1]);
    }
    let at = |i: usize| points.get(i).copied();
    let mut used: Vec<u8> = vec![0; len];
    let mut smooth: Vec<[usize; 3]> = Vec::new();
    for joint in joints {
        let (Some(l), Some(m), Some(r)) = (at(joint[0]), at(joint[1]), at(joint[2])) else {
            continue;
        };
        let (u, v) = (m - l, r - m);
        let (lu, lv) = (u.length(), v.length());
        if lu <= tiny || lv <= tiny || u.dot(v) <= 0.0 || u.cross(v).length() > 1e-6 * lu * lv {
            continue;
        }
        if let Some(f) = fixed.get_mut(joint[1]) {
            *f = true;
        }
        for side in [joint[0], joint[2]] {
            if let Some(k) = used.get_mut(side) {
                *k += 1;
            }
        }
        smooth.push(joint);
    }
    for joint in smooth {
        let Some(m) = at(joint[1]) else { continue };
        for i in [joint[0], joint[2]] {
            let alone = used.get(i) == Some(&1);
            let free = fixed.get(i) == Some(&false);
            if alone
                && free
                && let Some(slot) = anchors.get_mut(i)
            {
                *slot = Some(m);
            }
        }
    }
    anchors
}

/// The entry `(r, c)` of a row-major system's matrix, its absolute value (0 past its end).
fn abs_at(rows: &[(Vec<f64>, Vec3)], r: usize, c: usize) -> f64 {
    rows.get(r)
        .and_then(|(row, _)| row.get(c))
        .map_or(0.0, |v| v.abs())
}

/// `m x = b` (a square system, each `b` a vector) by elimination with partial pivoting;
/// `None` when `m` is singular or not square.
fn solve(m: Vec<Vec<f64>>, b: Vec<Vec3>) -> Option<Vec<Vec3>> {
    let n = b.len();
    if m.len() != n || m.iter().any(|row| row.len() != n) {
        return None;
    }
    let mut rows: Vec<(Vec<f64>, Vec3)> = m.into_iter().zip(b).collect();
    let scale = rows
        .iter()
        .flat_map(|(row, _)| row.iter())
        .fold(0.0f64, |a, v| a.max(v.abs()));
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| abs_at(&rows, i, c).total_cmp(&abs_at(&rows, j, c)))?;
        rows.swap(c, p);
        let (head, tail) = rows.split_at_mut(c + 1);
        let (prow, pb) = head.last()?;
        let pivot = prow.get(c).copied()?;
        if pivot.is_nan() || pivot.abs() <= 1e-12 * scale {
            return None;
        }
        for (row, bv) in tail.iter_mut() {
            let f = row.get(c).copied()? / pivot;
            if f != 0.0 {
                for (x, y) in row.iter_mut().skip(c).zip(prow.iter().skip(c)) {
                    *x -= f * y;
                }
                *bv -= *pb * f;
            }
        }
    }
    // back substitution, the solution built last unknown first
    let mut sol: Vec<Vec3> = Vec::with_capacity(n);
    for r in (0..n).rev() {
        let (row, bv) = rows.get(r)?;
        let mut acc = *bv;
        for (k, xj) in sol.iter().enumerate() {
            acc -= *xj * row.get(n - 1 - k).copied()?;
        }
        let diag = row.get(r).copied()?;
        sol.push(acc * (1.0 / diag));
    }
    sol.reverse();
    Some(sol)
}

/// The sections `curves` (segment `j` on `[j, j + 1]`) with more control points for a warp
/// to move, refined alike so they stay compatible: sections of degree 1 are elevated to
/// cubics, and every segment is given `spans` even spans by knots not already there. The
/// points and parameters are unchanged.
pub(super) fn refine(
    curves: &CompatibleCurves<3>,
    spans: usize,
) -> Result<CompatibleCurves<3>, LoftError> {
    let mut out = Vec::with_capacity(curves.count());
    for k in 0..curves.count() {
        let Some(c) = curves.curve(k) else { continue };
        out.push(if c.degree() == 1 { c.elevate(2)? } else { c });
    }
    let Some(lead) = out.first() else {
        return Err(LoftError::Defect(LoftDefect::Matching));
    };
    let pieces = lead.domain().max().round() as usize;
    let mut new_knots: Vec<f64> = Vec::new();
    for j in 0..pieces {
        for i in 1..spans {
            let u = j as f64 + i as f64 / spans as f64;
            if !lead
                .knots()
                .iter()
                .any(|k| (k - u).abs() <= 1e-12 * (1.0 + u.abs()))
            {
                new_knots.push(u);
            }
        }
    }
    for c in &mut out {
        for &u in &new_knots {
            *c = c.insert_knot(u, 1)?;
        }
    }
    Ok(CompatibleCurves::from_curves(&out)?)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    /// The pin's `a_station_on_its_rails_stays_there_whichever_way_its_normal_leans` (#36339): a
    /// station on its rails stays, and rails one step off move all of it by that step, with the
    /// normal 30 degrees off the station's plane's. The station is refined as a loft refines it:
    /// with no more control points to move than rails, the field undoes a wrong affine move.
    #[test]
    fn a_station_on_its_rails_stays_there_whichever_way_its_normal_leans() {
        let corners = [
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [-10.0, 0.0, 0.0],
            [0.0, -10.0, 0.0],
            [10.0, 0.0, 0.0],
        ];
        let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let square =
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), corners.to_vec(), None).unwrap();
        let sections = CompatibleCurves::from_curves(&[square.clone(), square]).unwrap();
        let station = refine(&sections, WARP_SPANS).unwrap().curve(0).unwrap();
        let us = [0.0, 0.8, 2.0, 2.8];
        let normal = Vec3::new(0.0, 0.5, 0.75f64.sqrt());
        for step in [Vec3::ZERO, Vec3::new(1.0, -2.0, 3.0)] {
            let targets = us.map(|u| point_at(&station, u).unwrap() + step);
            let (place, rules) = ((0, 0.5), LoftRules::as_saved());
            let moved = warp_station(&station, &us, &targets, normal, 20.0, place, rules).unwrap();
            for (got, from) in points_of(&moved).iter().zip(points_of(&station)) {
                assert!(got.distance(from + step) < 1e-12, "{got:?} from {from:?}");
            }
        }
    }

    /// Five rails in a rectangle, one in the middle of its lowest side. Off the station's plane its
    /// place in the plane is `(-2, -0)`, where the other two of that side are at a height of `+0`: it
    /// isn't the lowest corner for that, so rails that swap places are found, and only they.
    #[test]
    fn a_rail_off_the_plane_in_the_lowest_side_is_not_its_corner() {
        let p = Point3::new;
        let (e1, e2) = (Vec3::X, Vec3::new(0.0, -1.0, 0.0));
        let us = [0.0, 1.0, 2.0, 3.0, 4.0];
        let rails = |z: f64, [d, e]: [f64; 2]| {
            [
                p(0.0, 0.0, 0.0),
                p(-2.0, 0.0, z),
                p(-4.0, 0.0, 0.0),
                p(d, -3.0, 0.0),
                p(e, -3.0, 0.0),
            ]
        };
        let off = (rails(-1.0, [-4.0, 0.0])[1] - Point3::ORIGIN).dot(e2);
        assert_eq!(off.to_bits(), (-0.0_f64).to_bits());
        for guided in [0.0, -1.0, 1.0] {
            for target in [0.0, -1.0, 1.0] {
                let g = rails(guided, [-4.0, 0.0]);
                let kept = folded(&g, &rails(target, [-4.0, 0.0]), &us, e1, e2);
                assert_eq!(kept, None, "{guided} {target}");
                // the last two change places: the sides that lead to them and from them cross
                let crossed = folded(&g, &rails(target, [0.0, -4.0]), &us, e1, e2);
                assert_eq!(crossed, Some([2, 4]), "{guided} {target}");
            }
        }
    }
}
