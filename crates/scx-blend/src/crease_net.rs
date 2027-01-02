// Written for solidcorex. Apache-2.0.
//! A curved rolling-ball law's region at a cliff (row `PF1092`, ruled 12-05): the crease trim
//! ([`crate::crease`]) of a round whose radius law is curved, along a straight edge between
//! two planes. A cross-section law's round (row `PF1746`; the pin's `fillet_overflow` trims
//! any blend sheet at the creases) is taken the same way: its sections lie square to the
//! edge, so each end below is that square section's plane rather than a touch circle's.
//!
//! The pin's round is the union of the law's balls, skinned. Here it is the round's
//! [`Blend`] net, certified, the same surface the trace route builds for a curved law with no
//! cliff (the only fitted surface crease takes, by the 12-05 ruling). The region it bounds
//! with the supports is closed by exact faces ([`crate::region_writer::closed_region`]):
//!
//! - each rail is the polynomial `start + dir x + foot law(x) / law(0)` ([`law_rail`]): every
//!   section square to the edge is the start's, scaled about the edge;
//! - each rail stood off its support, a twentieth of its foot out and as much back toward the
//!   edge, is a second polynomial, the rail of that moved foot by the same law. It leans back so
//!   that nothing of the region is past the rail: standing out over the face past it, it cut into
//!   what stands on the face there (row `PF7386`: the wall behind a ledge about as deep as the
//!   round). It leaves the support at an angle, so the two cross along the rail; a side in the
//!   support itself leaves the round running out under it within the resolution;
//! - a line behind the edge, off it by the same, along the bisector;
//! - the ruled faces rail to stand-off, stand-off to line, line to stand-off and stand-off to
//!   rail (each exact, degree 1 across), and at each end the touch circle's plane, past the
//!   end cut, bounded by the net's end row (an exact section) and the four segments.
//!
//! The long region is then cut between the two end planes (square to the edge, the only cuts
//! crease takes for a net, [`crate::crease`]'s `region`) by a box, and the caller takes it
//! away. Nothing loops beyond the end rows' reach ([`REACH_TRIES`]).

use std::cmp::Ordering;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::polyhedron;
use scx_num::budget::{Budget, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, Law, NetFit};
use scx_surface::{BlendSurface, Definition, Procedural, Surface};

use crate::RollWhy;
use crate::balance::{nested, swept};
use crate::crease::{CreaseError, oriented};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, closed_region};

/// How many times an end row's reach past its cut is doubled before the region is refused.
pub(crate) const REACH_TRIES: usize = 8;

/// The rail `start + dir x + foot law(x) / law(0)` over `over` (spine parameters, the
/// length from the edge's start), exactly: a Bézier curve of the law's degree, its control
/// points the blossom of the law over `over` and `over`'s Bernstein points of `x`. `None`
/// for a law that is zero at the start or a curve not made.
pub(crate) fn law_rail(
    start: Point3,
    dir: Vec3,
    foot: Vec3,
    law: &Law,
    over: Extent1d,
) -> Option<Curve> {
    law_rail_on(start, dir, foot, law, over, over)
}

/// The Bernstein values of `law` over `over`, two or more: its blossom there. `None` for a law read
/// along a curve's arc length (row PF5833), which is not affine in the spine's parameter (a straight
/// edge takes no map).
fn values_over(law: &Law, over: Extent1d) -> Option<Vec<f64>> {
    if law.arc_length().is_some() {
        return None;
    }
    let values = law.values();
    let n = values.len().checked_sub(1).filter(|n| *n > 0)?;
    let s = |t: f64| (t - law.origin()) * law.scale();
    let (sa, sb) = (s(over.min()), s(over.max()));
    let at = |i: usize| {
        // the blossom at (sa x (n - i), sb x i)
        let mut v = values.to_vec();
        for level in 0..n {
            let t = if level < n - i { sa } else { sb };
            for j in 0..n - level {
                let (lo, hi) = (v.get(j).copied()?, v.get(j + 1).copied()?);
                *v.get_mut(j)? = lo + (hi - lo) * t;
            }
        }
        v.first().copied()
    };
    (0..=n).map(at).collect()
}

/// The most `law` changes in a millimetre along the spine over `over`: its values' steps there bound
/// its rate. `None` as [`values_over`], and over no length.
pub(crate) fn most_rate(law: &Law, over: Extent1d) -> Option<f64> {
    let values = values_over(law, over)?;
    let step = values.windows(2).map(|w| match w {
        [a, b] => (b - a).abs(),
        _ => 0.0,
    });
    let most = step.fold(0.0, f64::max) * (values.len() - 1) as f64 / over.length();
    most.is_finite().then_some(most)
}

/// [`law_rail`] over `over`, the same points in even step on the parameters `on`.
fn law_rail_on(
    start: Point3,
    dir: Vec3,
    foot: Vec3,
    law: &Law,
    over: Extent1d,
    on: Extent1d,
) -> Option<Curve> {
    let r0 = law.at(0.0);
    if r0.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let (a, b) = (over.min(), over.max());
    let values = values_over(law, over)?;
    let n = values.len() - 1;
    let mut points = Vec::with_capacity(n + 1);
    for (i, value) in values.iter().enumerate() {
        let x = a + (b - a) * (i as f64) / (n as f64);
        let p = start + dir * x + foot * (value / r0);
        points.push([p.x, p.y, p.z]);
    }
    let mut knots = vec![on.min(); n + 1];
    knots.extend(std::iter::repeat_n(on.max(), n + 1));
    let kv = KnotVector::new(n, knots).ok()?;
    NurbsCurve::new(kv, points, None)
        .ok()
        .map(|c| Curve::Nurbs(Arc::new(c)))
}

/// What [`net_region`] reads of a crease round of a net: the edge's start and unit
/// direction, the feet at the start (from the edge, on the supports), the law on the spine's
/// parameter, whether the net's sections lie square to the edge (a cross-section law's; else
/// a rolling ball's touch circles) and the round's definition.
pub(crate) struct NetRound<'a> {
    pub(crate) start: Point3,
    pub(crate) dir: Vec3,
    pub(crate) feet: [Vec3; 2],
    pub(crate) law: Law,
    pub(crate) square: bool,
    pub(crate) blend: &'a Blend,
}

/// One end of the long region: the section's plane there (the touch circle's, or the square
/// section's) and the five corners in it (rail A, stand-off A, the line behind the edge, stand-off B,
/// rail B).
struct End {
    x: f64,
    corners: [Point3; 5],
    /// Where the rails of the two stood-off feet meet the plane, on the law's parameter.
    stood: [f64; 2],
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v * (1.0 / l))
}

/// How far the region stands off the supports and the edge, in feet.
const BACK: f64 = 0.05;

/// The corners of [`net_region`]'s section besides the two `feet`, from the edge along `dir`: the foot
/// each stand-off is the rail of, out of its support and back from the rail, and between them the line
/// behind the edge, which does not grow with the section. `None` for feet that lie in one line.
pub(crate) fn stood_off(dir: Vec3, [fa, fb]: [Vec3; 2]) -> Option<[Vec3; 3]> {
    let (ua, ub) = (unit(fa)?, unit(fb)?);
    // each support's outward normal (away from the other support)
    let stood = |foot: Vec3, u: Vec3, other: Vec3| {
        let n = dir.cross(u);
        let n = unit(if n.dot(other) < 0.0 { n } else { -n })?;
        Some(foot + (n - u) * (BACK * foot.length()))
    };
    let back = unit(ua + ub)? * -(BACK * fa.length().max(fb.length()));
    Some([stood(fa, ua, ub)?, back, stood(fb, ub, ua)?])
}

/// The region of `r` between the cut planes `cuts` (each a point and its unit normal into the
/// region; the module docs) and its face on the round, or the check that refuses.
///
/// # Errors
///
/// [`CreaseError::Net`] where the net is not made, [`CreaseError::Region`] where the region's
/// faces do not close, [`CreaseError::Make`] and [`CreaseError::Boolean`] for the box and its
/// intersection, [`CreaseError::NoRound`] where no face of the region is on the net.
pub(crate) fn net_region(
    r: &NetRound<'_>,
    cuts: [(Point3, Vec3); 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<(Brep, FaceId), RollWhy>, CreaseError> {
    let doc = *cx.doc;
    let tol = doc.resolution().approx().mm();
    let [fa, fb] = r.feet;
    let (Some(ua), Some(ub)) = (unit(fa), unit(fb)) else {
        return Ok(Err(RollWhy::Section));
    };
    let size = fa.length().max(fb.length());
    let Some(bis) = unit(ua + ub) else {
        return Ok(Err(RollWhy::Section));
    };
    let Some(w) = unit(r.dir.cross(bis)) else {
        return Ok(Err(RollWhy::Section));
    };
    let Some([oa, back, ob]) = stood_off(r.dir, r.feet) else {
        return Ok(Err(RollWhy::Section));
    };
    let e = BACK * size;
    let xc = cuts.map(|(c, _)| (c - r.start).dot(r.dir));
    // each cut plane's slope off square: how far along the edge it moves per unit off it (row
    // PF1437: an end face not square to the edge); a plane along the edge cuts no section
    let mut slope = [0.0; 2];
    for (k, (_, n)) in cuts.iter().enumerate() {
        let along = n.dot(r.dir).abs();
        let k_slope = (*n - r.dir * n.dot(r.dir)).length() / along;
        if !k_slope.is_finite() {
            return Ok(Err(RollWhy::Section));
        }
        if let Some(s) = slope.get_mut(k) {
            *s = k_slope;
        }
    }
    // how far a point lies off the edge's line
    let off = |p: Point3| {
        let q = p - r.start;
        (q - r.dir * q.dot(r.dir)).length()
    };
    let [xc0, xc1] = xc;
    if (xc1 - xc0).partial_cmp(&e) != Some(Ordering::Greater) {
        return Ok(Err(RollWhy::Section));
    }
    let r0 = r.law.at(0.0);
    let scale = |x: f64| r.law.at(x) / r0;
    let rail = |foot: Vec3, x: f64| r.start + r.dir * x + foot * scale(x);
    let behind = r.start + back;
    // the half wedge's sine: the ball's centre is `law(x) / half` off the edge
    let half = ua.cross(bis).length();
    // where the rail of `foot` meets the plane through `p` square to `n`, near `x`: at `x` for a
    // square section, off it by the foot's part along a touch circle's leaning normal. Newton's
    // steps on the law's polynomial to rounding, `None` where they do not settle
    let meets = |foot: Vec3, x: f64, p: Point3, n: Vec3| -> Option<f64> {
        let (along, part) = (n.dot(r.dir), n.dot(foot) / r0);
        let mut t = x;
        for _ in 0..REACH_TRIES {
            let gap = n.dot(rail(foot, t) - p);
            let step = gap / (along + part * r.law.rate(t));
            t -= step;
            if !t.is_finite() {
                return None;
            }
            if step.abs() <= 4.0 * f64::EPSILON * (t.abs() + size) {
                return Some(t);
            }
        }
        None
    };
    // the end at `x`: the section's plane (a touch circle's: its normal the centres' line's
    // direction, through both feet; a square section's: the edge's) and its five corners;
    // `None` where the law is not positive there
    let end_at = |x: f64| -> Option<End> {
        if r.law.at(x).partial_cmp(&0.0) != Some(Ordering::Greater) {
            return None;
        }
        let (pa, pb) = (rail(fa, x), rail(fb, x));
        // the centre's direction: the edge, and the bisector by the law's rate over the
        // half wedge's sine (the centre is `law(x) / sin` along it)
        let c1 = if r.square {
            r.dir
        } else {
            r.dir + bis * (r.law.rate(x) / half)
        };
        let n = unit(c1)?;
        let (ta, tb) = (meets(oa, x, pa, n)?, meets(ob, x, pb, n)?);
        let (qa, qb) = (rail(oa, ta), rail(ob, tb));
        // where the plane meets the line behind the edge
        let den = n.dot(r.dir);
        // `n` leans off the edge by the law's rate: never square to it, so `den` is positive
        if den.partial_cmp(&0.0) != Some(Ordering::Greater) {
            return None;
        }
        let y = (pa - behind).dot(n) / den;
        let c = behind + r.dir * y;
        Some(End {
            x,
            corners: [pa, qa, c, qb, pb],
            stood: [ta, tb],
        })
    };
    // each end's reach past its cut: the plane's corners and its circle all beyond it by `e`
    // (a cut plane off square reaches farther along the edge by its slope times the distance
    // off the edge, so each point is taken that much nearer).
    // The reach is bracketed by doubling from `2 e`, each step a closed-form check of the
    // corners and the circle (not a retry of a failed operation: no step fails, the first
    // reach past the cut is taken); at most `REACH_TRIES` steps, then `Section`. The law is
    // a polynomial read past the edge, so the reach has no closed form here.
    let mut ends = Vec::with_capacity(2);
    for ((xk, sign), tilt_k) in [(xc0, -1.0), (xc1, 1.0)].into_iter().zip(slope) {
        let mut m = 2.0 * e;
        let mut found = None;
        for _ in 0..REACH_TRIES {
            let x = xk + sign * m;
            let Some(end) = end_at(x) else {
                break;
            };
            // the corners past the cut by `e`, and the touch circle too: its centre is the
            // ball's moved back along the centres' line by r r' / |c'|^2, and its points lie
            // within its radius times the plane's tilt off square of the centre along the edge.
            // A square section is a circular arc tangent to the supports at its feet: it lies in
            // the triangle of the feet and the edge, inside the corners' hull, and the test is
            // `x` past the cut less the cut's slope times the distance off the edge, concave
            // over the plane, so the corners decide it alone
            let (rx, k) = (r.law.at(x), r.law.rate(x) / half);
            let c1 = 1.0 + k * k;
            let along = x - (rx * r.law.rate(x)) / c1;
            let rho = (rx * rx - rx * rx * fmath::powi(r.law.rate(x), 2) / c1)
                .max(0.0)
                .sqrt();
            let tilt = k.abs() / c1.sqrt();
            // the circle lies within its radius of its centre, and the centre within the
            // ball's distance off the edge
            let wide = rx / half + rho;
            let arc = r.square || sign * (along - xk) - rho * tilt - tilt_k * wide > e;
            let beyond = arc
                && end
                    .corners
                    .iter()
                    .all(|p| sign * ((*p - r.start).dot(r.dir) - xk) - tilt_k * off(*p) > e);
            if beyond {
                found = Some(end);
                break;
            }
            m *= 2.0;
        }
        let Some(end) = found else {
            return Ok(Err(RollWhy::Section));
        };
        ends.push(end);
    }
    let [e0, e1]: [End; 2] = match ends.try_into() {
        Ok(x) => x,
        Err(_) => return Ok(Err(RollWhy::Section)),
    };
    let (x0, x1) = (e0.x, e1.x);
    let Some(run) = Extent1d::new(x0, x1) else {
        return Ok(Err(RollWhy::Section));
    };
    // no ball folds over the run (the round past the edge, too)
    if !r
        .blend
        .balls_fold(run, tol, [false; 2], cx.stop)
        // its one cause is the stop
        .map_err(|Stopped| CreaseError::Stopped)?
        .is_clear()
    {
        return Ok(Err(RollWhy::Section));
    }
    let net = r
        .blend
        .to_nurbs(run, tol, NetFit::Exact, budget, cx.stop)
        .map_err(CreaseError::Net)?;
    let bound = net.bound();
    // the net's `u` at a spine parameter (a revolution net's is the arcs map's)
    let leader = net.leader();
    let grid = net.net().clone();
    let procedural = Procedural::new(Definition::Blend(BlendSurface::from(net)))
        .map_err(CreaseError::Surface)?;
    let round = Surface::Procedural(Arc::new(procedural));
    let record = bound.and_then(|b| {
        let bound = Length::from_mm(b);
        Accuracy::new(bound).map(|acc| {
            Arc::new(Recorded {
                acc,
                basis: Basis::Certified(Cert {
                    claim: Claim::CurveOnSurfaces,
                    bound,
                    method: Method::Bernstein,
                    reads: Reads::NONE,
                }),
            })
        })
    });
    let Some(record) = record else {
        return Ok(Err(RollWhy::NotExact));
    };
    // which of the net's v rows is rail A
    let d = grid.domain();
    let (vmin, vmax) = (d.y_interval().min(), d.y_interval().max());
    let at = |v: f64| {
        let p = round.point(Point2::new(leader.u(run.mid()), v));
        (p - rail(fa, run.mid())).length()
    };
    let (va, vb) = if at(vmin) <= at(vmax) {
        (vmin, vmax)
    } else {
        (vmax, vmin)
    };
    let long = |foot: Vec3| law_rail(r.start, r.dir, foot, &r.law, run);
    let long_off = |foot: Vec3, from: f64, to: f64| {
        law_rail_on(r.start, r.dir, foot, &r.law, Extent1d::new(from, to)?, run)
    };
    let (Some(rail_a), Some(rail_b), Some(off_a), Some(off_b)) = (
        long(fa),
        long(fb),
        long_off(oa, e0.stood[0], e1.stood[0]),
        long_off(ob, e0.stood[1], e1.stood[1]),
    ) else {
        return Ok(Err(RollWhy::NotExact));
    };
    let [c0, c1] = [e0.corners[2], e1.corners[2]];
    let Ok(line) = Line::new(
        c0 - (c1 - c0) * (x0 / (x1 - x0)),
        (c1 - c0) * (1.0 / (x1 - x0)),
    ) else {
        return Ok(Err(RollWhy::Section));
    };
    let line = Curve::Line(line);
    // the end rows, from v = vmin to vmax
    let (Ok(row0), Ok(row1)) = (
        grid.iso(ParamAxis::U, leader.u(x0)),
        grid.iso(ParamAxis::U, leader.u(x1)),
    ) else {
        return Ok(Err(RollWhy::NotExact));
    };
    let Some(vs) = Extent1d::new(vmin, vmax) else {
        return Ok(Err(RollWhy::NotExact));
    };
    // vertices: 5 per end, in the corners' order
    let mut vertices = Vec::with_capacity(10);
    vertices.extend(e0.corners);
    vertices.extend(e1.corners);
    let (iva0, ivb0) = if va < vb { (0, 4) } else { (4, 0) };
    let edge = |curve: Curve, over: Extent1d, ends: [usize; 2], acc: bool| RegionEdge {
        curve,
        over,
        ends,
        accuracy: acc.then(|| Arc::clone(&record)),
    };
    let seg = |a: usize, b: usize| -> Option<RegionEdge> {
        let (p, q) = (*vertices.get(a)?, *vertices.get(b)?);
        Some(edge(
            Curve::Line(Line::through(p, q).ok()?),
            Extent1d::new(0.0, 1.0)?,
            [a, b],
            false,
        ))
    };
    let mut edges = vec![
        edge(rail_a, run, [0, 5], true),
        edge(rail_b, run, [4, 9], true),
        edge(off_a, run, [1, 6], false),
        edge(off_b, run, [3, 8], false),
        edge(line, run, [2, 7], false),
        edge(Curve::Nurbs(Arc::new(row0)), vs, [iva0, ivb0], true),
        edge(Curve::Nurbs(Arc::new(row1)), vs, [iva0 + 5, ivb0 + 5], true),
    ];
    for k in [0, 5] {
        for (a, b) in [(0, 1), (1, 2), (2, 3), (3, 4)] {
            let Some(s) = seg(k + a, k + b) else {
                return Ok(Err(RollWhy::Section));
            };
            edges.push(s);
        }
    }
    // the ruled faces, each from its v = 0 row to its v = 1 row over the run
    let ruled = |lo: &Curve, hi: &Curve| -> Option<Surface> {
        let deg = r.law.values().len().checked_sub(1)?;
        let pts = |c: &Curve| -> Option<Vec<[f64; 3]>> {
            match c {
                Curve::Nurbs(n) => Some(n.points().to_vec()),
                Curve::Line(_) => {
                    let (p, q) = (c.point(x0), c.point(x1));
                    Some(
                        (0..=deg)
                            .map(|i| {
                                let t = (i as f64) / (deg as f64);
                                let x = p + (q - p) * t;
                                [x.x, x.y, x.z]
                            })
                            .collect(),
                    )
                }
                _ => None,
            }
        };
        let (a, b) = (pts(lo)?, pts(hi)?);
        if a.len() != deg + 1 || b.len() != deg + 1 {
            return None;
        }
        let mut net = Vec::with_capacity(2 * (deg + 1));
        for (p, q) in a.iter().zip(&b) {
            net.push(*p);
            net.push(*q);
        }
        let mut ku = vec![x0; deg + 1];
        ku.extend(std::iter::repeat_n(x1, deg + 1));
        let s = NurbsSurface::new(
            KnotVector::new(deg, ku).ok()?,
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?,
            Net::new(deg + 1, 2, net).ok()?,
            None,
        )
        .ok()?;
        Some(Surface::Nurbs(Arc::new(s)))
    };
    let curve_of = |i: usize| edges.get(i).map(|e| e.curve.clone());
    let (Some(ra), Some(rb), Some(oa), Some(ob), Some(ln)) = (
        curve_of(0),
        curve_of(1),
        curve_of(2),
        curve_of(3),
        curve_of(4),
    ) else {
        return Ok(Err(RollWhy::Section));
    };
    let (Some(fa_s), Some(ga_s), Some(gb_s), Some(fb_s)) = (
        ruled(&ra, &oa),
        ruled(&oa, &ln),
        ruled(&ln, &ob),
        ruled(&ob, &rb),
    ) else {
        return Ok(Err(RollWhy::NotExact));
    };
    let along = |v: f64| {
        Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))
            .ok()
            .map(Curve2::Line)
    };
    let across = |u: f64| {
        Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0))
            .ok()
            .map(Curve2::Line)
    };
    let u = |edge: usize, sense: Sense, pcurve: Option<Curve2>, bound: bool| RegionUse {
        edge,
        sense,
        pcurve,
        bound: bound.then(|| Arc::clone(&record)),
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    // the net's end rows run from rail A's row toward B's when va < vb
    let row_sense = if va < vb { fw } else { rv };
    let flip = |s: Sense| if s == fw { rv } else { fw };
    // segment edges: 7 + 4 k + j for end k, j = 0 (A to stand-off A) .. 3 (stand-off B to B)
    let sg = |k: usize, j: usize| 7 + 4 * k + j;
    let faces = vec![
        // the round: rail A, end row 1 (A to B), rail B back, end row 0 (B to A)
        RegionFace {
            surface: round.clone(),
            uses: vec![
                u(0, fw, along(va), true),
                u(6, row_sense, across(x1), true),
                u(1, rv, along(vb), true),
                u(5, flip(row_sense), across(x0), true),
            ],
        },
        RegionFace {
            surface: fa_s,
            uses: vec![
                u(0, fw, along(0.0), false),
                u(sg(1, 0), fw, across(x1), false),
                u(2, rv, along(1.0), false),
                u(sg(0, 0), rv, across(x0), false),
            ],
        },
        RegionFace {
            surface: ga_s,
            uses: vec![
                u(2, fw, along(0.0), false),
                u(sg(1, 1), fw, across(x1), false),
                u(4, rv, along(1.0), false),
                u(sg(0, 1), rv, across(x0), false),
            ],
        },
        RegionFace {
            surface: gb_s,
            uses: vec![
                u(4, fw, along(0.0), false),
                u(sg(1, 2), fw, across(x1), false),
                u(3, rv, along(1.0), false),
                u(sg(0, 2), rv, across(x0), false),
            ],
        },
        RegionFace {
            surface: fb_s,
            uses: vec![
                u(3, fw, along(0.0), false),
                u(sg(1, 3), fw, across(x1), false),
                u(1, rv, along(1.0), false),
                u(sg(0, 3), rv, across(x0), false),
            ],
        },
    ];
    let mut faces = faces;
    for (k, end) in [&e0, &e1].into_iter().enumerate() {
        let [pa, _, _, _, pb] = end.corners;
        let row = edges.get(5 + k).map(|e| e.curve.clone());
        let Some(row) = row else {
            return Ok(Err(RollWhy::Section));
        };
        let mid = row.point(vs.mid());
        let Some(n) = unit((pb - pa).cross(mid - pa)) else {
            return Ok(Err(RollWhy::Section));
        };
        let Some(frame) = scx_num::frame::Frame::new(pa, n, unit(pb - pa).unwrap_or(r.dir)) else {
            return Ok(Err(RollWhy::Section));
        };
        let plane = scx_surface::Plane::new(frame);
        // A to B along the row, then B back to A by the segments
        faces.push(RegionFace {
            surface: Surface::Plane(plane),
            uses: vec![
                u(5 + k, row_sense, None, true),
                u(sg(k, 3), rv, None, false),
                u(sg(k, 2), rv, None, false),
                u(sg(k, 1), rv, None, false),
                u(sg(k, 0), rv, None, false),
            ],
        });
    }
    let inside = r.start + r.dir * (0.5 * (xc0 + xc1));
    let (long_region, ids) =
        closed_region(&vertices, edges, faces, inside, doc).map_err(CreaseError::Region)?;
    if ids.is_empty() {
        return Err(CreaseError::NoRound);
    }
    // the box between the cut planes, wide of the region's section: each corner where its
    // line along the edge meets the cut plane
    let big = 4.0 * (size * (r.law.largest() / r0).max(1.0) + e);
    let mut corners = Vec::with_capacity(8);
    for (c, n) in cuts {
        for (sb, sw) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            let base = r.start + bis * (sb * big) + w * (sw * big);
            corners.push(base + r.dir * (n.dot(c - base) / n.dot(r.dir)));
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2, 3],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ],
    );
    let slab = swept(budget, cx, |cx| {
        polyhedron(&corners, &rings, cx).map_err(CreaseError::Make)
    })?
    .body;
    let w_body = nested(budget, cx, |cx| {
        boolean(&long_region, &slab, BooleanOp::Intersect, cx).map_err(CreaseError::Boolean)
    })?
    .body;
    let round_face = w_body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .map(scx_brep::Face::id);
    let Some(id) = round_face else {
        return Err(CreaseError::NoRound);
    };
    Ok(Ok((w_body, id)))
}
