// Written for solidcorex. Apache-2.0.
//! The pin's tangent curve pass (`tangent_curves::find_tangent_curves`, the SolidCraft
//! fork's `SmSurfaceIntersector::FindTangentCurves`), for a pair [`intersect`](super::intersect)
//! refuses at a valley or an undecided pair: the curves along which the two surfaces touch.
//!
//! 1. The seeds are the survey's valleys, then the middles of its pairs where the normals may
//!    be parallel ([`Survey::parallel_pairs`]): the pin seeds from the node pairs its interior
//!    search passed over for parallel normals, and from the ends of its marched curves where
//!    the normals are within a degree (here the march runs after the pass, on what is left).
//!    A seed more than a hundredth of the model size from the other surface, or whose normals
//!    are more than 10 degrees apart, is passed over; one on a curve found already too.
//! 2. Each is solved to a contact point ([`Tracer::solve_free`]) and probed for the directions
//!    the contact goes on in ([`Tracer::probe_wide`]: the pin's probe on a circle chosen past
//!    the band where the surfaces are within the coincidence, so that a curve of contacts of
//!    order 4 is told from a coincident patch; row PF1072). One or two directions: a curve
//!    through it, marched both ways ([`Tracer::march`]) until it closes or reaches the rim.
//!    More: a tangent node ([`NodeKind::Tangent`]), each branch marched from it. None: a
//!    touch, or a contact crossing curves meet at. It is a crossing node ([`NodeKind::Crossing`]) where the probe
//!    in the crossing mode ([`Tracer::crossing`]) finds two or more directions not along one
//!    line and the surfaces meet there ([`Tracer::meets`]).
//! 3. Where two curves come within the node reach of each other away from a node, the contact
//!    solved there is a node too (its seed came after theirs); curves are cut at the nodes they
//!    pass through ([`split`]).
//! 4. The crossing branches through each crossing node (and through the node in another
//!    parameter chart, where a surface's corner is at the same point) are marched in the
//!    crossing mode both ways, on through the nodes they meet, which are added; a direction
//!    whose probe point is on a curve found already is passed over. They are cut at the
//!    crossing nodes.
//! 5. Each curve's spans are refined, up to 12 passes, until the cubic Hermite's middle is
//!    within half the coincidence of a contact solved on the plane across it, in space and on
//!    both surfaces.
//! 6. The rest of the pair is the survey's, away from the pieces the curves run through
//!    ([`Candidates::leave_found`](super::Candidates::leave_found)); a touch of it on a curve
//!    is that curve's (the pin drops the points along a tangent curve). Its nodes follow the
//!    pass's.
//!
//! There is no answer, and the refusal stands, where a valley is on no curve, where a curve
//! ends inside both extents away from a node, where the rest refuses, and where a curve of
//! the rest runs along a traced one. A tangent curve's certificate is to the surfaces, a
//! crossing branch's to the intersection. The pin's reconciliation with its marcher's curves
//! (`covers`, `covers_crossing` and the replacement of the curves along a traced one) has no
//! counterpart: the pass runs where `intersect` refused, before the rest is surveyed. The
//! answer is sampled and owes [`Owed::TangentTrace`].

pub(super) mod tracer;

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use self::tracer::{Contact, Tracer, near_poly, poly_distance, tangents, uv_velocity};
use super::loops::Survey;
use super::march::{Rule, Through, hermite_branch, span_length};
use super::rim_curves::{CurveBoxes, on_branch, runs_near};
use super::rims::Cut;
use super::traced::{Certificate, CurveBound, End, Ends, Node, NodeKind, OnSurface, Rim, Traced};
use super::{key, surveyed};
use crate::error::SsiError;

/// A traced curve (the pin's `NewCurve`).
pub(super) struct Run {
    pub(super) pts: Vec<Contact>,
    pub(super) closed: bool,
    /// The second normal's orientation relative to the first along it.
    pub(super) sign: f64,
    /// A crossing branch (else a tangent curve).
    pub(super) cross: bool,
    /// The node each end meets, if any (an index into the pass's nodes).
    pub(super) ends: [Option<usize>; 2],
}

/// Where `s[0]` over `e[0]` meets `s[1]` over `e[1]`, from the tangent curve pass first (module
/// docs), asked under `proofs`. `None` where this gives no answer. Either order of the operands gives the same bits.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn trace(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Traced, Owed)>, SsiError> {
    let swap = key(b, be) < key(a, ae);
    let [acc_a, acc_b] = acc;
    let (s, e, acc) = if swap {
        ([b, a], [be, ae], [acc_b, acc_a])
    } else {
        ([a, b], [ae, be], acc)
    };
    match answer(s, e, acc, res, (swap, proofs), budget, stop) {
        Ok(t) => Ok(Some((t, Owed::TangentTrace))),
        Err(Cut::Undecided) => Ok(None),
        Err(Cut::End(e)) => Err(e),
    }
}

/// Budget and stop pass; any other refusal is no answer here.
fn cut(e: SsiError) -> Cut {
    match e {
        SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
        _ => Cut::Undecided,
    }
}

/// The answer in the operands' order `s` (the caller's the other way round with `swap`).
fn answer(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    (swap, proofs): (bool, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, Cut> {
    let ([a, b], [ae, be]) = (s, e);
    let mut survey = Survey::new(a, ae, b, be, acc, res, budget, stop).map_err(cut)?;
    let valleys = survey.valleys(budget, stop).map_err(cut)?;
    let found = survey.candidates();
    let tol = found.tolerance();
    // The pin's model size: the smaller of the two surfaces' top boxes' diagonals.
    let size = match (found.piece_of_a(*ae), found.piece_of_b(*be)) {
        (Some(pa), Some(pb)) => pa.bbox.size().length().min(pb.bbox.size().length()),
        _ => return Err(Cut::Undecided),
    };
    if !(size > 0.0 && size.is_finite()) {
        return Err(Cut::Undecided);
    }
    let mut tr = Tracer::new(s, [*ae, *be], tol, size);
    // The valleys first, then the middles of the pairs where the normals may be parallel,
    // then those pairs again, each seeded as the pin's node pair is, by a point of each
    // surface near the other: the feet on both pieces of the middle of the box the two
    // pieces share (PF52, #24174 and #24307 on fitted nets: the middles of long pieces' uv
    // windows lie millimetres apart, past the pin's hundredth of the model size, and every
    // seed was passed over). All seeds are decided up front; a foot seed on a curve already
    // traced is passed over as any seed is. A pair whose middle has no foot on a piece adds
    // no second seed.
    // perf: two inversions per parallel pair, and the seeds they add (PF52 slice report).
    let mut seeds: Vec<[f64; 4]> = valleys
        .iter()
        .map(|c| c.uv)
        .chain(
            survey
                .parallel_pairs()
                .map(|p| [p.a.uv.mid(), p.b.uv.mid()]),
        )
        .map(|[p, q]| [p.x, p.y, q.x, q.y])
        .collect();
    for p in survey.parallel_pairs() {
        let mid = p.region().mid();
        let mut foot = |s: &Surface, uv: &Extent2d| {
            s.invert(mid, None, Some(uv), budget, stop)
                .ok()
                .map(|i| i.into_foot().at)
        };
        if let (Some(fa), Some(fb)) = (foot(a, &p.a.uv), foot(b, &p.b.uv)) {
            seeds.push([fa.x, fa.y, fb.x, fb.y]);
        }
    }
    let (runs, mut nodes, crossings) = runs(&mut tr, &seeds, tol, size, budget, stop)?;
    let reach = node_reach(tol, size);
    let mut runs = split_at_nodes(&tr, runs, &mut nodes, reach, budget, stop)?;
    let (cross_runs, cross_nodes) =
        crossing_branches(&tr, crossings, e, &runs, size, budget, stop)?;
    // The crossing nodes follow the tangent ones.
    let shift = nodes.len();
    let mut branches = cross_runs;
    for (k, n) in cross_nodes.iter().enumerate() {
        branches = branches
            .into_iter()
            .flat_map(|r| split(r, shift + k, n, reach))
            .collect();
    }
    runs.extend(branches);
    // Every valley is on a curve the pass traced.
    for c in &valleys {
        if !runs.iter().any(|r| near_poly(c.point, &r.pts, reach)) {
            return Err(Cut::Undecided);
        }
    }
    let node = |c: &Contact, kind| {
        let [p, q] = c.uv();
        Node {
            point: c.p,
            uv: if swap { [q, p] } else { [p, q] },
            kind,
            owed: None,
        }
    };
    let mut out = Traced {
        nodes: (nodes.iter().map(|c| node(c, NodeKind::Tangent)))
            .chain(cross_nodes.iter().map(|c| node(c, NodeKind::Crossing)))
            .collect(),
        ..Traced::default()
    };
    let crossing = tr.crossing();
    for mut r in runs {
        tr.sign = r.sign;
        let tr = if r.cross { &crossing } else { &tr };
        let Some(bound) = refine(tr, &mut r, tol, budget, stop)? else {
            return Err(Cut::Undecided);
        };
        let length: f64 = r
            .pts
            .windows(2)
            .map(|w| match w {
                [p, q] => (q.p - p.p).length(),
                _ => 0.0,
            })
            .sum();
        // The pin's: a curve shorter than ten tolerances is none.
        if length < 10.0 * tol {
            continue;
        }
        out.branches.push(branch(tr, &r, e, bound, swap)?);
    }
    // The rest: the survey's, away from the pieces the curves run through.
    let lines: Vec<(Curve, Extent1d)> = out
        .branches
        .iter()
        .filter_map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            Some((Curve::Nurbs(Arc::clone(&b.curve)), Extent1d::new(lo, hi)?))
        })
        .collect();
    if lines.len() != out.branches.len() {
        return Err(Cut::Undecided);
    }
    // Each line's boxes kept across the pairs (row PF3829, as `rim_curves`' search keeps them,
    // PF3239): every pair halved the same ranges of the same lines again, and those boxes were
    // about half of a slanted rod's screw (`Curve::enclose_over`). A box is a function of the
    // line and the range's bits alone, so each decision is the one made afresh.
    let mut kept: Vec<(CurveBoxes<'_>, Extent1d)> = lines
        .iter()
        .map(|(c, over)| (CurveBoxes::new(c), *over))
        .collect();
    let mut met =
        |pair: &super::pieces::PiecePair, _flat: bool, budget: &mut Budget, stop: &Stop| {
            let at = pair.region();
            for (c, over) in &mut kept {
                if runs_near(c, *over, &at, tol, budget, stop)?.is_some() {
                    return Ok(true);
                }
            }
            Ok(false)
        };
    survey
        .candidates_mut()
        .leave_found(&mut met, budget, stop)
        .map_err(cut)?;
    let rest = surveyed(
        a,
        ae,
        b,
        be,
        &survey,
        swap,
        super::Near::default(),
        None,
        None,
        Rule::CERTIFIED.under(proofs),
        budget,
        stop,
    )
    .map_err(cut)?;
    for r in &rest.branches {
        let (lo, hi) = r.curve.knot_vector().ends();
        let mid = Curve::Nurbs(Arc::clone(&r.curve)).point(0.5 * (lo + hi));
        if on_branch(mid, &out.branches, tol, budget, stop)? {
            return Err(Cut::Undecided);
        }
    }
    for kind in rest.debts() {
        out.owe(kind);
    }
    let mut touches = Vec::with_capacity(rest.touches.len());
    for t in rest.touches {
        if !on_branch(t.point, &out.branches, reach, budget, stop)? {
            touches.push(t);
        }
    }
    // The rest's nodes follow the pass's.
    let shift = out.nodes.len();
    out.branches.extend(rest.branches.into_iter().map(|mut b| {
        if let Ends::Open { start, end } = &mut b.ends {
            for e in [start, end] {
                if let End::Node(i) = e {
                    *i += shift;
                }
            }
        }
        b
    }));
    out.nodes.extend(rest.nodes);
    out.touches = touches;
    out.coincident = rest.coincident;
    out.by_fits |= rest.by_fits;
    Ok(out)
}

/// How far apart two contact points may lie and be one contact, and a contact from a curve
/// and lie on it (the pin's `node_reach`, its `near_tol`): a hundred tolerances or `1e-4` of
/// the model size, the larger.
fn node_reach(tol: f64, size: f64) -> f64 {
    (100.0 * tol).max(1e-4 * size)
}

/// Whether every direction of `dirs` is within 30 degrees (a probe cluster's width) of one
/// line: one curve passing through, not branches meeting (the pin's `along_one_line`). Two
/// branches crossing at under 30 degrees read as one.
fn along_one_line(dirs: &[Vec3]) -> bool {
    let cos30 = fmath::cosd(30.0);
    dirs.first()
        .is_none_or(|&d0| dirs.iter().all(|d| d.dot(d0).abs() > cos30))
}

/// A crossing node and the directions its branches leave it in.
type Crossing = (Contact, Vec<Vec3>);

/// What the seeds give: the tangent curves, the tangent nodes, and the crossing nodes.
type Seeded = (Vec<Run>, Vec<Contact>, Vec<Crossing>);

/// The curves traced from `seeds` (the seed loop of the pin's `find_tangent_curves`): the
/// tangent curves, the tangent nodes, and the crossing nodes with their directions.
fn runs(
    tr: &mut Tracer<'_>,
    seeds: &[[f64; 4]],
    tol: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Seeded, Cut> {
    let reach = node_reach(tol, size);
    let mut runs: Vec<Run> = Vec::new();
    let mut nodes: Vec<Contact> = Vec::new();
    let mut crossings: Vec<Crossing> = Vec::new();
    let mut contacts: Vec<Point3> = Vec::new();
    for &x in seeds {
        budget.charge(1).map_err(|e| Cut::End(e.into()))?;
        stop.check().map_err(|e| Cut::End(e.into()))?;
        let [u, v, s, t] = x;
        let (ua, ub) = (Point2::new(u, v), Point2::new(s, t));
        let (Some(e1), Some(e2)) = (tr.eval(0, ua), tr.eval(1, ub)) else {
            continue;
        };
        // The pin's: a hundredth of the model size, normals within 10 degrees.
        if (e1.p - e2.p).length() > 0.01 * size {
            continue;
        }
        let cos = e1.n.dot(e2.n);
        if cos.abs() < fmath::cosd(10.0) {
            continue;
        }
        tr.sign = if cos < 0.0 { -1.0 } else { 1.0 };
        let mid = e1.p + (e2.p - e1.p) * 0.5;
        if runs.iter().any(|r| near_poly(mid, &r.pts, reach)) {
            continue;
        }
        let Some(p) = tr.solve_free(x) else {
            continue;
        };
        if runs.iter().any(|r| near_poly(p.p, &r.pts, reach))
            || contacts.iter().any(|&c| (c - p.p).length() < reach)
        {
            continue;
        }
        contacts.push(p.p);
        // `None`: the surfaces coincide about `p`, which is no tangent curve; seeds elsewhere
        // may still give one. No direction: a touch, or a contact crossing branches meet at.
        let Some(dirs) = tr.probe_wide(&p) else {
            continue;
        };
        let (d0, d1) = match dirs.as_slice() {
            [] => {
                let cr = tr.crossing();
                if let Some(cross) = cr.probe(&p)
                    && cross.len() >= 2
                    && !crossings.iter().any(|(n, _)| (n.p - p.p).length() < reach)
                    && !along_one_line(&cross)
                    && cr.meets(&p.x) != Some(false)
                {
                    crossings.push((p, cross));
                }
                continue;
            }
            [d] => (*d, -*d),
            [d, e] => (*d, *e),
            // A node of several tangent branches: each is traced from it.
            _ => {
                let k = nodes.len();
                nodes.push(p);
                for &d in &dirs {
                    let (fwd, _) = tr.march(&p, d, &p, None, budget, stop).map_err(Cut::End)?;
                    if fwd.len() < 2 {
                        continue;
                    }
                    let mut pts = vec![p];
                    pts.extend(fwd);
                    runs.push(Run {
                        pts,
                        closed: false,
                        sign: tr.sign,
                        cross: false,
                        ends: [Some(k), None],
                    });
                }
                continue;
            }
        };
        let (fwd, closed) = tr.march(&p, d0, &p, None, budget, stop).map_err(Cut::End)?;
        let bwd = if closed {
            Vec::new()
        } else {
            tr.march(&p, d1, &p, None, budget, stop)
                .map_err(Cut::End)?
                .0
        };
        let mut pts: Vec<Contact> = bwd.into_iter().rev().collect();
        pts.push(p);
        pts.extend(fwd);
        if pts.len() < 3 {
            continue;
        }
        runs.push(Run {
            pts,
            closed,
            sign: tr.sign,
            cross: false,
            ends: [None; 2],
        });
    }
    Ok((runs, nodes, crossings))
}

/// The crossing branches through the crossing nodes `crossings` (the node loop of the pin's
/// `find_tangent_curves`, at most 50 nodes), and the nodes, those the marches met added.
/// Each node is also taken in the other parameter charts that reach it: a corner of an
/// extent whose point is within ten tolerances of the node. A direction whose probe point
/// lies within a twentieth of the probe's radius of a curve traced already (`tangent` or a
/// branch) is passed over; the rest are marched both ways, backwards along the direction
/// most opposite within 45 degrees.
fn crossing_branches(
    tr: &Tracer<'_>,
    crossings: Vec<Crossing>,
    e: [&Extent2d; 2],
    tangent: &[Run],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Run>, Vec<Contact>), Cut> {
    let tr = tr.crossing();
    let (mut nodes, mut node_dirs): (Vec<Contact>, Vec<Vec<Vec3>>) = crossings.into_iter().unzip();
    let probe_r = 2e-3 * size;
    let mut out: Vec<Run> = Vec::new();
    let cos45 = fmath::cosd(45.0);
    let mut i = 0;
    // The pin's: at most 50 nodes.
    while i < nodes.len() && i < 50 {
        budget.charge(1).map_err(|e| Cut::End(e.into()))?;
        stop.check().map_err(|e| Cut::End(e.into()))?;
        let Some(&node) = nodes.get(i) else { break };
        if i >= node_dirs.len() {
            node_dirs.push(tr.probe(&node).unwrap_or_default());
        }
        for (ic, n) in charts(&tr, &node, e).into_iter().enumerate() {
            let dirs = if ic == 0 {
                node_dirs.get(i).cloned().unwrap_or_default()
            } else {
                tr.probe(&n).unwrap_or_default()
            };
            for &dir in &dirs {
                let pr = n.p + dir * probe_r;
                let traced =
                    |r: &Run| poly_distance(pr, &r.pts).is_some_and(|(d, ..)| d < 0.05 * probe_r);
                if tangent.iter().chain(&out).any(traced) {
                    continue;
                }
                let (fwd, closed) = tr
                    .march(&n, dir, &n, Some(&mut nodes), budget, stop)
                    .map_err(Cut::End)?;
                let back = (!closed)
                    .then(|| {
                        dirs.iter()
                            .filter(|d| -d.dot(dir) > cos45)
                            .max_by(|a, b| (-a.dot(dir)).total_cmp(&-b.dot(dir)))
                    })
                    .flatten();
                let bwd = match back {
                    Some(&bd) => {
                        tr.march(&n, bd, &n, Some(&mut nodes), budget, stop)
                            .map_err(Cut::End)?
                            .0
                    }
                    None => Vec::new(),
                };
                if fwd.is_empty() && bwd.is_empty() {
                    continue;
                }
                let mut pts: Vec<Contact> = bwd.into_iter().rev().collect();
                pts.push(n);
                pts.extend(fwd);
                out.push(Run {
                    pts,
                    closed,
                    sign: 1.0,
                    cross: true,
                    ends: [None; 2],
                });
            }
        }
        i += 1;
    }
    Ok((out, nodes))
}

/// `node` and the same point in the other parameter charts: each corner of an extent whose
/// point is within ten tolerances of the node, paired with the other surface's own uv or its
/// corners, where the two points are within ten tolerances (the pin's; a folded or collapsed
/// side maps corners to one point).
fn charts(tr: &Tracer<'_>, node: &Contact, e: [&Extent2d; 2]) -> Vec<Contact> {
    let tol = tr.tol();
    let own = node.uv();
    let alt: Vec<Vec<Point2>> = (0..2)
        .map(|k| {
            let (Some(ext), Some(&o)) = (e.get(k), own.get(k)) else {
                return Vec::new();
            };
            let (lo, hi) = (ext.min(), ext.max());
            let corners = [lo, hi, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)];
            let near = |c: &Point2| {
                c.distance(o) >= 1e-9 * (1.0 + ext.max_dimension())
                    && tr
                        .eval(k, *c)
                        .is_some_and(|ec| (ec.p - node.p).length() < 10.0 * tol)
            };
            std::iter::once(o)
                .chain(corners.into_iter().filter(near))
                .collect()
        })
        .collect();
    let mut out = vec![*node];
    let (Some(a), Some(b)) = (alt.first(), alt.get(1)) else {
        return out;
    };
    for (ia, pa) in a.iter().enumerate() {
        for (ib, pb) in b.iter().enumerate() {
            if ia == 0 && ib == 0 {
                continue;
            }
            let (Some(ea), Some(eb)) = (tr.eval(0, *pa), tr.eval(1, *pb)) else {
                continue;
            };
            let gap = (ea.p - eb.p).length();
            if gap < 10.0 * tol {
                out.push(Contact {
                    x: [pa.x, pa.y, pb.x, pb.y],
                    p: ea.p + (eb.p - ea.p) * 0.5,
                    n: [ea.n, eb.n],
                    gap,
                });
            }
        }
    }
    out
}

/// `runs` split at the nodes they pass through. Where two runs come within `reach` of each
/// other away from a node, their tangent branches meet there (a contact whose node seed came
/// after the seeds of the runs through it): the contact solved there is a node too. A run
/// through a node ends at it on both sides; one that ends within `reach` of a node ends there.
fn split_at_nodes(
    tr: &Tracer<'_>,
    runs: Vec<Run>,
    nodes: &mut Vec<Contact>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, Cut> {
    for (i, r) in runs.iter().enumerate() {
        for s in runs.iter().skip(i + 1) {
            budget.charge(1).map_err(|e| Cut::End(e.into()))?;
            stop.check().map_err(|e| Cut::End(e.into()))?;
            let Some((d, a, b)) = closest(&r.pts, &s.pts) else {
                continue;
            };
            if d >= reach || nodes.iter().any(|n| (n.p - a.p).length() < reach) {
                continue;
            }
            let mut x = [0.0; 4];
            for ((g, &p), &q) in x.iter_mut().zip(&a.x).zip(&b.x) {
                *g = 0.5 * (p + q);
            }
            nodes.push(tr.solve_free(x).ok_or(Cut::Undecided)?);
        }
    }
    let mut out = runs;
    for (k, n) in nodes.iter().enumerate() {
        let mut next = Vec::with_capacity(out.len());
        for r in out {
            next.extend(split(r, k, n, reach));
        }
        out = next;
    }
    Ok(out)
}

/// The least distance between the points of `p` and the polyline of `q`, with the point of
/// `p` and the nearer end of the segment of `q` it is nearest.
fn closest<'r>(p: &'r [Contact], q: &'r [Contact]) -> Option<(f64, &'r Contact, &'r Contact)> {
    p.iter()
        .filter_map(|a| {
            let (d, i, t) = poly_distance(a.p, q)?;
            Some((d, a, q.get(if t > 0.5 { i + 1 } else { i })?))
        })
        .min_by(|x, y| x.0.total_cmp(&y.0))
}

/// `r` cut at node `k` (the contact `n`): its points within `reach` of `n` give way to `n`
/// itself, which ends the pieces on either side. A closed run becomes one open run from the
/// node round to it. `r` as it is where it does not come within `reach`.
pub(super) fn split(r: Run, k: usize, n: &Contact, reach: f64) -> Vec<Run> {
    let near = |c: &Contact| (c.p - n.p).length() < reach;
    if !r.pts.iter().any(near) {
        return vec![r];
    }
    let Run {
        pts,
        closed,
        sign,
        cross,
        ends,
    } = r;
    let first_far = pts.first().is_some_and(|c| !near(c));
    let last_far = pts.last().is_some_and(|c| !near(c));
    // The stretches of points away from the node, in order.
    let mut parts: Vec<Vec<Contact>> = vec![Vec::new()];
    for c in pts {
        if near(&c) {
            if parts.last().is_some_and(|p| !p.is_empty()) {
                parts.push(Vec::new());
            }
        } else if let Some(p) = parts.last_mut() {
            p.push(c);
        }
    }
    parts.retain(|p| !p.is_empty());
    if closed && first_far && last_far && parts.len() > 1 {
        // The stretch across the closing point is one.
        let head = parts.remove(0);
        if let Some(tail) = parts.last_mut() {
            tail.extend(head);
        }
    }
    let count = parts.len();
    parts
        .into_iter()
        .enumerate()
        .map(|(i, mid)| {
            // A stretch ends at the node on a side where points near it were cut.
            let at_start = i > 0 || !first_far || closed;
            let at_end = i + 1 < count || !last_far || closed;
            let mut pts = Vec::with_capacity(mid.len() + 2);
            if at_start {
                pts.push(*n);
            }
            pts.extend(mid);
            if at_end {
                pts.push(*n);
            }
            Run {
                pts,
                closed: false,
                sign,
                cross,
                ends: [
                    if at_start { Some(k) } else { ends[0] },
                    if at_end { Some(k) } else { ends[1] },
                ],
            }
        })
        .filter(|r| r.pts.len() >= 3)
        .collect()
}

/// The middle of span `i` of `r` against the contact solved on the plane across it: the
/// contact and the largest distance from it of the cubic Hermite's middle, in space and on
/// each surface (the span the branch is built with: `span_length`'s parameter). `None` where
/// the span is not tested (shorter than ten tolerances, or no contact near its middle).
fn span_middle(
    tr: &Tracer<'_>,
    r: &Run,
    tan: &[Vec3],
    fd: &[[f64; 4]],
    i: usize,
    tol: f64,
) -> Option<(Contact, f64)> {
    let (a, b) = (r.pts.get(i)?, r.pts.get(i + 1)?);
    let (ta, tb) = (*tan.get(i)?, *tan.get(i + 1)?);
    let chord = (b.p - a.p).length();
    // The pin's: spans shorter than ten tolerances are not refined.
    if chord < 10.0 * tol {
        return None;
    }
    let h = span_length(a.p, ta, b.p, tb);
    let hm = a.p + (b.p - a.p) * 0.5 + (ta - tb) * (h / 8.0);
    let t = (b.p - a.p) * (1.0 / chord);
    let [a0, a1, a2, a3] = a.x;
    let [b0, b1, b2, b3] = b.x;
    let xg = [
        0.5 * (a0 + b0),
        0.5 * (a1 + b1),
        0.5 * (a2 + b2),
        0.5 * (a3 + b3),
    ];
    let q = tr.solve_on_plane(xg, hm, t)?;
    // The pin's: a contact more than a quarter of the span from the middle is not its.
    if (q.p - hm).length() > 0.25 * chord {
        return None;
    }
    let mut err = (q.p - hm).length();
    let (va, vb) = (
        uv_velocity(tr, &r.pts, tan, fd, i)?,
        uv_velocity(tr, &r.pts, tan, fd, i + 1)?,
    );
    let (ua, ub) = (a.uv(), b.uv());
    for k in 0..2 {
        let (Some(&p), Some(&q2), Some(&dp), Some(&dq)) =
            (ua.get(k), ub.get(k), va.get(k), vb.get(k))
        else {
            continue;
        };
        let um = p + (q2 - p) * 0.5 + (dp - dq) * (h / 8.0);
        if let Some(em) = tr.eval(k, um) {
            err = err.max((em.p - q.p).length());
        }
    }
    Some((q, err))
}

/// The pin's refinement of a curve's spans (up to 12 passes, 6000 points): a span whose
/// middle is more than half the tolerance from the contact there gets that contact as a
/// vertex. The largest distance of a tested middle, and of a vertex's two surface points, in
/// the last pass: what the curve is sampled to be within of both surfaces. `None` where
/// no curve is left.
fn refine(
    tr: &Tracer<'_>,
    r: &mut Run,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Cut> {
    let mut worst = 0.0_f64;
    for pass in 0..=12 {
        stop.check().map_err(|e| Cut::End(e.into()))?;
        let Some((tan, fd)) = tangents(&r.pts, r.closed) else {
            return Ok(None);
        };
        // The 13th pass only measures what the 12th left.
        let split = pass < 12;
        let mut refined: Vec<Contact> = Vec::with_capacity(r.pts.len());
        let mut inserted = false;
        worst = 0.0;
        for i in 0..r.pts.len().saturating_sub(1) {
            budget.charge(1).map_err(|e| Cut::End(e.into()))?;
            let Some(&a) = r.pts.get(i) else { break };
            refined.push(a);
            let Some((q, err)) = span_middle(tr, r, &tan, &fd, i, tol) else {
                continue;
            };
            if err <= 0.5 * tol || !split || r.pts.len() + refined.len() > 6000 {
                worst = worst.max(err);
                continue;
            }
            refined.push(q);
            inserted = true;
        }
        if let Some(&last) = r.pts.last() {
            refined.push(last);
        }
        r.pts = refined;
        if !inserted {
            break;
        }
    }
    let gaps = r.pts.iter().fold(0.0_f64, |m, p| m.max(p.gap));
    Ok(Some(worst.max(gaps)))
}

/// Which extent's rim the point `x` is on, in the operands' order.
fn rim_at(tr_e: [&Extent2d; 2], c: &Contact) -> Option<Rim> {
    let on = |e: &Extent2d, uv| {
        e.is_point_on_boundary(uv, EFF_ZERO_SQRT * e.max_dimension())
            .0
    };
    let [ua, ub] = c.uv();
    match (on(tr_e[0], ua), on(tr_e[1], ub)) {
        (true, true) => Some(Rim::Both),
        (true, false) => Some(Rim::A),
        (false, true) => Some(Rim::B),
        (false, false) => None,
    }
}

/// A traced curve as a branch: the cubic Hermite through its points with their tangents and
/// uv velocities, sampled within `bound` of both surfaces.
fn branch(
    tr: &Tracer<'_>,
    r: &Run,
    e: [&Extent2d; 2],
    bound: f64,
    swap: bool,
) -> Result<super::traced::Branch, Cut> {
    let (tan, fd) = tangents(&r.pts, r.closed).ok_or(Cut::Undecided)?;
    let mut pts: Vec<Through> = Vec::with_capacity(r.pts.len());
    for (i, (c, &t)) in r.pts.iter().zip(&tan).enumerate() {
        let vel = uv_velocity(tr, &r.pts, &tan, &fd, i).ok_or(Cut::Undecided)?;
        pts.push((c.p, c.uv(), t, vel));
    }
    let ends = if r.closed {
        [End::Rim(Rim::Both); 2]
    } else {
        let (Some(first), Some(last)) = (r.pts.first(), r.pts.last()) else {
            return Err(Cut::Undecided);
        };
        let end = |node: Option<usize>, c: &Contact| match node {
            Some(k) => Some(End::Node(k)),
            None => rim_at(e, c).map(End::Rim),
        };
        let [n0, n1] = r.ends;
        [
            end(n0, first).ok_or(Cut::Undecided)?,
            end(n1, last).ok_or(Cut::Undecided)?,
        ]
    };
    let within = Length::from_mm(bound);
    let certificate = Certificate {
        curve: if r.cross {
            CurveBound::ToIntersection(within)
        } else {
            CurveBound::ToSurfaces(within)
        },
        on_surface: [OnSurface::Within(within); 2],
        away: None,
        definitions: None,
        walls: None,
        read: None,
        displaced: false,
        at_cut: false,
        stretch: None,
    };
    let b = hermite_branch(&pts, ends, r.closed, certificate, swap).map_err(cut)?;
    debug_assert_eq!(r.closed, b.ends == Ends::Closed);
    Ok(b)
}
