// Written for solidcorex. Apache-2.0.
//! One removal, one record (`PF8416`): which of the removals read apart are one that another
//! record holds. A record holds another only where it is on the same two faces, or on what they
//! run on into across edges that only part their surface ([`crate::mouth::sheet`]), and its
//! bound is proved to reach round the whole of what the other removed. Anything less keeps
//! both: a second record of one removal only widens the bound, a dropped one loses it.

use core::f64::consts::PI;

use scx_brep::{EdgeShape, FaceId};
use scx_num::cert::EdgeEnd;
use scx_num::certified::gamma;
use scx_num::vector3d::Point3;

use crate::faceface::DipLens;
use crate::geom::{Operands, Side};
use crate::points::EndCut;
use crate::weld::Weld;
use crate::{BooleanDefect, BooleanError};

/// A neck a union left out ([`crate::weld::Welded::Held`]), however many faces it is read on.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Neck {
    /// The pairs of faces it is read on, `a`'s then `b`'s: the parts of one sheet a side.
    pub(crate) pairs: Vec<[FaceId; 2]>,
    /// The touch.
    pub(crate) at: Point3,
    /// Every band read lies within this of [`Neck::at`].
    pub(crate) radius: f64,
    /// A bound on the area of them all, as [`Weld::area`]'s.
    pub(crate) area: f64,
}

/// Whether the faces of `p` and `q` are one sheet on each side.
fn one_sheet(ops: Operands<'_>, p: [FaceId; 2], q: [FaceId; 2]) -> Result<bool, BooleanError> {
    for ((side, f), g) in [Side::A, Side::B].into_iter().zip(p).zip(q) {
        if f == g {
            continue;
        }
        let body = ops.of(side);
        let face = body
            .face(f)
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        if !crate::mouth::sheet(body, face)?.iter().any(|s| s.id() == g) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The cuts of `cuts` neither a weld nor a held neck (`closed`) holds.
///
/// # Errors
///
/// As [`crate::mouth::sheet`].
// perf: nothing where no edge's end lost a sliver or nothing was welded or held.
pub(crate) fn unheld_cuts(
    ops: Operands<'_>,
    cuts: Vec<EndCut>,
    closed: [&[Weld]; 2],
) -> Result<Vec<EndCut>, BooleanError> {
    let mut out = Vec::with_capacity(cuts.len());
    'cuts: for cut in cuts {
        for w in closed.into_iter().flatten() {
            if holds(ops, w, &cut)? {
                continue 'cuts;
            }
        }
        out.push(cut);
    }
    Ok(out)
}

/// Whether what `w` closed holds the sliver `cut`: each face along the edge, with each
/// face the sliver was read against, is on the sheets of one of its pairs, and the edge from the farthest
/// crossing to its end lies, whole, a zone (more than the sliver's width) inside its band.
fn holds(ops: Operands<'_>, w: &Weld, cut: &EndCut) -> Result<bool, BooleanError> {
    let body = ops.of(cut.side);
    let (Some(edge), Some(vertex)) = (body.edge(cut.edge), body.vertex(cut.vertex)) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    if !interval.contains_value(cut.t, 0.0) {
        return Ok(false);
    }
    let (lo, hi) = match cut.end {
        EdgeEnd::Start => (interval.min(), cut.t),
        EdgeEnd::End => (cut.t, interval.max()),
    };
    // The far corner of the stretch's proved box, not its ends: a curve bulges between them.
    let b = curve.enclose_tight_over(lo, hi);
    let far = |v: scx_num::interval::Ivl, c: f64| (v.lo - c).abs().max((v.hi - c).abs());
    let corner = Point3::new(far(b.x, w.at.x), far(b.y, w.at.y), far(b.z, w.at.z));
    let zone = ops.a.resolution().zone().mm();
    // A NaN or an unbounded distance is not inside.
    let inside = |d: f64| d * (1.0 + gamma(8)) + zone <= w.radius;
    let end = vertex.point();
    let mut ends = cut.at.iter().chain([&end]);
    if !inside(corner.distance(Point3::ORIGIN))
        || !ends.all(|p| inside(p.distance(w.at)))
        || cut.faces.is_empty()
    {
        return Ok(false);
    }
    for f in edge.fins() {
        for &g in &cut.faces {
            let read = match cut.side {
                Side::A => [f.face, g],
                Side::B => [g, f.face],
            };
            let mut held = false;
            for pair in w.pairs() {
                held = held || one_sheet(ops, pair, read)?;
            }
            if !held {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The held necks `held`, one for each place: those on one sheet a side whose touches are
/// within a zone of each other are one, with a bound about one of them that holds every band.
/// The same necks in whatever order they were found.
///
/// # Errors
///
/// As [`crate::mouth::sheet`].
pub(crate) fn necks(ops: Operands<'_>, held: &[Weld]) -> Result<Vec<Neck>, BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let mut groups: Vec<Vec<&Weld>> = Vec::new();
    for w in held {
        let mut one = vec![w];
        let mut apart = Vec::with_capacity(groups.len());
        for g in groups {
            let mut same = false;
            for v in &g {
                same = same || v.at.distance(w.at) <= zone && one_sheet(ops, v.faces, w.faces)?;
            }
            if same {
                one.extend(g);
            } else {
                apart.push(g);
            }
        }
        apart.push(one);
        groups = apart;
    }
    let mut out: Vec<Neck> = groups
        .into_iter()
        .filter_map(|mut g| {
            g.sort_by_key(|w| w.faces);
            let first = *g.first()?;
            let radius = g
                .iter()
                .map(|w| first.at.distance(w.at) + w.radius + w.rounding)
                .fold(0.0, f64::max);
            // [`Weld::area`], for a point within `first.depth` of its feet on both faces.
            let r = radius + first.depth.abs();
            Some(Neck {
                pairs: g.iter().map(|w| w.faces).collect(),
                at: first.at,
                radius,
                area: PI * r * r * (1.0 + gamma(12)),
            })
        })
        .collect();
    out.sort_by(|p, q| p.pairs.cmp(&q.pairs));
    Ok(out)
}

/// Whether one of `necks` holds the lens `dip`: on its sheets, the lens's ball inside its bound.
///
/// # Errors
///
/// As [`crate::mouth::sheet`].
pub(crate) fn dip_held(
    ops: Operands<'_>,
    necks: &[Neck],
    dip: &DipLens,
) -> Result<bool, BooleanError> {
    for n in necks {
        if let Some(&pair) = n.pairs.first()
            && (dip.at.distance(n.at) + dip.gap) * (1.0 + gamma(8)) <= n.radius
            && one_sheet(ops, pair, dip.faces)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}
