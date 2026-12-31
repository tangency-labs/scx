// Written for solidcorex. Apache-2.0.
//! The lab's loft (PF6126, [`scx_lab::loft`]) on the pin, by SolidCraft's pin route: each
//! profile's pieces ([`scx_lab::taper::Profile::pieces`], the same points scx gets) as the
//! segments of a section on its frame's plane, the halves of a split side one drawn curve, the
//! sections matched as the loft's walls are built through them
//! (`solidcore_ops::sweep::match_loft_section_runs`: a circle against a square is cut at the
//! square's corners, a smooth vertex inside a drawn curve pairs with no feature), each matched segment placed as a sweep curve
//! (`solidcore_ops::sweep::Curve::from_seg2`) and the sections lofted by
//! `solidcore_ops::sweep::loft_leaving` (degree 1: two sections, capped) with each end's angle
//! (radians) and strength, or by `solidcore_ops::sweep::loft` where both ends are free.
//! Sections the pin cannot match are refused (SolidCraft then re-splits them evenly; the lab
//! does not). The pin has no limit on how far the walls swell ([`Loft::limited`]): it builds the
//! loft as asked whether or not one is set. Built in world coordinates: the caller's placement is the identity.

use scx_lab::loft::Loft;
use scx_lab::taper::{Piece, Profile};
use scx_num::frame::Frame;
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::{Curve, LoftLeave, LoftSection};
use solidcore_record::vec::{Vec2, Vec3};
use solidcore_record::{Plane, Seg2};

/// The most segments a matched section may have: SolidCraft's.
const MAX_SEGS: usize = 20_000;

/// The pin's segments of `profile` in its plane's coordinates, `None` where
/// [`Profile::pieces`] makes none.
pub(crate) fn segments(profile: &Profile) -> Option<Vec<Seg2>> {
    let v = |p: [f64; 2]| Vec2::new(p[0], p[1]);
    Some(
        profile
            .pieces()?
            .into_iter()
            .map(|piece| match piece {
                Piece::Line { start, end } => Seg2::Line {
                    a: v(start),
                    b: v(end),
                },
                // clockwise arcs run to a smaller angle: a negative sweep
                Piece::Arc {
                    centre,
                    radius,
                    from,
                    to,
                    ..
                } => Seg2::Arc {
                    center: v(centre),
                    radius,
                    start: from,
                    sweep: to - from,
                },
                Piece::Cubic { start, c1, c2, end } => Seg2::Cubic {
                    p0: v(start),
                    p1: v(c1),
                    p2: v(c2),
                    p3: v(end),
                },
                Piece::Conic {
                    start,
                    apex,
                    end,
                    weight,
                } => Seg2::Conic {
                    a: v(start),
                    apex: v(apex),
                    b: v(end),
                    w: weight,
                },
                Piece::Circle { centre, radius } => Seg2::Arc {
                    center: v(centre),
                    radius,
                    start: 0.0,
                    sweep: 2.0 * core::f64::consts::PI,
                },
            })
            .collect(),
    )
}

/// Which of `segs` go on the drawn curve of the one before (segment 0 on the last's): an arc
/// on the circle of the arc before, or a line on the line before, as the halves of a split side
/// are (one side drawn, cut where the sketch's inner square touches it).
fn joins(segs: &[Seg2]) -> Vec<bool> {
    const SAME: f64 = 1e-9;
    let n = segs.len();
    (0..n)
        .map(|i| {
            let (Some(a), Some(b)) = (segs.get((i + n - 1) % n), segs.get(i)) else {
                return false;
            };
            match (a, b) {
                _ if n < 2 => false,
                (
                    Seg2::Arc {
                        center: c0,
                        radius: r0,
                        ..
                    },
                    Seg2::Arc {
                        center: c1,
                        radius: r1,
                        ..
                    },
                ) => {
                    (c0.x - c1.x).abs() <= SAME * r0
                        && (c0.y - c1.y).abs() <= SAME * r0
                        && (r0 - r1).abs() <= SAME * r0
                }
                (Seg2::Line { a: p, b: q }, Seg2::Line { a: q1, b: r }) => {
                    let (u, v) = ([q.x - p.x, q.y - p.y], [r.x - q1.x, r.y - q1.y]);
                    let cross = u[0] * v[1] - u[1] * v[0];
                    let dot = u[0] * v[0] + u[1] * v[1];
                    dot > 0.0 && cross.abs() <= SAME * dot
                }
                _ => false,
            }
        })
        .collect()
}

/// `frame`'s `x, y` plane as the pin's record.
pub(crate) fn plane(frame: &Frame) -> Plane {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Plane {
        origin: v(frame.origin().to_array()),
        x: v(frame.x().as_vec().to_array()),
        y: v(frame.y().as_vec().to_array()),
    }
}

/// `l` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame, a profile that makes no region or sections
/// the pin does not match; the pin's loft's error.
pub fn make(l: &Loft) -> ops::Result<Body> {
    let mut given = Vec::with_capacity(2 + l.through.len());
    for (at, profile) in l.sections() {
        let f = scx_lab::run::frame(at).ok_or(ops::Error::Argument)?;
        given.push(LoftSection {
            plane: plane(&f),
            segs: segments(profile).ok_or(ops::Error::Argument)?,
        });
    }
    let joins: Vec<Vec<bool>> = given.iter().map(|g| joins(&g.segs)).collect();
    let ops::sweep::LoftMatched::Matched(matched) =
        ops::sweep::match_loft_section_runs(&given, &joins, &[], &[], MAX_SEGS)?
    else {
        return Err(ops::Error::Argument);
    };
    let matched = matched.sections;
    let sections = given
        .iter()
        .zip(&matched)
        .map(|(g, m)| {
            m.segs
                .iter()
                .map(|s| Curve::from_seg2(s, &g.plane))
                .collect::<Option<Vec<Curve>>>()
                .ok_or(ops::Error::Argument)
        })
        .collect::<ops::Result<Vec<_>>>()?;
    // (a cubic, as the app asks for, or a line between two sections)
    let degree = if l.through.is_empty() { 1 } else { 3 };
    if l.is_free() {
        return ops::sweep::loft(&sections, degree, true);
    }
    let leaves = [0, 1].map(|k| LoftLeave {
        angle: l.leave.get(k).copied().unwrap_or(0.0).to_radians(),
        strength: l.strength.get(k).copied().unwrap_or(1.0),
    });
    ops::sweep::loft_leaving(&sections, degree, true, leaves, false)
}
