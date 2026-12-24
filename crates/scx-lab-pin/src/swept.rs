// Written for solidcorex. Apache-2.0.
//! The lab's sweep (PF6366, [`scx_lab::swept`]) on the pin: the profile's pieces (the outer
//! loop's and each hole's, [`Profile::pieces`], the same points scx gets) as
//! `solidcore_ops::sweep::Curve`s placed in the frame's `x, y` plane, swept along the path's
//! pieces ([`scx_lab::swept::Swept::segs`], the same segments scx sweeps along: a line, an arc,
//! a helix) by the pin's controlled sweep (`solidcore_ops::sweep::controlled::sweep_controlled`,
//! perpendicular, the twist in radians and the end scale), as SolidCraft's pin route sweeps
//! with a twist or a scale. A spline path (cubic spans) has no piece in the controlled sweep:
//! untwisted and unscaled it is the pin's curve sweep turning with the path
//! (`solidcore_ops::sweep::sweep_placed`, `SweepFrame::Follow`, capped) along the spans as
//! one-span cubic B-splines; twisted or scaled it is refused (`Unsupported`): SolidCraft's
//! station sweep through the app is not repeated here. Built in world coordinates: the caller's
//! placement is the identity.

use scx_lab::swept::Swept;
use scx_lab::taper::{Piece, Profile};
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_paths::PathSeg;
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::controlled::{ControlledSweep, Orientation, Piece as PathPiece};
use solidcore_ops::sweep::{Curve, SweepFrame};

/// The pin's curves of `profile` placed in `f`'s `x, y` plane, `None` where
/// [`Profile::pieces`] makes none.
fn curves(profile: &Profile, f: &Frame) -> Option<Vec<Curve>> {
    Some(placed(profile.pieces()?, f))
}

/// The pin's curves of `pieces` placed in `f`'s `x, y` plane.
pub fn placed(pieces: Vec<Piece>, f: &Frame) -> Vec<Curve> {
    let w = |p: [f64; 2]| f.to_world(Point3::new(p[0], p[1], 0.0)).to_array();
    let (x, z) = (f.x().as_vec().to_array(), f.z().as_vec().to_array());
    let minus_z = z.map(|c| -c);
    pieces
        .into_iter()
        .map(|piece| match piece {
            Piece::Line { start, end } => Curve::Line {
                start: w(start),
                end: w(end),
            },
            Piece::Arc {
                centre,
                radius,
                from,
                to,
                clockwise: false,
                ..
            } => Curve::Arc {
                center: w(centre),
                axis: z,
                reference: x,
                radius,
                start: from,
                end: to,
            },
            // clockwise: the same arc about -z, its angles negated
            Piece::Arc {
                centre,
                radius,
                from,
                to,
                clockwise: true,
                ..
            } => Curve::Arc {
                center: w(centre),
                axis: minus_z,
                reference: x,
                radius,
                start: -from,
                end: -to,
            },
            Piece::Cubic { start, c1, c2, end } => Curve::Nurbs {
                degree: 3,
                points: [start, c1, c2, end]
                    .map(|q| {
                        let [a, b, c] = w(q);
                        [a, b, c, 1.0]
                    })
                    .to_vec(),
                knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            },
            Piece::Conic {
                start,
                apex,
                end,
                weight,
            } => Curve::Nurbs {
                degree: 2,
                points: [(start, 1.0), (apex, weight), (end, 1.0)]
                    .map(|(q, h)| {
                        let [a, b, c] = w(q);
                        [a, b, c, h]
                    })
                    .to_vec(),
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            },
            Piece::Circle { centre, radius } => Curve::Arc {
                center: w(centre),
                axis: z,
                reference: x,
                radius,
                start: 0.0,
                end: 2.0 * core::f64::consts::PI,
            },
        })
        .collect()
}

/// `axis` and `angle` with the angle made positive (the axis turned round with it).
fn positive(axis: [f64; 3], angle: f64) -> ([f64; 3], f64) {
    let l = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let k = axis.map(|c| c / l);
    if angle < 0.0 {
        (k.map(|c| -c), -angle)
    } else {
        (k, angle)
    }
}

/// The cubic spans of a drawn spline as the one C1 cubic B-spline they are (each span's knot
/// length set by its first derivative's match with the span before, every inner knot double):
/// one path curve, as the pin's application draws it. `None` for a span that is not a plain
/// cubic or does not leave the last along its tangent.
fn one_spline(segs: &[PathSeg]) -> Option<Curve> {
    let mut points: Vec<[f64; 4]> = Vec::new();
    let mut knots = vec![0.0; 4];
    let (mut at, mut span) = (0.0, 1.0);
    for g in segs {
        let PathSeg::Bezier(b) = g else {
            return None;
        };
        let &[p, q, r, e] = b.ctrl() else {
            return None;
        };
        if [p, q, r, e].iter().any(|c| c[3] != 1.0) {
            return None;
        }
        let xyz = |c: [f64; 4]| Point3::new(c[0], c[1], c[2]);
        if let Some(joint) = points.pop() {
            // the joint is implied by its neighbours at a double knot
            let before = xyz(*points.last()?).distance(xyz(joint));
            let next = span * xyz(p).distance(xyz(q)) / before;
            if !(next.is_finite() && next > 0.0) {
                return None;
            }
            span = next;
            knots.extend([at, at]);
            points.extend([q, r, e]);
        } else {
            points.extend([p, q, r, e]);
        }
        at += span;
    }
    knots.extend([at; 4]);
    Some(Curve::Nurbs {
        degree: 3,
        points,
        knots,
    })
}

/// `s` built on the pin in world coordinates (module docs).
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or a profile or path that makes none,
/// [`ops::Error::Unsupported`] for a twisted or scaled spline path; the pin's sweep's error.
pub fn make(s: &Swept) -> ops::Result<Body> {
    let f = scx_lab::run::frame(&s.at).ok_or(ops::Error::Argument)?;
    let mut profile = curves(&s.section.outer, &f).ok_or(ops::Error::Argument)?;
    for h in &s.section.holes {
        profile.extend(curves(h, &f).ok_or(ops::Error::Argument)?);
    }
    let segs = s.segs(&f).ok_or(ops::Error::Argument)?;
    let p = |q: Point3| q.to_array();
    if segs.iter().any(|g| matches!(g, PathSeg::Bezier(_))) {
        if s.twist != 0.0 || s.scale != 1.0 {
            return Err(ops::Error::Unsupported(
                "lab: the pin's controlled sweep has no spline piece (twisted or scaled)",
            ));
        }
        let path = one_spline(&segs).ok_or(ops::Error::Argument)?;
        return ops::sweep::sweep_placed(&profile, &[path], SweepFrame::Follow, true)
            .map(|(body, _, _)| body);
    }
    let pieces = segs
        .iter()
        .map(|g| match *g {
            PathSeg::Line { a, b } => Ok(PathPiece::Line { a: p(a), b: p(b) }),
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let (axis, angle) = positive(axis.to_array(), angle);
                Ok(PathPiece::Arc {
                    centre: p(centre),
                    axis,
                    start: p(a),
                    angle,
                })
            }
            PathSeg::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let (axis, angle) = positive(axis.to_array(), angle);
                Ok(PathPiece::Helix {
                    centre: p(centre),
                    axis,
                    start: p(a),
                    angle,
                    rise,
                })
            }
            PathSeg::Bezier(_) => Err(ops::Error::Argument),
        })
        .collect::<ops::Result<Vec<_>>>()?;
    let laws = ControlledSweep {
        orientation: Orientation::Perpendicular,
        twist: s.twist.to_radians(),
        end_scale: s.scale,
        ..ControlledSweep::default()
    };
    ops::sweep::controlled::sweep_controlled(&profile, f.z().as_vec().to_array(), &pieces, &laws)
        .map(|(body, _)| body)
}
