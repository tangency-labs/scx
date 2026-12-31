// Written for solidcorex. Apache-2.0.
//! An edge that starts on the side line of a face's net and goes on through the surface along that
//! line meets the face in its own end (PF12562: a loft's sloping foot against the underside of its
//! mirror image).
//!
//! **Truth.** The face lies in a plane and the edge is straight, so the two meet in one point, the
//! edge's end, and the edge leaves the plane at a known angle.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Contact, CurveSurfaceHit, Surface, SurfaceError, intersect_curve};

/// The underside of a tapering loft in the frame `at`, straight across (u) and of three patches
/// along the loft (v), its side `v = 0` from `-w` to `w` along the frame's x.
fn underside(at: &Frame, w: f64) -> Surface {
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.3, 0.6, 1.0, 1.0, 1.0]).unwrap();
    let rows = [0.0, 0.15, 0.45, 0.8, 1.0];
    let net = [-1.0, 1.0].iter().flat_map(|s| {
        rows.map(|v| {
            let p = at.to_world(Point3::new(s * w * (1.0 - 0.3 * v), 140.0 * v, 0.0));
            [p.x, p.y, p.z]
        })
    });
    let net = Net::new(2, rows.len(), net.collect()).unwrap();
    NurbsSurface::new(across, along, net, None).unwrap().into()
}

/// The edge from `from` to `to`, a line or a net of degree 1, its low end at `from` or its high one.
fn edge(from: Point3, to: Point3, net: bool, at_lo: bool) -> (Curve, Extent1d) {
    let [a, b] = if at_lo { [from, to] } else { [to, from] };
    if net {
        let k = KnotVector::new(1, vec![1.0, 1.0, 2.0, 2.0]).unwrap();
        let p = vec![[a.x, a.y, a.z], [b.x, b.y, b.z]];
        let c = NurbsCurve::new(k, p, None).unwrap();
        (c.into(), Extent1d::new(1.0, 2.0).unwrap())
    } else {
        let c = Curve::Line(Line::new(a, b - a).unwrap());
        (c, Extent1d::new(0.0, 1.0).unwrap())
    }
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface) -> Vec<CurveSurfaceHit> {
    let box_ = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let res = Resolution::default();
    intersect_curve(c, ce, s, &box_, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The frame turned `k` steps about a skew axis, so that the roundings differ from one to the next.
fn turned(k: usize) -> Frame {
    let a = 0.37 * k as f64;
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let z = Vec3::new(0.6 * s, 0.8 * s, c);
    let x = Vec3::new(0.8, -0.6, 0.0) * fmath::cos(0.7 * a)
        + z.cross(Vec3::new(0.8, -0.6, 0.0)) * fmath::sin(0.7 * a);
    Frame::new(Point3::new(3.0 * a, 0.0, -a), z, x).unwrap()
}

/// The edge stands on the side line, or past it by far less than the resolution: which of the two is
/// a matter of the last bits where a loft meets its mirror image.
#[test]
fn an_edge_through_a_face_from_its_side_line_meets_it_in_its_end() {
    let mut wrong = Vec::new();
    for k in 0..24 {
        let at = turned(k);
        let w = 180.0 + 7.0 * k as f64;
        let s = underside(&at, w);
        // the edge's end along the side line, from its corner to its other corner
        for from in [-1.0, -0.4, 1.0] {
            for (degrees, past) in [90.0_f64, 45.0, 12.0, 5.0]
                .into_iter()
                .flat_map(|d| [0.0, 1e-13, 1e-9, 1e-6].map(|past| (d, past)))
            {
                let angle = degrees.to_radians();
                let (up, on) = (4.0 * fmath::sin(angle), 4.0 * fmath::cos(angle));
                let inwards = if from > 0.0 { -on } else { on };
                let end = at.to_world(Point3::new(from * w, -past, 0.0));
                let to = at.to_world(Point3::new(from * w + inwards, -past, up));
                for (net, at_lo) in [(false, true), (false, false), (true, true), (true, false)] {
                    let (c, ce) = edge(end, to, net, at_lo);
                    let found = hits(&c, &ce, &s);
                    let right = matches!(&found[..], [CurveSurfaceHit::Point { point, contact, .. }]
                        if point.distance(end) <= 1e-8 && *contact == Contact::Crossing);
                    if !right {
                        wrong.push(format!(
                            "{k} {from} {degrees} {past} {net} {at_lo}: {found:?}"
                        ));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong, first {}",
        wrong.len(),
        wrong[0]
    );
}

/// The edge starts half the resolution under the face and comes through it well past its end. Its
/// end is not where it meets the face.
#[test]
fn an_edge_that_crosses_past_its_end_is_not_told_at_its_end() {
    let zone = Resolution::default().zone().mm();
    for k in 0..24 {
        let at = turned(k);
        let s = underside(&at, 200.0);
        for slope in [0.02, 0.05, 0.1] {
            let end = at.to_world(Point3::new(-90.0, 0.0, -0.5 * zone));
            let to = at.to_world(Point3::new(-86.0, 0.0, 4.0 * slope - 0.5 * zone));
            let meets = at.to_world(Point3::new(-90.0 + 0.5 * zone / slope, 0.0, 0.0));
            for (net, at_lo) in [(false, true), (true, false)] {
                let (c, ce) = edge(end, to, net, at_lo);
                let holds = hits(&c, &ce, &s).iter().any(|h| match h {
                    CurveSurfaceHit::Point { point, .. } => point.distance(meets) <= zone,
                    CurveSurfaceHit::Overlap { t } => {
                        let [a, b] = [t.min(), t.max()].map(|t| c.point(t));
                        (b - a).dot(meets - a) >= 0.0 && (a - b).dot(meets - b) >= 0.0
                    }
                });
                assert!(holds, "{k} {slope} {net}: {:?}", hits(&c, &ce, &s));
            }
        }
    }
}

/// A face folded back over itself, one and a half resolutions apart, its two side lines one above the
/// other: the edge starts on the lower and goes on through the upper, and that contact is told too.
/// Turned half round on its way, the sheet faces the same way in both places.
#[test]
fn an_edge_through_two_sheets_is_not_told_at_its_end_alone() {
    let zone = Resolution::default().zone().mm();
    let gap = 1.5 * zone;
    let (x, z) = (Vec3::new(200.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 200.0));
    let shapes = [[x; 5], [x, x, z, -x, -x]];
    for (k, half) in (0..24).flat_map(|k| shapes.map(|s| (k, s))) {
        let at = turned(k);
        let line = |knots: Vec<f64>| KnotVector::new(1, knots).unwrap();
        let fold = [
            [0.0, 0.0],
            [100.0, 0.0],
            [400.0, 0.0],
            [100.0, gap],
            [0.0, gap],
        ];
        let net = [-1.0, 1.0].iter().flat_map(|side| {
            core::array::from_fn::<_, 5, _>(|i| {
                let p = at.to_world(Point3::new(0.0, fold[i][0], fold[i][1]) + half[i] * *side);
                [p.x, p.y, p.z]
            })
        });
        let net = Net::new(2, fold.len(), net.collect()).unwrap();
        let along = line(vec![0.0, 0.0, 0.2, 0.5, 0.8, 1.0, 1.0]);
        let s: Surface = NurbsSurface::new(line(vec![0.0, 0.0, 1.0, 1.0]), along, net, None)
            .unwrap()
            .into();
        for past in [0.0, 1e-13, 1e-9] {
            let end = at.to_world(Point3::new(-90.0, -past, 0.0));
            let to = at.to_world(Point3::new(-86.0, -past, 4.0));
            let upper = at.to_world(Point3::new(-90.0 + gap, 0.0, gap));
            for at_lo in [true, false] {
                let (c, ce) = edge(end, to, true, at_lo);
                let found = hits(&c, &ce, &s);
                let holds = |q: Point3| {
                    found.iter().any(|h| match h {
                        CurveSurfaceHit::Point { point, .. } => point.distance(q) <= zone,
                        CurveSurfaceHit::Overlap { t } => {
                            let [a, b] = [t.min(), t.max()].map(|t| c.point(t));
                            let reach = zone * (b - a).length();
                            (b - a).dot(q - a) >= -reach && (a - b).dot(q - b) >= -reach
                        }
                    })
                };
                assert!(holds(end) && holds(upper), "{k} {past} {at_lo}: {found:?}");
            }
        }
    }
}

/// An edge of one or two straight runs from the first point, its low end there or its high one.
fn bent(at: &Frame, points: &[[f64; 2]], at_lo: bool) -> (Curve, Extent1d) {
    let mut p: Vec<[f64; 3]> = (points.iter())
        .map(|[x, z]| at.to_world(Point3::new(*x, 0.0, *z)))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let mut knots = vec![0.0, 0.0, 1.0, 1.0];
    if points.len() == 3 {
        knots.insert(2, if at_lo { 0.25 } else { 0.75 });
    }
    if !at_lo {
        p.reverse();
    }
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), p, None).unwrap();
    (c.into(), Extent1d::new(0.0, 1.0).unwrap())
}

/// An edge that starts above the face, however little, and only moves away from it crosses nothing:
/// the stretch within the resolution is told, as long as it is. From the face itself it is a
/// crossing. The straight edges leave by a slope of 0.018, the bent ones by 0.02 and then steeply.
/// In three of the frames a start off the face is not asked: the feet there round to just inside the
/// side, and the search takes the root behind the edge's start for one at it, up to 1e-6 off the face.
#[test]
fn an_edge_that_starts_off_the_face_and_leaves_it_is_no_crossing() {
    let zone = Resolution::default().zone().mm();
    let mut wrong = Vec::new();
    for k in 0..24 {
        let at = turned(k);
        let s = underside(&at, 200.0);
        let inside = [0, 9, 17].contains(&k);
        for h in [0.0, 1e-9, 1e-8, 1.5e-7, 1.6e-7, 1e-6] {
            if inside && h > 0.0 {
                continue;
            }
            let straight = vec![[-90.0, h], [-88.0, h + 0.036]];
            let steep = vec![[-90.0, h], [-89.99982, h + 3.6e-6], [-88.0, 2.0]];
            for points in [straight, steep] {
                for at_lo in [true, false] {
                    let (c, ce) = bent(&at, &points, at_lo);
                    let found = hits(&c, &ce, &s);
                    let end = at.to_world(Point3::new(-90.0, 0.0, h));
                    let height = |t: f64| at.to_local(c.point(t)).z;
                    let right = match &found[..] {
                        [CurveSurfaceHit::Point { point, contact, .. }] => {
                            h == 0.0 && point.distance(end) <= 1e-8 && *contact == Contact::Crossing
                        }
                        [CurveSurfaceHit::Overlap { t }] => {
                            let [near, far] = if at_lo {
                                [t.min(), t.max()]
                            } else {
                                [t.max(), t.min()]
                            };
                            h > 0.0
                                && c.point(near).distance(end) <= 1e-9
                                && (height(far) - zone).abs() <= zone / 32.0
                        }
                        _ => false,
                    };
                    if !right {
                        wrong.push(format!("{k} {h} {} {at_lo}: {found:?}", points.len()));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong, first {}",
        wrong.len(),
        wrong[..wrong.len().min(6)].join("\n")
    );
}

/// An edge that lies in the face along its side line for ten resolutions and then leaves it is never
/// told as one contact at its end: over that part, or not at all.
#[test]
fn an_edge_that_lies_in_the_face_first_is_not_told_at_its_end() {
    let res = Resolution::default();
    let long = 10.0 * res.zone().mm();
    let extent = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for k in 0..24 {
        let at = turned(k);
        let s = underside(&at, 200.0);
        for at_lo in [true, false] {
            let points = [[-90.0, 0.0], [-90.0 + long, 0.0], [-88.0, 2.0]];
            let (c, ce) = bent(&at, &points, at_lo);
            let budget = &mut Budget::unlimited();
            let found = intersect_curve(&c, &ce, &s, &extent, res, budget, &Stop::new());
            let right = match &found {
                Ok(hits) => matches!(&hits[..], [CurveSurfaceHit::Overlap { t }]
                    if c.point(t.min()).distance(c.point(t.max())) >= long),
                Err(e) => matches!(e, SurfaceError::Undecided { .. }),
            };
            assert!(right, "{k} {at_lo}: {found:?}");
        }
    }
}
