// Written for solidcorex. Apache-2.0.
//! Rounds of edges that run into a point where their faces are tangent, the round closing on
//! it (rows PF7169, PF7170; the case lab's `three_cylinders` and `spindles`).
//!
//! **A changing radius** (PF7169). Three cylinders of radius 5 along x, y and z have a common
//! part of volume `8 (2 - sqrt 2) 125`. Its edge from `(5, 0, 0)`, where the walls of the
//! cylinders along y and z are tangent, to the corner `(k, k, -k)`, `k = 5 / sqrt 2`, is rounded
//! by a ball whose radius runs straight from one end to the other. Each volume is written twice
//! ([`Truth`]): with the radius read along the edge's length, which is the rule (D83), and read in
//! the edge's own parameter, its angle on the cylinder, which is what a law does on a curved
//! edge before PF5833; the tests hold to the first. Both are the flux through the
//! envelope by quadrature, no kernel in it (two orders agree to 1e-9), the radius running on
//! straight past the corner of a single edge. With all 24 edges rounded the three balls at each
//! of the eight corners are one, `r` from the three walls, and the flux is the walls' (`x . n = 5`
//! on each, so their area between the rails), the 24 strips' up to that ball, and the eight
//! spheres' between their three touch circles, which close one turn to 1e-12.
//!
//! **Several rounds at one point** (PF7170). Three bars of radius 5 with axes in the plane
//! `y = 0`, 45 degrees apart, touch at `(0, 5, 0)` and `(0, -5, 0)`: the six edges between them
//! all run from one point to the other. No round reaches another but at the two points, so what
//! several add in one blend is the sum of what each adds alone.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::SQRT_2;

use scx_blend::{
    BlendAsk, BlendOptions, EdgeLaw, InsertError, PlanError, SetBack, SetbackWhy, Size, TraceError,
    blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{BlendError, LawRound, Measure, Section};

const R: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A bar of radius 5 and length 40 about the origin along `axis`.
fn bar(axis: Vec3, across: Vec3, cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::ORIGIN + axis * -20.0, axis, across).unwrap();
    scx_make::cylinder(&f, mm(R), mm(40.0), cx).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn clean(b: &Brep) {
    let report = in_mode(Proofs::Sample, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The vertex at `p`.
fn at(b: &Brep, p: Point3) -> VertexId {
    b.vertices()
        .find(|v| (v.point() - p).length() < 1e-6)
        .unwrap()
        .id()
}

/// The three cylinders' common part, and its edge from `(5, 0, 0)` to the corner
/// `(k, k, -k)`.
fn crossed() -> (Brep, EdgeId) {
    let b = in_mode(Proofs::Sample, |cx| {
        let [x, y, z] = [(Vec3::X, Vec3::Y), (Vec3::Y, Vec3::Z), (Vec3::Z, Vec3::X)]
            .map(|(a, b)| bar(a, b, cx));
        let xy = boolean(&x, &y, BooleanOp::Intersect, cx).unwrap().body;
        boolean(&xy, &z, BooleanOp::Intersect, cx).unwrap().body
    });
    let k = R / SQRT_2;
    let (pole, corner) = (
        at(&b, Point3::new(R, 0.0, 0.0)),
        at(&b, Point3::new(k, k, -k)),
    );
    let edge = b
        .edges()
        .find(|e| {
            let ends = e.ends();
            ends.contains(&pole) && ends.contains(&corner)
        })
        .unwrap()
        .id();
    (b, edge)
}

/// A volume with the radius read along the edge's length, and in the edge's own parameter.
struct Truth {
    /// The rule (D83).
    by_length: f64,
    /// What a law read on a curved edge before PF5833.
    by_parameter: f64,
}

/// [`crossed`]'s edge, or with `all` each of the 24, rounded by a radius running from `pole` at
/// its end where its faces are tangent to `corner` at the other.
fn changing([pole, corner]: [f64; 2], all: bool, proofs: Proofs) -> Result<Brep, InsertError> {
    let (b, edge) = crossed();
    let edges = b.edges().filter(|e| all || e.id() == edge);
    let asks: Vec<BlendAsk> = edges
        .map(|e| changing_ask(&b, e.id(), [pole, corner]))
        .collect();
    in_mode(proofs, |cx| blend(&b, &asks, cx)).map(|d| d.done.body)
}

/// The ask of a radius running along the edge `e` of [`crossed`]'s body from `pole` at its end
/// where its faces are tangent to `corner` at the other.
fn changing_ask(b: &Brep, e: EdgeId, [pole, corner]: [f64; 2]) -> BlendAsk {
    // a corner stands off all three axes
    let is_pole = |v: &VertexId| {
        let p = b.vertex(*v).unwrap().point();
        [p.x, p.y, p.z].iter().any(|c| c.abs() < 1e-6)
    };
    let ends = b.edge(e).unwrap().ends();
    let from = *ends.iter().find(|v| is_pole(v)).unwrap();
    let radii = [mm(pole), mm(corner)];
    let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &radii, from).unwrap();
    BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    }
}

/// Whether the result says that the last piece before a tangent point is owed.
fn owes_the_fold(b: &Brep) -> bool {
    b.noted().contains(&Basis::Sampled {
        owed: Owed::BallsFold,
    })
}

#[test]
fn a_radius_that_changes_toward_a_tangent_point_is_built() {
    for (radii, by_length, by_parameter) in [
        ([2.0, 1.0], 585.649_919_689, 585.646_879_187),
        ([1.0, 2.0], 585.435_313_239, 585.440_830_051),
        ([0.2, 0.1], 585.785_396_925, 585.785_376_603),
        ([1.01, 1.0], 585.697_485_840, 585.697_464_460),
    ] {
        let want = Truth {
            by_length,
            by_parameter,
        };
        let out = changing(radii, false, Proofs::Sample).unwrap();
        clean(&out);
        assert_eq!(out.faces().len(), 13, "{radii:?}");
        assert!(owes_the_fold(&out), "{radii:?}: {:?}", out.noted());
        let got = vol(&out);
        assert!(
            (got - want.by_length).abs() < 5e-6,
            "{radii:?}: {got} for {}",
            want.by_length
        );
        assert!((got - want.by_parameter).abs() > 1e-5, "{radii:?}: {got}");
    }
}

/// Every edge in one blend: 12 walls, 24 rounds and a sphere at each of the eight corners,
/// where three rounds end on one ball.
#[test]
fn every_edge_takes_a_radius_that_changes_toward_its_tangent_point() {
    for (radii, by_length, by_parameter) in [
        ([2.0, 1.0], 582.787_836_410, 582.712_464_606),
        ([1.0, 2.0], 580.140_849_082, 580.242_809_781),
    ] {
        let want = Truth {
            by_length,
            by_parameter,
        };
        let out = changing(radii, true, Proofs::Sample).unwrap();
        clean(&out);
        assert_eq!(out.faces().len(), 44, "{radii:?}");
        assert!(owes_the_fold(&out), "{radii:?}: {:?}", out.noted());
        let got = vol(&out);
        assert!(
            (got - want.by_length).abs() < 5e-5,
            "{radii:?}: {got} for {}",
            want.by_length
        );
        assert!((got - want.by_parameter).abs() > 1e-5, "{radii:?}: {got}");
    }
}

/// Three changing rounds that meet at a corner are not enough for its ball: with a setback asked
/// there the corner is the vertex blend's, and laws that end on different balls have none. Each is
/// refused at its corner, the setback also where the laws agree.
#[test]
fn a_corner_of_changing_rounds_with_no_one_ball_is_refused() {
    let (b, edge) = crossed();
    let k = R / SQRT_2;
    let v = at(&b, Point3::new(k, k, -k));
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.ends().contains(&v))
        .map(scx_brep::Edge::id)
        .collect();
    assert!(edges.len() == 3 && edges.contains(&edge));
    let setbacks: Vec<SetBack> = edges
        .iter()
        .map(|&edge| SetBack {
            edge,
            vertex: Some(v),
            distance: mm(2.5),
        })
        .collect();
    let made = |last: f64, setbacks: Vec<SetBack>| {
        let asks: Vec<BlendAsk> = edges
            .iter()
            .zip([1.0, 1.0, last])
            .map(|(&e, corner)| changing_ask(&b, e, [2.0, corner]))
            .collect();
        let opts = BlendOptions {
            setbacks,
            ..BlendOptions::default()
        };
        in_mode(Proofs::Sample, |cx| blend_with(&b, &asks, &opts, cx)).map(|d| d.done.body)
    };
    clean(&made(1.0, Vec::new()).unwrap());
    for (last, setbacks) in [(1.4, Vec::new()), (1.4, setbacks.clone()), (1.0, setbacks)] {
        let asked = !setbacks.is_empty();
        let got = made(last, setbacks).map(|b| b.faces().len());
        let Err(InsertError::ViaSetback { vertex, why, .. }) = got else {
            panic!("{last}, setback {asked}: {got:?}");
        };
        assert_eq!(
            (vertex, why),
            (v, SetbackWhy::SizeNotRadius),
            "{last}, setback {asked}"
        );
    }
}

/// Under `Prove` the last piece before the tangent point is not proved, which the refusal says;
/// it says nothing of the radius being too large.
#[test]
fn a_radius_that_changes_toward_a_tangent_point_is_undecided_under_prove() {
    let got = changing([2.0, 1.0], false, Proofs::Prove);
    let Err(InsertError::Plan(PlanError::Trace {
        cause:
            TraceError::Blend {
                cause: BlendError::FoldUndecided { .. },
                ..
            },
        ..
    })) = got
    else {
        panic!("{:?}", got.map(|b| b.faces().len()))
    };
}

/// The three bars joined, each bar's seam `seam` degrees up from the plane of their axes.
fn bars(seam: f64) -> Brep {
    in_mode(Proofs::Sample, |cx| {
        let [a, b, c] = [0.0, 45.0, 90.0].map(|d| {
            let (s, c) = fmath::sincosd(d);
            let (up, on) = fmath::sincosd(seam);
            bar(
                Vec3::new(s, 0.0, c),
                Vec3::new(c, 0.0, -s) * on + Vec3::Y * up,
                cx,
            )
        });
        let ab = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        boolean(&ab, &c, BooleanOp::Union, cx).unwrap().body
    })
}

/// The three bars joined, and their six valleys, each the pieces its bars' seams part it in, in
/// the order of its angle about y. A valley lies in a half plane from the y axis, so its pieces
/// have one angle; the bars' far rims do not, and a seam has one face on both sides.
fn star() -> (Brep, Vec<Vec<EdgeId>>) {
    let b = bars(30.0);
    let mut valleys: Vec<(f64, Vec<EdgeId>)> = Vec::new();
    for e in b.edges() {
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let about = |s: f64| {
            let p = curve.point(interval.min() + s * (interval.max() - interval.min()));
            fmath::atan2(p.x, p.z).to_degrees()
        };
        let a = about(0.5);
        if faces[0] == faces[1] || (about(0.25) - a).abs() > 1e-6 {
            continue;
        }
        match valleys.iter_mut().find(|v| (v.0 - a).abs() < 1e-6) {
            Some(v) => v.1.push(e.id()),
            None => valleys.push((a, vec![e.id()])),
        }
    }
    valleys.sort_by(|a, b| a.0.total_cmp(&b.0));
    (b, valleys.into_iter().map(|v| v.1).collect())
}

fn rounded(b: &Brep, edges: Vec<EdgeId>) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let out = in_mode(Proofs::Sample, |cx| blend(b, &[ask], cx))
        .unwrap()
        .done
        .body;
    clean(&out);
    out
}

#[test]
fn rounds_that_meet_at_a_tangent_point_are_built_together() {
    let (b, valleys) = star();
    assert_eq!(valleys.len(), 6, "{valleys:?}");
    let bare = vol(&b);
    let adds: Vec<f64> = valleys
        .iter()
        .map(|v| vol(&rounded(&b, v.clone())) - bare)
        .collect();
    assert!(adds.iter().all(|a| *a > 0.0), "{adds:?}");
    // two valleys half a turn apart run straight on through the point; two next to each other
    // leave it at a sharp angle; and all six
    for pick in [vec![0, 3], vec![0, 1], (0..6).collect::<Vec<_>>()] {
        let out = rounded(&b, pick.iter().flat_map(|&i| valleys[i].clone()).collect());
        let want = bare + pick.iter().map(|&i| adds[i]).sum::<f64>();
        let got = vol(&out);
        assert!((got - want).abs() < 1e-5, "{pick:?}: {got} for {want}");
    }
}

/// With the seams in the plane of the axes two of them meet the edge between the outer bars at
/// its middle, (5, 0, -5), and part it there. One half's round ends on that plane, its cap's two
/// sides along the seams: by symmetry it adds half of what the whole edge's round adds.
#[test]
fn a_half_edge_that_ends_where_both_seams_meet_it_is_rounded() {
    let b = bars(0.0);
    let middle = at(&b, Point3::new(R, 0.0, -R));
    let halves = [-R, R].map(|y| {
        let pole = at(&b, Point3::new(0.0, y, 0.0));
        let mut on = b
            .edges()
            .filter(|e| e.ends().contains(&middle) && e.ends().contains(&pole));
        let e = on.next().unwrap().id();
        assert!(on.next().is_none());
        e
    });
    let bare = vol(&b);
    let both = vol(&rounded(&b, halves.to_vec())) - bare;
    assert!(both > 0.0);
    for e in halves {
        let out = rounded(&b, vec![e]);
        assert_eq!(out.faces().len(), b.faces().len() + 2);
        let got = vol(&out) - bare;
        assert!((got - 0.5 * both).abs() < 1e-5, "{got} for half of {both}");
    }
}

/// A round of one radius `r` on the edge stands on the envelope of its balls within the body's
/// resolution, on its edges and between them. The ball's centre is `r` inside both walls, on
/// `(a cos t, a sin t, -a sin t)`, `a = 5 - r`, so a point of the envelope is `r` from that
/// curve, and a rail's point is the foot of its nearest centre.
#[test]
fn a_round_of_one_radius_stands_on_its_balls() {
    let (b, edge) = crossed();
    for (r, proofs) in [
        (1.0, Proofs::Sample),
        (2.0, Proofs::Sample),
        (2.0, Proofs::Prove),
    ] {
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let out = in_mode(proofs, |cx| blend(&b, &[ask], cx))
            .unwrap()
            .done
            .body;
        let a = R - r;
        let centre = |t: f64| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            Point3::new(a * c, a * s, -a * s)
        };
        // the nearest centre: a scan, then ever smaller steps. The round runs on past the
        // corner to the third wall, at radius 2 to `asin(5 / sqrt 34) = 1.03`
        let nearest = |p: Point3| {
            let off = |t: f64| (p - centre(t)).length();
            let mut t = (0..=500)
                .map(|k| f64::from(k) * 0.0025 - 0.05)
                .min_by(|x, y| off(*x).total_cmp(&off(*y)))
                .unwrap();
            let mut h = 0.0025;
            while h > 1e-13 {
                for u in [t - h, t + h] {
                    if off(u) < off(t) {
                        t = u;
                    }
                }
                h *= 0.7;
            }
            centre(t)
        };
        let round = out
            .faces()
            .find(|f| !matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .unwrap();
        let within = out.resolution().approx().mm();
        let (mut rails, mut skin) = (0.0_f64, 0.0_f64);
        let mut stands = |p: Point3| {
            let c = nearest(p);
            skin = skin.max(((p - c).length() - r).abs());
            c
        };
        for u in round.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            for k in 0..=200 {
                let s = f64::from(k) / 200.0;
                let p = curve.point(interval.min() + s * (interval.max() - interval.min()));
                let c = stands(p);
                // a rail's point lies on one of the walls, about y or about z
                for d in [Vec3::new(p.x, 0.0, p.z), Vec3::new(p.x, p.y, 0.0)] {
                    if (d.length() - R).abs() < 1e-7 {
                        let foot = c + d * (r / d.length());
                        rails = rails.max((p - foot).length());
                    }
                }
            }
        }
        let on = round.uv_extent().unwrap();
        for i in 0..=40 {
            for j in 0..=20 {
                let (i, j) = (f64::from(i) / 40.0, f64::from(j) / 20.0);
                let x = on.min().x + i * (on.max().x - on.min().x);
                let y = on.min().y + j * (on.max().y - on.min().y);
                stands(round.surface().point(Point2::new(x, y)));
            }
        }
        assert!(
            rails <= within && skin <= within,
            "{r} {proofs:?}: rails {rails:e}, surface {skin:e}"
        );
    }
}
