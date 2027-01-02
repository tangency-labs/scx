// Written for solidcorex. Apache-2.0.
//! `thicken` of sheets with rims that lie off their face and record it (#2769): over several shapes of
//! sheet and ways the rim is off. Each solid is held to the one of the same sheet with its rims on it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Proofs, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};
use scx_surface::{Plane, Surface};

/// A patch 10 by 10 of degree 3 both ways over these control heights.
fn patch(z: [[f64; 4]; 4], turned: bool) -> NurbsSurface<3> {
    let at = |k: usize| 10.0 * f64::from(u8::try_from(k).unwrap()) / 3.0;
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            points.push(if turned {
                [at(j), at(i), z[j][i]]
            } else {
                [at(i), at(j), z[i][j]]
            });
        }
    }
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(kv(), kv(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

const HILL: [[f64; 4]; 4] = [
    [0.0, 0.6, 0.8, 0.2],
    [0.5, 2.0, 1.6, 0.6],
    [0.2, 1.4, 2.2, 0.9],
    [0.0, 0.3, 0.9, 0.4],
];
/// Bent along x alone, straight along y.
const ARCH: [[f64; 4]; 4] = [[0.0; 4], [2.0; 4], [2.0; 4], [0.0; 4]];
const FLAT: [[f64; 4]; 4] = [[0.0; 4]; 4];

#[derive(Debug, Clone, Copy, PartialEq)]
enum Bow {
    /// The edge's curve moved by this between its ends.
    Curve([f64; 3]),
    /// The curve on the face moved this far between its ends, in mm along x and y.
    OnFace([f64; 2]),
    /// The curve on the face `(1 - k t (t - 0.2) (1 - t), t)`, for the side x = 10: a cubic on the knots 0.2 and 1,
    /// used from 0. With weights of 1 where asked, which change nothing of it.
    RunOn { k: f64, weights: bool },
    /// [`Self::OnFace`], where the edge's curve is held three times at each eighth and the edge begins
    /// [`LATE`] on its curves: a curve made over the edge has its eighths a rounding beside those.
    Jointed([f64; 2]),
}

impl Bow {
    fn size(self) -> f64 {
        match self {
            Self::Curve([x, y, z]) => Vec3::new(x, y, z).length(),
            // the hill is steeper than flat by less than this
            Self::OnFace([x, y]) => 1.2 * Vec3::new(x, y, 0.0).length(),
            Self::Jointed(by) => Self::OnFace(by).size(),
            Self::RunOn { k, .. } => Self::OnFace([k, 0.003]).size(),
        }
    }
}

fn bowed<const N: usize>(c: &NurbsCurve<N>, by: [f64; N]) -> NurbsCurve<N> {
    let last = c.points().len() - 1;
    let points = c.points().iter().enumerate().map(|(i, p)| {
        let on = if i == 0 || i == last { 0.0 } else { 1.0 };
        core::array::from_fn(|k| p[k] + on * by[k])
    });
    let knots = KnotVector::new(c.degree(), c.knots().to_vec()).unwrap();
    NurbsCurve::new(knots, points.collect(), None).unwrap()
}

/// Where a [`Bow::Jointed`] edge begins on curves that begin at 0.
const LATE: f64 = 1.8e-14;

/// `c`, over `[0, 1]`, held three times at each eighth.
fn eighths(c: &NurbsCurve<3>) -> NurbsCurve<3> {
    (1..8).fold(c.clone(), |c, k| {
        c.insert_knot(f64::from(k) / 8.0, 3).unwrap()
    })
}

/// The face of `z` inside `corners` (mm in x and y), each edge named in `loose` off it by the bow.
fn sheet(
    z: [[f64; 4]; 4],
    analytic: bool,
    turned: bool,
    corners: &[[f64; 2]],
    loose: &[(usize, Bow)],
) -> Brep {
    let net = patch(z, turned);
    let n = corners.len();
    let mut uv: Vec<Point2> = corners
        .iter()
        .map(|&[x, y]| {
            if turned {
                Point2::new(y / 10.0, x / 10.0)
            } else {
                Point2::new(x / 10.0, y / 10.0)
            }
        })
        .collect();
    let mut loose = loose.to_vec();
    if turned {
        uv.reverse();
        for (e, _) in &mut loose {
            *e = (2 * n - 2 - *e) % n;
        }
    }
    let surface = Surface::Nurbs(Arc::new(net.clone()));
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let (mut edges, mut pcurves) = (Vec::new(), Vec::new());
    for i in 0..n {
        let (a, b) = (uv[i], uv[(i + 1) % n]);
        let mut curve = scx_nurbs_surface::parameter_line::extract(
            &net,
            [a.x, a.y],
            [b.x, b.y],
            &mut Budget::unlimited(),
        )
        .unwrap();
        // mm on the plane, uv on the net
        let k = if analytic { 10.0 } else { 1.0 };
        let (pa, pb) = (Point2::new(k * a.x, k * a.y), Point2::new(k * b.x, k * b.y));
        let mut on = Curve2::Line(Line2::new(pa, pb - pa).unwrap());
        let mut over = unit;
        let bow = loose.iter().find(|(e, _)| *e == i).map(|(_, b)| *b);
        match bow {
            Some(Bow::Curve(by)) => curve = bowed(&curve, by),
            Some(Bow::OnFace([x, y]) | Bow::Jointed([x, y])) => {
                let at = |t: f64| [pa.x + (pb.x - pa.x) * t, pa.y + (pb.y - pa.y) * t];
                let c = NurbsCurve::new(
                    KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
                    vec![at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)],
                    None,
                )
                .unwrap();
                let (x, y) = if turned { (y, x) } else { (x, y) };
                on = Curve2::Nurbs(Arc::new(bowed(&c, [k * x / 10.0, k * y / 10.0])));
                if matches!(bow, Some(Bow::Jointed(_))) {
                    curve = eighths(&curve);
                    over = Extent1d::new(LATE, 1.0).unwrap();
                }
            }
            Some(Bow::RunOn { k, weights }) => {
                let (h, d) = (0.2, 0.8);
                let points = vec![
                    [1.0, h],
                    [1.0 - k * h * d * d / 3.0, h + d / 3.0],
                    [1.0 - k * d * d / 3.0, h + 2.0 * d / 3.0],
                    [1.0, 1.0],
                ];
                let knots = KnotVector::new(3, [[h; 4], [1.0; 4]].concat()).unwrap();
                let c = NurbsCurve::new(knots, points, weights.then(|| vec![1.0; 4])).unwrap();
                on = Curve2::Nurbs(Arc::new(c));
            }
            None => {}
        }
        let record = |b: Bow| Arc::new(Recorded::measured(Length::from_mm(b.size())).unwrap());
        edges.push(SplineEdge {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: over,
            ends: [i, (i + 1) % n],
            accuracy: bow.map(record),
        });
        pcurves.push(SplinePcurve {
            edge: i,
            sense: Sense::Forward,
            pcurve: on,
            interval: over,
        });
    }
    let points = uv.iter().map(|&p| surface.point(p)).collect();
    let face = if analytic {
        Surface::Plane(Plane::new(
            Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap(),
        ))
    } else {
        surface
    };
    let body = SplineBody {
        points,
        edges,
        collapsed: Vec::new(),
        faces: vec![SplineFace {
            surface: face,
            front: Sense::Forward,
            loops: vec![(0..n).map(|i| (i, Sense::Forward)).collect()],
            pcurves,
        }],
        kind: BodyKind::Sheet,
    };
    scx_make::spline_body(&body, &PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn made(sheet: &Brep, how: Thicken, proofs: Proofs) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

/// What the full check finds in `b`, a solid.
fn findings(b: &Brep, what: &str) -> usize {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}");
    r.list.len()
}

/// The sheet with the rims `loose` thickens every way as the one whose rims lie on it does: its volume
/// to within the gaps over the walls on those rims, each no longer than 12, and no finding of the full
/// check that the other has not. The rims are in the solid with their gaps where a wall stands on them,
/// and nowhere else.
fn as_the_tight_one(
    (z, turned, corners): ([[f64; 4]; 4], bool, &[[f64; 2]]),
    loose: &[(usize, Bow)],
    t: f64,
) {
    let tight = sheet(z, false, turned, corners, &[]);
    let off = sheet(z, false, turned, corners, loose);
    let least = loose
        .iter()
        .map(|(_, b)| b.size())
        .fold(f64::INFINITY, f64::min);
    let gaps: f64 = loose.iter().map(|(_, b)| b.size()).sum();
    for (how, name, high, one_sided) in hows(t) {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{name} {t} {proofs:?}, turned {turned}, {loose:?}");
            let want = made(&tight, how, proofs).unwrap();
            let got = made(&off, how, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(got.faces().len(), corners.len() + 2, "{what}");
            let (v, w) = (vol(&got), vol(&want));
            assert!(
                (v - w).abs() <= 12.0 * high * gaps,
                "{what}: {v}, tight {w}"
            );
            let kept = (got.edges())
                .filter(|e| e.accuracy().is_some_and(|r| r.acc.length().mm() >= least))
                .count();
            assert_eq!(kept, if one_sided { loose.len() } else { 0 }, "{what}");
            let (found, before) = (findings(&got, &what), findings(&want, &what));
            assert!(found <= before, "{what}: {found} findings, tight {before}");
        }
    }
}

/// Each way to thicken by `t`, its name, how high its walls are, and whether they stand on the sheet's own rims.
fn hows(t: f64) -> [(Thicken, &'static str, f64, bool); 4] {
    let m = Length::from_mm;
    [
        (Thicken::Out(m(t)), "out", t, true),
        (Thicken::In(m(t)), "in", t, true),
        (
            Thicken::Both {
                out: m(t),
                inside: m(t),
            },
            "both",
            2.0 * t,
            false,
        ),
        (
            Thicken::Both {
                out: m(t),
                inside: m(t / 4.0),
            },
            "uneven",
            1.25 * t,
            false,
        ),
    ]
}

const QUAD: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 2.5], [0.0, 7.5]];
const WHOLE: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
/// A corner of 5.7 degrees at the origin.
const SHARP: [[f64; 2]; 3] = [[0.0, 0.0], [10.0, 0.0], [10.0, 1.0]];
/// An edge 0.05 long across the corner at the top.
const TINY: [[f64; 2]; 5] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 5.0],
    [9.96, 5.03],
    [0.0, 5.0],
];

#[test]
fn a_rim_off_the_hill_any_way_thickens_as_one_on_it() {
    for turned in [false, true] {
        for bow in [
            Bow::Curve([0.0, 0.0, -0.0099]),
            Bow::Curve([0.0044, 0.0088, 0.0]),
            Bow::Curve([-0.0044, -0.0088, 0.0]),
            Bow::OnFace([0.0, 0.008]),
            Bow::OnFace([0.0, -0.008]),
        ] {
            as_the_tight_one((HILL, turned, &QUAD), &[(2, bow)], 0.5);
        }
    }
}

#[test]
fn every_rim_off_the_hill_and_a_rim_at_a_sharp_corner_or_a_short_one() {
    let up = Bow::Curve([0.0, 0.0, 0.0099]);
    let all: Vec<_> = (0..4).map(|i| (i, up)).collect();
    as_the_tight_one((HILL, false, &WHOLE), &all, 0.5);
    for y in [0.0099, -0.0099] {
        as_the_tight_one(
            (HILL, false, &SHARP),
            &[(2, Bow::Curve([0.0, y, 0.0]))],
            0.5,
        );
    }
    for by in [
        [0.004, 0.005, 0.0],
        [-0.004, -0.005, 0.0],
        [0.0, 0.0, 0.009],
    ] {
        as_the_tight_one((HILL, false, &TINY), &[(2, Bow::Curve(by))], 0.5);
    }
}

/// A rim whose image on the other side has its joints where the rim's own are, rounded apart: its wall has no span 1e-14 long, in which the check would read a crease (#2769).
#[test]
fn a_rim_with_joints_a_rounding_apart_gets_a_wall_without_tiny_spans() {
    for turned in [false, true] {
        for by in [0.001, -0.008] {
            let bow = Bow::Jointed([0.0, by]);
            as_the_tight_one((HILL, turned, &QUAD), &[(2, bow)], 0.1);
            let off = sheet(HILL, false, turned, &QUAD, &[(2, bow)]);
            for (how, name, ..) in hows(0.1) {
                for f in made(&off, how, Proofs::Sample).unwrap().faces() {
                    let Surface::Nurbs(n) = f.surface() else {
                        continue;
                    };
                    let breaks: Vec<f64> = (n.knot_vector(ParamAxis::U).breakpoints())
                        .map(|(t, _)| t)
                        .collect();
                    let least = (breaks.windows(2).map(|w| w[1] - w[0])).fold(1.0, f64::min);
                    assert!(least > 1e-3, "{name}, turned {turned}, {by}: {least:e}");
                }
            }
        }
    }
}

/// The normals along a straight side of the arch, and along any line on a flat net, lie in one plane
/// with the side. Where the side's own curve is that line and its curve on the face is not, no plane holds
/// both ends of the wall: it is ruled.
#[test]
fn a_straight_rim_whose_curve_on_the_face_bows_gets_a_ruled_wall() {
    for (z, corners, edge, by) in [
        (ARCH, WHOLE, 1, [-0.008, 0.0]),
        (FLAT, QUAD, 2, [0.0, 0.005]),
        (FLAT, QUAD, 2, [0.0, -0.005]),
        (FLAT, WHOLE, 1, [-0.008, 0.0]),
    ] {
        for turned in [false, true] {
            as_the_tight_one((z, turned, &corners), &[(edge, Bow::OnFace(by))], 0.5);
        }
    }
}

/// A flat net and the plane it lies on, the rim bowed along both: the same solid, to within the gap.
#[test]
fn a_flat_net_thickens_as_its_plane() {
    for bow in [Bow::Curve([0.0, 0.005, 0.0]), Bow::OnFace([0.0, 0.005])] {
        let [net, plane] = [false, true].map(|p| sheet(FLAT, p, false, &QUAD, &[(2, bow)]));
        for (how, name, high, _) in hows(0.5) {
            let [a, b] = [&net, &plane].map(|s| made(s, how, Proofs::Sample).unwrap());
            assert_eq!(a.faces().len(), b.faces().len(), "{name} {bow:?}");
            let (a, b) = (vol(&a), vol(&b));
            assert!(
                (a - b).abs() <= 12.0 * high * bow.size(),
                "{name} {bow:?}: {a} {b}"
            );
        }
    }
}

/// A rim whose curve on the face runs off the net's end, as far as its record allows, has no edge on the
/// offset's net: refused, not a defect. It is moved along the edge too, so that its gap is past its run off the net.
#[test]
fn a_rim_whose_curve_on_the_face_runs_off_the_net_is_refused() {
    for (z, by) in [(HILL, 0.008), (FLAT, 0.008), (ARCH, 0.000_1)] {
        let off = sheet(z, false, false, &WHOLE, &[(1, Bow::OnFace([by, 0.5 * by]))]);
        for (how, name, ..) in hows(0.5) {
            let got = made(&off, how, Proofs::Sample);
            let refused = matches!(
                got,
                Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                    SheetWhy::Edge { .. }
                )))
            );
            assert!(refused, "{name} {by}: {got:?}");
        }
    }
}

/// A rim whose curve on the face runs 9e-7 past the net's end in its parameter: 9e-6 on a flat net, and
/// 1.3e-5 at the middle of a net that climbs there and is level at the edge's ends. What the corners of the
/// curve's box say is the same for both.
#[test]
fn a_run_off_the_net_is_measured_where_the_face_is_steep() {
    let bow = [(1, Bow::OnFace([0.000_012, 0.001]))];
    for turned in [false, true] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for height in [0.0, 4.5, 5.0] {
                let mut z = FLAT;
                z[2] = [0.0, height, height, 0.0];
                let off = sheet(z, false, turned, &WHOLE, &bow);
                for (how, name, ..) in hows(0.5) {
                    let what = format!("{name} {height} {turned} {proofs:?}");
                    match made(&off, how, proofs) {
                        Ok(b) => {
                            assert!(height == 0.0, "{what}");
                            assert_eq!(findings(&b, &what), 0, "{what}");
                        }
                        Err(e) => assert!(height > 0.0 && is_edge(&e), "{what}: {e:?}"),
                    }
                }
            }
        }
    }
}

/// A curve on the face whose control points all lie on the net, but which is used from before its first knot and
/// is past the net's end there: by 9e-5, and by 3.6e-6, which is within the resolution.
#[test]
fn a_rim_used_past_its_knots_is_measured_there_too() {
    for weights in [false, true] {
        for (k, builds) in [(0.001, false), (0.000_04, true)] {
            let off = sheet(
                FLAT,
                false,
                false,
                &WHOLE,
                &[(1, Bow::RunOn { k, weights })],
            );
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for (how, name, ..) in hows(0.5) {
                    let what = format!("{name} {k} {weights} {proofs:?}");
                    match made(&off, how, proofs) {
                        Ok(b) => {
                            assert!(builds, "{what}");
                            assert_eq!(findings(&b, &what), 0, "{what}");
                        }
                        Err(e) => assert!(!builds && is_edge(&e), "{what}: {e:?}"),
                    }
                }
            }
        }
    }
}

fn is_edge(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Edge { .. }))
    )
}

/// Every grant too short for the refusal ends as a spent budget, never as a refusal or a fault.
#[test]
fn a_short_grant_on_a_rim_that_runs_off_ends_as_one() {
    let mut z = FLAT;
    z[2] = [0.0, 4.5, 4.5, 0.0];
    let bow = [(1, Bow::OnFace([0.000_012, 0.001]))];
    let off = sheet(z, false, false, &WHOLE, &bow);
    let ask = |limit: u64| {
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let how = Thicken::Out(Length::from_mm(0.5));
        thicken(&off, how, Join::Extend, &mut cx).unwrap_err()
    };
    // the least grant the refusal comes with
    let (mut short, mut enough) = (0, 1);
    while !is_edge(&ask(enough)) {
        (short, enough) = (enough, 2 * enough);
        assert!(enough < 1 << 40);
    }
    while enough - short > 1 {
        let mid = short + (enough - short) / 2;
        if is_edge(&ask(mid)) {
            enough = mid;
        } else {
            short = mid;
        }
    }
    let near = (1..=40).map(|k| enough.saturating_sub(k));
    for limit in near.chain((1..16).map(|k| enough * k / 16)) {
        let e = ask(limit);
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {enough}: {e:?}");
    }
}

/// The rim's gap has to leave a resolution of the wall on it: with less, the wall's two sides run
/// together where the rim is farthest off.
#[test]
fn a_gap_that_leaves_less_than_a_resolution_of_its_wall_is_refused() {
    let off = sheet(
        HILL,
        false,
        false,
        &QUAD,
        &[(2, Bow::Curve([0.0, 0.0, 0.003]))],
    );
    let tight = sheet(HILL, false, false, &QUAD, &[]);
    let m = Length::from_mm;
    for t in [0.002, 0.003, 0.003_005, 0.003_009] {
        for how in [Thicken::Out(m(t)), Thicken::In(m(t))] {
            let got = made(&off, how, Proofs::Sample);
            let refused = matches!(
                got,
                Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                    SheetWhy::Edge { .. }
                )))
            );
            assert!(refused, "{how:?}: {got:?}");
        }
    }
    for t in [0.003_011, 0.0032] {
        for how in [Thicken::Out(m(t)), Thicken::In(m(t))] {
            let [a, b] = [&off, &tight].map(|s| vol(&made(s, how, Proofs::Sample).unwrap()));
            assert!((a - b).abs() <= 12.0 * t * 0.003, "{how:?}: {a} {b}");
        }
    }
}
