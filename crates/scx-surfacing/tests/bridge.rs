// Written for solidcorex. Apache-2.0.
//! Bridges, boundary patches and boundary surfaces (`scx_surfacing::bridge`, research 88
//! PT37), judged against closed forms: planar bridges, a circle held to G2, ruled and Hermite
//! blends between block edges, the Coons and Gordon sheets of straight curves, and the pin's
//! refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_make::{EndOrder, Made, SectionFrame};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surfacing::bridge::{
    Between, BetweenFace, Boundary, BoundaryCurve, BridgeError, BridgeUnsupported, Bridged,
    ChainSide, CurveSource, FaceEnd, blend_between, boundary_gap, boundary_join, boundary_patch,
    boundary_surface, loft_blend,
};
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn at_point(q: Point3, x: f64, y: f64, z: f64, tol: f64) {
    assert!(
        q.distance(p(x, y, z)) <= tol,
        "{q:?} against ({x}, {y}, {z})"
    );
}

/// The surface of the sheet's one face, at `(u, v)`.
fn on(made: &Made<FaceId>, u: f64, w: f64) -> Point3 {
    let f = made.body.face(made.faces).unwrap();
    let Surface::Nurbs(s) = f.surface() else {
        panic!("not a NURBS face")
    };
    Point3::from_array(s.point([u, w], [Approach::Above; 2]).unwrap())
}

/// A bridge's surface at `(u, v)`.
fn at(out: &Bridged, u: f64, w: f64) -> Point3 {
    Point3::from_array(out.surface.point([u, w], [Approach::Above; 2]).unwrap())
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Stations along a straight run from `a` to `b`, leaving in `leave` with `bend`.
fn run(a: Point3, b: Point3, n: usize, leave: Vec3, bend: Vec3) -> Vec<SectionFrame> {
    (0..n)
        .map(|i| {
            let t = i as f64 / (n - 1) as f64;
            SectionFrame {
                p: p(
                    a.x + (b.x - a.x) * t,
                    a.y + (b.y - a.y) * t,
                    a.z + (b.z - a.z) * t,
                ),
                leave,
                bend,
                bend_change: v(0.0, 0.0, 0.0),
            }
        })
        .collect()
}

// ---- boundary patches ----

#[test]
fn a_g1_bridge_between_parallel_lines_is_their_plane() {
    let a = Boundary {
        frames: run(
            p(0.0, 0.0, 0.0),
            p(10.0, 0.0, 0.0),
            9,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order: EndOrder::G1,
    };
    let b = Boundary {
        frames: run(
            p(0.0, 10.0, 0.0),
            p(10.0, 10.0, 0.0),
            9,
            v(0.0, -1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order: EndOrder::G1,
    };
    let out = boundary_patch(&[a, b], 0.0, 9, &mut PlainCx::new().cx(&doc())).unwrap();
    for (u, w) in [(0.0, 0.0), (0.5, 0.25), (0.3, 0.9), (1.0, 1.0)] {
        let q = at(&out, u, w);
        near(q.z, 0.0, 1e-9);
        near(q.x, 10.0 * w, 1e-9);
    }
    near(at(&out, 0.5, 0.5).y, 5.0, 1e-9);
    near(area_of(&out.made.as_ref().unwrap().body), 100.0, 1e-6);
    assert!(out.through < 1e-9);
}

#[test]
fn a_g2_bridge_holds_the_tangent_and_curvature_of_a_circle_at_both_ends() {
    // the circle x^2 + (z - r)^2 = r^2 left at the origin along +x and arrived at, from the
    // other boundary, at angle phi: tangent, curvature vector (centre - p) / r^2
    let (r, phi) = (10.0_f64, 0.6_f64);
    let n = 9;
    let a_frames = run(
        p(0.0, 0.0, 0.0),
        p(0.0, 8.0, 0.0),
        n,
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0 / r),
    );
    let end = p(r * phi.sin(), 0.0, r * (1.0 - phi.cos()));
    let b_frames = run(
        end,
        p(end.x, 8.0, end.z),
        n,
        v(-phi.cos(), 0.0, -phi.sin()),
        v(-phi.sin() / r, 0.0, phi.cos() / r),
    );
    let out = boundary_patch(
        &[
            Boundary {
                frames: a_frames,
                order: EndOrder::G2,
            },
            Boundary {
                frames: b_frames,
                order: EndOrder::G2,
            },
        ],
        0.0,
        n,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    at_point(at(&out, 0.0, 0.5), 0.0, 4.0, 0.0, 1e-9);
    at_point(at(&out, 1.0, 0.5), end.x, 4.0, end.z, 1e-9);
    // the section curve leaves each end along its tangent with the circle's curvature: from a
    // point a small step in, `2 (d . n) / (d . t)^2` is the curvature, to the step's order
    for (u0, du, tangent, normal) in [
        (0.0, 1.0, v(1.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
        (
            1.0,
            -1.0,
            v(-phi.cos(), 0.0, -phi.sin()),
            v(-phi.sin(), 0.0, phi.cos()),
        ),
    ] {
        let q0 = at(&out, u0, 0.5);
        let curvature = |h: f64| {
            let d = at(&out, u0 + du * h, 0.5) - q0;
            2.0 * d.dot(normal) / d.dot(tangent).powi(2)
        };
        let k = 2.0 * curvature(5e-4) - curvature(1e-3);
        near(k, 1.0 / r, 2e-3);
        let d = at(&out, u0 + du * 1e-4, 0.5) - q0;
        near(d.dot(normal) / d.dot(tangent), 0.0, 1e-3);
    }
}

#[test]
fn a_patch_refuses_what_the_pin_refuses() {
    let line = |y: f64, order| Boundary {
        frames: run(
            p(0.0, y, 0.0),
            p(10.0, y, 0.0),
            5,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order,
    };
    let two = [line(0.0, EndOrder::G1), line(10.0, EndOrder::G1)];
    assert!(
        boundary_patch(&two[..1], 0.0, 5, &mut PlainCx::new().cx(&doc()))
            .is_err_and(|e| e == BridgeError::BoundaryCount(1))
    );
    assert_eq!(
        boundary_patch(&two, 0.0, 1, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::Samples(1)
    );
    for c in [4.0, -1.0, f64::NAN] {
        assert!(matches!(
            boundary_patch(&two, c, 5, &mut PlainCx::new().cx(&doc())),
            Err(BridgeError::Crown(_))
        ));
    }
    assert!(matches!(
        boundary_patch(&two, 0.0, 6, &mut PlainCx::new().cx(&doc())),
        Err(BridgeError::StationCount {
            boundary: 0,
            count: 5,
            samples: 6
        })
    ));
    let mut nan = two.clone();
    nan[1].frames[2].p.x = f64::NAN;
    assert_eq!(
        boundary_patch(&nan, 0.0, 5, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::NotFinite { boundary: 1 }
    );
    let mut noleave = two.clone();
    noleave[0].frames[1].leave = v(0.0, 0.0, 0.0);
    assert_eq!(
        boundary_patch(&noleave, 0.0, 5, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::NoLeave { boundary: 0 }
    );
    let point = Boundary {
        frames: run(
            p(1.0, 1.0, 0.0),
            p(1.0, 1.0, 0.0),
            5,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order: EndOrder::G0,
    };
    assert_eq!(
        boundary_patch(
            &[two[0].clone(), point],
            0.0,
            5,
            &mut PlainCx::new().cx(&doc())
        )
        .unwrap_err(),
        BridgeError::NoLength { boundary: 1 }
    );
    // three boundaries running on into one another: the pin's Gregory corner, refused by name
    let tri = |a: Point3, b: Point3| Boundary {
        frames: run(a, b, 5, v(0.0, 1.0, 0.0), v(0.0, 0.0, 0.0)),
        order: EndOrder::G0,
    };
    let (x, y, z) = (p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(5.0, 8.0, 0.0));
    assert_eq!(
        boundary_patch(
            &[tri(x, y), tri(y, z), tri(z, x)],
            0.0,
            5,
            &mut PlainCx::new().cx(&doc())
        )
        .unwrap_err(),
        BridgeError::Unsupported(BridgeUnsupported::GregoryCorner { sides: 3 })
    );
    // and a loop that does not close
    assert!(matches!(
        boundary_patch(
            &[tri(x, y), tri(y, z), tri(p(0.0, 5.0, 0.0), x)],
            0.0,
            5,
            &mut PlainCx::new().cx(&doc())
        ),
        Err(BridgeError::LoopGap { boundary: 1, .. })
    ));
}

#[test]
fn a_loft_blend_passes_through_every_section() {
    let sec = |y: f64| {
        run(
            p(0.0, y, 0.0),
            p(10.0, y, 0.0),
            5,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        )
    };
    let out = loft_blend(
        &[sec(0.0), sec(3.0), sec(10.0)],
        [EndOrder::G0, EndOrder::G0],
        [0.0, 0.0],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    for (u, y) in [(0.0, 0.0), (0.5, 3.0), (1.0, 10.0)] {
        for w in [0.0, 0.3, 1.0] {
            let q = at(&out, u, w);
            near(q.y, y, 1e-9);
            near(q.z, 0.0, 1e-9);
            near(q.x, 10.0 * w, 1e-9);
        }
    }
}

// ---- blends between chains ----

fn slab(x: f64, h: f64) -> Brep {
    block(
        &Frame::new(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        [10.0, 10.0, h].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

fn side<'a>(body: &'a Brep, edge: &'a EdgeId, order: EndOrder) -> ChainSide<'a> {
    ChainSide {
        body,
        chain: std::slice::from_ref(edge),
        order,
        align: None,
        seam: None,
    }
}

/// The one face of a blend between chains that turn no corner.
fn only(out: &Between) -> &BetweenFace {
    assert_eq!(out.faces.len(), 1);
    &out.faces[0]
}

/// The edge of `b` whose ends are both on the plane `axis = value`... picked by its middle.
fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(at)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| {
            let mids: Vec<_> = b
                .edges()
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        Some(curve.point(0.5 * (interval.min() + interval.max())))
                    }
                    EdgeShape::Collapsed => None,
                })
                .collect();
            panic!("no edge through {at:?}: middles {mids:?}")
        })
        .id()
}

/// The edges of `b` lying in the plane `z = h`, run on from one another.
fn rim(b: &Brep, h: f64) -> Vec<EdgeId> {
    let flat: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.min()).z == h && curve.point(interval.max()).z == h
            }
            EdgeShape::Collapsed => false,
        })
        .collect();
    assert_eq!(flat.len(), 4);
    let mut out = vec![flat[0].id()];
    let mut end = flat[0].ends()[1];
    while out.len() < 4 {
        let next = flat
            .iter()
            .find(|e| !out.contains(&e.id()) && e.ends().contains(&end))
            .unwrap();
        end = if next.ends()[0] == end {
            next.ends()[1]
        } else {
            next.ends()[0]
        };
        out.push(next.id());
    }
    out
}

#[test]
fn a_ruled_blend_between_two_edges_is_the_strip_between_them() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let (ea, eb) = (
        edge_at(&a, p(10.0, 5.0, 10.0)),
        edge_at(&b, p(20.0, 5.0, 5.0)),
    );
    let out = blend_between(
        &side(&a, &ea, EndOrder::G0),
        &side(&b, &eb, EndOrder::G0),
        [0.0, 0.0],
        9,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(!out.closed);
    // a strip from z = 10 down to z = 5 across 10 in x: sqrt(10^2 + 5^2) by 10
    near(
        area_of(&only(&out).blend.made.as_ref().unwrap().body),
        10.0 * 125.0_f64.sqrt(),
        1e-6,
    );
    let m = at(&only(&out).blend, 0.5, 0.5);
    at_point(m, 15.0, 5.0, 7.5, 1e-9);
}

#[test]
fn a_g1_blend_leaves_each_top_face_flat_and_meets_halfway() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let (ea, eb) = (
        edge_at(&a, p(10.0, 5.0, 10.0)),
        edge_at(&b, p(20.0, 5.0, 5.0)),
    );
    let out = blend_between(
        &side(&a, &ea, EndOrder::G1),
        &side(&b, &eb, EndOrder::G1),
        [0.0, 0.0],
        9,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // symmetric in x and z about the middle (15, 7.5): every station is on the S-curve's centre
    for w in [0.0, 0.3, 1.0] {
        let q = at(&only(&out).blend, 0.5, w);
        at_point(q, 15.0, 10.0 * w, 7.5, 1e-6);
        // near its ends it runs flat along the top faces
        near(at(&only(&out).blend, 0.02, w).z, 10.0, 0.01);
        near(at(&only(&out).blend, 0.98, w).z, 5.0, 0.01);
    }
}

#[test]
fn two_closed_rims_pair_corner_to_corner_whichever_way_they_run() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let ra = rim(&a, 10.0);
    let mut rb = rim(&b, 5.0);
    for reversed in [false, true] {
        if reversed {
            rb.reverse();
        }
        let sa = ChainSide {
            body: &a,
            chain: &ra,
            order: EndOrder::G0,
            align: None,
            seam: None,
        };
        let sb = ChainSide {
            body: &b,
            chain: &rb,
            order: EndOrder::G0,
            align: None,
            seam: None,
        };
        let out = blend_between(&sa, &sb, [0.0, 0.0], 17, &mut PlainCx::new().cx(&doc())).unwrap();
        assert!(out.closed);
        // a face to each side of the square, its boundaries on the rims (row PF3349)
        assert_eq!(out.faces.len(), 4);
        let zone = doc().resolution().zone().mm();
        assert_eq!(out.gap.exceeds(zone), Some(false), "{:?}", out.gap);
        // The ruled strip between the rims: each side of the square moves by (20, 0, -5), so a
        // side along x adds |x cross d| = 5 a mm and a side along y 20.6155 a mm.
        let strip = 20.0 * 5.0 + 20.0 * (20.0f64 * 20.0 + 5.0 * 5.0).sqrt();
        let area: f64 = (out.faces.iter())
            .map(|f| area_of(&f.blend.made.as_ref().unwrap().body))
            .sum();
        near(area, strip, 1e-6);
        for (k, f) in out.faces.iter().enumerate() {
            assert_eq!(f.stations, 5);
            assert_eq!(f.ends, [[FaceEnd::Corner; 2]; 2]);
            assert_eq!([f.edges[0].len(), f.edges[1].len()], [1, 1]);
            // with no pick the first face starts where the first chain does
            assert_eq!(f.edges[0][0], ra[k]);
            // every station of the first rim meets its partner 20 along x and 5 down: no twist
            for w in [0.0, 0.1, 0.35, 0.5, 0.8] {
                let (q0, q1) = (at(&f.blend, 0.0, w), at(&f.blend, 1.0, w));
                at_point(q1, q0.x + 20.0, q0.y, q0.z - 5.0, 1e-9);
            }
        }
    }
}

#[test]
fn a_blend_refuses_what_the_pin_refuses() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let ea = edge_at(&a, p(10.0, 5.0, 10.0));
    let eb = edge_at(&b, p(20.0, 5.0, 5.0));
    let ra = rim(&a, 10.0);
    let sa = side(&a, &ea, EndOrder::G0);
    let sb = side(&b, &eb, EndOrder::G0);
    assert_eq!(
        blend_between(&sa, &sb, [0.0, 0.0], 4, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::BetweenStations(4)
    );
    let mut bad = sb;
    bad.seam = Some(p(f64::NAN, 0.0, 0.0));
    assert_eq!(
        blend_between(&sa, &bad, [0.0, 0.0], 9, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::AlignSeam
    );
    let closed = ChainSide {
        body: &a,
        chain: &ra,
        order: EndOrder::G0,
        align: None,
        seam: None,
    };
    assert_eq!(
        blend_between(&closed, &sb, [0.0, 0.0], 9, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::ClosedOpen
    );
}

// ---- boundary surfaces ----

fn pts(points: &[(f64, f64, f64)]) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Points(points.iter().map(|&(x, y, z)| p(x, y, z)).collect()),
        order: EndOrder::G0,
        strength: None,
    }
}

fn surface(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Result<Made<FaceId>, BridgeError> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc()))?;
    assert_eq!(m.faces.basis, None, "a G0 surface is proved");
    Ok(Made {
        body: m.body,
        faces: m.faces.face,
    })
}

#[test]
fn four_straight_curves_make_a_coons_rectangle() {
    let us = [
        pts(&[(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)]),
        pts(&[(0.0, 6.0, 0.0), (10.0, 6.0, 0.0)]),
    ];
    let vs = [
        pts(&[(0.0, 0.0, 0.0), (0.0, 6.0, 0.0)]),
        pts(&[(10.0, 0.0, 0.0), (10.0, 6.0, 0.0)]),
    ];
    let made = surface(&us, &vs).unwrap();
    near(area_of(&made.body), 60.0, 1e-8);
    let q = on(&made, 0.5, 0.5);
    at_point(q, 5.0, 3.0, 0.0, 1e-9);
}

#[test]
fn a_grid_of_curves_makes_a_gordon_plane() {
    let hs: Vec<BoundaryCurve> = [0.0, 5.0, 10.0]
        .iter()
        .map(|&y| pts(&[(0.0, y, 0.0), (10.0, y, 0.0)]))
        .collect();
    let vs: Vec<BoundaryCurve> = [0.0, 5.0, 10.0]
        .iter()
        .map(|&x| pts(&[(x, 0.0, 0.0), (x, 10.0, 0.0)]))
        .collect();
    let made = surface(&hs, &vs).unwrap();
    near(area_of(&made.body), 100.0, 1e-7);
}

/// One curve across two (the pin's network with one crossing curve, swapped so the two are
/// the u-curves): the lines `y = 0` and `y = 6` from `x = 0` to `10` and the line `x = 5`
/// across them, either way round, make the rectangle of area 60; the two lines given as `v`
/// only are their loft, the same rectangle.
#[test]
fn one_curve_across_two_and_curves_one_way_as_v_build() {
    let a = || pts(&[(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)]);
    let b = || pts(&[(0.0, 6.0, 0.0), (10.0, 6.0, 0.0)]);
    let mid = || pts(&[(5.0, 0.0, 0.0), (5.0, 6.0, 0.0)]);
    for made in [
        surface(&[a(), b()], &[mid()]).unwrap(),
        surface(&[mid()], &[a(), b()]).unwrap(),
        surface(&[], &[a(), b()]).unwrap(),
    ] {
        near(area_of(&made.body), 60.0, 1e-8);
    }
}

#[test]
fn a_boundary_surface_refuses_what_it_does_not_build_by_name() {
    let line = || pts(&[(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)]);
    let other = || pts(&[(0.0, 5.0, 0.0), (10.0, 5.0, 0.0)]);
    // One curve each way (the pin's `OneCurve`); a curve with none across.
    assert_eq!(
        surface(&[line()], &[other()]).unwrap_err(),
        BridgeError::Curves { us: 1, vs: 1 }
    );
    assert_eq!(
        surface(&[line()], &[]).unwrap_err(),
        BridgeError::Curves { us: 1, vs: 0 }
    );
    let mut g1 = line();
    g1.order = EndOrder::G1;
    // Points have no face to hold against.
    assert_eq!(
        surface(&[g1.clone(), other()], &[line(), other()]).unwrap_err(),
        BridgeError::NoFace { curve: 0 }
    );
    // Held curves both ways are built (#23840): the points still have no face.
    assert_eq!(
        surface(&[g1.clone(), other()], &[g1, other()]).unwrap_err(),
        BridgeError::NoFace { curve: 0 }
    );
    assert!(matches!(
        surface(&[pts(&[(0.0, 0.0, 0.0)]), other()], &[line(), other()]),
        Err(BridgeError::Points { curve: 0 })
    ));
}

fn rectangle(x0: f64, x1: f64) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    let plane = scx_surface::Plane::new(
        Frame::new(p(x0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
    );
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, x1 - x0).unwrap(),
        Extent1d::new(0.0, 6.0).unwrap(),
    ));
    face(
        &Surface::Plane(plane),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_join_sews_sheets_that_share_an_edge_and_refuses_those_that_do_not() {
    let (a, b) = (rectangle(0.0, 10.0), rectangle(10.0, 20.0));
    let joined = with_cx(|cx| boundary_join(&a, &b, cx)).unwrap();
    near(area_of(&joined), 120.0, 1e-7);
    let apart = rectangle(30.0, 40.0);
    assert_eq!(
        with_cx(|cx| boundary_join(&a, &apart, cx)).unwrap_err(),
        BridgeError::NoSharedEdge
    );
}

fn box_at(x: f64, y: f64) -> Brep {
    block(
        &Frame::new(p(x, y, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        [10.0, 8.0, 6.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

/// The top-front edge, the front-right upright and the bottom-right edge of the block at `(x, y)`:
/// no one face bounds all three.
fn three_faces(b: &Brep, x: f64, y: f64) -> Vec<EdgeId> {
    vec![
        edge_at(b, p(x + 5.0, y, 6.0)),
        edge_at(b, p(x + 10.0, y, 3.0)),
        edge_at(b, p(x + 10.0, y + 4.0, 0.0)),
    ]
}

#[test]
fn a_blend_between_chains_along_several_faces_builds() {
    let (a, b) = (box_at(0.0, 0.0), box_at(20.0, 16.0));
    let (ca, cb) = (three_faces(&a, 0.0, 0.0), three_faces(&b, 20.0, 16.0));
    let side = |body, chain: &'static [EdgeId]| ChainSide {
        body,
        chain,
        order: EndOrder::G0,
        align: None,
        seam: None,
    };
    let (ca, cb): (&'static [EdgeId], &'static [EdgeId]) = (
        Box::leak(ca.into_boxed_slice()),
        Box::leak(cb.into_boxed_slice()),
    );
    let out = blend_between(
        &side(&a, ca),
        &side(&b, cb),
        [0.0, 0.0],
        25,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(!out.closed);
    // a face to each edge, its boundaries on the chains (row PF3349)
    assert_eq!(out.faces.len(), 3);
    let zone = doc().resolution().zone().mm();
    assert_eq!(out.gap.exceeds(zone), Some(false), "{:?}", out.gap);
    // The boundaries pass through the chains' vertices, each its partner's 20 along x and 16
    // along y away.
    let stops = [
        p(0.0, 0.0, 6.0),
        p(10.0, 0.0, 6.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 8.0, 0.0),
    ];
    for (f, w) in out.faces.iter().zip(stops.windows(2)) {
        for (v, q) in [(0.0, w[0]), (1.0, w[1])] {
            at_point(at(&f.blend, 0.0, v), q.x, q.y, q.z, 1e-9);
            at_point(at(&f.blend, 1.0, v), q.x + 20.0, q.y + 16.0, q.z, 1e-9);
        }
    }
    let ends = |k: usize| out.faces[k].ends[0];
    assert_eq!(ends(0), [FaceEnd::ChainEnd, FaceEnd::Corner]);
    assert_eq!(ends(1), [FaceEnd::Corner; 2]);
    assert_eq!(ends(2), [FaceEnd::Corner, FaceEnd::ChainEnd]);
    // Ruled between partners, each station moving by d = (20, 16, 0): the area is the integral
    // of |tangent x d| along the chain: the top-front edge (x, 10 long) gives 10 * 16, the
    // upright (down z, 6 long) 6 * |(16, -20, 0)| = 6 * sqrt(656), the bottom edge (y, 8 long) 8 * 20.
    let want = 160.0 + 6.0 * 656.0f64.sqrt() + 160.0;
    let area: f64 = (out.faces.iter())
        .map(|f| area_of(&f.blend.made.as_ref().unwrap().body))
        .sum();
    near(area, want, 1e-6);
}

/// A blend surface of degree 1 along its chains whose boundary rows run through the corners of
/// the blocks' three-edge chains (`three_faces`), each row going on `past` beyond its chain's
/// end along the last edge.
fn rows_through_corners(past: f64) -> NurbsSurface<3> {
    let row = |x: f64, y: f64| {
        let mut r = vec![
            [x, y, 6.0],
            [x + 10.0, y, 6.0],
            [x + 10.0, y, 0.0],
            [x + 10.0, y + 8.0, 0.0],
        ];
        if past > 0.0 {
            r.push([x + 10.0, y + 8.0 + past, 0.0]);
        }
        r
    };
    let points = [row(0.0, 0.0), row(20.0, 16.0)].concat();
    let n = points.len() / 2;
    let mut v = vec![0.0, 0.0];
    v.extend((1..n - 1).map(|i| i as f64 / (n - 1) as f64));
    v.extend([1.0, 1.0]);
    NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, v).unwrap(),
        Net::new(2, n, points).unwrap(),
        None,
    )
    .unwrap()
}

/// The boundary gap is read both ways (review of row PF3068): a row that lies on every edge of
/// a chain of several edges but goes on 2 past its end is 2 from the chain, though every point
/// of the chain is on the row; the same row stopped at the chain's end is within the zone.
#[test]
fn a_blend_row_past_its_chains_end_is_read_from_the_row_too() {
    let (a, b) = (box_at(0.0, 0.0), box_at(20.0, 16.0));
    let (ca, cb) = (three_faces(&a, 0.0, 0.0), three_faces(&b, 20.0, 16.0));
    let (sa, sb) = (side_of(&a, &ca), side_of(&b, &cb));
    let zone = doc().resolution().zone().mm();
    let past = with_cx(|cx| boundary_gap(&sa, &sb, &rows_through_corners(2.0), cx)).unwrap();
    assert!(
        past.upper() >= 2.0 - 1e-9 && past.lower() <= 2.0 + 1e-9,
        "{past:?}"
    );
    assert_ne!(past.exceeds(zone), Some(false), "{past:?}");
    let on = with_cx(|cx| boundary_gap(&sa, &sb, &rows_through_corners(0.0), cx)).unwrap();
    assert_eq!(on.exceeds(zone), Some(false), "{on:?}");
}

fn side_of<'a>(body: &'a Brep, chain: &'a [EdgeId]) -> ChainSide<'a> {
    ChainSide {
        body,
        chain,
        order: EndOrder::G0,
        align: None,
        seam: None,
    }
}

fn chain_of(body: &Brep, edges: Vec<EdgeId>) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Chain {
            body: body.clone(),
            edges,
        },
        order: EndOrder::G0,
        strength: None,
    }
}

#[test]
fn curves_in_one_direction_are_skinned() {
    // Three parallel lines of length 10 at y = 0, 4 and 10, z = 0: the skin is the plane z = 0,
    // x = 10 u, area 10 * 10, and every line is on it.
    let l = |y: f64| pts(&[(0.0, y, 0.0), (10.0, y, 0.0)]);
    let out = surface(&[l(0.0), l(4.0), l(10.0)], &[]).unwrap();
    near(area_of(&out.body), 100.0, 1e-9);
    at_point(on(&out, 0.0, 0.0), 0.0, 0.0, 0.0, 1e-9);
    at_point(on(&out, 1.0, 1.0), 10.0, 10.0, 0.0, 1e-9);
    // The middle line is at the parameter 4 / 10 (chord length across).
    at_point(on(&out, 0.3, 0.4), 3.0, 4.0, 0.0, 1e-9);
    // A curve run the other way is turned to run with the rest.
    let back = pts(&[(10.0, 4.0, 0.0), (0.0, 4.0, 0.0)]);
    let out = surface(&[l(0.0), back, l(10.0)], &[]).unwrap();
    near(area_of(&out.body), 100.0, 1e-9);
    // Arcs of a quarter circle at heights 0 and 6 make the quarter cylinder: area (pi / 2) r h.
    let arc = |z: f64| {
        let pts: Vec<(f64, f64, f64)> = (0..=8)
            .map(|i| {
                let a = core::f64::consts::FRAC_PI_2 * f64::from(i) / 8.0;
                (3.0 * a.cos(), 3.0 * a.sin(), z)
            })
            .collect();
        pts
    };
    let cyl = surface(&[pts(&arc(0.0)), pts(&arc(6.0))], &[]).unwrap();
    let want = core::f64::consts::FRAC_PI_2 * 3.0 * 6.0;
    assert!(
        (area_of(&cyl.body) - want).abs() < 2e-3 * want,
        "{} vs {want}",
        area_of(&cyl.body)
    );
}

#[test]
fn a_side_of_several_edges_is_one_curve() {
    // The top-front edge and the front-right upright of two slabs 20 apart in x, each pair an
    // L (0,0,10) - (10,0,10) - (10,0,0) of two edges, chained into one curve each. The chain
    // is one curve: its joint is the middle of its parameter, at the L's corner. The L turns by
    // 90 degrees there, so the loft is refused naming that corner (the pin's fit refuses it,
    // `NotFitted` naming the joint; built through, the skin would crease along the joint's iso
    // line, PF4615).
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 10.0));
    let l_a = chain_of(
        &a,
        vec![
            edge_at(&a, p(5.0, 0.0, 10.0)),
            edge_at(&a, p(10.0, 0.0, 5.0)),
        ],
    );
    let l_b = chain_of(
        &b,
        vec![
            edge_at(&b, p(25.0, 0.0, 10.0)),
            edge_at(&b, p(30.0, 0.0, 5.0)),
        ],
    );
    let e = surface(&[l_a, l_b], &[]).map(|m| m.faces).unwrap_err();
    let BridgeError::Corner { curve, at, turn } = e else {
        panic!("not a corner: {e:?}");
    };
    assert_eq!(curve, 0);
    at_point(at, 10.0, 0.0, 10.0, 1e-9);
    near(turn, core::f64::consts::FRAC_PI_2, 1e-12);
}

#[test]
fn a_point_side_makes_a_three_sided_patch() {
    // A quarter disc: the arc from (5, 0) to (0, 5) (a cubic through points of the circle), the
    // centre as a point, the two radii. Over the plane the patch is the sector: area 25 pi / 4
    // up to the arc's fit; the apex is a collapsed edge.
    let arc: Vec<(f64, f64, f64)> = (0..=16)
        .map(|i| {
            let a = core::f64::consts::FRAC_PI_2 * f64::from(i) / 16.0;
            (5.0 * a.cos(), 5.0 * a.sin(), 0.0)
        })
        .collect();
    let apex = BoundaryCurve {
        source: CurveSource::Point(p(0.0, 0.0, 0.0)),
        order: EndOrder::G0,
        strength: None,
    };
    let x = pts(&[(5.0, 0.0, 0.0), (0.0, 0.0, 0.0)]);
    let y = pts(&[(0.0, 5.0, 0.0), (0.0, 0.0, 0.0)]);
    let out = surface(&[pts(&arc), apex], &[x, y]).unwrap();
    let want = 25.0 * core::f64::consts::PI / 4.0;
    assert!(
        (area_of(&out.body) - want).abs() < 2e-3 * want,
        "{} vs {want}",
        area_of(&out.body)
    );
    assert_eq!(out.body.faces().len(), 1);
    // Two points are no patch.
    let nope = BoundaryCurve {
        source: CurveSource::Point(p(f64::NAN, 0.0, 0.0)),
        order: EndOrder::G0,
        strength: None,
    };
    assert!(matches!(
        surface(
            &[pts(&arc), nope],
            &[
                pts(&[(5.0, 0.0, 0.0), (0.0, 0.0, 0.0)]),
                pts(&[(0.0, 5.0, 0.0), (0.0, 0.0, 0.0)])
            ]
        ),
        Err(BridgeError::Points { curve: 1 })
    ));
}

// ---- G1 and G2 against an edge's face (row PT37c) ----

/// A flat sheet `x0..x1` by `0..6` at height `z`, its normal +z.
fn flat(x0: f64, x1: f64, z: f64) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    let plane = scx_surface::Plane::new(
        Frame::new(p(x0, 0.0, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
    );
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, x1 - x0).unwrap(),
        Extent1d::new(0.0, 6.0).unwrap(),
    ));
    face(
        &Surface::Plane(plane),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A quarter of a cylinder of radius `r` about the z axis, from `x` to `y` (angles 0 to
/// pi/2), 6 tall: its open edge at angle pi/2 is the line `x = 0, y = r`.
fn quarter(r: f64) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    let cyl = scx_surface::Cylinder::new(
        Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        // The cylinder's u is arc length.
        Extent1d::new(0.0, core::f64::consts::FRAC_PI_2 * r).unwrap(),
        Extent1d::new(0.0, 6.0).unwrap(),
    ));
    face(
        &Surface::Cylinder(cyl),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn held(body: &Brep, at: Point3, order: EndOrder) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Edge {
            body: body.clone(),
            edge: edge_at(body, at),
        },
        order,
        strength: None,
    }
}

fn held_surface(u: &[BoundaryCurve]) -> Made<FaceId> {
    held_network(u, &[])
}

/// A held surface that builds, without the import check: a strength near a fold leaves the
/// surface regular but nearly singular across a line, which the sampled health check calls a
/// fold (the pin's tests measure the section's slope instead).
fn held_near_fold(u: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, &[], &mut PlainCx::new().cx(&doc())).unwrap();
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

fn held_network(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(
        m.faces.basis.and_then(|b| b.owed()),
        Some(scx_num::cert::Owed::BoundaryContinuity)
    );
    let clean = with_cx(|cx| scx_check::check(&m.body, cx, scx_check::Scope::Import)).unwrap();
    assert!(clean.list.is_empty(), "{clean:?}");
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

/// The patch's unit normal and its normal curvature across (along `S_v`) at `(u, w)`.
fn across(made: &Made<FaceId>, u: f64, w: f64) -> (Vec3, f64) {
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let uv = scx_num::vector2d::Point2::new(u, w);
    let side = [Approach::Above; 2];
    let n = s.normal(uv, side).unwrap().as_vec();
    let sv = s.jet::<1>(uv, side).get(0, 1).unwrap();
    (n, s.normal_curvature(uv, side, sv).unwrap().along)
}

#[test]
fn a_loft_held_g1_between_two_flat_sheets_leaves_each_flat() {
    // Sheet A ends at x = 10 (z = 0), sheet B starts at x = 20 (z = 5): the G1 loft from A's
    // edge to B's leaves each with its normal, +-z; the G0 loft is the straight ramp between.
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let ea = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G1);
    let made = held_surface(&[ea.clone(), eb.clone()]);
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        for w in [0.0, 1.0] {
            let (n, _) = across(&made, u, w);
            assert!(
                n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
                "normal {n:?} at ({u}, {w})"
            );
        }
    }
    let ramp = surface(
        &[
            BoundaryCurve {
                order: EndOrder::G0,
                ..ea
            },
            BoundaryCurve {
                order: EndOrder::G0,
                ..eb
            },
        ],
        &[],
    )
    .unwrap();
    let (n, _) = across(&ramp, 0.5, 0.0);
    assert!(n.cross(v(0.0, 0.0, 1.0)).length() > 0.1, "{n:?}");
}

/// The fit across a held curve is refined only where it misses (the pin's #24605): a loft
/// from sheet A's edge to a line with a narrow bump near a quarter of the way along. The
/// derivative across follows the bump, so the spans there are split, while the far quarter,
/// where the neighbour is straight, keeps the start mesh's eighths. The patch still leaves A
/// flat along the whole edge.
#[test]
fn a_held_fit_is_refined_only_where_it_misses() {
    let a = flat(0.0, 10.0, 0.0);
    let ea = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    // x = 20, z = 5, y from 0 to 6, pushed to x = 23 by the middle control point
    let knots = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.25, 0.3, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let ys = [0.0, 0.6, 1.2, 1.5, 1.8, 2.4, 6.0];
    let pts: Vec<[f64; 3]> = ys
        .iter()
        .enumerate()
        .map(|(i, &y)| [if i == 3 { 23.0 } else { 20.0 }, y, 5.0])
        .collect();
    let bump = scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap();
    let nb = curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(bump)), 0.0, 1.0);
    let made = held_surface(&[ea, nb]);
    for i in 0..=64 {
        let u = f64::from(i) / 64.0;
        let (n, _) = across(&made, u, 0.0);
        assert!(
            n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
            "normal {n:?} at {u}"
        );
    }
    let f = made.body.face(made.faces).unwrap();
    let Surface::Nurbs(s) = f.surface() else {
        panic!("not a NURBS face");
    };
    let mut ku: Vec<f64> = s.knots(scx_nurbs_surface::ParamAxis::U).to_vec();
    ku.dedup();
    // The curve runs by its length, so its own refit's knots are the surface's too; the held fit's
    // are the start mesh's eighths and halves of its spans, whole 1024ths. The grading widens the
    // spans by at most a factor two a span away from the bump (by its length, past a third of the
    // way along), so the last eighth is the start mesh's.
    let halved = |x: f64| (x * 1024.0).fract() == 0.0;
    let far: Vec<f64> = ku
        .iter()
        .copied()
        .filter(|&x| x >= 0.75 && halved(x))
        .collect();
    assert_eq!(far, [0.75, 0.8125, 0.875, 1.0], "{ku:?}");
    let near = ku
        .windows(2)
        .filter(|w| w[0] >= 0.1 && w[1] <= 0.5)
        .map(|w| w[1] - w[0])
        .fold(1.0_f64, f64::min);
    assert!(near <= 1.0 / 32.0, "{ku:?}");
    // fewer spans than equal spans of the finest width
    assert!(((ku.len() - 1) as f64) < 0.5 / near, "{ku:?}");
}

#[test]
fn a_loft_held_g2_to_a_cylinder_takes_its_curvature_across_the_edge() {
    // The cylinder of radius 10 about z, its open edge the line x = 0, y = 10; the loft runs
    // from it to the line x = -12, y = 0. Held G2, the patch's normal at the edge is the
    // cylinder's (+-y) and its normal curvature across is the cylinder's, -1/R about the
    // outward normal; held G1 only the normal is.
    let r = 10.0;
    let c = quarter(r);
    let far = || pts(&[(-12.0, 0.0, 0.0), (-12.0, 0.0, 6.0)]);
    let check = |order: EndOrder| {
        let made = held_surface(&[held(&c, p(0.0, r, 3.0), order), far()]);
        let mut worst: f64 = 0.0;
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let (n, bend) = across(&made, u, 0.0);
            assert!(n.cross(v(0.0, 1.0, 0.0)).length() <= 1e-6, "normal {n:?}");
            // The curvature about the outward normal +y.
            let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
            worst = worst.max((k + 1.0 / r).abs());
        }
        worst
    };
    let g2 = check(EndOrder::G2);
    assert!(g2 <= 1e-3 / r, "G2 curvature off by {g2}");
    let g1 = check(EndOrder::G1);
    assert!(g1 > 1e-2 / r, "G1 alone matched the curvature to {g1}");
}

#[test]
fn a_held_loft_refuses_what_has_no_face_or_more_than_one() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G0);
    // Points have no face.
    let mut g1 = pts(&[(10.0, 0.0, 0.0), (10.0, 6.0, 0.0)]);
    g1.order = EndOrder::G1;
    assert_eq!(
        boundary_surface(&[g1, eb.clone()], &[], &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::NoFace { curve: 0 }
    );
    // An edge between two faces of a block.
    let blk = box_at(0.0, 0.0);
    let inner = held(&blk, p(10.0, 4.0, 6.0), EndOrder::G1);
    assert!(matches!(
        boundary_surface(&[inner, eb.clone()], &[], &mut PlainCx::new().cx(&doc())),
        Err(BridgeError::Patch(scx_make::PatchError::Refused(
            scx_make::PatchRefusal::NotOpen { curve: 0 }
        )))
    ));
    // An inner curve of a loft.
    let mid = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let ends = || pts(&[(0.0, 20.0, 0.0), (6.0, 20.0, 0.0)]);
    assert_eq!(
        boundary_surface(&[ends(), mid, eb], &[], &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::InnerHeld { curve: 1 }
    );
    // G3 is not held.
    let g3 = held(&a, p(10.0, 3.0, 0.0), EndOrder::G3);
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G0);
    assert!(matches!(
        boundary_surface(&[g3, eb], &[], &mut PlainCx::new().cx(&doc())),
        Err(BridgeError::Patch(scx_make::PatchError::Unsupported(
            scx_make::PatchUnsupported::AcrossOrder
        )))
    ));
}

// ---- G1 and G2 on a network (row PT37d) ----

/// A side along `curve` over `lo..hi`.
fn curve_side(curve: scx_curve::Curve, lo: f64, hi: f64) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(scx_make::PatchSide::new(
            curve,
            scx_num::extent1d::Extent1d::new(lo, hi).unwrap(),
        )),
        order: EndOrder::G0,
        strength: None,
    }
}

/// The cubic from `(10, y, 0)` to `(20, y, 5)` level at both ends: `x` linear, `z` five
/// times the smoothstep.
fn s_curve(y: f64) -> BoundaryCurve {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let third = 10.0 / 3.0;
    let c = scx_nurbs::NurbsCurve::new(
        knots.unwrap(),
        vec![
            [10.0, y, 0.0],
            [10.0 + third, y, 0.0],
            [20.0 - third, y, 5.0],
            [20.0, y, 5.0],
        ],
        None,
    )
    .unwrap();
    curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(c)), 0.0, 1.0)
}

#[test]
fn a_network_held_g1_between_two_flat_sheets_leaves_each_flat() {
    // The two sheets of the loft test, with level S-curves across at y = 0 and y = 6: held
    // G1 both ways along x, the patch's normal on each held edge is +-z.
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let ea = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G1);
    // Coons (two each way), then Gordon through the S-curves' middle line as well.
    let mid = pts(&[(15.0, 0.0, 2.5), (15.0, 6.0, 2.5)]);
    for u in [vec![ea.clone(), eb.clone()], vec![ea, mid, eb]] {
        let made = held_network(&u, &[s_curve(0.0), s_curve(6.0)]);
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            for w in [0.0, 1.0] {
                let (n, _) = across(&made, u, w);
                assert!(
                    n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
                    "normal {n:?} at ({u}, {w})"
                );
            }
        }
    }
}

/// The arc of the circle of radius `r` about z at height `z`, from angle pi/2 on by `turn`.
fn arc(r: f64, z: f64, turn: f64) -> BoundaryCurve {
    use scx_num::frame::Sense;
    let c = scx_curve::Circle::new(
        Frame::new(p(0.0, 0.0, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let start = core::f64::consts::FRAC_PI_2;
    curve_side(scx_curve::Curve::Circle(c), start, start + turn)
}

#[test]
fn a_network_held_g2_to_a_cylinder_takes_its_curvature_across_the_edge() {
    // The cylinder of radius 10 continued past its open edge (x = 0, y = 10) by arcs at
    // z = 0 and z = 6 to the line at angle pi/2 + 0.6: held G2, the patch's normal at the
    // edge is the cylinder's and its normal curvature across is -1/R about the outward
    // normal, and the patch keeps to the cylinder.
    let (r, turn) = (10.0, 0.6);
    let c = quarter(r);
    let end = core::f64::consts::FRAC_PI_2 + turn;
    let (x, y) = (r * end.cos(), r * end.sin());
    let made = held_network(
        &[
            held(&c, p(0.0, r, 3.0), EndOrder::G2),
            pts(&[(x, y, 0.0), (x, y, 6.0)]),
        ],
        &[arc(r, 0.0, turn), arc(r, 6.0, turn)],
    );
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        let (n, bend) = across(&made, u, 0.0);
        assert!(n.cross(v(0.0, 1.0, 0.0)).length() <= 1e-6, "normal {n:?}");
        let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
        assert!((k + 1.0 / r).abs() <= 1e-3 / r, "curvature {k} at {u}");
        for j in 0..=8 {
            let w = f64::from(j) / 8.0;
            let q = s.point(scx_num::vector2d::Point2::new(u, w));
            let off = (q.x.hypot(q.y) - r).abs();
            assert!(off <= 1e-3, "{off} off the cylinder at ({u}, {w})");
        }
    }
}

#[test]
fn a_held_network_refuses_what_the_pin_refuses() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let ea = || held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let eb = || held(&b, p(20.0, 3.0, 5.0), EndOrder::G2);
    let run = |u: &[BoundaryCurve], w: &[BoundaryCurve]| {
        boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    let refused = |r| BridgeError::Patch(scx_make::PatchError::Refused(r));
    // A straight ramp across leaves the sheets at an angle.
    let ramp = |y: f64| pts(&[(10.0, y, 0.0), (20.0, y, 5.0)]);
    assert_eq!(
        run(&[ea(), eb()], &[ramp(0.0), ramp(6.0)]),
        refused(scx_make::PatchRefusal::CrossNotTangent { curve: 2 })
    );
    // The level S-curves meet B's flat sheet tangent but curved: held G2 against a plane.
    assert_eq!(
        run(&[ea(), eb()], &[s_curve(0.0), s_curve(6.0)]),
        refused(scx_make::PatchRefusal::CrossCurvature { curve: 2 })
    );
    // An inner held curve of a network.
    let mut inner = pts(&[(15.0, 0.0, 2.5), (15.0, 6.0, 2.5)]);
    inner.order = EndOrder::G1;
    assert_eq!(
        run(
            &[pts(&[(10.0, 0.0, 0.0), (10.0, 6.0, 0.0)]), inner, eb()],
            &[s_curve(0.0), s_curve(6.0)]
        ),
        BridgeError::InnerHeld { curve: 1 }
    );
}

/// The S-curve's sheet from `y = y0` to `y1` along the S-curve at `y = edge`: `z` five times
/// the smoothstep along `x` from 10 to 20, plus `lean (y - edge)` on the inner control points
/// (on all of them with `ends`): leaning across the S-curve, level at its ends unless `ends`.
fn s_sheet(y0: f64, y1: f64, edge: f64, lean: f64, ends: bool) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let cubic = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let linear = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
    let third = 10.0 / 3.0;
    let mut points = Vec::new();
    for (i, (x, z)) in [
        (10.0, 0.0),
        (10.0 + third, 0.0),
        (20.0 - third, 5.0),
        (20.0, 5.0),
    ]
    .into_iter()
    .enumerate()
    {
        let k = if ends || (i == 1 || i == 2) {
            lean
        } else {
            0.0
        };
        for y in [y0, y1] {
            points.push([x, y, z + k * (y - edge)]);
        }
    }
    let s = NurbsSurface::new(
        cubic.unwrap(),
        linear.unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    ));
    face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_network_held_g1_both_ways_takes_each_face_s_tangent_plane() {
    // The flat sheets of the loft test hold the lines at x = 10 and x = 20; the S-curves'
    // own sheets beside y = 0 and y = 6 hold the S-curves (#23840). The faces meet the
    // corners level, so the patch is the S-curves' sheet continued: its normal on every held
    // edge is the face's.
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, 0.0, false),
        s_sheet(6.0, 12.0, 6.0, 0.0, false),
    );
    let line = |x: f64, z: f64, body: &Brep| held(body, p(x, 3.0, z), EndOrder::G1);
    let side = |y: f64, body: &Brep| held(body, p(15.0, y, 2.5), EndOrder::G1);
    let made = held_network(
        &[line(10.0, 0.0, &a), line(20.0, 5.0, &b)],
        &[side(0.0, &c), side(6.0, &d)],
    );
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let side2 = [Approach::Above; 2];
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        for (uv, want) in [
            // u runs along the lines (y), v across them (x)
            ((t, 0.0), Some(v(0.0, 0.0, 1.0))),
            ((t, 1.0), Some(v(0.0, 0.0, 1.0))),
            ((0.0, t), None),
            ((1.0, t), None),
        ] {
            let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
            let n = s.normal(uv, side2).unwrap().as_vec();
            // On the S-curves' edges the sheet's normal is (-z'(x), 0, 1) normalised.
            let want = want.unwrap_or_else(|| {
                let q = s.point(uv);
                let x = (q.x - 10.0) / 10.0;
                let slope = 5.0 * 6.0 * x * (1.0 - x) / 10.0;
                v(-slope, 0.0, 1.0).normalized().unwrap().as_vec()
            });
            assert!(n.cross(want).length() <= 1e-5, "normal {n:?} at {uv:?}");
        }
        for j in 0..=8 {
            let w = f64::from(j) / 8.0;
            let q = s.point(scx_num::vector2d::Point2::new(t, w));
            let x = (q.x - 10.0) / 10.0;
            let z = 5.0 * x * x * (3.0 - 2.0 * x);
            assert!(
                (q.z - z).abs() <= 1e-4,
                "{} off the sheet at ({t}, {w})",
                q.z - z
            );
        }
    }
}

#[test]
fn a_network_held_both_ways_refuses_a_creased_corner_and_g2() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let run = |u: &[BoundaryCurve], w: &[BoundaryCurve]| {
        boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    let line = |x: f64, z: f64, body: &Brep, o| held(body, p(x, 3.0, z), o);
    // The sheet beside y = 0 leans 45 degrees across the S-curve: at the corner with the flat
    // sheet A the two tangent planes are 45 degrees apart.
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, 1.0, true),
        s_sheet(6.0, 12.0, 6.0, 0.0, false),
    );
    let side = |y: f64, body: &Brep, o| held(body, p(15.0, y, 2.5), o);
    let err = run(
        &[
            line(10.0, 0.0, &a, EndOrder::G1),
            line(20.0, 5.0, &b, EndOrder::G1),
        ],
        &[side(0.0, &c, EndOrder::G1), side(6.0, &d, EndOrder::G1)],
    );
    let BridgeError::Patch(scx_make::PatchError::Refused(scx_make::PatchRefusal::CreasedCorner {
        u,
        v: vv,
        degrees,
    })) = err
    else {
        panic!("{err:?}");
    };
    assert_eq!((u, vv), (0, 2));
    assert!((degrees - 45.0).abs() < 1e-6, "{degrees}");
    // G2 on a curve of either family, held both ways: not built (the pin's too).
    let level = s_sheet(-6.0, 0.0, 0.0, 0.0, false);
    assert_eq!(
        run(
            &[
                line(10.0, 0.0, &a, EndOrder::G2),
                line(20.0, 5.0, &b, EndOrder::G1)
            ],
            &[side(0.0, &level, EndOrder::G1), side(6.0, &d, EndOrder::G1)],
        ),
        BridgeError::Patch(scx_make::PatchError::Unsupported(
            scx_make::PatchUnsupported::CurvatureBothWays
        ))
    );
}

#[test]
fn a_network_held_both_ways_follows_faces_that_lean_between_the_corners() {
    // As above, but the S-curves' sheets lean across them between the corners (level at
    // them): the fields' residuals over their coarse parts are not zero, and the weighted fit
    // carries them. The patch's normal on each S-curve is its sheet's, `(-z', -10 L, 10)` at
    // `s = (x - 10) / 10` with `z' = 30 s (1 - s)`, `L = 3 lean s (1 - s)`; on the lines +z.
    let lean = 0.4;
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, lean, false),
        s_sheet(6.0, 12.0, 6.0, lean, false),
    );
    let made = held_network(
        &[
            held(&a, p(10.0, 3.0, 0.0), EndOrder::G1),
            held(&b, p(20.0, 3.0, 5.0), EndOrder::G1),
        ],
        &[
            held(&c, p(15.0, 0.0, 2.5), EndOrder::G1),
            held(&d, p(15.0, 6.0, 2.5), EndOrder::G1),
        ],
    );
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let side = [Approach::Above; 2];
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        for (uv, line) in [
            ((t, 0.0), true),
            ((t, 1.0), true),
            ((0.0, t), false),
            ((1.0, t), false),
        ] {
            let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
            let n = s.normal(uv, side).unwrap().as_vec();
            let want = if line {
                v(0.0, 0.0, 1.0)
            } else {
                let x = (s.point(uv).x - 10.0) / 10.0;
                let (dz, l) = (30.0 * x * (1.0 - x), 3.0 * lean * x * (1.0 - x));
                v(-dz, -10.0 * l, 10.0).normalized().unwrap().as_vec()
            };
            assert!(
                n.cross(want).length() <= 1e-4,
                "normal {n:?} want {want:?} at {uv:?}"
            );
        }
    }
}

/// The bilinear sheet through the corners `p00`, `p01` (along v), `p10` (along u) and `p11`.
fn bilinear(p00: [f64; 3], p01: [f64; 3], p10: [f64; 3], p11: [f64; 3]) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let linear = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(
        linear(),
        linear(),
        Net::new(2, 2, vec![p00, p01, p10, p11]).unwrap(),
        None,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    ));
    face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The polynomial quadratic through the control points `a`, `b`, `c`.
fn quadratic(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> BoundaryCurve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let q = scx_nurbs::NurbsCurve::new(knots, vec![a, b, c], None).unwrap();
    curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(q)), 0.0, 1.0)
}

/// The pin's `conditions_on_both_ways_leave_both_faces_tangent` (#23840) on real faces: the
/// first u-curve (y = 0) and the first v-curve (x = 0) of the square [0, 10]^2 held G1, the
/// far curves `z = 2 t^2` rising from the plane z = 0. With `c` = 0 both faces are that plane;
/// with `c` = 0.01 the face beside the first v-curve is the saddle `z = c x y` over x < 0,
/// tangent to the plane at the corner but bending differently there, and the last u-curve
/// starts along its slope, `dz/dx = 10 c` at (0, 10). The patch leaves both faces tangent all
/// along both edges, within 0.01 degrees (the pin's bound).
#[test]
fn conditions_on_both_ways_leave_both_faces_tangent() {
    for c in [0.0, 0.01] {
        let plane = bilinear(
            [0.0, -10.0, 0.0],
            [0.0, 0.0, 0.0],
            [10.0, -10.0, 0.0],
            [10.0, 0.0, 0.0],
        );
        let z = |x: f64, y: f64| c * x * y;
        let saddle = bilinear(
            [-10.0, 0.0, z(-10.0, 0.0)],
            [-10.0, 10.0, z(-10.0, 10.0)],
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
        );
        let made = held_network(
            &[
                held(&plane, p(5.0, 0.0, 0.0), EndOrder::G1),
                quadratic(
                    [0.0, 10.0, 0.0],
                    [5.0, 10.0, 50.0 * c],
                    [10.0, 10.0, 100.0 * c + 2.0],
                ),
            ],
            &[
                held(&saddle, p(0.0, 5.0, 0.0), EndOrder::G1),
                quadratic(
                    [10.0, 0.0, 0.0],
                    [10.0, 5.0, 0.0],
                    [10.0, 10.0, 2.0 + 100.0 * c],
                ),
            ],
        );
        let f = made.body.face(made.faces).unwrap();
        let s = f.surface();
        let side = [Approach::Above; 2];
        let mut seen = [0, 0];
        for k in 0..=40 {
            let t = f64::from(k) / 40.0;
            for uv in [(t, 0.0), (t, 1.0), (0.0, t), (1.0, t)] {
                let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
                let q = s.point(uv);
                let n = s.normal(uv, side).unwrap().as_vec();
                let off = |want: Vec3| {
                    let want = want.normalized().unwrap().as_vec();
                    n.cross(want).length().asin().to_degrees()
                };
                if q.y.abs() < 1e-9 {
                    seen[0] += 1;
                    let o = off(v(0.0, 0.0, 1.0));
                    assert!(o < 0.01, "c = {c}: {o} degrees off the plane at {q:?}");
                }
                if q.x.abs() < 1e-9 {
                    seen[1] += 1;
                    let o = off(v(-c * q.y, 0.0, 1.0));
                    assert!(o < 0.01, "c = {c}: {o} degrees off the saddle at {q:?}");
                }
            }
        }
        assert!(seen.iter().all(|n| *n >= 41), "{seen:?}");
    }
}

/// The pin's `conditions_on_both_ways_with_curves_inside` (#23840): five u-curves and two
/// v-curves of the flat square [0, 10]^2, the first of each held G1 against the plane z = 0.
/// The u-curves put breaks inside the v-direction's interpolation, which the weighted fit
/// takes with its other breaks. The surface is the plane.
#[test]
fn conditions_on_both_ways_with_curves_inside() {
    let below = bilinear(
        [0.0, -10.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 0.0, 0.0],
    );
    let left = bilinear(
        [-10.0, 0.0, 0.0],
        [-10.0, 10.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
    );
    let mut us = vec![held(&below, p(5.0, 0.0, 0.0), EndOrder::G1)];
    for y in [2.5, 5.0, 7.5, 10.0] {
        us.push(pts(&[(0.0, y, 0.0), (10.0, y, 0.0)]));
    }
    let vs = [
        held(&left, p(0.0, 5.0, 0.0), EndOrder::G1),
        pts(&[(10.0, 0.0, 0.0), (10.0, 10.0, 0.0)]),
    ];
    let made = held_network(&us, &vs);
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    for i in 0..=10 {
        for j in 0..=10 {
            let q = s.point(scx_num::vector2d::Point2::new(
                f64::from(i) / 10.0,
                f64::from(j) / 10.0,
            ));
            assert!(q.z.abs() < 1e-9, "{q:?} off the plane");
        }
    }
}

// Tangent strength (#24168) and the fold check (#24168 review), the pin's
// `nurbs::network` tests on the flat sheets: the held edge of `flat(0, 10, 0)` runs along y at
// x = 10, its face behind it (outward +x), so a far line at x = 20 in the plane is the step
// `D = (10, 0, 0)` and the loft's section is `x(v) = 10 + 10 (sigma v + (1 - sigma) v^2)`.

/// `c` at the tangent strength `strength`.
fn strong(c: BoundaryCurve, strength: f64) -> BoundaryCurve {
    BoundaryCurve {
        strength: Some(strength),
        ..c
    }
}

/// The held edge of `flat(0, 10, 0)` at the strength `sigma`.
fn plane_edge(body: &Brep, sigma: f64) -> BoundaryCurve {
    strong(held(body, p(10.0, 3.0, 0.0), EndOrder::G1), sigma)
}

/// The line along y at `x`, height `z`.
fn y_line(x: f64, z: f64) -> BoundaryCurve {
    pts(&[(x, 0.0, z), (x, 6.0, z)])
}

/// The strength and largest that fits of a fold refusal of `curve`.
fn folds(r: Result<Made<FaceId>, BridgeError>, curve: usize) -> (f64, f64) {
    match r {
        Err(BridgeError::Patch(scx_make::PatchError::Refused(
            scx_make::PatchRefusal::StrengthFolds {
                curve: c,
                strength,
                largest,
            },
        ))) if c == curve => (strength, largest),
        other => panic!("not a fold of {curve}: {:?}", other.map(|m| m.faces)),
    }
}

/// `S_v` at `(u, w)` of the sheet's one face.
fn sv(made: &Made<FaceId>, u: f64, w: f64) -> Vec3 {
    let f = made.body.face(made.faces).unwrap();
    let uv = scx_num::vector2d::Point2::new(u, w);
    f.surface()
        .jet::<1>(uv, [Approach::Above; 2])
        .get(0, 1)
        .unwrap()
}

/// The least of `S_v . x` over a grid (21 along, 801 across): how fast the section runs
/// along the step.
fn least_along_x(made: &Made<FaceId>) -> f64 {
    let mut least = f64::INFINITY;
    for i in 0..=20 {
        for j in 0..=800 {
            let (u, w) = (f64::from(i) / 20.0, f64::from(j) / 800.0);
            least = least.min(sv(made, u, w).x);
        }
    }
    least
}

/// The pin's `strengths_out_of_range_are_refused`: a strength that is not a number from 0.1
/// to 3 is refused naming the curve, on a loft and on a network; the bounds build. A strength
/// on a curve not held is refused by the bridge.
#[test]
fn strengths_out_of_range_are_refused() {
    let a = flat(0.0, 10.0, 0.0);
    for sigma in [
        0.0,
        0.099,
        -1.0,
        3.001,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        let r = surface(&[y_line(20.0, 5.0), plane_edge(&a, sigma)], &[]);
        assert!(
            matches!(&r, Err(BridgeError::Patch(scx_make::PatchError::Refused(
                scx_make::PatchRefusal::StrengthOutOfRange { curve: 1, strength }
            ))) if strength.to_bits() == sigma.to_bits()),
            "{sigma}: {:?}",
            r.map(|m| m.faces)
        );
        let r = surface(
            &[plane_edge(&a, sigma), y_line(20.0, 5.0)],
            &[s_curve(0.0), s_curve(6.0)],
        );
        assert!(
            matches!(
                &r,
                Err(BridgeError::Patch(scx_make::PatchError::Refused(
                    scx_make::PatchRefusal::StrengthOutOfRange { curve: 0, .. }
                )))
            ),
            "{sigma}: {:?}",
            r.map(|m| m.faces)
        );
    }
    for sigma in [scx_make::MIN_STRENGTH, scx_make::MAX_STRENGTH] {
        held_surface(&[plane_edge(&a, sigma), y_line(20.0, 20.0)]);
    }
    let r = surface(&[strong(y_line(0.0, 5.0), 2.0), plane_edge(&a, 1.0)], &[]);
    assert!(
        matches!(r, Err(BridgeError::StrengthUnheld { curve: 0 })),
        "{:?}",
        r.map(|m| m.faces)
    );
}

/// The pin's `a_weaker_tangent_rises_less_above_a_neighbour_beside_a_wall`: the edge at the
/// top of a wall in the plane x = 10 (the surface leaves it straight up), the neighbouring
/// line 10 mm along x at the same height. The section is the quadratic with the edge's value,
/// the tangent `sigma` times the step's length up and the neighbour's value, so it rises
/// `2.5 sigma` mm above the neighbour, falling with the strength.
#[test]
fn a_weaker_tangent_rises_less_above_a_neighbour_beside_a_wall() {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    // the plane x = 10, u along y and v along -z, below z = 0
    let plane = scx_surface::Plane::new(
        Frame::new(p(10.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)).unwrap(),
    );
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, 6.0).unwrap(),
        Extent1d::new(-6.0, 0.0).unwrap(),
    ));
    let wall = face(
        &Surface::Plane(plane),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let mut last = f64::INFINITY;
    for sigma in [3.0, 2.0, 1.0, 0.5, 0.25, 0.1] {
        let edge = strong(held(&wall, p(10.0, 3.0, 0.0), EndOrder::G1), sigma);
        let made = held_surface(&[edge, y_line(20.0, 0.0)]);
        let top = (0..=200)
            .map(|k| on(&made, 0.5, f64::from(k) / 200.0).z)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!((top - 2.5 * sigma).abs() < 1e-9, "{sigma}: {top}");
        assert!(top < last, "{sigma}: {top} not below {last}");
        last = top;
    }
}

/// The pin's `tangent_strength_scales_the_cross_derivative_one_way` and
/// `strength_one_is_the_construction_without_it` on a loft from the flat sheet's edge to a
/// line above it: `S_v` along the edge is `sigma` times strength 1's (the field is the natural
/// tangent, scaled), to rounding, and a strength one part in 2^40 above 1 is the surface at 1
/// to 1e-9 mm. On a network across S-curves the field at 2 is twice the field just above 1
/// (both refitted, the strands' ends placed at the strength).
#[test]
fn tangent_strength_scales_the_cross_derivative_one_way() {
    let a = flat(0.0, 10.0, 0.0);
    let near = 1.0 + 2.0_f64.powi(-40);
    let loft = |sigma: f64| held_surface(&[plane_edge(&a, sigma), y_line(20.0, 5.0)]);
    let one = loft(1.0);
    for sigma in [0.25, 0.5, 2.0, 3.0] {
        let s = loft(sigma);
        for k in 0..=40 {
            let u = f64::from(k) / 40.0;
            let (d, d1) = (sv(&s, u, 0.0), sv(&one, u, 0.0));
            assert!(
                d.z.abs() <= 1e-9 * d.length() && d.x > 0.0,
                "{sigma}: {d:?}"
            );
            let off = (d - d1 * sigma).length() / (sigma * d1.length());
            assert!(off < 1e-9, "{sigma}, u = {u}: {off:e}");
        }
    }
    let nearly = loft(near);
    for i in 0..=20 {
        for j in 0..=20 {
            let (u, w) = (f64::from(i) / 20.0, f64::from(j) / 20.0);
            let gap = on(&one, u, w).distance(on(&nearly, u, w));
            assert!(gap < 1e-9, "({u}, {w}): {gap:e}");
        }
    }
    let net = |sigma: f64| {
        held_network(
            &[plane_edge(&a, sigma), y_line(20.0, 5.0)],
            &[s_curve(0.0), s_curve(6.0)],
        )
    };
    let (base, two) = (net(near), net(2.0));
    let mut worst = 0.0_f64;
    for k in 0..=40 {
        let u = f64::from(k) / 40.0;
        let (d, d1) = (sv(&two, u, 0.0), sv(&base, u, 0.0));
        let tilt = d.z.abs() / d.length();
        assert!(tilt < 1e-6 && d.x > 0.0, "u = {u}: {d:?}");
        worst = worst.max((d - d1 * 2.0).length() / (2.0 * d1.length()));
    }
    eprintln!("network: S_v at 2 off twice S_v at 1 + 2^-40 by {worst:e}");
    assert!(worst < 1e-6, "{worst:e}");
}

/// The pin's `tangent_strength_both_ways_leaves_both_faces_tangent` on the network of
/// `a_network_held_g1_both_ways_takes_each_face_s_tangent_plane`: at strengths 0.5 and 2 on
/// the first line, on the first S-curve and on both, and 0.5 with 2, the patch's normal on the
/// held edges is the faces'.
#[test]
fn tangent_strength_both_ways_leaves_both_faces_tangent() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, 0.0, false),
        s_sheet(6.0, 12.0, 6.0, 0.0, false),
    );
    let mut cases: Vec<[f64; 2]> = Vec::new();
    for s in [0.5, 2.0] {
        cases.extend([[s, 1.0], [1.0, s], [s, s]]);
    }
    cases.extend([[0.5, 2.0], [2.0, 0.5]]);
    for [su, sv_] in cases {
        let line =
            |x: f64, z: f64, body: &Brep, s: f64| strong(held(body, p(x, 3.0, z), EndOrder::G1), s);
        let side =
            |y: f64, body: &Brep, s: f64| strong(held(body, p(15.0, y, 2.5), EndOrder::G1), s);
        let made = boundary_surface(
            &[line(10.0, 0.0, &a, su), line(20.0, 5.0, &b, 1.0)],
            &[side(0.0, &c, sv_), side(6.0, &d, 1.0)],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("[{su}, {sv_}]: {e:?}"));
        let made = Made {
            body: made.body,
            faces: made.faces.face,
        };
        let f = made.body.face(made.faces).unwrap();
        let s = f.surface();
        let side2 = [Approach::Above; 2];
        for i in 0..=8 {
            let t = f64::from(i) / 8.0;
            for (uv, want) in [((t, 0.0), Some(v(0.0, 0.0, 1.0))), ((0.0, t), None)] {
                let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
                let n = s.normal(uv, side2).unwrap().as_vec();
                let want = want.unwrap_or_else(|| {
                    let q = s.point(uv);
                    let x = (q.x - 10.0) / 10.0;
                    let slope = 5.0 * 6.0 * x * (1.0 - x) / 10.0;
                    v(-slope, 0.0, 1.0).normalized().unwrap().as_vec()
                });
                assert!(
                    n.cross(want).length() <= 1e-4,
                    "[{su}, {sv_}]: normal {n:?} at {uv:?}"
                );
            }
        }
    }
}

/// The pin's `a_strength_that_would_fold_a_loft_is_refused`: the far line at x = 20 in the
/// plane. At 1.9 the section's slope `10 (2 - sigma)` at the far line is 1 and it builds;
/// at 2 it is 0 there, at 2.5 and 3 inside: refused, the largest strength that fits 2 less
/// the field's tolerance.
#[test]
fn a_strength_that_would_fold_a_loft_is_refused() {
    let a = flat(0.0, 10.0, 0.0);
    let least = least_along_x(&held_surface(&[plane_edge(&a, 1.9), y_line(20.0, 0.0)]));
    assert!((least - 1.0).abs() < 1e-6, "{least}");
    for sigma in [2.0, 2.5, 3.0] {
        let r = surface(&[plane_edge(&a, sigma), y_line(20.0, 0.0)], &[]);
        let (strength, largest) = folds(r, 0);
        assert!(
            strength == sigma && largest < 2.0 && largest > 2.0 - 2e-3,
            "{sigma}: {largest}"
        );
    }
}

/// The pin's `both_ends_and_three_curves_fold_at_three`: both ends held at 3 stand still at
/// the midline, refused with the largest that fits just below 3, while 3 and 2.9 build; three
/// lines at x = 10, 15, 20 with the edge at 3 stand still at the inner line, refused, and 2.9
/// builds with the slope at least 0.5 there.
#[test]
fn both_ends_and_three_curves_fold_at_three() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 0.0));
    let far = |sigma: f64| strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), sigma);
    let (_, largest) = folds(surface(&[plane_edge(&a, 3.0), far(3.0)], &[]), 0);
    assert!(largest < 3.0 && largest > 3.0 - 3e-3, "{largest}");
    let least = least_along_x(&held_near_fold(&[plane_edge(&a, 3.0), far(2.9)]));
    assert!(least > 0.0, "{least}");
    let three = |sigma: f64| [plane_edge(&a, sigma), y_line(15.0, 0.0), y_line(20.0, 0.0)];
    let (_, largest) = folds(surface(&three(3.0), &[]), 0);
    assert!(largest < 3.0 && largest > 3.0 - 3e-3, "{largest}");
    let least = least_along_x(&held_near_fold(&three(2.9)));
    assert!((least - 0.5).abs() < 1e-6, "{least}");
}

/// The pin's `a_fold_past_the_first_neighbour_is_refused`: lines at x = 10 (held), 12.5 and
/// 20, at the parameters 0, 1/4 and 1. The section's least slope `10 - 65 (sigma - 1) / 6`
/// is 0 at 25/13, past the end segment: at 2 refused with the largest just below 25/13, at
/// 1.9 it builds with the least slope 0.25.
#[test]
fn a_fold_past_the_first_neighbour_is_refused() {
    let a = flat(0.0, 10.0, 0.0);
    let loft = |sigma: f64| [plane_edge(&a, sigma), y_line(12.5, 0.0), y_line(20.0, 0.0)];
    let (strength, largest) = folds(surface(&loft(2.0), &[]), 0);
    let fold = 25.0 / 13.0;
    assert!(
        strength == 2.0 && largest < fold && largest > fold - 1e-3,
        "{largest}"
    );
    let least = least_along_x(&held_near_fold(&loft(1.9)));
    assert!(least > 0.25 && least < 0.25 + 1e-4, "{least}");
}

/// The pin's `a_strength_on_the_far_curve`: the near line at x = 10, z = 5 and the held edge
/// of `flat(20, 30, 0)` at x = 20, its face beyond. `S_v` along the edge is `sigma L` along
/// +x, `L = |D| = sqrt(125)`; at 3 the section overhangs and comes back, and it builds.
#[test]
fn a_strength_on_the_far_curve() {
    let b = flat(20.0, 30.0, 0.0);
    let l = 125.0_f64.sqrt();
    for sigma in [0.5, 2.0, 3.0] {
        let edge = strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), sigma);
        let made = held_surface(&[y_line(10.0, 5.0), edge]);
        for k in 0..=10 {
            let u = f64::from(k) / 10.0;
            let d = sv(&made, u, 1.0);
            assert!(
                (d - v(sigma * l, 0.0, 0.0)).length() < 1e-9 * l,
                "{sigma}, u = {u}: {d:?}"
            );
        }
    }
}

/// The pin's `crossing_curves_carry_the_section_past_the_operator`: a Coons patch whose cross
/// lines run along the step, in the plane, the edge at 3. Every section is the cross lines'
/// placement, the Hermite map of end slopes 3 and 1, slope `10 (3 - 8v + 6v^2)`, least 10/3:
/// it builds. Both edges at 3 make each placement stand still at the middle: refused naming
/// the first edge, the largest that fits just below 3.
#[test]
fn crossing_curves_carry_the_section_past_the_operator() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 0.0));
    let sides = || {
        [
            pts(&[(10.0, 0.0, 0.0), (20.0, 0.0, 0.0)]),
            pts(&[(10.0, 6.0, 0.0), (20.0, 6.0, 0.0)]),
        ]
    };
    let m = boundary_surface(
        &[plane_edge(&a, 3.0), y_line(20.0, 0.0)],
        &sides(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let made = Made {
        body: m.body,
        faces: m.faces.face,
    };
    let least = least_along_x(&made);
    assert!((least - 10.0 / 3.0).abs() < 1e-3, "{least}");
    let far = strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), 3.0);
    let r = surface(&[plane_edge(&a, 3.0), far], &sides());
    let (strength, largest) = folds(r, 0);
    assert!(
        strength == 3.0 && largest < 3.0 && largest > 3.0 - 3e-3,
        "{largest}"
    );
}

/// A line of length `l` along x, a tangent arc of radius `r` turning left by 90 degrees and a
/// line of length `l`, in the plane z = `z`, as one exact degree-2 curve on `[0, 1]` with its
/// joints at their fractions of the length (the pin's network test `Fillet`).
fn fillet(l: f64, r: f64, z: f64) -> BoundaryCurve {
    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let total = 2.0 * l + r * core::f64::consts::FRAC_PI_2;
    let x = l / total;
    let knots = KnotVector::new(
        2,
        vec![0.0, 0.0, 0.0, x, x, 1.0 - x, 1.0 - x, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let points = vec![
        [0.0, 0.0, z],
        [0.5 * l, 0.0, z],
        [l, 0.0, z],
        [l + r, 0.0, z],
        [l + r, r, z],
        [l + r, r + 0.5 * l, z],
        [l + r, r + l, z],
    ];
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::new(knots, points, Some(vec![1.0, 1.0, 1.0, w, 1.0, 1.0, 1.0])).unwrap();
    BoundaryCurve {
        source: CurveSource::Side(scx_make::PatchSide::new(
            Curve::Nurbs(std::sync::Arc::new(c)),
            Extent1d::new(0.0, 1.0).unwrap(),
        )),
        order: EndOrder::G0,
        strength: None,
    }
}

/// From the pin's `a_joint_just_past_a_table_sample_is_placed_at_steady_speed` (#24647) and
/// `fillets_between_lines_are_lofted` (#24604 review): a fillet whose first joint falls 2e-9 or
/// 2e-8 past sample 104 of the pin's 256-cell arc-length table (`l = (pi r / 2) x / (1 - 2 x)`
/// puts it at `x`, about 17 mm, R5), and the 17 + R5 + 17 and 500 + R10 + 500 fillets, each
/// lofted with its copy 10 mm up. The pin placed the curves by an arc-length table, whose cell
/// beside such a joint was singular or amplified rounding; scx keeps each curve exact in its own
/// parameter (`scx_make::loft_curves`), so there is no table: the loft is the ruled surface
/// between them, its sides the curves exactly (at the joints, the arc's middle and its mid
/// height), every case built and proved.
#[test]
fn a_fillet_with_a_joint_anywhere_lofts_to_its_ruled_surface() {
    let cell = 1.0 / 256.0;
    let mut cases: Vec<(f64, f64)> = [2e-9, 2e-8]
        .iter()
        .map(|past| {
            let x = 104.0 * cell + past;
            (
                5.0 * core::f64::consts::FRAC_PI_2 * x / (1.0 - 2.0 * x),
                5.0,
            )
        })
        .collect();
    cases.extend([(17.0, 5.0), (500.0, 10.0)]);
    for (l, r) in cases {
        let made = surface(&[fillet(l, r, 0.0), fillet(l, r, 10.0)], &[]).unwrap();
        let total = 2.0 * l + r * core::f64::consts::FRAC_PI_2;
        let x = l / total;
        let tol = 1e-9 * (l + r);
        let mid = core::f64::consts::FRAC_1_SQRT_2 * r;
        for (w, z) in [(0.0, 0.0), (0.5, 5.0), (1.0, 10.0)] {
            at_point(on(&made, 0.0, w), 0.0, 0.0, z, tol);
            at_point(on(&made, x, w), l, 0.0, z, tol);
            at_point(on(&made, 0.5, w), l + mid, r - mid, z, tol);
            at_point(on(&made, 1.0 - x, w), l + r, r, z, tol);
            at_point(on(&made, 1.0, w), l + r, r + l, z, tol);
        }
    }
}

/// `S_v` of the sheet's one face at `(u, w)`.
fn s_v(made: &Made<FaceId>, u: f64, w: f64) -> Vec3 {
    let f = made.body.face(made.faces).unwrap();
    let uv = scx_num::vector2d::Point2::new(u, w);
    f.surface()
        .jet::<1>(uv, [Approach::Above; 2])
        .get(0, 1)
        .unwrap()
}

/// The pin's `a_strength_on_a_single_conditioned_curve` (row PF1825): one held curve, the
/// edge `x = 10` of the plane `z = 0`, crossed by two lines that start on it, `(10, 0, 0)` to
/// `(20, 0, 0)` and `(10, 6, 0)` to `(20, 8, 0)`. With no neighbour the held field is the
/// lines' own derivative, `D_l' phi'`, and a strength scales the lines' speed at the edge
/// (their placements' end factor), so `S_v` along the edge at strength `sigma` is `sigma`
/// times strength 1's (the pin's bar, 1e-9 of it), and the surface is the lines' bilinear
/// patch at every strength: flat, of area `10 (6 + 8) / 2 = 70`. A strength out of range is
/// refused before the network is read.
#[test]
fn a_strength_on_a_single_held_curve_scales_its_cross_derivative() {
    let a = flat(0.0, 10.0, 0.0);
    let net = |sigma: f64| {
        let mut edge = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
        edge.strength = Some(sigma);
        held_network(
            &[edge],
            &[
                pts(&[(10.0, 0.0, 0.0), (20.0, 0.0, 0.0)]),
                pts(&[(10.0, 6.0, 0.0), (20.0, 8.0, 0.0)]),
            ],
        )
    };
    let one = net(1.0);
    for sigma in [1.0, 0.5, 2.0, 3.0] {
        let s = net(sigma);
        near(area_of(&s.body), 70.0, 1e-6);
        let mut worst = 0.0_f64;
        for k in 0..=20 {
            let u = f64::from(k) / 20.0;
            let (d, d1) = (s_v(&s, u, 0.0), s_v(&one, u, 0.0));
            worst = worst.max((d - d1 * sigma).length() / (sigma * d1.length()));
            for j in 0..=8 {
                let q = on(&s, u, f64::from(j) / 8.0);
                assert!(q.z.abs() <= 1e-9, "{q:?} off the plane at strength {sigma}");
            }
        }
        assert!(worst < 1e-9, "strength {sigma}: {worst:e}");
    }
    for sigma in [0.0, -1.0, f64::NAN] {
        let mut edge = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
        edge.strength = Some(sigma);
        let r = boundary_surface(
            &[edge],
            &[
                pts(&[(10.0, 0.0, 0.0), (20.0, 0.0, 0.0)]),
                pts(&[(10.0, 6.0, 0.0), (20.0, 8.0, 0.0)]),
            ],
            &mut PlainCx::new().cx(&doc()),
        );
        assert!(
            matches!(
                r,
                Err(BridgeError::Patch(scx_make::PatchError::Refused(
                    scx_make::PatchRefusal::StrengthOutOfRange { curve: 0, .. }
                )))
            ),
            "strength {sigma}: {r:?}"
        );
    }
}

/// The S-curves `z = 5 smoothstep((x - 10) / 10)` at `y = 0` and `y = 6` (the second given
/// from its far end) across the one held edge `x = 10` of the plane `z = 0` (row PF1825): the
/// surface is the S-curve swept along `y` (`L1 - T` vanishes, the curves being one shape),
/// its normal along the edge is `+-z` (held G1), and its area is `6` times the S-curve's
/// length. Held G2 the S-curves' curvature at the edge (30 / 100) is not the plane's: refused
/// naming the first curve across. A line across the edge partway is refused as not starting
/// on it (the pin's `MustStartOn`). The pin builds the S-sheet (area 68.2111208 by its
/// probe's quadrature), refuses G2 as `CurvatureOff` and the line as `MustStartOn`.
#[test]
fn a_single_held_curve_takes_the_curves_across_it() {
    let a = flat(0.0, 10.0, 0.0);
    let edge = |order| held(&a, p(10.0, 3.0, 0.0), order);
    let back = s_back(6.0);
    let made = held_network(&[edge(EndOrder::G1)], &[s_curve(0.0), back.clone()]);
    on_s_sheet(&made, 0.0);
    let run = |u: &[BoundaryCurve], w: &[BoundaryCurve]| {
        boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    let refused = |r| BridgeError::Patch(scx_make::PatchError::Refused(r));
    assert_eq!(
        run(&[edge(EndOrder::G2)], &[s_curve(0.0), back]),
        refused(scx_make::PatchRefusal::CrossCurvature { curve: 1 })
    );
    assert_eq!(
        run(
            &[edge(EndOrder::G1)],
            &[
                pts(&[(10.0, 0.0, 0.0), (20.0, 0.0, 0.0)]),
                pts(&[(5.0, 6.0, 0.0), (20.0, 6.0, 0.0)]),
            ]
        ),
        refused(scx_make::PatchRefusal::MustStartOn { v: 2, u: 0 })
    );
    // Held G2 to the cylinder of radius 10 (its open edge x = 0, y = 10), the arcs at z = 0
    // and z = 6 running on from it by 0.6: the surface is that piece of the cylinder, of area
    // 6 r 0.6 = 36, its normal curvature across the edge -1/R.
    let r = 10.0;
    let c = quarter(r);
    let made = held_network(
        &[held(&c, p(0.0, r, 3.0), EndOrder::G2)],
        &[arc(r, 0.0, 0.6), arc(r, 6.0, 0.6)],
    );
    near(area_of(&made.body), 36.0, 1e-6);
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        let (n, bend) = across(&made, u, 0.0);
        let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
        assert!((k + 1.0 / r).abs() <= 1e-3 / r, "curvature {k} at {u}");
        for j in 0..=8 {
            let q = on(&made, u, f64::from(j) / 8.0);
            assert!((q.x.hypot(q.y) - r).abs() <= 1e-6, "{q:?} off the cylinder");
        }
    }
}

/// [`s_curve`] given from its far end.
fn s_back(y: f64) -> BoundaryCurve {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let third = 10.0 / 3.0;
    let c = scx_nurbs::NurbsCurve::new(
        knots.unwrap(),
        vec![
            [20.0, y, 5.0],
            [20.0 - third, y, 5.0],
            [10.0 + third, y, 0.0],
            [10.0, y, 0.0],
        ],
        None,
    )
    .unwrap();
    curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(c)), 0.0, 1.0)
}

/// That `made` is the S-curve `z = 5 smoothstep((x - 10) / 10)` swept along `y` over
/// `[0, 6]`: its area 6 times the S-curve's length (by Simpson's rule), every point on the
/// sheet, and the normal `+-z` along its side `w = held` (the held edge, G1 to `z = 0`).
fn on_s_sheet(made: &Made<FaceId>, held: f64) {
    // the S-curve's length: |D'(t)| = sqrt(100 + 900 t^2 (1 - t)^2), Simpson's rule
    let steps = 2000;
    let speed = |t: f64| (100.0 + 900.0 * (t * (1.0 - t)).powi(2)).sqrt();
    let mut length = speed(0.0) + speed(1.0);
    for i in 1..steps {
        let t = f64::from(i) / f64::from(steps);
        length += speed(t) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    length /= 3.0 * f64::from(steps);
    near(area_of(&made.body), 6.0 * length, 1e-6);
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        let (n, _) = across(made, u, held);
        assert!(
            n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
            "normal {n:?} at {u}"
        );
        for j in 0..=8 {
            let q = on(made, u, f64::from(j) / 8.0);
            let s = (q.x - 10.0) / 10.0;
            let z = 5.0 * s * s * (3.0 - 2.0 * s);
            assert!((q.z - z).abs() <= 1e-6, "{q:?} off the S-sheet");
            assert!((-1e-9..=6.0 + 1e-9).contains(&q.y), "{q:?} past the edge");
        }
    }
}

/// That `made` is the rectangle `[10, 20] x [0, 6]` of the plane `z = 0`.
fn on_rectangle(made: &Made<FaceId>) {
    near(area_of(&made.body), 60.0, 1e-6);
    for i in 0..=8 {
        for j in 0..=8 {
            let q = on(made, f64::from(i) / 8.0, f64::from(j) / 8.0);
            assert!(q.z.abs() <= 1e-9, "{q:?} off the plane");
            assert!(
                (10.0 - 1e-9..=20.0 + 1e-9).contains(&q.x) && (-1e-9..=6.0 + 1e-9).contains(&q.y),
                "{q:?} off the rectangle"
            );
        }
    }
}

/// A family of one curve across a held curve, or one curve across held curves (row PF1825,
/// the pin's `build` with one curve a way). The held edge `x = 10` of the plane `z = 0`, a line
/// from it along `x` (at `y = 0` or `y = 3`): the surface is the edge swept along the line,
/// the rectangle of area 60; given the other way round (the edge as the v-curve) the same. An
/// S-curve from the edge (either way) sweeps the S-sheet. Held G2 the S-curve's curvature is
/// not the plane's (refused naming it); a line starting before the edge is refused as not
/// starting on it. Two or three u-curves, the first held, and one curve across them, at their
/// middles or at their starts: the same rectangle or S-sheet, whichever u-curve comes first.
/// A curve across at the start of one and the end of another, or at the end of one and
/// partway along another, is refused (no common crossing); so is a held curve inside.
/// Every answer is the pin's (its probe: areas 60 and 68.2111208, `CurvatureOff`,
/// `MustStartOn`, `CrossOppositeEnds`, `CrossEndAndPartway`, `ConditionInside`; at strength 2
/// it fits the rectangle to 59.9999063).
#[test]
fn one_curve_across_a_held_curve_and_held_curves_across_one() {
    let a = flat(0.0, 10.0, 0.0);
    let edge = |order| held(&a, p(10.0, 3.0, 0.0), order);
    let line = |y: f64| pts(&[(10.0, y, 0.0), (20.0, y, 0.0)]);
    let far = || pts(&[(20.0, 0.0, 0.0), (20.0, 6.0, 0.0)]);
    let top = || pts(&[(20.0, 0.0, 5.0), (20.0, 6.0, 5.0)]);
    let g1 = || edge(EndOrder::G1);
    for (u, w) in [
        (vec![g1()], vec![line(0.0)]),
        (vec![g1()], vec![line(3.0)]),
        (vec![line(0.0)], vec![g1()]),
        (vec![g1(), far()], vec![line(3.0)]),
        (vec![g1(), far()], vec![line(0.0)]),
        (
            vec![g1(), pts(&[(15.0, 0.0, 0.0), (15.0, 6.0, 0.0)]), far()],
            vec![line(3.0)],
        ),
    ] {
        on_rectangle(&held_network(&u, &w));
    }
    // at strength 2 the edge's cross derivative is twice strength 1's
    let one = held_network(&[g1()], &[line(0.0)]);
    let mut twice = g1();
    twice.strength = Some(2.0);
    let two = held_network(&[twice], &[line(0.0)]);
    on_rectangle(&two);
    for k in 0..=8 {
        let u = f64::from(k) / 8.0;
        let (d1, d2) = (s_v(&one, u, 0.0), s_v(&two, u, 0.0));
        assert!(
            (d2 - d1 * 2.0).length() <= 1e-9 * d1.length(),
            "{d1:?} {d2:?}"
        );
    }
    on_s_sheet(&held_network(&[g1()], &[s_curve(0.0)]), 0.0);
    on_s_sheet(&held_network(&[g1()], &[s_back(3.0)]), 0.0);
    on_s_sheet(&held_network(&[g1(), top()], &[s_curve(3.0)]), 0.0);
    // the far curve first (given from its far end), the S-curve from its far end: the held
    // curve is the last u-curve
    on_s_sheet(
        &held_network(
            &[pts(&[(20.0, 6.0, 5.0), (20.0, 0.0, 5.0)]), g1()],
            &[s_back(3.0)],
        ),
        1.0,
    );
    let run = |u: &[BoundaryCurve], w: &[BoundaryCurve]| {
        boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    let refused = |r| BridgeError::Patch(scx_make::PatchError::Refused(r));
    assert_eq!(
        run(&[edge(EndOrder::G2)], &[s_curve(0.0)]),
        refused(scx_make::PatchRefusal::CrossCurvature { curve: 1 })
    );
    assert_eq!(
        run(&[edge(EndOrder::G2), top()], &[s_curve(3.0)]),
        refused(scx_make::PatchRefusal::CrossCurvature { curve: 2 })
    );
    assert_eq!(
        run(&[g1()], &[pts(&[(5.0, 0.0, 0.0), (20.0, 0.0, 0.0)])]),
        refused(scx_make::PatchRefusal::MustStartOn { v: 1, u: 0 })
    );
    assert_eq!(
        run(
            &[g1(), pts(&[(20.0, 6.0, 0.0), (20.0, 12.0, 0.0)])],
            &[line(6.0)]
        ),
        refused(scx_make::PatchRefusal::CrossOppositeEnds { curve: 2 })
    );
    assert_eq!(
        run(
            &[g1(), pts(&[(20.0, -3.0, 0.0), (20.0, 6.0, 0.0)])],
            &[line(0.0)]
        ),
        refused(scx_make::PatchRefusal::CrossEndAndPartway)
    );
    assert_eq!(
        run(
            &[pts(&[(5.0, 0.0, 0.0), (5.0, 6.0, 0.0)]), g1(), far()],
            &[pts(&[(5.0, 3.0, 0.0), (20.0, 3.0, 0.0)])]
        ),
        BridgeError::InnerHeld { curve: 1 }
    );
}

/// The least of `|S_u x S_v| / |S_u|` over a grid (21 along, 801 across): the section's speed
/// square to the held edge, which is 0 where the surface folds. And whether the sign of the
/// normal's part along `reference` never changes along the grid's columns (the normal does not
/// reverse).
fn least_normal(made: &Made<FaceId>) -> f64 {
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let mut least = f64::INFINITY;
    for i in 0..=20 {
        for j in 0..=800 {
            let uv = scx_num::vector2d::Point2::new(f64::from(i) / 20.0, f64::from(j) / 800.0);
            let jet = s.jet::<1>(uv, [Approach::Above; 2]);
            let (su, sv) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
            least = least.min(su.cross(sv).length() / su.length());
        }
    }
    least
}

/// The distance from the origin to the segment `p0 p1` in the plane (the pin's
/// `least_on_segment`).
fn least_on_segment(p0: [f64; 2], p1: [f64; 2]) -> f64 {
    let d = [p1[0] - p0[0], p1[1] - p0[1]];
    let t = (-(p0[0] * d[0] + p0[1] * d[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0.0, 1.0);
    (p0[0] + t * d[0]).hypot(p0[1] + t * d[1])
}

/// The pin's `a_section_that_overhangs_its_neighbour_builds`: the held edge at x = 10 on the
/// plane z = 0, the far line at x = 20 and height `h = 10 tan(phi)`, so `D = (10, 0, h)` and
/// the natural tangent is `L = |D|` along +x. The section's derivative is
/// `S_v = sigma L x (1 - 2v) + 2 D v`, along the segment from `(sigma L, 0)` to
/// `(20 - sigma L, 2h)` in `(x, z)`; past `sigma = 2 / cos(phi)` its part along `D` turns
/// negative before the far line (an overhang), but the segment misses 0, so `S_v` never
/// vanishes and `S_u` (along y) is square to it: the surface is regular and builds, with
/// `|S_u x S_v| / |S_u|` at least the segment's distance from 0. At 5 degrees and 2 the
/// section stops short of an overhang and its least `S_v . D` is `L (2 - 2 cos phi)`. At 30
/// degrees and 3 the normal at the far line points against the normal at the edge (past 90
/// degrees, which is no fold).
#[test]
fn a_section_that_overhangs_its_neighbour_builds() {
    let a = flat(0.0, 10.0, 0.0);
    let loft = |degrees: f64, sigma: f64| {
        let h = 10.0 * degrees.to_radians().tan();
        held_near_fold(&[plane_edge(&a, sigma), y_line(20.0, h)])
    };
    let h = 10.0 * 5.0_f64.to_radians().tan();
    let len = (100.0 + h * h).sqrt();
    // S_v . D / |D| least at the far end: no overhang at 5 degrees and 2
    let made = loft(5.0, 2.0);
    let least = (0..=20)
        .flat_map(|i| (0..=800).map(move |j| (i, j)))
        .map(|(i, j)| {
            let sv = sv(&made, f64::from(i) / 20.0, f64::from(j) / 800.0);
            (sv.x * 10.0 + sv.z * h) / len
        })
        .fold(f64::INFINITY, f64::min);
    let want = len * (2.0 - 2.0 * 10.0 / len);
    assert!((least - want).abs() < 1e-6, "{least} against {want}");
    for (degrees, sigma) in [(5.0_f64, 2.1), (5.0, 3.0), (30.0, 3.0)] {
        let h = 10.0 * degrees.to_radians().tan();
        let l = (100.0 + h * h).sqrt();
        let want = least_on_segment([sigma * l, 0.0], [20.0 - sigma * l, 2.0 * h]);
        let made = loft(degrees, sigma);
        let least = least_normal(&made);
        assert!(
            least > want * (1.0 - 1e-6) && least < want + 1e-3,
            "{degrees} degrees, sigma {sigma}: {least} against {want}"
        );
        if degrees == 30.0 {
            // the normal at the far line points against the one at the edge
            let f = made.body.face(made.faces).unwrap();
            let s = f.surface();
            let normal = |w: f64| {
                s.normal(scx_num::vector2d::Point2::new(0.5, w), [Approach::Above; 2])
                    .unwrap()
                    .as_vec()
            };
            assert!(normal(0.0).dot(normal(1.0)) < 0.0, "turns past 90 degrees");
        }
    }
}

/// The pin's `crossing_curves_moved_onto_their_crossings_keep_moving_at_three`: the two held
/// edges of `crossing_curves_carry_the_section_past_the_operator` at 3 and 3, but the cross
/// lines run from x = 10.008 to 19.992, inside a crossing zone of 0.01. Each crossing is the
/// gap's middle, so each line is moved by -0.004 along x at its first crossing and +0.004 at
/// its last, the move spread linearly: 0.008 per unit of the network's parameter. The
/// placement stands still at the middle as before, so there the lines' derivative is that move
/// alone, `S_v = 0.008 x` (lines, a cubic placement and a linear move are exact), square to
/// `S_u`: the surface is regular and builds, `|S_u x S_v| / |S_u|` least at that midline,
/// 0.008. With exact crossings it stands still and is refused (the test above). Until PF1823
/// scx refused this one too, as `StrengthFolds` (largest 2.99896): its cross lines were kept as
/// given, not moved onto their crossings.
#[test]
fn crossing_curves_moved_onto_their_crossings_keep_moving_at_three() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 0.0));
    let sides = || {
        [
            pts(&[(10.008, 0.0, 0.0), (19.992, 0.0, 0.0)]),
            pts(&[(10.008, 6.0, 0.0), (19.992, 6.0, 0.0)]),
        ]
    };
    let far = strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), 3.0);
    let coarse =
        Document::with_resolution(scx_num::units::Resolution::new(Length::from_mm(0.01)).unwrap());
    assert!(
        coarse.resolution().zone().mm() >= 0.01,
        "{:?}",
        coarse.resolution().zone()
    );
    let m = boundary_surface(
        &[plane_edge(&a, 3.0), far],
        &sides(),
        &mut PlainCx::new().cx(&coarse),
    )
    .unwrap();
    let made = Made {
        body: m.body,
        faces: m.faces.face,
    };
    let least = least_normal(&made);
    assert!((least - 0.008).abs() < 1e-6, "{least}");
}

/// The pin's `g2_with_a_tangent_strength_keeps_the_face_curvature`, on the quarter cylinder of
/// radius 10 about z held G2 at its open edge `(0, 10)` (the face lies at +x behind it,
/// outward -x): the normal part of the second cross derivative is `II(sigma d, sigma d) =
/// sigma^2 II(d, d)` and the tangent is `sigma d`, so the normal curvature across the edge,
/// `S_vv . N / |S_v|^2`, is the face's `-1/r` at any strength. Here the loft: the held edge
/// and a far line at `(-12, 3)`, `D = (-12, -7, 0)`, held to the face's curvature to rounding
/// (1e-6 of `1/r`) at 0.5, 1.3 and 2.
///
/// The loft overhangs at 2 and does not fold: its section is the cubic with the edge's value,
/// tangent `T = sigma a` (`a = |D| = sqrt(193)`), second derivative `K` (the face's
/// `sigma^2 a^2 / r` toward the axis) and the far line's value, so with `E = D - T - K / 2` its
/// derivative is `S_v = T + K v + 3 E v^2`; the closed form of its least `|S_v|` at 2 is read
/// at 801 stations.
#[test]
fn g2_with_a_tangent_strength_keeps_the_face_curvature() {
    let r = 10.0;
    let c = quarter(r);
    let edge = |sigma: f64| strong(held(&c, p(0.0, r, 3.0), EndOrder::G2), sigma);
    let far = || pts(&[(-12.0, 3.0, 0.0), (-12.0, 3.0, 6.0)]);
    let a = 193.0_f64.sqrt();
    let sigma = 2.0;
    let closed = (0..=800)
        .map(|j| {
            let w = f64::from(j) / 800.0;
            let y = -19.3 * sigma * sigma * w + 3.0 * (9.65 * sigma * sigma - 7.0) * w * w;
            let x = sigma * a + 3.0 * (12.0 - sigma * a) * w * w;
            x.hypot(y)
        })
        .fold(f64::INFINITY, f64::min);
    let least = least_normal(&held_near_fold(&[edge(sigma), far()]));
    assert!((least - closed).abs() < 1e-6, "{least} against {closed}");
    for sigma in [0.5, 1.3, 2.0] {
        let made = held_near_fold(&[edge(sigma), far()]);
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let (n, bend) = across(&made, u, 0.0);
            let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
            assert!(
                (k + 1.0 / r).abs() < 1e-6 / r,
                "sigma {sigma}, u {u}: normal curvature {k} against {}",
                -1.0 / r
            );
        }
    }
}

/// The Coons half of the pin's `g2_with_a_tangent_strength_keeps_the_face_curvature`: the held
/// edge, a line at the end angle and two cross arcs of the cylinder, at strengths 0.5, 1.3 and
/// 2; each keeps the face's curvature across the edge to 1e-6 of `1/r`. Until PF1822 scx
/// refused the network at every strength but 1 as `PastTolerance`: the certificate's knot-line
/// cuts of the cross arcs' bend placement stood as the bound (6.6e-5 at 0.9 up to 1.3e-3 at 3).
#[test]
fn g2_with_a_tangent_strength_keeps_the_face_curvature_on_a_coons_patch() {
    let r = 10.0;
    let c = quarter(r);
    let turn = 0.6;
    let end = core::f64::consts::FRAC_PI_2 + turn;
    let (x, y) = (r * end.cos(), r * end.sin());
    for sigma in [0.5, 1.3, 2.0] {
        let made = held_near_fold_network(
            &[
                strong(held(&c, p(0.0, r, 3.0), EndOrder::G2), sigma),
                pts(&[(x, y, 0.0), (x, y, 6.0)]),
            ],
            &[arc(r, 0.0, turn), arc(r, 6.0, turn)],
        );
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let (n, bend) = across(&made, u, 0.0);
            let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
            assert!(
                (k + 1.0 / r).abs() < 1e-6 / r,
                "sigma {sigma}, u {u}: normal curvature {k} against {}",
                -1.0 / r
            );
        }
    }
}

/// A held network that builds, without the import check (see [`held_near_fold`]).
fn held_near_fold_network(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap();
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

/// The face of `known` over the box `u x v`.
fn known_face(known: &Surface, u: [f64; 2], w: [f64; 2]) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    face(
        known,
        &Bound::Box(Extent2d::from_intervals(
            Extent1d::new(u[0], u[1]).unwrap(),
            Extent1d::new(w[0], w[1]).unwrap(),
        )),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The distance from `q` to the curve of `edge` of `body`.
fn gap_to_edge(body: &Brep, edge: EdgeId, q: Point3) -> f64 {
    let EdgeShape::Curve { curve, .. } = body.edge(edge).unwrap().shape() else {
        panic!("no curve")
    };
    curve
        .invert_within(q, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

/// The edge of `body` whose curve passes through `q`.
fn edge_through(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .map(scx_brep::Edge::id)
        .find(|&e| gap_to_edge(body, e, q) < 1e-6)
        .unwrap_or_else(|| panic!("no edge through {q:?}"))
}

/// The edge `edge` of `body` as a boundary curve held to order `order`.
fn through(body: &Brep, edge: EdgeId, order: EndOrder) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Edge {
            body: body.clone(),
            edge,
        },
        order,
        strength: None,
    }
}

/// The pin's `tangent_strength_at_known_corners_stays_tangent`, on the sphere of radius 20
/// and the torus of radii 20 and 8 (the pin's sphere cap and torus patch; its bilinear sheet
/// is no analytic surface here): the patch `u x w` of `known`, its first `u`-iso curve
/// `(w = w0)` and first `w`-iso curve `(u = u0)` held G1 against the faces of `known` beside
/// them (the patch continued), its far curves the patch's own edges. With the tangent
/// strengths 0.5 and 2 on the first curve, on the cross curve and on both, the surface stays
/// tangent to `known` along both held edges within 0.01 degrees (the fields' tolerance). Away
/// from the edges it is not `known`: a strength other than 1 asks for another tangent length.
fn known_corner_stays_tangent(
    name: &str,
    known: &Surface,
    normal: &dyn Fn(Point3) -> Vec3,
    u: [f64; 2],
    w: [f64; 2],
    cases: &[[f64; 2]],
) {
    let at = |a: f64, b: f64| known.point(scx_num::vector2d::Point2::new(a, b));
    let (um, wm) = (0.5 * (u[0] + u[1]), 0.5 * (w[0] + w[1]));
    let (du, dw) = (u[1] - u[0], w[1] - w[0]);
    let patch = known_face(known, u, w);
    let below = known_face(known, u, [w[0] - dw, w[0]]);
    let left = known_face(known, [u[0] - du, u[0]], w);
    let first_u = edge_through(&below, at(um, w[0]));
    let first_w = edge_through(&left, at(u[0], wm));
    let far_u = edge_through(&patch, at(um, w[1]));
    let far_w = edge_through(&patch, at(u[1], wm));
    for strengths in cases.iter().copied() {
        let us = [
            strong(through(&below, first_u, EndOrder::G1), strengths[0]),
            through(&patch, far_u, EndOrder::G0),
        ];
        let vs = [
            strong(through(&left, first_w, EndOrder::G1), strengths[1]),
            through(&patch, far_w, EndOrder::G0),
        ];
        let made = held_near_fold_network(&us, &vs);
        let f = made.body.face(made.faces).unwrap();
        let s = f.surface();
        // A point of the face's boundary is on a held edge where it is within the zone of it:
        // each curve is certified within the zone, and at a strength other than 1 the curves
        // are refitted (the pin's route), so the held edges are within the zone, not exact.
        let on = doc().resolution().zone().mm();
        let (mut worst, mut seen) = (0.0_f64, 0);
        for k in 0..=40 {
            let t = f64::from(k) / 40.0;
            for uv in [(t, 0.0), (t, 1.0), (0.0, t), (1.0, t)] {
                let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
                let q = s.point(uv);
                if gap_to_edge(&below, first_u, q) > on && gap_to_edge(&left, first_w, q) > on {
                    continue;
                }
                let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let want = normal(q).normalized().unwrap().as_vec();
                seen += 1;
                worst = worst.max(n.cross(want).length().asin().to_degrees());
            }
        }
        assert!(
            seen >= 80,
            "{name}, {strengths:?}: {seen} points on the held edges"
        );
        assert!(
            worst < 0.01,
            "{name}, {strengths:?}: {worst} degrees off along the edges"
        );
    }
}

const STRENGTHS: [[f64; 2]; 6] = [
    [0.5, 1.0],
    [1.0, 0.5],
    [0.5, 0.5],
    [2.0, 1.0],
    [1.0, 2.0],
    [2.0, 2.0],
];

fn sphere_and_torus(cases: &[[f64; 2]]) {
    let sphere = Surface::Sphere(
        scx_surface::Sphere::new(
            Frame::WORLD,
            Length::from_mm(20.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap(),
    );
    known_corner_stays_tangent(
        "sphere",
        &sphere,
        &|q| q - Point3::ORIGIN,
        [0.1, 0.2],
        [0.35, 0.45],
        cases,
    );
    let torus = Surface::Torus(
        scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(8.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap(),
    );
    let ring = |q: Point3| {
        let r = q.x.hypot(q.y);
        q - Point3::new(q.x * 20.0 / r, q.y * 20.0 / r, 0.0)
    };
    known_corner_stays_tangent("torus", &torus, &ring, [0.1, 0.2], [0.1, 0.2], cases);
}

/// The pin's `conditions_both_ways_on_known_surfaces` edge half (strength 1): the surface
/// through a known sphere's and torus's curves, held G1 against the known surface on a curve
/// and a cross curve, is tangent to it along both within 0.01 degrees.
#[test]
fn known_corners_are_tangent_at_strength_one() {
    sphere_and_torus(&[[1.0, 1.0]]);
}

/// `known_corner_stays_tangent` at the strengths 0.5 and 2. Until PF1822 scx refused the
/// network of circular arcs as `PastTolerance` at every strength but 1 (bound 3.6e-4 at the
/// sphere's 0.5, the certificate's knot-line cuts), where the pin builds it.
#[test]
fn tangent_strength_at_known_corners_stays_tangent() {
    sphere_and_torus(&STRENGTHS);
}

/// A face held at a strength just under the largest that fits (2.99 of 3, 1.92 of 25/13) passes
/// the import check. The row's premise (the sampled check calls such a face a Fold) is stale at
/// these strengths: the check accepts all three. The section's least
/// slope across the step is positive (closed forms: 0.25 for the loft at 1.9, 0.5 for the
/// three lines at 2.9, above 0 for the 2.9 pair), so the surface is regular and the proved
/// fold check accepts it; the sampled import check must not call it a Fold.
#[test]
fn a_face_held_near_its_fold_passes_the_import_check() {
    let a = flat(0.0, 10.0, 0.0);
    let b = flat(20.0, 30.0, 0.0);
    let far = strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), 2.99);
    let cases: [Vec<BoundaryCurve>; 3] = [
        vec![plane_edge(&a, 3.0), far],
        vec![plane_edge(&a, 2.99), y_line(15.0, 0.0), y_line(20.0, 0.0)],
        vec![plane_edge(&a, 1.92), y_line(12.5, 0.0), y_line(20.0, 0.0)],
    ];
    for (i, u) in cases.iter().enumerate() {
        let m = boundary_surface(u, &[], &mut PlainCx::new().cx(&doc())).unwrap();
        let made = Made {
            body: m.body.clone(),
            faces: m.faces.face,
        };
        assert!(least_along_x(&made) > 0.0, "case {i} is regular");
        let found = with_cx(|cx| scx_check::check(&m.body, cx, scx_check::Scope::Import)).unwrap();
        assert!(found.list.is_empty(), "case {i}: {found:?}");
    }
}

// ---- SolidCraft's blends between closed rims (row `PF3018`, batch B4; SolidCraft
// `crates/kernel-solidcore/src/bridge_tests.rs` at 3ca17ff6e4). SolidCraft opens its tubes at
// the rim (`unstitch`); scx's side reads the wall the blend leaves along, so the tubes here are
// solid cylinders. ----

/// The solid cylinder of radius `r` standing `h` high on `(0, 0, z0)`, its seam along `seam`.
fn tube(z0: f64, r: f64, h: f64, seam: Vec3) -> Brep {
    scx_make::cylinder(
        &Frame::new(p(0.0, 0.0, z0), v(0.0, 0.0, 1.0), seam).unwrap(),
        Length::from_mm(r),
        Length::from_mm(h),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The edges of `b` lying in the plane `z = h` (a cylinder's rim there).
fn circle_rim(b: &Brep, h: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4.0;
                (curve.point(t).z - h).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// A closed side along `chain`, its stations starting at `seam`.
fn rim_side<'a>(
    body: &'a Brep,
    chain: &'a [EdgeId],
    order: EndOrder,
    seam: Option<Point3>,
) -> ChainSide<'a> {
    ChainSide {
        body,
        chain,
        order,
        align: None,
        seam,
    }
}

/// The angle between two vectors, in degrees.
fn angle_deg(a: Vec3, b: Vec3) -> f64 {
    scx_num::fmath::acos((a.dot(b) / (a.length() * b.length())).clamp(-1.0, 1.0)).to_degrees()
}

/// How far a blend between two coaxial rims turns round the axis: the most, over 33 of its
/// stations, of the angle between where a section starts and where it ends.
fn worst_turn(out: &Bridged) -> f64 {
    (0..=32)
        .map(|i| {
            let w = f64::from(i) / 32.0;
            let (a, b) = (at(out, 0.0, w), at(out, 1.0, w));
            angle_deg(v(a.x, a.y, 0.0), v(b.x, b.y, 0.0))
        })
        .fold(0.0, f64::max)
}

/// The first partials `(S_u, S_v)` of a bridge's surface at `(u, w)`, read from inside.
fn partials(out: &Bridged, u: f64, w: f64) -> (Vec3, Vec3) {
    let side = [
        if u >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        },
        if w >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        },
    ];
    let jet = out.surface.jet::<1>([u, w], side).unwrap();
    let [a, b] = [jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap()];
    (v(a[0], a[1], a[2]), v(b[0], b[1], b[2]))
}

/// SolidCraft `bridge_tests.rs::a_blend_between_closed_rims_lines_their_seams_up`: two coaxial
/// R10 tubes 10 apart, the upper one turned a quarter round (its rim's seam 90° from the
/// lower's): the blend between them at G0, G1 and G2 is the cylinder wall between, every
/// ruling straight up the axis, none turning round it, its boundary on the rims.
#[test]
fn a_blend_between_closed_rims_lines_their_seams_up() {
    let low = tube(0.0, 10.0, 30.0, v(1.0, 0.0, 0.0));
    let high = tube(40.0, 10.0, 30.0, v(0.0, 1.0, 0.0));
    let (rl, rh) = (circle_rim(&low, 30.0), circle_rim(&high, 40.0));
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
        let out = blend_between(
            &rim_side(&low, &rl, order, None),
            &rim_side(&high, &rh, order, None),
            [0.0, 0.0],
            65,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert!(out.closed);
        assert!(
            only(&out).blend.through < 1e-4,
            "{order:?}: {}",
            only(&out).blend.through
        );
        let turn = worst_turn(&only(&out).blend);
        assert!(
            turn < 0.1,
            "{order:?}: the blend turns {turn}° round the axis"
        );
        for i in 0..17 {
            for j in 0..9 {
                let q = at(&only(&out).blend, f64::from(j) / 8.0, f64::from(i) / 16.0);
                assert!(
                    (v(q.x, q.y, 0.0).length() - 10.0).abs() < 1e-5,
                    "{order:?}: off the wall at {q:?}"
                );
            }
        }
    }
}

/// SolidCraft `bridge_tests.rs::a_picked_seam_sets_where_a_closed_blend_starts`: the same rims,
/// seams aligned: unpicked, no turn; the upper chain told to start a quarter round from where
/// the lower one starts, the blend turns a quarter round the axis; seam points that are not
/// numbers are refused.
#[test]
fn a_picked_seam_sets_where_a_closed_blend_starts() {
    let low = tube(0.0, 10.0, 30.0, v(1.0, 0.0, 0.0));
    let high = tube(40.0, 10.0, 30.0, v(1.0, 0.0, 0.0));
    let (rl, rh) = (circle_rim(&low, 30.0), circle_rim(&high, 40.0));
    let between = |a: Option<Point3>, b: Option<Point3>| {
        blend_between(
            &rim_side(&low, &rl, EndOrder::G1, a),
            &rim_side(&high, &rh, EndOrder::G1, b),
            [0.0, 0.0],
            65,
            &mut PlainCx::new().cx(&doc()),
        )
    };
    let free = between(None, None).unwrap();
    assert!(
        worst_turn(&only(&free).blend) < 0.1,
        "unpicked: {}°",
        worst_turn(&only(&free).blend)
    );
    let first = at(&only(&free).blend, 0.0, 0.0);
    let quarter = p(-first.y, first.x, 40.0);
    let turned = between(Some(p(first.x, first.y, 30.0)), Some(quarter)).unwrap();
    let turn = worst_turn(&only(&turned).blend);
    assert!((turn - 90.0).abs() < 0.1, "a quarter round: {turn}°");
    assert_eq!(
        between(Some(p(f64::NAN, 0.0, 30.0)), Some(quarter)).unwrap_err(),
        BridgeError::AlignSeam
    );
}

/// The two boxes of SolidCraft's `a_blend_leaves_each_face_square_to_its_rim`, 40 long and 10
/// apart in y, the second 5 higher and 3 along x, and their facing top edges.
fn offset_boxes() -> (Brep, Brep) {
    let bx = |o: Point3| {
        block(
            &Frame::new(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
            [40.0, 10.0, 10.0].map(Length::from_mm),
            &doc(),
        )
        .unwrap()
        .body
    };
    (bx(p(0.0, 0.0, 0.0)), bx(p(3.0, 20.0, 5.0)))
}

/// The most, over the G1 blend's boundaries, of the angle its sections leave at off square to
/// the rims (in the top faces), each side aligned towards `align`.
fn off_square(a: &Brep, b: &Brep, align: [Option<Point3>; 2]) -> f64 {
    let (ea, eb) = (
        edge_at(a, p(20.0, 10.0, 10.0)),
        edge_at(b, p(23.0, 20.0, 15.0)),
    );
    let mut sa = side(a, &ea, EndOrder::G1);
    let mut sb = side(b, &eb, EndOrder::G1);
    (sa.align, sb.align) = (align[0], align[1]);
    let out = blend_between(&sa, &sb, [0.0, 0.0], 9, &mut PlainCx::new().cx(&doc())).unwrap();
    let mut worst = 0.0f64;
    for i in 0..=16 {
        let w = f64::from(i) / 16.0;
        for u in [0.0, 1.0] {
            let (su, _) = partials(&only(&out).blend, u, w);
            worst = worst.max(angle_deg(v(0.0, su.y, su.z), su));
        }
    }
    worst
}

/// SolidCraft `bridge_tests.rs::a_blend_leaves_each_face_square_to_its_rim`: unaligned, each
/// side of the G1 blend between the offset boxes' rims leaves its top face square to its rim,
/// so the blend's ends run on from the boxes' side faces without a corner. Its aligned half is
/// [`a_blend_aligned_along_the_chord_leaves_along_it`].
#[test]

fn a_blend_leaves_each_face_square_to_its_rim() {
    let (a, b) = offset_boxes();
    let square = off_square(&a, &b, [None, None]);
    assert!(square < 1e-6, "{square}° off square");
}

/// SolidCraft `bridge_tests.rs::a_blend_leaves_each_face_square_to_its_rim`, aligned: along the
/// chord between the rims' middles, (3, 10, 5), each side leaves along the chord's run in its
/// face, atan(3/10) off square.
#[test]
fn a_blend_aligned_along_the_chord_leaves_along_it() {
    let (a, b) = offset_boxes();
    let chord = v(3.0, 10.0, 5.0);
    let along = off_square(
        &a,
        &b,
        [
            Some(p(20.0, 10.0, 10.0) + chord),
            Some(p(23.0, 20.0, 15.0) - chord),
        ],
    );
    let asked = (3f64 / 10.0).atan().to_degrees();
    assert!(
        (along - asked).abs() < 1e-6,
        "{along}° off square, {asked}° asked"
    );
}

/// SolidCraft `bridge_tests.rs::a_blend_between_closed_rims_has_no_crease_along_its_seam`: the
/// solid of solidcore#3458's script, an R15 cylinder's bottom rim (z = 40) blended to an R25
/// one's top rim (z = 0) with crown (3, 2.43), at G0, G1 and G2: round the closed rims the
/// face's two sides of its seam are one point (within rounding) and one tangent plane (the sine of the angle
/// between their normals under 1e-10).
#[test]

fn a_blend_between_closed_rims_has_no_crease_along_its_seam() {
    let high = tube(40.0, 15.0, 20.0, v(1.0, 0.0, 0.0));
    let low = tube(-20.0, 25.0, 20.0, v(1.0, 0.0, 0.0));
    let (rh, rl) = (circle_rim(&high, 40.0), circle_rim(&low, 0.0));
    for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
        let out = blend_between(
            &rim_side(&high, &rh, order, None),
            &rim_side(&low, &rl, order, None),
            [3.0, 2.43],
            41,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        for k in 0..=8 {
            let u = f64::from(k) / 8.0;
            // the pin's two sides are one control row, bit for bit; here within rounding
            let gap = at(&only(&out).blend, u, 0.0).distance(at(&only(&out).blend, u, 1.0));
            assert!(gap < 1e-12, "{order:?}: the seam opens by {gap} at u = {u}");
            let normal = |w: f64| {
                let (su, sv) = partials(&only(&out).blend, u, w);
                let n = su.cross(sv);
                n * (1.0 / n.length())
            };
            let crease = normal(0.0).cross(normal(1.0)).length();
            assert!(
                crease < 1e-10,
                "{order:?}: the seam bends by {crease} rad at u = {u}"
            );
        }
    }
}
