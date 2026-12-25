// Written for solidcorex. Apache-2.0.
//! PF7179: the edge between two rounds of one radius whose axes pass a rounding apart. A block's upright
//! edge at the origin is rounded 15, two leaning planes cut the corner back, and the edge they meet in is
//! rounded 15 too, so the second round ends on the first. Drawn a hair to one side of the diagonal, the
//! two walls' true branches part by microns and the ellipse built is on both walls to the hair: its edge
//! records how far it is from them, and each of its two uses how far its pcurve's image is from it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Method, Recorded};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The one straight edge that runs along the line through `p` along `d`.
fn edge_along(b: &Brep, p: Point3, d: Vec3) -> EdgeId {
    let d = d / d.length();
    let on = |q: Point3| d.cross(q - p).length() < 1e-6;
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                on(curve.point(interval.min())) && on(curve.point(interval.max()))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [one] = found[..] else {
        panic!("{} edges along {p:?} {d:?}", found.len())
    };
    one
}

fn rounded(b: &Brep, edge: EdgeId) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(15.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// The block, its corner rounded, cut by the planes through `P` whose outward normals are `(-1, -3, n)` and
/// `(-3, -1, n)`, and their edge rounded. They meet in a line leaning `atan(1 / 2)`, through the first
/// round. `P` stands `hair` off the plane `x = y`, so the axes pass `hair` apart.
fn corner(hair: f64) -> Brep {
    let up = Vec3::Z;
    let at = Frame::new(Point3::ORIGIN, up, Vec3::X).unwrap();
    let block = with_cx(|cx| scx_make::block(&at, [mm(50.0), mm(50.0), mm(30.0)], cx))
        .unwrap()
        .body;
    let mut body = rounded(&block, edge_along(&block, Point3::ORIGIN, up));
    // Across the diagonal the edge moves `n / 4` along x and y a unit down: `1 / 2` along the diagonal.
    let n = 2.0_f64.sqrt();
    let by = hair / 2.0_f64.sqrt();
    let p = Point3::new(9.0 + by, 9.0 - by, 30.0);
    let normals = [Vec3::new(-1.0, -3.0, n), Vec3::new(-3.0, -1.0, n)];
    for out in normals {
        let z = out / out.length();
        let x = up.cross(z) / up.cross(z).length();
        let corner = p - (x + z.cross(x)) * 100.0;
        let tool = Frame::new(corner, z, x).unwrap();
        let tool = with_cx(|cx| scx_make::block(&tool, [mm(200.0), mm(200.0), mm(100.0)], cx))
            .unwrap()
            .body;
        body = with_cx(|cx| boolean(&body, &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let edge = edge_along(&body, p, normals[0].cross(normals[1]));
    rounded(&body, edge)
}

#[test]
fn the_edge_and_both_its_uses_record_what_was_enclosed_of_each() {
    // Either side of the diagonal: the first round's axis is to one side of the second's, or the other.
    // Branches of rounds 1e-13 apart would part by more than the approximation tolerance, 5e-6, and be traced.
    for hair in [5e-14, -5e-14] {
        let body = corner(hair);
        let class = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "{hair:e}");
        let mut between = 0;
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let on: Vec<_> = e.fins().map(|f| body.face(f.face).unwrap()).collect();
            let wall = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 15.0).abs() < 1e-9);
            if !on.iter().all(|f| wall(f.surface())) {
                continue;
            }
            between += 1;
            assert!(matches!(curve, Curve::Ellipse(_)), "{hair:e}: {curve:?}");
            let Some(Recorded {
                acc,
                basis:
                    Basis::Certified(Cert {
                        claim: Claim::CurveOnSurfaces,
                        method: Method::Interval,
                        ..
                    }),
            }) = e.accuracy()
            else {
                panic!("{hair:e}: {:?}", e.accuracy())
            };
            let walls = acc.length().mm();
            // What the points of a curve this far out are rounded by.
            let rounding = 1e-13;
            assert!(walls >= 0.2 * hair.abs() && walls <= 2e-12, "{walls:e}");
            let mut uses = 0;
            for f in on {
                for u in f.uses().filter(|u| u.record().edge == e.id()) {
                    uses += 1;
                    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                        panic!("{hair:e}: no pcurve")
                    };
                    let rec = u.bound().expect("a distance");
                    let bound = rec.acc.length().mm();
                    let Basis::Certified(cert) = rec.basis else {
                        panic!("{hair:e}: {rec:?}")
                    };
                    assert_eq!(cert.claim, Claim::PcurveOnSurface);
                    assert_eq!(cert.method, Method::Interval);
                    let Surface::Cylinder(c) = f.surface() else {
                        unreachable!()
                    };
                    let (o, z) = (c.frame().origin(), *c.frame().z());
                    for k in 0..=2000 {
                        let t = interval.evaluate(f64::from(k) / 2000.0);
                        let p = curve.point(t);
                        let gap = f.surface().point(pc.point(t)).distance(p);
                        assert!(gap <= bound, "{hair:e} at {t}: {gap:e} past {bound:e}");
                        let off = (z.cross(p - o).length() - 15.0).abs();
                        assert!(
                            off <= walls + rounding,
                            "{hair:e} at {t}: {off:e}, {walls:e}"
                        );
                    }
                    assert!(bound <= 1e-11, "{hair:e}: {bound:e}");
                }
            }
            assert_eq!(uses, 2, "{hair:e}");
        }
        assert_eq!(between, 1, "{hair:e}");
    }
}
