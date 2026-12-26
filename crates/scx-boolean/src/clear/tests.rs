// Written for solidcorex. Apache-2.0.
//! What [`Clear`] must leave undecided: a net read past its knots, and a plane whose own points
//! round by more than the gap (PF8400, review 1286J).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Plane;

use super::*;

/// The bilinear net with the corners `at(u, v)` at the ends of the knots `u` and `v`.
fn bilinear(u: [f64; 2], v: [f64; 2], at: impl Fn(f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
    let knots = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let points = u.iter().flat_map(|&u| v.map(|v| at(u, v))).collect();
    NurbsSurface::new(knots(u), knots(v), Net::new(2, 2, points).unwrap(), None).unwrap()
}

/// One face, `surface` over `uv`, whose image there is `net`.
fn sheet(surface: &Surface, net: &NurbsSurface<3>, uv: Extent2d) -> Brep {
    let loops = box_loops(&uv).unwrap();
    let (budget, doc) = (&mut Budget::unlimited(), Document::default());
    iso_sheet(surface, net, loops, true, budget, doc).unwrap().0
}

/// `body` with its edges and vertices recorded to 1e-4.
fn loose(body: &Brep) -> Brep {
    let mut d = body.edit();
    let record = || {
        let acc = Accuracy::new(Length::from_mm(1e-4)).unwrap();
        let basis = Basis::Measured;
        Some(Arc::new(Recorded { acc, basis }))
    };
    for e in body.edges().map(scx_brep::Edge::id).collect::<Vec<_>>() {
        d.edge_mut(e).unwrap().accuracy = record();
    }
    for v in body
        .vertices()
        .map(scx_brep::Vertex::id)
        .collect::<Vec<_>>()
    {
        d.vertex_mut(v).unwrap().accuracy = record();
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Whether the one faces of `a` and `b` are clear, the same in either order.
fn clear(a: &Brep, b: &Brep) -> bool {
    let ask = |a: &Brep, b: &Brep| {
        let ops = Operands { a, b };
        let pair = [(
            a.faces().next().unwrap().id(),
            b.faces().next().unwrap().id(),
        )];
        let touched = Touched::of(ops, &pair);
        let (mut readings, budget) = (Readings::default(), &mut Budget::unlimited());
        let clear = Clear::of(ops, &touched, &pair, &mut readings, budget, &Stop::new()).unwrap();
        clear.faces(pair[0].0, pair[0].1)
    };
    let found = ask(a, b);
    assert_eq!(found, ask(b, a), "the order decides");
    found
}

fn over(u: [f64; 2], v: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap()
}

/// The plane z = 0 over [-3, 3] squared.
fn floor() -> Brep {
    let net = bilinear([-3.0, 3.0], [-3.0, 3.0], |u, v| [u, v, 0.0]);
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    sheet(&plane, &net, over([-3.0, 3.0], [-3.0, 3.0]))
}

/// S(u, v) = (u, v, 2e-5 (1 + u)) on the knots 0 and 1 stands 2e-5 to 4e-5 over the floor there,
/// and a face of it over the knots is clear. On to u = -1.5 it passes through the floor at u = -1,
/// though no control point is nearer than 2e-5, and its heights say so. (No body has such a face
/// today: one that runs past the knots of a net is refused when it is finished.)
#[test]
fn a_net_is_read_past_its_knots_as_it_goes_on_there() {
    let net = bilinear([0.0, 1.0], [0.0, 1.0], |u, v| [u, v, 2e-5 * (1.0 + u)]);
    let surface = Surface::Nurbs(Arc::new(net.clone()));
    let within = over([0.0, 1.0], [0.0, 1.0]);
    assert!(clear(&loose(&sheet(&surface, &net, within)), &floor()));

    let h = height_over(&surface, &within, Vec3::Z).unwrap();
    assert!(
        (h.lo - 2e-5).abs() < 1e-15 && (h.hi - 4e-5).abs() < 1e-15,
        "{h:?}"
    );
    let past = over([-1.5, 1.0], [0.0, 1.0]);
    let h = height_over(&surface, &past, Vec3::Z).unwrap();
    assert!(h.lo <= -1e-5 && h.hi >= 4e-5 && h.hi - h.lo < 1e-4, "{h:?}");
}

/// A net 1.35e-5 / sqrt 2 = 9.546e-6 off the plane x + y = 0, under the resolution. With the
/// plane's frame started 2^35 out along it, a height taken from that origin reads 1.144e-5 at every
/// control point, past it. The pair is clear by neither frame. At 2.5e-5 off it is clear by the
/// near one; the far one's own points round by too much to tell.
#[test]
fn a_plane_that_starts_far_off_is_not_read_closer_than_it_rounds() {
    let n = Vec3::new(1.0, 1.0, 0.0);
    for (off, near) in [(1.35e-5, false), (2.5e-5, true)] {
        let net = bilinear([0.0, 1.0], [0.0, 1.0], |i, z| [i + off, -i, z]);
        let tool = Surface::Nurbs(Arc::new(net.clone()));
        let tool = loose(&sheet(&tool, &net, over([0.0, 1.0], [0.0, 1.0])));
        for far in [0.0, 34_359_738_368.0] {
            let origin = Point3::new(far, -far, 0.0);
            let plane = Plane::new(Frame::new(origin, n, Vec3::new(1.0, -1.0, 0.0)).unwrap());
            if far > 0.0 && !near {
                let unit = plane.frame().z().as_vec();
                let naive = (Point3::new(off, 0.0, 0.0) - origin).dot(unit);
                assert!(naive > 1.1e-5, "the control no longer reads wrong: {naive}");
            }
            // the uv of (0, 0, 0) is (-far sqrt 2, 0)
            let u = -far * core::f64::consts::SQRT_2;
            let uv = over([u - 3.0, u + 3.0], [-3.0, 3.0]);
            let image = plane.to_nurbs(&uv).unwrap();
            let wall = sheet(&Surface::Plane(plane), &image, uv);
            assert_eq!(
                clear(&tool, &wall),
                near && far == 0.0,
                "off {off} far {far}"
            );
        }
    }
}
