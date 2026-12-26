// Written for solidcorex. Apache-2.0.
//! A sector of a cylinder with both walls and both ends leaned, so that its round wall is held by
//! four oblique cuts (PF9497 and PF9498, from PR #584 and PR #586). A wall leaned by 0.01 cuts the
//! cylinder at a slope of about 100.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin, sin_cos};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3 as P, Vec3 as V};
use scx_offset::direct::replace_faces;
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

/// A plane by its outward normal and a point on it.
type Half = (V, P);

/// The sector from -1 to 1 radian of the cylinder of radius `r` about z, 4 r high.
fn sector(r: f64, cx: &mut Cx<'_>) -> Brep {
    let o = Point2::new(0., 0.);
    let on = |a: f64| Point2::new(r * cos(a), r * sin(a));
    let section = vec![
        Segment::line(o, on(-1.)),
        Segment::arc(o, on(-1.), on(1.), Sense::Forward),
        Segment::line(on(1.), o),
    ];
    let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(-2. * r), Length::from_mm(2. * r));
    scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body
}

/// The volume inside the cylinder and every plane: along each ray from the axis a convex polygon,
/// summed round the turn.
fn truth(r: f64, planes: &[Half]) -> f64 {
    let rays = 40_000_u32;
    let step = TAU / f64::from(rays);
    let mut sum = 0.;
    for k in 0..rays {
        let (s, c) = sin_cos(step * (f64::from(k) + 0.5));
        let h = 100. * r;
        let mut poly = vec![(0., -h), (r, -h), (r, h), (0., h)];
        for (n, at) in planes {
            let out = |(d, z): (f64, f64)| n.dot(P::new(d * c, d * s, z) - *at);
            let mut kept = Vec::new();
            for (i, &p) in poly.iter().enumerate() {
                let q = poly[(i + 1) % poly.len()];
                let (x, y) = (out(p), out(q));
                if x <= 0. {
                    kept.push(p);
                }
                if x * y < 0. {
                    let t = x / (x - y);
                    kept.push((p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1)));
                }
            }
            poly = kept;
        }
        for (i, p) in poly.iter().enumerate() {
            let q = poly[(i + 1) % poly.len()];
            sum += (p.0 + q.0) * (p.0 * q.1 - q.0 * p.1) / 6.;
        }
    }
    sum * step
}

#[test]
fn a_sector_with_all_its_planes_leaned_keeps_its_round_wall() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for r in [0.01, 5., 1000.] {
        let plain = sector(r, cx);
        for lean in [[0.01, 0.01], [0.01, -0.01], [-0.1, 0.2]] {
            let wall = |s: f64, lean: f64| (V::new(-sin(1.), s * cos(1.), lean), P::ORIGIN);
            let end = |x: f64, y: f64, s: f64| (V::new(x, y, s), P::new(0., 0., s * 2. * r));
            // each plane beside the normal it had
            let planes = [
                (V::new(-sin(1.), -cos(1.), 0.), wall(-1., lean[0])),
                (V::new(-sin(1.), cos(1.), 0.), wall(1., lean[1])),
                (V::Z, end(0.3, 0.2, 1.)),
                (-V::Z, end(-0.1, 0.4, -1.)),
            ];
            let mut with = Vec::new();
            for f in plain.faces() {
                let Surface::Plane(p) = f.surface() else {
                    continue;
                };
                let z = p.frame().z().as_vec();
                let on = |(old, (_, at)): &&(V, Half)| {
                    old.dot(z).abs() > 0.999 && (*at - p.frame().origin()).dot(z).abs() < 0.1 * r
                };
                let (old, (n, at)) = planes.iter().find(on).unwrap();
                let frame = Frame::new(*at, *n * old.dot(z).signum(), V::new(0.3, 0.4, 0.5));
                with.push((f.id(), Surface::Plane(Plane::new(frame.unwrap()))));
            }
            assert_eq!(with.len(), 4);
            let done = replace_faces(&plain, &with, cx)
                .unwrap_or_else(|e| panic!("{r} {lean:?}: {e:?}"))
                .body;
            let check = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
            assert!(check.is_clean(), "{r} {lean:?}: {check:?}");
            let round = done
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap();
            assert_eq!(round.uses().count(), 4);
            let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
            let acc = RelAccuracy::new(1e-9).unwrap();
            let v = volume(&done, acc, &mut s, &mut n, &Stop::new())
                .unwrap()
                .value;
            let want = truth(r, &planes.map(|(_, half)| half));
            assert!((v / want - 1.).abs() < 1e-6, "{r} {lean:?}: {v} for {want}");
        }
    }
}
