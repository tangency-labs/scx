// Written for solidcorex. Apache-2.0.
//! PF7671: an edge on its own body's net lies on the same net in the other body only as far as that
//! face's box goes, told in mm and not in parameters.

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::face_face::{X, Z, cyl};
use super::whole::{INTERSECT, SUBTRACT, op};
use crate::contact::{on_own_net, past_box};
use crate::{Fact, Incidences, boolean_given};

/// A sheet 10 mm long in x over `u` in 0 to 1, bowed over `v`, whose `v` starts at `from`.
fn bowed(from: f64) -> Surface {
    let bow = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let points = [0.0, 10.0]
        .iter()
        .flat_map(|x| bow.map(|[y, z]| [*x, y, z]))
        .collect();
    let v = vec![from, from, from, from + 1.0, from + 1.0, from + 1.0];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, v).unwrap(),
            Net::new(2, 3, points).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// A line along `u` at the middle of `v` runs a mm past a box that ends at 0.9, wherever the
/// numbers of `v` lie: with `v` near 1e13 a slack of their rounding is a third of `u`.
#[test]
fn what_runs_past_the_box_is_told_in_mm() {
    for from in [0.0, 1.0e13] {
        let net = bowed(from);
        let mid = from + 0.5;
        let along = |u: [f64; 2]| {
            let line = Line2::new(Point2::new(0.0, mid), Vec2::new(1.0, 0.0)).unwrap();
            (Curve2::Line(line), Extent1d::new(u[0], u[1]).unwrap())
        };
        let to = |u: f64| Extent2d::from_bounds(0.0, from, u, from + 1.0).unwrap();
        let past = |u: [f64; 2], end: f64| {
            let (line, run) = along(u);
            past_box(&net, &line, &run, &to(end)).unwrap()
        };
        assert_eq!(past([0.2, 0.8], 0.9), 0.0, "{from}");
        let over = past([0.8, 1.0], 0.9);
        assert!((1.0..1.0 + 1e-9).contains(&over), "{from}: {over}");
        // 1e-7 of u is 1e-6 mm.
        let hair = past([0.2, 0.9 + 1e-7], 0.9);
        assert!((0.9e-6..1.1e-6).contains(&hair), "{from}: {hair}");
    }
}

/// A rod twice as wide as high, its wall a net, and the part of it from `0` to `5` cut from it.
fn rods() -> [Brep; 2] {
    let doc = Document::default();
    let rod = cyl([0.0, 0.0, 0.0], Z, X, 5.0, 20.0, doc);
    let mut draft = rod.edit();
    let map = Affine::from_axes(Vec3::X * 2.0, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    draft.transform(&map, &doc).unwrap();
    let (long, _) = draft.finish(&doc).map_err(|u| u.cause).unwrap();
    let past = cyl([0.0, 0.0, 5.0], Z, X, 30.0, 40.0, doc);
    let short = op(&long, &past, SUBTRACT, doc).unwrap().body;
    [long, short]
}

fn wall(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id()
}

/// The end of the short rod lies on the long one's net and in its face's box; the long one's far
/// end is 15 mm past the short one's box, and its seam runs out of it. Stated as one wall, whose
/// edges that implies, the two meet in the short rod.
#[test]
fn an_edge_on_the_net_is_on_it_as_far_as_the_other_face_goes() {
    let doc = Document::default();
    let [long, short] = rods();
    let (a, b) = (wall(&long), wall(&short));
    let (fa, fb) = (long.face(a).unwrap(), short.face(b).unwrap());
    assert_eq!(fa.surface(), fb.surface());
    let res = long.resolution();
    let on = |edge: scx_brep::Edge<'_>, face: scx_brep::Face<'_>| {
        let reach = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
        on_own_net(
            edge,
            face.surface(),
            &face.uv_box().unwrap(),
            (reach.max(res.zone().mm()), res),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for u in fb.uses() {
        assert!(on(u.edge(), fa).is_some(), "{:?}", u.edge().id());
    }
    let mut out = 0;
    for u in fa.uses() {
        let e = u.edge();
        let high = e.start().point().z.max(e.end().point().z);
        assert_eq!(on(e, fb).is_some(), high < 1.0, "{:?}", e.id());
        out += usize::from(high > 1.0);
    }
    assert!(out > 0);

    let facts: Incidences = [Fact::FaceOnFace { a, b }].into_iter().collect();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = boolean_given(&long, &short, INTERSECT, &facts, &mut cx)
        .unwrap()
        .body;
    let want = 5.0 * 10.0 * 5.0 * core::f64::consts::PI;
    assert!((super::whole::volume(&made) - want).abs() < 1e-7 * want);
}
