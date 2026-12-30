// Written for solidcorex. Apache-2.0.
//! A bevel on a cone generator, with a second meeting away from the generator.
use super::prove;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    fmath,
    frame::{
        Frame,
        Sense::{Forward, Reversed},
    },
    units::Length,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cone, Surface};
use std::sync::Arc;

// At height z, r = 1 + z/2. With t = 1-u, the strip has x = r-t/4
// and y = t/4 + bow*t*(1-t). The cubic control rows share both ends.
// With bow = 0 the strip stays inside the cone except at t = 0.
// With bow = 2 and z = 1/2 it is outside at t = 1/2 and inside at
// t = 1. Both points project into the cone's first quadrant.
fn bevel(doc: Document, bow: f64) -> (Brep, EdgeId) {
    let cone = Cone::new(Frame::WORLD, Length::from_mm(1.), fmath::atan(0.5), Forward).unwrap();
    let radius = |z: f64| 1. + cone.slope_along_z() * z;
    let row = |z: f64| {
        let r = radius(z);
        [
            [r - 0.25, 0.25, z],
            [r - 1. / 6., 1. / 6. + bow / 3., z],
            [r - 1. / 12., 1. / 12. + bow / 3., z],
            [r, 0., z],
        ]
    };
    let cubic = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let unit = Extent1d::new(0., 1.).unwrap();
    let curve =
        |p: Vec<[f64; 3]>| Curve::Nurbs(Arc::new(NurbsCurve::new(cubic.clone(), p, None).unwrap()));
    let circle = |z: f64| {
        let r = radius(z);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                vec![[r, 0., z], [r, r, z], [0., r, z]],
                Some(vec![1., core::f64::consts::FRAC_1_SQRT_2, 1.]),
            )
            .unwrap(),
        ))
    };
    let strip = NurbsSurface::new(
        cubic.clone(),
        KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
        Net::new(
            4,
            2,
            row(0.)
                .into_iter()
                .zip(row(1.))
                .flat_map(|(a, b)| [a, b])
                .collect(),
        )
        .unwrap(),
        None,
    )
    .unwrap();
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let ends = [0., 1.].map(|z| {
        let r = radius(z);
        [
            Point3::new(r, 0., z),
            Point3::new(0., r, z),
            Point3::from_array(row(z)[0]),
        ]
    });
    let vertices = ends.map(|ring| ring.map(|p| draft.add_vertex(VertexRecord::new(p)).unwrap()));
    let mut edge = |curve, a, b| {
        draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: unit,
                },
                [a, b],
            ))
            .unwrap()
    };
    let common = edge(
        curve(
            [0., 1. / 3., 2. / 3., 1.]
                .map(|z| [radius(z), 0., z])
                .to_vec(),
        ),
        vertices[0][0],
        vertices[1][0],
    );
    let [base, top] = [0, 1].map(|i| edge(circle(i as f64), vertices[i][0], vertices[i][1]));
    let [low, high] = [0, 1].map(|i| {
        edge(
            curve(row(i as f64).to_vec()),
            vertices[i][2],
            vertices[i][0],
        )
    });
    let [far, side] = [1, 2].map(|i| {
        edge(
            Curve::Line(Line::new(ends[0][i], ends[1][i] - ends[0][i]).unwrap()),
            vertices[0][i],
            vertices[1][i],
        )
    });
    let path = |id, sense, a: (f64, f64), b: (f64, f64)| {
        let p = Point2::new(a.0, a.1);
        let curve = Curve2::Line(Line2::new(p, Point2::new(b.0, b.1) - p).unwrap());
        EdgeUse::new(
            id,
            sense,
            UseGeom::Pcurve {
                curve,
                interval: unit,
            },
        )
    };
    let mut face = |surface, uses| {
        draft
            .add_face(FaceRecord::new(
                surface,
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
    };
    face(
        Surface::Cone(cone),
        vec![
            path(base, Forward, (0., 0.), (0.25, 0.)),
            path(far, Forward, (0.25, 0.), (0.25, 1.)),
            path(top, Reversed, (0., 1.), (0.25, 1.)),
            path(common, Reversed, (0., 0.), (0., 1.)),
        ],
    );
    face(
        Surface::Nurbs(Arc::new(strip)),
        vec![
            path(low, Forward, (0., 0.), (1., 0.)),
            path(common, Forward, (1., 0.), (1., 1.)),
            path(high, Reversed, (0., 1.), (1., 1.)),
            path(side, Reversed, (0., 0.), (0., 1.)),
        ],
    );
    (draft.finish(&doc).map_err(|e| e.cause).unwrap().0, common)
}

#[test]
fn the_strip_can_return_through_the_cone_away_from_the_same_shared_edge() {
    for bow in [0., 2.] {
        let doc = Document::default();
        let (body, id) = bevel(doc, bow);
        let mut faces = body.faces();
        let a = faces.next().unwrap();
        let b = faces.next().unwrap();
        let stop = Stop::new();
        for (one, two) in [(a, b), (b, a)] {
            let mut work = Budget::unlimited();
            let proof = prove(one, two, id, 1e-5, &mut work, &stop);
            assert_eq!(proof.is_some(), bow == 0.);
            assert!(work.used() > 0);
        }
        let mut scratch = Scratch::default();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let f = crate::faces_cross(&body, &mut cx).unwrap();
        assert!(f.undecided.is_empty(), "{:?}", f.undecided);
        if bow == 0. {
            assert!(f.list.is_empty(), "{:?}", f.list);
        } else {
            assert!(
                matches!(&f.list[..], [crate::Finding::FacesCross { .. }]),
                "{:?}",
                f.list
            );
        }
    }
}
