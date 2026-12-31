// Written for solidcorex. Apache-2.0.
use super::prove;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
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
use scx_surface::{Cylinder, Surface};

fn knots(d: usize) -> KnotVector {
    KnotVector::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
}

// A quarter cylinder and a degree (7,2) ribbon. With a joint, the
// ribbon is trimmed to u <= end + (1-end)v. The cylinder continues
// vertically above the shared edge. Without a joint, vary x quadratically
// along the ribbon and put each sheet in its own shell.
fn panels(
    end: f64,
    shift: f64,
    separate: Option<(f64, f64)>,
    returns: bool,
) -> (Brep, Option<EdgeId>) {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let other = if separate.is_some() {
        d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap()
    } else {
        shell
    };
    let row = |i: usize| {
        let z = i as f64 / 7.;
        let (x, slope) = if let Some((r, dip)) = separate {
            (r - dip * z * (7 - i) as f64 / 6., 0.)
        } else if returns {
            (1., 0.6 - z)
        } else {
            (1., 0.25)
        };
        [[x, 0., z], [x + slope / 2., 0.125, z], [x + slope, 0.25, z]]
    };
    let strip = NurbsSurface::new(
        knots(7),
        knots(2),
        Net::new(8, 3, (0..8).flat_map(row).collect()).unwrap(),
        Some(Net::new(8, 3, vec![1.; 24]).unwrap()),
    )
    .unwrap();
    let mut vertex = |p| {
        d.add_vertex(VertexRecord::new(Point3::from_array(p)))
            .unwrap()
    };
    let height = if returns { 1. } else { end };
    let [a, b, c, e] = [
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 1., height],
        [1., 0., height],
    ]
    .map(&mut vertex);
    let tip = if end < height {
        vertex([1., 0., end])
    } else {
        e
    };
    let (p, q) = if separate.is_some() {
        (vertex(row(0)[0]), vertex(row(7)[0]))
    } else {
        (a, tip)
    };
    let [r, s] = [row(0)[2], row(7)[2]].map(&mut vertex);

    let mut edge = |pts: Vec<[f64; 3]>, weights, ends, hi| {
        let curve = Curve::Nurbs(
            NurbsCurve::new(knots(pts.len() - 1), pts, weights)
                .unwrap()
                .into(),
        );
        d.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: Extent1d::new(0., hi).unwrap(),
            },
            ends,
        ))
        .unwrap()
    };
    let [base, top] = [(0., [a, b]), (height, [e, c])].map(|(z, ends)| {
        edge(
            vec![[1., 0., z], [1., 1., z], [0., 1., z]],
            Some(vec![1., core::f64::consts::FRAC_1_SQRT_2, 1.]),
            ends,
            1.,
        )
    });
    let far = edge(vec![[0., 1., 0.], [0., 1., height]], None, [b, c], 1.);
    let column = |j: usize| (0..8).map(|i| row(i)[j]).collect::<Vec<_>>();
    let mut rail = column(0);
    rail[3][0] += shift;
    let left = edge(rail, None, [p, q], end);
    let side = if separate.is_some() {
        edge(vec![[1., 0., 0.], [1., 0., 1.]], None, [a, e], 1.)
    } else {
        left
    };
    let low = edge(row(0).to_vec(), None, [p, r], 1.);
    // Composition with the sloping trim is quadratic in v.
    let slope = if returns {
        0.6 - end
    } else {
        row(7)[2][0] - row(7)[0][0]
    };
    let x = row(7)[0][0];
    let high = edge(
        vec![
            [x, 0., end],
            [x + slope / 2., 0.125, (1. + end) / 2.],
            row(7)[2],
        ],
        None,
        [q, s],
        1.,
    );
    let right = edge(column(2), None, [r, s], 1.);
    let path = |id, sense, a: (f64, f64), b: (f64, f64)| {
        let hi = if id == left { end } else { 1. };
        let unit = Extent1d::new(0., hi).unwrap();
        let p = Point2::new(a.0, a.1);
        let curve = Curve2::Line(Line2::new(p, (Point2::new(b.0, b.1) - p) * (1. / hi)).unwrap());
        EdgeUse::new(
            id,
            sense,
            UseGeom::Pcurve {
                curve,
                interval: unit,
            },
        )
    };
    let mut wall = vec![
        path(base, Forward, (0., 0.), (core::f64::consts::FRAC_PI_2, 0.)),
        path(
            far,
            Forward,
            (core::f64::consts::FRAC_PI_2, 0.),
            (core::f64::consts::FRAC_PI_2, height),
        ),
        path(
            top,
            Reversed,
            (0., height),
            (core::f64::consts::FRAC_PI_2, height),
        ),
    ];
    if end < height {
        let extra = edge(vec![[1., 0., end], [1., 0., 1.]], None, [tip, e], 1.);
        wall.push(path(extra, Reversed, (0., end), (0., 1.)));
    }
    wall.push(path(side, Reversed, (0., 0.), (0., end)));
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Forward).unwrap();
    d.add_face(FaceRecord::new(
        Surface::Cylinder(cylinder),
        [shell, shell],
        vec![LoopRecord::new(wall)],
    ))
    .unwrap();
    d.add_face(FaceRecord::new(
        Surface::Nurbs(strip.into()),
        [other, other],
        vec![LoopRecord::new(vec![
            path(left, Forward, (0., 0.), (end, 0.)),
            path(high, Forward, (end, 0.), (1., 1.)),
            path(right, Reversed, (0., 1.), (1., 1.)),
            path(low, Reversed, (0., 0.), (0., 1.)),
        ])],
    ))
    .unwrap();
    (
        d.finish(&doc).map_err(|e| e.cause).unwrap().0,
        separate.is_none().then_some(left),
    )
}

fn check((b, id): (Brep, Option<EdgeId>), expected: bool) {
    let mut faces = b.faces();
    let a = faces.next().unwrap();
    let c = faces.next().unwrap();
    for (one, two) in [(a, c), (c, a)] {
        let mut budget = Budget::unlimited();
        let proof = prove(one, two, id.as_slice(), 1e-6, &mut budget, &Stop::new());
        assert_eq!(proof.is_some(), expected);
        assert!(budget.used() > 0);
    }
}

#[test]
fn bound_the_edge_error_against_the_rail() {
    check(panels(1., 1e-7, None, false), true);
    check(panels(1., 5e-6, None, false), false);
}
#[test]
fn cover_the_trim_past_the_shared_edge() {
    check(panels(1. - 1e-7, 0., None, false), true);
    // At v=1/2 both u=0.55 and 0.7 lie beyond the joint and
    // below the slanted trim. Their radii straddle 1.
    check(panels(0.5, 0., None, true), false);
}
#[test]
fn test_the_whole_span_between_the_ends() {
    check(panels(1., 0., Some((1.1, 0.)), false), true);
    check(panels(1., 0., Some((0.8, 0.)), false), true);
    // x = 1.1 - u(1-u) drops to 0.85 at midspan.
    check(panels(1., 0., Some((1.1, 1.)), false), false);
}

#[test]
fn the_full_check_finds_both_crossings() {
    let doc = Document::default();
    for (body, _) in [
        panels(0.5, 0., None, true),
        panels(1., 0., Some((1.1, 1.)), false),
    ] {
        let mut plain = scx_brep::op::PlainCx::new();
        let findings = crate::check(&body, &mut plain.cx(&doc), crate::Scope::Full).unwrap();
        assert!(findings.undecided.is_empty());
        assert!(matches!(
            &findings.list[..],
            [crate::Finding::FacesCross { .. }]
        ));
    }
}
