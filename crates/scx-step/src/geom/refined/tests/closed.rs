// Written for solidcorex. Apache-2.0.
//! #939: a patch that closes on itself, and faces over its seam.

use super::*;
use scx_num::fmath::{cos, hypot, sin};
use std::f64::consts::{FRAC_1_SQRT_2, PI};

/// The functions, the point, the place on the square and the scale factor of a term.
type Product = (usize, u32, usize, usize, &'static str);

/// The wall of a cylinder of radius 5 and height 8 about z, from the x axis round to it, in four
/// quadratic quarters of a turn, `#920`. The functions at 90 degrees and on the first quarter's middle
/// are refined below half the height, the latter also along the turn.
fn wall(closed: &str) -> String {
    let mut data = "#901=LOCAL_B_SPLINE('',1,(1,3),(2,1));
#902=LOCAL_B_SPLINE('',1,(1,3),(1,2));
#903=LOCAL_B_SPLINE('',1,(1,2),(2,1));
#904=LOCAL_B_SPLINE('',1,(1,2,3),(1,1,1));
"
    .to_owned();
    // The functions along the turn on the knots 0, 1/2, 1, 2, 3, 4, and the place on the square.
    let square = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
        [1., 0.],
    ];
    let functions = [
        "(1,3),(3,1)",
        "(1,3),(2,2)",
        "(1,3,4),(1,2,1)",
        "(3,4),(2,2)",
        "(3,4,5),(1,2,1)",
        "(4,5),(2,2)",
        "(4,5,6),(1,2,1)",
        "(5,6),(2,2)",
        "(5,6),(1,3)",
        // The two halves of the second: from 0, 0, 1, 1 with 1/2 put in.
        "(1,2,3),(2,1,1)",
        "(1,2,3),(1,1,2)",
    ];
    for (i, f) in functions.iter().enumerate() {
        writeln!(data, "#{}=LOCAL_B_SPLINE('',2,{f});", 930 + i).unwrap();
    }
    let mut terms: Vec<Product> = Vec::new();
    for (i, [x, y]) in square.into_iter().enumerate() {
        for (k, z) in [0., 8.].into_iter().enumerate() {
            let id = 950 + 10 * k + i;
            writeln!(
                data,
                "#{id}=CARTESIAN_POINT('',({:?},{:?},{z:?}));",
                5. * x,
                5. * y
            )
            .unwrap();
        }
        // The function up the wall that is 1 below is the whole one at 1 and half of that at 1/2.
        match i {
            1 => {
                for u in [939, 940] {
                    terms.push((u, 903, 950 + i, i, "0.5"));
                    terms.push((u, 904, 950 + i, i, "0.25"));
                }
            }
            2 => {
                terms.push((930 + i, 903, 950 + i, i, "1."));
                terms.push((930 + i, 904, 950 + i, i, "0.5"));
            }
            _ => terms.push((930 + i, 901, 950 + i, i, "1.")),
        }
        terms.push((930 + i, 902, 960 + i, i, "1."));
    }
    let list = |of: &dyn Fn(&Product) -> String| terms.iter().map(of).collect::<Vec<_>>().join(",");
    let weight = |i: usize| {
        if i.is_multiple_of(2) {
            1.0
        } else {
            FRAC_1_SQRT_2
        }
    };
    write!(
        data,
        "#920=RATIONAL_LOCALLY_REFINED_SPLINE_SURFACE('',({}),({}),(0.,0.5,1.,2.,3.,4.),(0.,0.5,1.),
({}),({}),.INDEPENDENT.,.LR_B_SPLINE.,.F.,{closed},.F.,((0.,4.),(0.,1.)),({}));",
        list(&|t| format!("#{}", t.0)),
        list(&|t| format!("#{}", t.1)),
        list(&|t| format!("#{}", t.2)),
        list(&|t| t.4.to_owned()),
        list(&|t| format!("{:?}", weight(t.3))),
    )
    .unwrap();
    data
}

/// The face of the wall from the angle `from` to `to` (degrees), over its whole height.
fn part(surface: &str, from: f64, to: f64) -> String {
    let mut data = SHEET.to_owned();
    let at = |a: f64| [cos(a.to_radians()), sin(a.to_radians())].map(|x| 5.0 * x);
    for (k, (a, z)) in [(from, 0.0), (to, 0.0), (to, 8.0), (from, 8.0)]
        .into_iter()
        .enumerate()
    {
        let [x, y] = at(a);
        writeln!(
            data,
            "#{}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));",
            100 + k
        )
        .unwrap();
        writeln!(data, "#{}=VERTEX_POINT('',#{});", 110 + k, 100 + k).unwrap();
    }
    data + &format!(
        "#120=DIRECTION('',(0.,0.,1.));
#121=DIRECTION('',(1.,0.,0.));
#122=VECTOR('',#120,1.);
#123=CARTESIAN_POINT('',(0.,0.,0.));
#124=CARTESIAN_POINT('',(0.,0.,8.));
#125=AXIS2_PLACEMENT_3D('',#123,#120,#121);
#126=AXIS2_PLACEMENT_3D('',#124,#120,#121);
#130=CIRCLE('',#125,5.);
#131=LINE('',#101,#122);
#132=CIRCLE('',#126,5.);
#133=LINE('',#100,#122);
#140=EDGE_CURVE('',#110,#111,#130,.T.);
#141=EDGE_CURVE('',#111,#112,#131,.T.);
#142=EDGE_CURVE('',#113,#112,#132,.T.);
#143=EDGE_CURVE('',#110,#113,#133,.T.);
#150=ORIENTED_EDGE('',*,*,#140,.T.);
#151=ORIENTED_EDGE('',*,*,#141,.T.);
#152=ORIENTED_EDGE('',*,*,#142,.F.);
#153=ORIENTED_EDGE('',*,*,#143,.F.);
#14=EDGE_LOOP('',(#150,#151,#152,#153));
{surface}"
    )
}

/// A face over the seam is as large as one of the same width beside it, and the flag for closed changes
/// nothing: the patch is what its points and functions say.
#[test]
fn a_face_over_the_seam_of_a_closed_patch() {
    for closed in [".T.", ".F.", ".U."] {
        let wall = wall(closed);
        for (from, to, want) in [
            (350.0, 10.0, 40.0 * PI / 9.0),
            (350.0, 20.0, 20.0 * PI / 3.0),
            (40.0, 60.0, 40.0 * PI / 9.0),
            (200.0, 80.0, 40.0 * PI * 240.0 / 180.0),
        ] {
            let what = format!("{closed}, {from} to {to}");
            let (area, found) = area_of(&part(&wall, from, to)).unwrap_or_else(|why| {
                panic!("{what}: {why}");
            });
            assert!((area - want).abs() < 1e-7, "{what}: {area} for {want}");
            assert_eq!(found, "", "{what}");
        }
    }
}

/// The patch is on the cylinder before it is taken for one, and closes.
#[test]
fn a_closed_patch_keeps_its_flag_and_its_points() {
    let ex = file(&wall(".T."), 4);
    let mut rec = Recognize {
        accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::unlimited(),
        stop: &Stop::new(),
    };
    let mut reader = Reader::new(&ex, Units::default());
    let (s, note) = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap();
    assert!(matches!(
        note,
        Some(Note::LocalRefinementLost { grid: [10, 3], .. })
    ));
    let Surface::BSpline(b) = &*s else { panic!() };
    assert_eq!((b.u_closed, b.v_closed), (Logical::True, Logical::False));
    assert_eq!((b.u_degree, b.v_degree), (2, 1));
    let n = super::super::super::nurbs(b).unwrap();
    for v in [0.0, 0.2, 0.5, 0.9, 1.0] {
        for (a, b) in at(&n, 0.0, v).into_iter().zip(at(&n, 4.0, v)) {
            close(a, b);
        }
        for i in 0..=40 {
            let [x, y, z] = at(&n, 0.1 * f64::from(i), v);
            close(hypot(x, y), 5.0);
            close(z, 8.0 * v);
        }
    }
}
