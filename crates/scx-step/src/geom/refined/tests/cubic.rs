// Written for solidcorex. Apache-2.0.
//! #939: a locally raised corner on a bicubic patch with unequal weights.

use super::*;

/// Replace just the (0,0) Bernstein product by its 2 x 4 children at
/// u = 1/4 (simple) and v = 1/2 (triple). Raise only the first child.
/// The other 15 coarse products still cross the inserted lines.
fn corner(scale: f64) -> String {
    let (kind, weights) = if scale == 0.0 {
        ("", String::new())
    } else {
        // Coarse weight (i,j) is 1 + i + 2j. All children inherit weight 1.
        let w = [
            1., 1., 1., 1., 1., 1., 1., 1., 2., 3., 4., 3., 4., 5., 6., 5., 6., 7., 8., 7., 8., 9.,
            10.,
        ];
        let scaled = w.map(|x| format!("{:?}", x * scale)).join(",");
        ("RATIONAL_", format!(",({scaled})"))
    };
    format!(
        "#901=LOCAL_B_SPLINE('',3,(1,3),(4,1));
#902=LOCAL_B_SPLINE('',3,(1,3),(3,2));
#903=LOCAL_B_SPLINE('',3,(1,3),(2,3));
#904=LOCAL_B_SPLINE('',3,(1,3),(1,4));
#905=LOCAL_B_SPLINE('',3,(1,2),(4,1));
#906=LOCAL_B_SPLINE('',3,(1,2,3),(3,1,1));
#907=LOCAL_B_SPLINE('',3,(1,2),(3,2));
#908=LOCAL_B_SPLINE('',3,(1,2),(2,3));
#909=LOCAL_B_SPLINE('',3,(1,2,3),(1,3,1));
#910=CARTESIAN_POINT('',(0.,0.,2.));
#911=CARTESIAN_POINT('',(0.,0.,0.));
#931=CARTESIAN_POINT('',(3.,0.,0.));
#932=CARTESIAN_POINT('',(6.,0.,0.));
#933=CARTESIAN_POINT('',(9.,0.,0.));
#934=CARTESIAN_POINT('',(0.,2.,0.));
#935=CARTESIAN_POINT('',(3.,2.,4.));
#936=CARTESIAN_POINT('',(6.,2.,0.));
#937=CARTESIAN_POINT('',(9.,2.,0.));
#938=CARTESIAN_POINT('',(0.,4.,0.));
#939=CARTESIAN_POINT('',(3.,4.,0.));
#940=CARTESIAN_POINT('',(6.,4.,0.));
#941=CARTESIAN_POINT('',(9.,4.,0.));
#942=CARTESIAN_POINT('',(0.,6.,0.));
#943=CARTESIAN_POINT('',(3.,6.,0.));
#944=CARTESIAN_POINT('',(6.,6.,0.));
#945=CARTESIAN_POINT('',(9.,6.,0.));
#920={kind}LOCALLY_REFINED_SPLINE_SURFACE('',
(#905,#906,#905,#906,#905,#906,#905,#906,
 #902,#903,#904,#901,#902,#903,#904,#901,#902,#903,#904,#901,#902,#903,#904),
(#905,#905,#907,#907,#908,#908,#909,#909,
 #901,#901,#901,#902,#902,#902,#902,#903,#903,#903,#903,#904,#904,#904,#904),
(0.,0.25,1.),(0.,0.5,1.),
(#910,#911,#911,#911,#911,#911,#911,#911,
 #931,#932,#933,#934,#935,#936,#937,#938,#939,#940,#941,#942,#943,#944,#945),
(1.,0.75,0.5,0.375,0.25,0.1875,0.125,0.09375,1.,1.,1.,1.,1.,1.,1.,1.,1.,1.,1.,1.,1.,1.,1.),
.INDEPENDENT.,.HIERARCHICAL_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)){weights});"
    )
}

/// Evaluate the source polynomials and differentiate before insertion.
/// With unequal weights, the denominator is 1 + 3u + 6v up to scale.
/// Only the raised corner and coarse (1,1) term contribute to z.
fn expected(u: f64, v: f64, rational: bool) -> [P3; 3] {
    let (k, h) = if rational { (1.0, 144.0) } else { (0.0, 36.0) };
    let d = 1.0 + k * (3.0 * u + 6.0 * v);
    let s = |t: f64| t * (1.0 - t) * (1.0 - t);
    let ds = |t: f64| (1.0 - t) * (1.0 - 3.0 * t);
    let (a, b) = ((1.0 - 4.0 * u).max(0.0), (1.0 - 2.0 * v).max(0.0));
    let x = k * 9.0 * u * (1.0 - u) / d;
    let y = k * 12.0 * v * (1.0 - v) / d;
    let corner = a * a * b * b;
    let z = (h * s(u) * s(v) + 2.0 * corner * a * b) / d;
    let zu = (h * ds(u) * s(v) - 24.0 * corner * b - 3.0 * k * z) / d;
    let zv = (h * s(u) * ds(v) - 12.0 * corner * a - 6.0 * k * z) / d;
    [
        [9.0 * u + x, 6.0 * v + y, z],
        [
            9.0 + (9.0 * k * (1.0 - 2.0 * u) - 3.0 * x) / d,
            -3.0 * y / d,
            zu,
        ],
        [
            -6.0 * x / d,
            6.0 + (12.0 * k * (1.0 - 2.0 * v) - 6.0 * y) / d,
            zv,
        ],
    ]
}

#[test]
fn the_corner_and_both_slopes_survive_simple_and_triple_insertion() {
    for (edition, scale) in [(3, 0.0), (4, 1.0), (7, 3.0)] {
        let mut data = corner(scale);
        if scale == 3.0 {
            data = data.replace(".HIERARCHICAL_B_SPLINE.", ".LR_B_SPLINE.");
        }
        let ex = file(&data, edition);
        let mut reader = Reader::new(&ex, Units::default());
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut Budget::new(805),
            stop: &Stop::new(),
        };
        let (surface, loss) = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap();
        assert_eq!(rec.budget.used(), 23 * 5 * 7);
        assert!(matches!(loss, Some(Note::LocalRefinementLost {
            face: 42, surface: 920, grid: [5, 7], moved
        }) if moved <= 1e-9 && (scale == 0.0 || moved > 0.0)));
        let Surface::BSpline(b) = &*surface else {
            panic!()
        };
        assert_eq!((b.u_degree, b.v_degree), (3, 3));
        assert_eq!(b.u_multiplicities, [4, 1, 4]);
        assert_eq!(b.v_multiplicities, [4, 3, 4]);
        assert_eq!(b.u_knots, [0.0, 0.25, 1.0]);
        assert_eq!(b.v_knots, [0.0, 0.5, 1.0]);
        if scale == 0.0 {
            assert!(b.weights.is_none());
        } else {
            let weights = b.weights.as_ref().unwrap();
            assert_eq!(weights.len(), 5);
            for (row, wu) in weights.iter().zip([1., 1.25, 2.25, 3.25, 4.]) {
                assert_eq!(
                    *row,
                    [0., 1., 2., 3., 4., 5., 6.].map(|wv| scale * (wu + wv))
                );
            }
        }
        let n = crate::geom::nurbs(b).unwrap();
        for i in 0..=8 {
            for j in 0..=8 {
                let (u, v) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                // In this example even the triple knot has matching first derivatives.
                for side in [Approach::Below, Approach::Above] {
                    let jet = n.jet::<1>([u, v], [side; 2]).unwrap();
                    for ((du, dv), want) in
                        [(0, 0), (1, 0), (0, 1)]
                            .into_iter()
                            .zip(expected(u, v, scale != 0.0))
                    {
                        for (got, value) in jet.get(du, dv).unwrap().iter().zip(want) {
                            close(*got, value);
                        }
                    }
                }
            }
        }
    }
}

/// Refine [0,1,3,7,9] with a second 3, three new knots and two more 7s.
/// Successive single insertions give 13/28 for the all-new triple (4,5,6).
#[test]
fn an_interior_cubic_has_exact_coefficients_at_repeated_knots() {
    let ex = file(
        "#901=LOCAL_B_SPLINE('',3,(1,2,3,7,8),(1,1,1,1,1));
#902=LOCAL_B_SPLINE('',3,(1,3,9),(2,2,1));
#903=LOCAL_B_SPLINE('',3,(1,7,9),(1,3,1));",
        3,
    );
    let knots = [0., 1., 3., 4., 5., 6., 7., 9., 13.];
    let axis = grid(&ex, &[901, 902, 903], &knots, [0., 13.]).unwrap();
    assert_eq!(axis.mult, [4, 1, 2, 1, 1, 1, 3, 1, 4]);
    let got = axis
        .coefficients(ex.get(901).unwrap(), |_| Ok::<_, Fault>(()))
        .unwrap();
    let ratio = |a, b| Q::from_u128(a).try_div(&Q::from_u128(b)).unwrap();
    assert_eq!(
        got,
        [
            Q::zero(),
            Q::zero(),
            Q::zero(),
            ratio(3, 7),
            ratio(33, 56),
            ratio(17, 28),
            ratio(13, 28),
            ratio(1, 4),
            ratio(1, 8),
            ratio(1, 12),
            Q::zero(),
            Q::zero(),
            Q::zero(),
            Q::zero(),
        ]
    );
}

#[test]
fn charge_the_expanded_cubic_grid_before_reading_any_control_point() {
    let data = corner(1.0).replace("#910=CARTESIAN_POINT", "#910=BAD_POINT");
    let ex = file(&data, 7);
    let mut reader = Reader::new(&ex, Units::default());
    let mut rec = Recognize {
        accuracy: Accuracy::ZERO,
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::new(804),
        stop: &Stop::new(),
    };
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Exhausted(_))
    ));
    assert_eq!(rec.budget.used(), 805);

    // 23 x 51 x 51 fits. Counting repeats gives 23 x 53 x 55, over
    // the product limit even though the net itself would fit.
    let many = even(51);
    let large = data
        .replace("(0.,0.25,1.)", &many)
        .replace("(0.,0.5,1.)", &many)
        .replace("(1,3),", "(1,51),")
        .replace("(1,2,3),", "(1,2,51),");
    assert!(matches!(
        read(&file(&large, 7), 1e-7),
        Err(BuildError::LocalSpline {
            face: 42,
            surface: 920,
            cause: Fault::Size,
            ..
        })
    ));
}

#[test]
fn cubic_refusals_identify_the_face_surface_form_and_reason() {
    let data = corner(1.0);
    for (bad, tol, why) in [
        (
            data.replace("(1,2,3),(1,3,1)", "(1,2,2),(1,3,1)"),
            1e-7,
            Fault::Support,
        ),
        (
            data.replace("(1,2),(2,3)", "(1,2),(1,4)"),
            1e-7,
            Fault::Support,
        ),
        (data.replace("(3,1,1)", "(2,1,1)"), 1e-7, Fault::Support),
        (
            data.replace(
                "#907=LOCAL_B_SPLINE('',3,(1,2),(3,2)",
                "#907=LOCAL_B_SPLINE('',2,(1,2),(3,1)",
            ),
            1e-7,
            Fault::Unsupported,
        ),
        (
            data.replace("LOCAL_B_SPLINE('',3,", "LOCAL_B_SPLINE('',4,"),
            1e-7,
            Fault::Support,
        ),
        (data.replace("0.09375", "0.0625"), 1e-7, Fault::Scaling),
        (
            data.replace("2.0,3.0,4.0,", "0.0,3.0,4.0,"),
            1e-7,
            Fault::Weight,
        ),
        (data.clone(), 0.0, Fault::Rounding),
    ] {
        assert!(
            matches!(read(&file(&bad, 7), tol), Err(BuildError::LocalSpline {
            face: 42, surface: 920, entity_name: RATIONAL, form, cause
        }) if form == "HIERARCHICAL_B_SPLINE" && cause == why),
            "{why:?}: {bad}"
        );
    }
}

/// Raise the interior child (1,1) instead, keeping the four sides straight.
/// Its contribution is 3/4 times the product of the two fine functions.
/// It vanishes on and beyond the triple knot. The local basis is lost
/// on the first read, while the edit must survive an ordinary STEP export.
#[test]
fn the_interior_edit_survives_an_exchange_as_an_ordinary_spline() {
    let patch = corner(0.0).replace("(#910,#911,#911,#911,", "(#911,#911,#911,#910,");
    let corners = [
        ([0.0, 0.0, 0.0], [0.0, 0.0]),
        ([9.0, 0.0, 0.0], [1.0, 0.0]),
        ([9.0, 6.0, 0.0], [1.0, 1.0]),
        ([0.0, 6.0, 0.0], [0.0, 1.0]),
    ];
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ex = file(&sheet(&patch, &corners, true), 7);
    let first = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let [built] = &first.built[..] else {
        panic!("{:?}", first.unbuilt)
    };
    assert!(built.notes.iter().any(|n| matches!(
        n,
        Note::LocalRefinementLost {
            face: 12,
            surface: 920,
            grid: [5, 7],
            moved: 0.0
        }
    )));
    let bodies = [Body::new("sheet", &built.body)];
    let text = write_bodies("result", &bodies, &WriteOptions::default(), &mut cx).unwrap();
    let exported = parse(&text.into_parts().0.text).unwrap().exchange;
    let second = import(&exported, &ReadOptions::default(), &mut cx).unwrap();
    let [reread] = &second.built[..] else {
        panic!("{:?}", second.unbuilt)
    };
    assert!(
        !reread
            .notes
            .iter()
            .any(|n| matches!(n, Note::LocalRefinementLost { .. }))
    );
    for item in [built, reread] {
        assert!(item.findings.is_clean(), "{:?}", item.findings.list);
        assert_eq!(item.body.faces().len(), 1);
        let face = item.body.faces().next().unwrap();
        let scx_surface::Surface::Nurbs(n) = face.surface() else {
            panic!()
        };
        for (u, v, z) in [
            (0.125, 0.25, 5643.0 / 8192.0),
            (0.25, 0.25, 891.0 / 1024.0),
            (0.25, 0.5, 81.0 / 128.0),
            (0.5, 0.75, 27.0 / 128.0),
        ] {
            let [x, y, height] = at(n, u, v);
            close(x, 9.0 * u);
            close(y, 6.0 * v);
            close(height, z);
        }
    }
}

/// One axis can have half of all nodes in one row. What makes a coefficient long is paid as it is
/// made, and the stop is asked for at each.
#[test]
fn a_long_row_of_coefficients_is_paid_for_and_can_be_stopped() {
    let ex = file("#901=LOCAL_B_SPLINE('',3,(1,3),(4,1));", 3);
    let e = ex.get(901).unwrap();
    let run = |knots: [f64; 3], limit, stop: &Stop| {
        let axis = grid(&ex, &[901], &knots, [0.0, 1.0]).unwrap();
        let mut rec = Recognize {
            accuracy: Accuracy::ZERO,
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut Budget::new(limit),
            stop,
        };
        let mut left = MAX_EXTRA;
        along(&axis, e, &mut rec, &mut left).map(|c| c.len())
    };
    let stop = Stop::new();
    assert!(matches!(run([0.0, 0.5, 1.0], 0, &stop), Ok(5)));
    let far = [0.0, 1e-300, 1.0];
    assert!(matches!(run(far, 0, &stop), Err(Halt::Exhausted(_))));
    assert!(matches!(run(far, 1000, &stop), Ok(5)));
    stop.set();
    assert!(matches!(
        run([0.0, 0.5, 1.0], 0, &stop),
        Err(Halt::Cancelled)
    ));
}

/// The closed prism under a patch whose sides are straight: `corners` as for `sheet`, the bottom
/// `depth` below the first of them. The four walls and the bottom are planes.
fn prism(surface: &str, corners: &[([f64; 3], [f64; 2]); 4], depth: f64, pcurves: bool) -> String {
    let mut data = sheet(surface, corners, pcurves);
    let mut walls = String::from("#12,#707");
    let mut round = Vec::new();
    for (k, &([x, y, z], _)) in corners.iter().enumerate() {
        let next = (k + 1) % 4;
        let ([p, q, _], _) = corners[next];
        // The records of the sheet's side, of this wall and of the next.
        let side = 100 + 20 * k;
        let (b, c) = (500 + 40 * k, 500 + 40 * next);
        let far = ((p - x) * (p - x) + (q - y) * (q - y)).sqrt();
        let (nx, ny) = ((q - y) / far, (x - p) / far);
        for (i, text) in [
            (
                0,
                format!("CARTESIAN_POINT('',({x:?},{y:?},{:?}))", z - depth),
            ),
            (1, format!("VERTEX_POINT('',#{b})")),
            (2, format!("LINE('',#{b},#{})", side + 3)),
            (
                3,
                format!("EDGE_CURVE('',#{},#{},#{},.T.)", b + 1, c + 1, b + 2),
            ),
            (4, format!("LINE('',#{b},#702)")),
            (
                5,
                format!("EDGE_CURVE('',#{},#{},#{},.T.)", b + 1, side + 1, b + 4),
            ),
            (6, format!("ORIENTED_EDGE('',*,*,#{},.T.)", b + 3)),
            (7, format!("ORIENTED_EDGE('',*,*,#{},.T.)", c + 5)),
            (8, format!("ORIENTED_EDGE('',*,*,#{},.F.)", side + 6)),
            (9, format!("ORIENTED_EDGE('',*,*,#{},.F.)", b + 5)),
            (
                10,
                format!(
                    "EDGE_LOOP('',(#{},#{},#{},#{}))",
                    b + 6,
                    b + 7,
                    b + 8,
                    b + 9
                ),
            ),
            (11, format!("FACE_OUTER_BOUND('',#{},.T.)", b + 10)),
            (12, format!("DIRECTION('',({nx:?},{ny:?},0.))")),
            (
                13,
                format!("AXIS2_PLACEMENT_3D('',#{b},#{},#{})", b + 12, side + 2),
            ),
            (14, format!("PLANE('',#{})", b + 13)),
            (
                15,
                format!("ADVANCED_FACE('',(#{}),#{},.T.)", b + 11, b + 14),
            ),
            (16, format!("ORIENTED_EDGE('',*,*,#{},.F.)", b + 3)),
        ] {
            writeln!(data, "#{}={text};", b + i).unwrap();
        }
        write!(walls, ",#{}", b + 15).unwrap();
        round.push(format!("#{}", b + 16));
    }
    round.reverse();
    write!(
        data,
        "#700=DIRECTION('',(0.,0.,1.));
#701=DIRECTION('',(0.,0.,-1.));
#702=VECTOR('',#700,1.);
#703=AXIS2_PLACEMENT_3D('',#500,#701,#102);
#704=PLANE('',#703);
#705=EDGE_LOOP('',({}));
#706=FACE_OUTER_BOUND('',#705,.T.);
#707=ADVANCED_FACE('',(#706),#704,.T.);
",
        round.join(",")
    )
    .unwrap();
    for (old, new) in [
        (
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
        ),
        (
            "SHELL_BASED_SURFACE_MODEL('',(#11))",
            "MANIFOLD_SOLID_BREP('',#11)",
        ),
        (
            "OPEN_SHELL('',(#12))",
            &format!("CLOSED_SHELL('',({walls}))"),
        ),
    ] {
        assert_eq!(data.matches(old).count(), 1);
        data = data.replace(old, new);
    }
    data
}

/// The patch as the top of a block 9 x 6 x 5 mm: its four sides are edges of plane walls, and the
/// solid closes with no gap. The coarse bump adds 9 * 6 / 4 mm3 (4 mm times two cubics of mean
/// 1/4), the raised child 9 * 6 * 3/128 (2 mm times 3/8, two cubics of means 1/4 and 1/8).
#[test]
fn a_cubic_patch_closes_a_solid_with_its_plane_neighbours() {
    let patch = corner(0.0).replace("(#910,#911,#911,#911,", "(#911,#911,#911,#910,");
    let corners = [
        ([0.0, 0.0, 0.0], [0.0, 0.0]),
        ([9.0, 0.0, 0.0], [1.0, 0.0]),
        ([9.0, 6.0, 0.0], [1.0, 1.0]),
        ([0.0, 6.0, 0.0], [0.0, 1.0]),
    ];
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for pcurves in [false, true] {
        let ex = file(&prism(&patch, &corners, 5.0, pcurves), 7);
        let first = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
        assert!(first.unbuilt.is_empty(), "{:?}", first.unbuilt);
        let body = &first.built[0].body;
        let written = write_bodies(
            "block",
            &[Body::new("block", body)],
            &WriteOptions::default(),
            &mut cx,
        );
        let text = written.unwrap().into_parts().0.text;
        let again = parse(&text).unwrap().exchange;
        let second = import(&again, &ReadOptions::default(), &mut cx).unwrap();
        for got in [&first, &second] {
            let [built] = &got.built[..] else {
                panic!("{:?}", got.unbuilt)
            };
            assert!(built.findings.is_clean(), "{:?}", built.findings.list);
            let body = &built.body;
            assert_eq!(
                [
                    body.faces().len(),
                    body.edges().len(),
                    body.vertices().len()
                ],
                [6, 12, 8]
            );
            let volume = scx_mass::volume(
                body,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let truth = 270.0 + 54.0 * 35.0 / 128.0;
            assert!((volume.value - truth).abs() < 1e-7, "{}", volume.value);
        }
    }
}
