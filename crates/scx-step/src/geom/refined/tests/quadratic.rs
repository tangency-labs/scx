// Written for solidcorex. Apache-2.0.
//! #939: compare against the original polynomials, before surface recognition.

use super::*;

/// A biquadratic Bezier patch with its lower-left function truncated.
/// (1-u)^2 splits at 1/4 with coefficients 1, 3/4. For (1-v)^2 the
/// double knot at 1/2 gives 1, 1/2, 1/4. Keep five of the six products
/// at the old point and raise the fine corner alone by 2 mm. All eight
/// other functions remain coarse across the two lines.
fn corner(scale: f64) -> String {
    let (kind, weights) = if scale == 0.0 {
        ("", String::new())
    } else {
        let w = [1., 1., 1., 1., 1., 1., 1.5, 2., 1.5, 2.25, 3., 2., 3., 4.];
        let scaled = w.map(|x| format!("{:?}", x * scale)).join(",");
        ("RATIONAL_", format!(",({scaled})"))
    };
    format!(
        "#901=LOCAL_B_SPLINE('',2,(1,3),(3,1));
#902=LOCAL_B_SPLINE('',2,(1,3),(2,2));
#903=LOCAL_B_SPLINE('',2,(1,3),(1,3));
#904=LOCAL_B_SPLINE('',2,(1,2),(3,1));
#905=LOCAL_B_SPLINE('',2,(1,2,3),(2,1,1));
#906=LOCAL_B_SPLINE('',2,(1,2),(2,2));
#907=LOCAL_B_SPLINE('',2,(1,2,3),(1,2,1));
#910=CARTESIAN_POINT('',(0.,0.,2.));
#911=CARTESIAN_POINT('',(0.,0.,0.));
#912=CARTESIAN_POINT('',(4.,0.,0.));
#913=CARTESIAN_POINT('',(10.,0.,0.));
#914=CARTESIAN_POINT('',(0.,4.,0.));
#915=CARTESIAN_POINT('',(4.,4.,4.));
#916=CARTESIAN_POINT('',(10.,4.,0.));
#917=CARTESIAN_POINT('',(0.,8.,0.));
#918=CARTESIAN_POINT('',(4.,8.,0.));
#919=CARTESIAN_POINT('',(10.,8.,0.));
#920={kind}LOCALLY_REFINED_SPLINE_SURFACE('',
(#904,#905,#904,#905,#904,#905,#902,#903,#901,#902,#903,#901,#902,#903),
(#904,#904,#906,#906,#907,#907,#901,#901,#902,#902,#902,#903,#903,#903),
(0.,0.25,1.),(0.,0.5,1.),
(#910,#911,#911,#911,#911,#911,#912,#913,#914,#915,#916,#917,#918,#919),
(1.,0.75,0.5,0.375,0.25,0.1875,1.,1.,1.,1.,1.,1.,1.,1.),
.INDEPENDENT.,.HIERARCHICAL_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)){weights});"
    )
}

/// Value and first derivatives in the file's parameters. The rational
/// denominator is (1+u)(1+v) up to a common factor. Only the corner
/// contributes the compactly supported polynomial 2 a² b².
fn expected(u: f64, v: f64, rational: bool) -> [P3; 3] {
    let (k, m, end) = if rational {
        (1.0, 1.5, 2.0)
    } else {
        (0.0, 1.0, 1.0)
    };
    let (wu, wv) = (1.0 + k * u, 1.0 + k * v);
    let (a, b) = ((1.0 - 4.0 * u).max(0.0), (1.0 - 2.0 * v).max(0.0));
    let (s, t) = (u * (1.0 - u), v * (1.0 - v));
    let x = (8.0 * m * s + 10.0 * end * u * u) / wu;
    let y = (8.0 * m * t + 8.0 * end * v * v) / wv;
    let z = (16.0 * m * m * s * t + 2.0 * a * a * b * b) / (wu * wv);
    let dx = (8.0 * m * (1.0 - 2.0 * u) + 20.0 * end * u - k * x) / wu;
    let dy = (8.0 * m * (1.0 - 2.0 * v) + 16.0 * end * v - k * y) / wv;
    let zu = (16.0 * m * m * (1.0 - 2.0 * u) * t - 16.0 * a * b * b - k * wv * z) / (wu * wv);
    let zv = (16.0 * m * m * s * (1.0 - 2.0 * v) - 8.0 * a * a * b - k * wu * z) / (wu * wv);
    [[x, y, z], [dx, 0.0, zu], [0.0, dy, zv]]
}

#[test]
fn the_local_edit_and_both_slopes_survive_simple_and_double_insertion() {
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
            budget: &mut Budget::new(280),
            stop: &Stop::new(),
        };
        let (surface, loss) = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap();
        assert_eq!(rec.budget.used(), 14 * 4 * 5);
        assert!(matches!(loss, Some(Note::LocalRefinementLost {
            face: 42, surface: 920, grid: [4, 5], moved
        }) if moved <= 1e-9 && (scale == 0.0 || moved > 0.0)));
        let Surface::BSpline(b) = &*surface else {
            panic!()
        };
        assert_eq!((b.u_degree, b.v_degree), (2, 2));
        assert_eq!(b.u_multiplicities, [3, 1, 3]);
        assert_eq!(b.v_multiplicities, [3, 2, 3]);
        assert_eq!(b.u_knots, [0.0, 0.25, 1.0]);
        assert_eq!(b.v_knots, [0.0, 0.5, 1.0]);
        if scale == 0.0 {
            assert!(b.weights.is_none());
        } else {
            for (row, wu) in b
                .weights
                .as_ref()
                .unwrap()
                .iter()
                .zip([1., 1.125, 1.625, 2.])
            {
                assert_eq!(*row, [1., 1.25, 1.5, 1.75, 2.].map(|wv| scale * wu * wv));
            }
        }
        let n = crate::geom::nurbs(b).unwrap();
        for u in [0.0, 0.125, 0.25, 1.0 / 3.0, 0.5, 0.91, 1.0] {
            for v in [0.0, 0.2, 0.5, 0.75, 1.0] {
                let jet = n.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
                for ((i, j), want) in
                    [(0, 0), (1, 0), (0, 1)]
                        .into_iter()
                        .zip(expected(u, v, scale != 0.0))
                {
                    for (a, b) in jet.get(i, j).unwrap().iter().zip(want) {
                        close(*a, b);
                    }
                }
            }
        }
    }
}

/// One basis function on [1, 3, 7, 11], with four distinct knots.
/// At the middle pair (4, 5) both paths contribute: 3/4 times 4/6
/// and 1/4 times 6/8. The first span also needs a non-dyadic 1/6.
#[test]
fn an_interior_function_on_an_uneven_grid_has_exact_coefficients() {
    let ex = file("#901=LOCAL_B_SPLINE('',2,(1,3,6,8),(1,1,1,1));", 3);
    let term = ex.get(901).unwrap();
    let knots = [1., 2., 3., 4., 5., 7., 9., 11.];
    let axis = grid(&ex, &[901], &knots, [1., 11.]).unwrap();
    let got = axis.coefficients(term, |_| Ok::<_, Fault>(())).unwrap();
    let ratio = |a, b| Q::from_u128(a).try_div(&Q::from_u128(b)).unwrap();
    assert_eq!(
        got,
        [
            Q::zero(),
            Q::zero(),
            ratio(1, 6),
            ratio(1, 2),
            ratio(11, 16),
            ratio(3, 4),
            ratio(1, 4),
            Q::zero(),
            Q::zero(),
        ]
    );
}

#[test]
fn the_expanded_grid_is_bounded_before_allocating_or_reading_points() {
    let data = corner(1.0).replace("#910=CARTESIAN_POINT", "#910=BAD_POINT");
    let ex = file(&data, 7);
    let mut reader = Reader::new(&ex, Units::default());
    let mut rec = Recognize {
        accuracy: Accuracy::ZERO,
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::new(279),
        stop: &Stop::new(),
    };
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Exhausted(_))
    ));
    assert_eq!(rec.budget.used(), 280);
    // 64 x 64 distinct knots fit, but the control net would be 65 x 66.
    let many = even(64);
    let large = data
        .replace("(0.,0.25,1.)", &many)
        .replace("(0.,0.5,1.)", &many)
        .replace("(1,3),", "(1,64),")
        .replace("(1,2,3),", "(1,2,64),");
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
fn refuse_an_unproved_quadratic_by_form_and_face() {
    let data = corner(1.0);
    for (bad, tol, why) in [
        (
            data.replace("(1,2,3),(2,1,1)", "(1,2,2),(2,1,1)"),
            1e-7,
            Fault::Support,
        ),
        (
            data.replace("(1,2),(2,2)", "(1,2),(1,3)"),
            1e-7,
            Fault::Support,
        ),
        (data.replace("(1,2,1)", "(1,1,1)"), 1e-7, Fault::Support),
        (
            data.replace("#902=LOCAL_B_SPLINE('',2", "#902=LOCAL_B_SPLINE('',3"),
            1e-7,
            Fault::Unsupported,
        ),
        // A valid linear function in v cannot share this quadratic grid.
        (
            data.replace(
                "#906=LOCAL_B_SPLINE('',2,(1,2),(2,2)",
                "#906=LOCAL_B_SPLINE('',1,(1,2),(2,1)",
            ),
            1e-7,
            Fault::Unsupported,
        ),
        (data.replace("0.1875", "0.125"), 1e-7, Fault::Scaling),
        (data.replace("1.5,2.0,", "0.0,2.0,"), 1e-7, Fault::Weight),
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

/// The quadratic B-spline on the knots `[a, b, c, d]` and its slope, from the definition.
fn spline_at([a, b, c, d]: [f64; 4], x: f64) -> [f64; 2] {
    let hat = |a: f64, b: f64, c: f64| {
        if a <= x && x < b {
            (x - a) / (b - a)
        } else if b <= x && x < c {
            (c - x) / (c - b)
        } else {
            0.0
        }
    };
    let over = |y: f64, span: f64| if span == 0.0 { 0.0 } else { y / span };
    let (f, g) = (hat(a, b, c), hat(b, c, d));
    [
        over(f * (x - a), c - a) + over(g * (d - x), d - b),
        2.0 * (over(f, c - a) - over(g, d - b)),
    ]
}

/// The record of the function on four `flat` knots, which are indices from zero.
fn record(id: usize, flat: &[usize]) -> String {
    let mut ids = flat.to_vec();
    ids.dedup();
    let text = |v: Vec<usize>| {
        let v: Vec<String> = v.iter().map(ToString::to_string).collect();
        v.join(",")
    };
    let mult = ids.iter().map(|i| flat.iter().filter(|j| *j == i).count());
    let mult = text(mult.collect());
    let ids = text(ids.iter().map(|i| i + 1).collect());
    format!("#{id}=LOCAL_B_SPLINE('',2,({ids}),({mult}));\n")
}

/// Between uneven knots, where each row of functions has knots of its own along u and one row
/// a double one, the expanded surface has the points and slopes of the file's own functions,
/// summed here from their definition.
#[test]
fn quadratic_rows_with_knots_of_their_own_keep_points_and_slopes() {
    let (us, vs) = ([0.0, 0.3, 0.45, 1.2], [0.0, 0.7, 1.1]);
    let rows: [&[usize]; 4] = [
        &[0, 0, 0, 1, 2, 3, 3, 3],
        &[0, 0, 0, 2, 2, 3, 3, 3],
        &[0, 0, 0, 1, 3, 3, 3],
        &[0, 0, 0, 3, 3, 3],
    ];
    let across = [0, 0, 0, 1, 2, 2, 2];
    for row_weights in [None, Some([1.0, 2.5, 3.0, 1.5])] {
        let mut data = String::new();
        let mut terms = Vec::new();
        let mut lists: [Vec<String>; 5] = Default::default();
        for (j, (row, v)) in rows.iter().zip(across.windows(4)).enumerate() {
            data += &record(700 + j, v);
            for u in row.windows(4) {
                let k = terms.len();
                let x = k as f64;
                let p = [1.7 * x - 3.0, 0.4 * x * x - 5.1 * j as f64, (7.0 * x) % 5.0];
                let w = row_weights.map_or(1.0, |w| w[j]);
                data += &record(800 + k, u);
                let [a, b, c] = p;
                writeln!(
                    data,
                    "#{}=CARTESIAN_POINT('',({a:?},{b:?},{c:?}));",
                    900 + k
                )
                .unwrap();
                let texts = [
                    format!("#{}", 800 + k),
                    format!("#{}", 700 + j),
                    format!("#{}", 900 + k),
                    "1.".to_owned(),
                    format!("{w:?}"),
                ];
                for (to, text) in lists.iter_mut().zip(texts) {
                    to.push(text);
                }
                let at = |k: &[f64], ids: &[usize]| [0, 1, 2, 3].map(|i| k[ids[i]]);
                terms.push((at(&us, u), at(&vs, v), p, w));
            }
        }
        let [hu, hv, points, ones, weights] = lists.map(|l| l.join(","));
        let (kind, weights) = match row_weights {
            Some(_) => ("RATIONAL_", format!(",({weights})")),
            None => ("", String::new()),
        };
        write!(
            data,
            "#990={kind}LOCALLY_REFINED_SPLINE_SURFACE('',({hu}),({hv}),(0.,0.3,0.45,1.2),
(0.,0.7,1.1),({points}),({ones}),.INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,
((0.,1.2),(0.,1.1)){weights});"
        )
        .unwrap();
        let ex = file(&data, 3);
        let mut reader = Reader::new(&ex, Units::default());
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        let (s, note) = on_face(&ex, &mut reader, 42, 990, &mut rec).unwrap();
        assert!(matches!(
            note,
            Some(Note::LocalRefinementLost { grid: [6, 4], .. })
        ));
        let Surface::BSpline(b) = &*s else { panic!() };
        assert_eq!(b.u_multiplicities, [3, 1, 2, 3]);
        let n = crate::geom::nurbs(b).unwrap();
        for i in 0..23 {
            for j in 0..17 {
                let u = 1.2 * (f64::from(i) + 0.37) / 23.0;
                let v = 1.1 * (f64::from(j) + 0.41) / 17.0;
                // Numerator and denominator, then their slopes along u and along v.
                let mut sums = [[0.0; 4]; 3];
                for &(a, b, p, w) in &terms {
                    let ([f, df], [g, dg]) = (spline_at(a, u), spline_at(b, v));
                    for (sum, c) in sums.iter_mut().zip([f * g, df * g, f * dg]) {
                        for (to, x) in sum.iter_mut().zip([p[0], p[1], p[2], 1.0]) {
                            *to += c * w * x;
                        }
                    }
                }
                let [x, xu, xv] = sums;
                let jet = n.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
                let got = [(0, 0), (1, 0), (0, 1)].map(|(i, j)| jet.get(i, j).unwrap());
                for d in 0..3 {
                    let at = x[d] / x[3];
                    let want = [at, (xu[d] - at * xu[3]) / x[3], (xv[d] - at * xv[3]) / x[3]];
                    for (got, want) in got.iter().zip(want) {
                        assert!(
                            (got[d] - want).abs() < 1e-10,
                            "({u}, {v}) {d}: {} vs {want}",
                            got[d]
                        );
                    }
                }
            }
        }
    }
}

/// A face on a quadratic patch with straight sides, x = 10u and y = 8v: a bulge of the coarse
/// functions and a smaller one of a fine function alone, near one corner. Its area is that of
/// the integral, with and without lines in the parameters, and it is the same after an export.
#[test]
fn a_bulged_quadratic_patch_is_a_face_before_and_after_an_exchange() {
    let mut surface = [
        (901, [0, 0, 0, 2]),
        (902, [0, 0, 2, 2]),
        (903, [0, 2, 2, 2]),
        (904, [0, 0, 0, 1]),
        (905, [0, 0, 1, 2]),
    ]
    .map(|(id, flat)| record(id, &flat))
    .concat();
    for (id, p) in [
        (910, "0.,0.,0."),
        (911, "0.,0.,4."),
        (912, "5.,0.,0."),
        (913, "10.,0.,0."),
        (914, "0.,4.,0."),
        (915, "5.,4.,4."),
        (916, "10.,4.,0."),
        (917, "0.,8.,0."),
        (918, "5.,8.,0."),
        (919, "10.,8.,0."),
    ] {
        writeln!(surface, "#{id}=CARTESIAN_POINT('',({p}));").unwrap();
    }
    surface += "#920=LOCALLY_REFINED_SPLINE_SURFACE('',
(#904,#905,#904,#905,#902,#903,#901,#902,#903,#901,#902,#903),
(#904,#904,#905,#905,#901,#901,#902,#902,#902,#903,#903,#903),
(0.,0.25,1.),(0.,0.5,1.),(#910,#910,#910,#911,#912,#913,#914,#915,#916,#917,#918,#919),
(1.,0.75,0.5,0.375,1.,1.,1.,1.,1.,1.,1.,1.),
.INDEPENDENT.,.HIERARCHICAL_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)));";
    let corners = [
        ([0.0, 0.0, 0.0], [0.0, 0.0]),
        ([10.0, 0.0, 0.0], [1.0, 0.0]),
        ([10.0, 8.0, 0.0], [1.0, 1.0]),
        ([0.0, 8.0, 0.0], [0.0, 1.0]),
    ];
    // Su x Sv = (-8 zu, -10 zv, 80), its length by the midpoint rule.
    let steps = 400;
    let at = |k: i32| (f64::from(k) + 0.5) / f64::from(steps);
    let mut want = 0.0;
    for i in 0..steps {
        let coarse = spline_at([0.0, 0.0, 1.0, 1.0], at(i));
        let fine = spline_at([0.0, 0.0, 0.25, 1.0], at(i));
        for j in 0..steps {
            let across = spline_at([0.0, 0.0, 1.0, 1.0], at(j));
            let small = spline_at([0.0, 0.0, 0.5, 1.0], at(j));
            let zu = 4.0 * coarse[1] * across[0] + 1.5 * fine[1] * small[0];
            let zv = 4.0 * coarse[0] * across[1] + 1.5 * fine[0] * small[1];
            want += (64.0 * zu * zu + 100.0 * zv * zv + 6400.0).sqrt();
        }
    }
    want /= f64::from(steps * steps);
    let area = |body: &Brep| {
        scx_mass::area(
            body,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for pcurves in [false, true] {
        let ex = file(&sheet(&surface, &corners, pcurves), 3);
        let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
        assert!(got.unbuilt.is_empty(), "{pcurves}: {:?}", got.unbuilt);
        let [built] = &got.built[..] else { panic!() };
        assert!(built.findings.is_clean(), "{:?}", built.findings.list);
        assert!(built.notes.iter().any(|n| matches!(
            n,
            Note::LocalRefinementLost {
                face: 12,
                surface: 920,
                grid: [4, 4],
                ..
            }
        )));
        let read = area(&built.body);
        assert!((read - want).abs() < 1e-3, "{read} vs {want}");
        let opts = WriteOptions::default();
        let bodies = [Body::new("sheet", &built.body)];
        let text = write_bodies("result", &bodies, &opts, &mut cx).unwrap();
        let again = parse(&text.into_parts().0.text).unwrap().exchange;
        let again = import(&again, &ReadOptions::default(), &mut cx).unwrap();
        let [reread] = &again.built[..] else {
            panic!("{:?}", again.unbuilt)
        };
        assert!(reread.findings.is_clean(), "{:?}", reread.findings.list);
        let second = area(&reread.body);
        assert!((second - read).abs() < 1e-8, "{second} vs {read}");
    }
}

/// Exact sums over knots that share no factor grow long and slow. That is paid for beyond the
/// one unit of each pair, in all three degrees, and a budget that ends there ends the expansion.
#[test]
fn long_exact_sums_are_paid_for_as_they_grow() {
    const KNOTS: usize = 12;
    for degree in [1, 2, 3] {
        let run = |uneven: bool, limit: u64| {
            let mut data = "#990=CARTESIAN_POINT('',(1.,2.,3.));\n".to_owned();
            let mut lists: [Vec<String>; 2] = Default::default();
            for k in 0..200 {
                for (axis, list) in lists.iter_mut().enumerate() {
                    let pick = k / (1 + 6 * axis);
                    let (a, b, d) = (1 + pick % 3, 5 + pick % 4, 10 + pick % 2);
                    let id = 1000 * (axis + 1) + k;
                    let knots = match degree {
                        1 => format!("({a},{b},{d}),(1,1,1)"),
                        2 => format!("({a},{b},{},{d}),(1,1,1,1)", b + 1),
                        _ => format!("({a},4,{b},{},{d}),(1,1,1,1,1)", b + 1),
                    };
                    writeln!(data, "#{id}=LOCAL_B_SPLINE('',{degree},{knots});").unwrap();
                    list.push(format!("#{id}"));
                }
            }
            let [hu, hv] = lists.map(|l| l.join(","));
            let knot = |i: usize| i as f64 + if uneven { (i as f64).sqrt() / 9.0 } else { 0.0 };
            let knots: Vec<String> = (0..KNOTS).map(|i| format!("{:?}", knot(i))).collect();
            let (knots, end) = (knots.join(","), knot(KNOTS - 1));
            let points = vec!["#990"; 200].join(",");
            let ones = vec!["1."; 200].join(",");
            write!(
                data,
                "#920=LOCALLY_REFINED_SPLINE_SURFACE('',({hu}),({hv}),({knots}),({knots}),
({points}),({ones}),.INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,((0.,{end:?}),(0.,{end:?})));"
            )
            .unwrap();
            let ex = file(&data, 3);
            let mut reader = Reader::new(&ex, Units::default());
            let mut rec = Recognize {
                accuracy: Accuracy::ZERO,
                kind: crate::geom::KIND,
                rims: Vec::new(),
                ends: crate::geom::Ends::EACH,
                hull: None,
                budget: &mut Budget::new(limit),
                stop: &Stop::new(),
            };
            let why = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap_err();
            (rec.budget.used(), why)
        };
        let side = KNOTS + degree - 1;
        let pairs = (200 * side * side) as u64;
        let (even, why) = run(false, u64::MAX);
        assert_eq!(even, pairs);
        assert!(matches!(
            why,
            BuildError::LocalSpline {
                cause: Fault::Scaling,
                ..
            }
        ));
        let (uneven, _) = run(true, u64::MAX);
        assert!(uneven > pairs + pairs / 10, "{uneven} for {pairs}");
        assert!(matches!(run(true, pairs), (_, BuildError::Exhausted(_))));
        assert!(matches!(
            run(false, pairs),
            (_, BuildError::LocalSpline { .. })
        ));
    }
}
