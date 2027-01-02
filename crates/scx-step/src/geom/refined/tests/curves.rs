// Written for solidcorex. Apache-2.0.
//! #939: locally refined curves under edges, in curve sets and round swept areas.

use super::nested::parabola;
use super::*;
use crate::ImportWarning;
use scx_num::fmath::{cos, sin};
use scx_nurbs::NurbsCurve;
use scx_p21::part42::geom::Curve;
use std::f64::consts::{FRAC_1_SQRT_2, PI};

/// The curve of `data`, and how far its rounding may have moved it.
fn made(data: &str, tol: f64) -> std::result::Result<(BSplineCurve, f64), BuildError> {
    let ex = file(data, 3);
    let mut rec = Recognize {
        accuracy: Accuracy::new(Length::from_mm(tol)).unwrap(),
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::unlimited(),
        stop: &Stop::new(),
    };
    let mut reader = Reader::new(&ex, Units::default());
    let (read, given) = Locals::default().on_edge(&ex, &mut reader, 42, 920, &mut rec)?;
    let (Curve::BSpline(b), Some(Note::CurveRefinementLost { points, moved, .. })) =
        (&*read, given.note)
    else {
        panic!()
    };
    assert_eq!(points, b.points.len());
    Ok(((**b).clone(), moved))
}

fn nurbs(b: &BSplineCurve) -> NurbsCurve<3> {
    match super::super::super::curve(&Curve::BSpline(Box::new(b.clone()))).unwrap() {
        scx_curve::Curve::Nurbs(n) => (*n).clone(),
        other => panic!("{other:?}"),
    }
}

/// A turn of the circle of radius `r` about z in quarters, `#920`, the first of them refined at its
/// middle. It starts on the x axis, and closes.
fn circle(r: f64, closed: &str) -> String {
    let functions = [
        "(1,3),(3,1)",
        "(1,2,3),(2,1,1)",
        "(1,2,3),(1,1,2)",
        "(1,3,4),(1,2,1)",
        "(3,4),(2,2)",
        "(3,4,5),(1,2,1)",
        "(4,5),(2,2)",
        "(4,5,6),(1,2,1)",
        "(5,6),(2,2)",
        "(5,6),(1,3)",
    ];
    // Both halves of the corner's function have its point and weight.
    let corners = [
        [1., 0.],
        [1., 1.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
        [1., 0.],
    ];
    let mut data = String::new();
    for (i, (f, [x, y])) in functions.iter().zip(corners).enumerate() {
        writeln!(data, "#{}=LOCAL_B_SPLINE('',2,{f});", 930 + i).unwrap();
        writeln!(
            data,
            "#{}=CARTESIAN_POINT('',({:?},{:?},0.));",
            950 + i,
            r * x,
            r * y
        )
        .unwrap();
    }
    let ids = |from: usize| {
        let all: Vec<_> = (0..10).map(|i| format!("#{}", from + i)).collect();
        all.join(",")
    };
    let weights = corners.map(|[x, y]: [f64; 2]| {
        let corner = x != 0.0 && y != 0.0;
        format!("{:?}", if corner { FRAC_1_SQRT_2 } else { 1.0 })
    });
    data + &format!(
        "#920=RATIONAL_LOCALLY_REFINED_SPLINE_CURVE('',({}),(0.,0.5,1.,2.,3.,4.),({}),
(1.,0.5,0.5,1.,1.,1.,1.,1.,1.,1.),{closed},.LR_B_SPLINE.,.F.,(0.,4.),({}));",
        ids(930),
        ids(950),
        weights.join(",")
    )
}

/// Every point is the sum of the products, for a curve of each degree with one function split, with and
/// without weights, also of a complex instance in either order of its components.
#[test]
fn a_curve_of_every_degree_is_its_own_sum() {
    for degree in [1, 2, 3, 4, 7, 16, 31] {
        for weighted in [false, true] {
            // Bernstein's functions, the second split at 1/4 where there is one between the ends.
            let of = degree.min(2) - 1;
            let mut functions: Vec<(Vec<f64>, f64)> = Vec::new();
            for i in 0..=degree {
                let mut k = vec![0.0; degree + 1 - i];
                k.resize(degree + 2, 1.0);
                if i == of {
                    // The knots 0 but one, 1/4, and all but the first 0, 1/4.
                    let zeros = degree + 1 - i;
                    let ones = i + 1;
                    let [low, high] = [
                        [vec![0.0; zeros], vec![0.25], vec![1.0; ones - 1]].concat(),
                        [vec![0.0; zeros - 1], vec![0.25], vec![1.0; ones]].concat(),
                    ];
                    let low_by = if ones == 1 { 1.0 } else { 0.25 };
                    let high_by = if zeros == 1 { 1.0 } else { 0.75 };
                    functions.push((low, low_by));
                    functions.push((high, high_by));
                } else {
                    functions.push((k, 1.0));
                }
            }
            let point = |i: usize| {
                let x = i as f64;
                [x, 0.25 * x * x - 0.5 * x, (i % 3) as f64]
            };
            let weight = |i: usize| {
                if weighted {
                    1.0 + (i % 4) as f64 * 0.25
                } else {
                    1.0
                }
            };
            let mut data = String::new();
            let mut lists = [const { Vec::new() }; 4];
            for (i, (k, scale)) in functions.iter().enumerate() {
                let count = |x: f64| k.iter().filter(|k| **k == x).count();
                let runs = [0.0, 0.25, 1.0].map(count);
                let runs: Vec<_> = (1..).zip(runs).filter(|r| r.1 > 0).collect();
                let [ids, mult] = [0, 1].map(|part| {
                    let all: Vec<_> = runs
                        .iter()
                        .map(|r: &(usize, usize)| [r.0, r.1][part].to_string())
                        .collect();
                    all.join(",")
                });
                let [x, y, z] = point(i);
                writeln!(
                    data,
                    "#{}=LOCAL_B_SPLINE('',{degree},({ids}),({mult}));",
                    2000 + i
                )
                .unwrap();
                writeln!(
                    data,
                    "#{}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));",
                    3000 + i
                )
                .unwrap();
                lists[0].push(format!("#{}", 2000 + i));
                lists[1].push(format!("#{}", 3000 + i));
                lists[2].push(format!("{scale:?}"));
                lists[3].push(format!("{:?}", weight(i)));
            }
            let [fs, ps, ss, ws] = lists.map(|l| l.join(","));
            let own = format!(
                "({fs}),(0.,0.25,1.),({ps}),({ss}),.F.,.HIERARCHICAL_B_SPLINE.,.U.,(0.,1.)"
            );
            let rational = format!("RATIONAL_LOCALLY_REFINED_SPLINE_CURVE(({ws}))");
            let simple = if weighted {
                format!("RATIONAL_LOCALLY_REFINED_SPLINE_CURVE('',{own},({ws}))")
            } else {
                format!("LOCALLY_REFINED_SPLINE_CURVE('',{own})")
            };
            let mut parts = vec![
                "BOUNDED_CURVE()".to_owned(),
                "CURVE()".to_owned(),
                "GEOMETRIC_REPRESENTATION_ITEM()".to_owned(),
                format!("LOCALLY_REFINED_SPLINE_CURVE({own})"),
                "REPRESENTATION_ITEM('')".to_owned(),
            ];
            if weighted {
                parts.push(rational);
            }
            let complex = format!("({})", parts.join(" "));
            parts.reverse();
            let other = format!("({})", parts.join(" "));
            let [b, c, d] = [simple, complex, other]
                .map(|of| made(&format!("{data}#920={of};"), 1e-9).unwrap());
            assert_eq!(b, c);
            assert_eq!(b, d);
            let (b, moved) = b;
            assert!(moved < 1e-12, "{moved:e}");
            assert_eq!((b.degree, b.weights.is_some()), (degree, weighted));
            assert_eq!(b.multiplicities, [degree + 1, 1, degree + 1]);
            let n = nurbs(&b);
            for k in 0..=20 {
                let t = f64::from(k) / 20.0;
                let mut sum = [0.0; 4];
                for (i, (k, scale)) in functions.iter().enumerate() {
                    let [f, _] = degrees::function_at(k, t);
                    let [x, y, z] = point(i);
                    for (to, x) in sum.iter_mut().zip([x, y, z, 1.0]) {
                        *to += f * scale * weight(i) * x;
                    }
                }
                let at = n.point(t, Approach::Above).unwrap();
                for (a, b) in at.iter().zip(&sum[..3]) {
                    let b = b / sum[3];
                    assert!(
                        (a - b).abs() < 1e-10 * (1.0 + b.abs()),
                        "{degree} at {t}: {a} {b}"
                    );
                }
            }
        }
    }
}

/// The schema has a scale factor between 0 and 1 for a surface alone. A curve can have a greater one:
/// here the middle function one half more than whole, and its two halves for what is left.
#[test]
fn a_scale_factor_of_a_curve_can_be_over_one() {
    let data = |scale: &str| {
        format!(
            "#901=LOCAL_B_SPLINE('',2,(1,2),(3,1));
#902=LOCAL_B_SPLINE('',2,(1,3),(2,2));
#903=LOCAL_B_SPLINE('',2,(1,2,3),(2,1,1));
#904=LOCAL_B_SPLINE('',2,(1,2,3),(1,1,2));
#905=LOCAL_B_SPLINE('',2,(2,3),(1,3));
#911=CARTESIAN_POINT('',(0.,0.,0.));
#912=CARTESIAN_POINT('',(4.,4.,0.));
#913=CARTESIAN_POINT('',(8.,0.,0.));
#920=LOCALLY_REFINED_SPLINE_CURVE('',(#901,#902,#903,#904,#905),(0.,0.5,1.),
(#911,#912,#911,#913,#913),(1.,{scale},0.25,0.25,1.),.F.,.LR_B_SPLINE.,.F.,(0.,1.));"
        )
    };
    let (b, moved) = made(&data("1.5"), 1e-9).unwrap();
    assert_eq!(moved, 0.0);
    assert_eq!(
        b.points,
        [[0.0; 3], [3.0, 3.0, 0.0], [5.0, 3.0, 0.0], [8.0, 0.0, 0.0]]
    );
    for (scale, cause) in [
        ("1.25", Fault::Scaling),
        ("0.", Fault::Scaling),
        ("-1.5", Fault::Scaling),
        ("#911", Fault::Support),
    ] {
        assert!(
            matches!(made(&data(scale), 1e-9), Err(BuildError::LocalCurve {
            user: 42, curve: 920, cause: c, ..
        }) if c == cause)
        );
    }
}

#[test]
fn malformed_curves_and_their_limits() {
    let good = circle(5.0, ".T.");
    assert!(made(&good, 1e-9).is_ok());
    for (from, to, cause) in [
        (".LR_B_SPLINE.", ".TORN.", Fault::Unsupported),
        (".T.,.LR", ".X.,.LR", Fault::Support),
        ("(0.,4.)", "(0.,5.)", Fault::Support),
        ("(0.,4.)", "(0.,4.,5.)", Fault::Support),
        ("(1.,0.5,0.5,", "(1.,0.5,", Fault::Support),
        ("(1.,0.5,0.5,", "(1.,0.5,0.25,", Fault::Scaling),
        ("(#930,#931", "(#931,#931", Fault::Scaling),
        ("(#930,#931", "(#950,#931", Fault::Support),
        ("(1.0,0.7", "(0.,0.7", Fault::Weight),
        ("(1.0,0.7", "(-1.,0.7", Fault::Weight),
        ("'',2,(1,3),(3,1)", "'',1,(1,3),(2,1)", Fault::Unsupported),
    ] {
        assert!(good.contains(from), "{from}");
        let why = made(&good.replacen(from, to, 1), 1e-9).unwrap_err();
        assert!(
            matches!(&why, BuildError::LocalCurve {
                user: 42, curve: 920, entity_name: RATIONAL_CURVE, cause: c, ..
            } if *c == cause),
            "{from} to {to}: {why}"
        );
        assert!(
            why.to_string()
                .contains("#42, RATIONAL_LOCALLY_REFINED_SPLINE_CURVE #920")
        );
    }
    // As many terms as there may be, and one more. Hats on whole numbers.
    let hats = |n: usize| {
        let mut data = "#5=CARTESIAN_POINT('',(1.,2.,3.));\n".to_owned();
        for i in 1..=n {
            let (ids, mult) = match i {
                1 => ("1,2".to_owned(), "2,1"),
                _ if i == n => (format!("{},{n}", n - 1), "1,2"),
                _ => (format!("{},{i},{}", i - 1, i + 1), "1,1,1"),
            };
            writeln!(data, "#{}=LOCAL_B_SPLINE('',1,({ids}),({mult}));", 1000 + i).unwrap();
        }
        let list = |of: &dyn Fn(usize) -> String| (1..=n).map(of).collect::<Vec<_>>().join(",");
        data + &format!(
            "#920=LOCALLY_REFINED_SPLINE_CURVE('',({}),({}),({}),({}),.F.,.LR_B_SPLINE.,.F.,(1.,{n}.));",
            list(&|i| format!("#{}", 1000 + i)),
            list(&|i| format!("{i}.")),
            list(&|_| "#5".to_owned()),
            list(&|_| "1.".to_owned()),
        )
    };
    assert!(made(&hats(1024), 1e-9).is_ok());
    assert!(matches!(
        made(&hats(1025), 1e-9),
        Err(BuildError::LocalCurve {
            cause: Fault::Size,
            ..
        })
    ));
}

/// Functions that run over much of the grid, each of a high degree, would be worked on for minutes and
/// refused at the end. The work has its limit too, which as many functions side by side keep.
#[test]
fn the_steps_of_a_high_degree_have_a_limit() {
    let curve = |n: usize, apart: usize| {
        let last = 34 * apart + n;
        let list = |of: &dyn Fn(usize) -> String, n| (1..=n).map(of).collect::<Vec<_>>().join(",");
        let mut data = "#5=CARTESIAN_POINT('',(1.,2.,3.));\n".to_owned();
        for i in 1..=n {
            let ids = list(&|k| (i + (k - 1) * apart).to_string(), 33);
            let ones = list(&|_| "1".to_owned(), 33);
            writeln!(
                data,
                "#{}=LOCAL_B_SPLINE('',31,({ids}),({ones}));",
                1000 + i
            )
            .unwrap();
        }
        data + &format!(
            "#920=LOCALLY_REFINED_SPLINE_CURVE('',({}),({}),({}),({}),.F.,.LR_B_SPLINE.,.F.,({}.,{}.));",
            list(&|i| format!("#{}", 1000 + i), n),
            list(&|i| format!("{i}."), last),
            list(&|_| "#5".to_owned(), n),
            list(&|_| "1.".to_owned(), n),
            32 * apart,
            n + apart,
        )
    };
    let run = |data: &str| {
        let ex = file(data, 3);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut budget,
            stop: &stop,
        };
        let mut reader = Reader::new(&ex, Units::default());
        let got = Locals::default().on_edge(&ex, &mut reader, 42, 920, &mut rec);
        (got.map(|_| ()), budget.used())
    };
    assert!(run(&curve(960, 1)).0.is_ok());
    let (why, used) = run(&curve(850, 4));
    assert!(
        matches!(
            why,
            Err(BuildError::LocalCurve {
                cause: Fault::Size,
                ..
            })
        ),
        "{why:?}"
    );
    assert!(used <= MAX_CURVE_PRODUCTS as u64 + MAX_EXTRA, "{used}");
}

const EDGES: &str = "
#100=CARTESIAN_POINT('',(0.,0.,0.));
#101=CARTESIAN_POINT('',(10.,0.,0.));
#110=VERTEX_POINT('',#100);
#111=VERTEX_POINT('',#101);
#120=DIRECTION('',(0.,0.,1.));
#121=DIRECTION('',(1.,0.,0.));
#122=VECTOR('',#121,1.);
#125=AXIS2_PLACEMENT_3D('',#100,#120,#121);
#130=LINE('',#100,#122);
#140=EDGE_CURVE('',#110,#111,#130,.T.);
#141=EDGE_CURVE('',#111,#110,#919,.F.);
#150=ORIENTED_EDGE('',*,*,#140,.T.);
#151=ORIENTED_EDGE('',*,*,#141,.T.);
#14=EDGE_LOOP('',(#150,#151));
";

fn imported(data: &str, edition: u8) -> crate::Import {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(&file(data, edition), &ReadOptions::default(), &mut cx).unwrap()
}

/// The plane face under the parabola, two thirds of 10 by 5, whose edge is the curve, a trimmed one, or
/// the curve of a surface curve. The edition is said once.
#[test]
fn an_edge_on_a_refined_curve() {
    for around in [
        "#919=TRIMMED_CURVE('',#920,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);",
        "#919=SURFACE_CURVE('',#920,(#921),.CURVE_3D.);",
        "",
    ] {
        let mut data = format!(
            "{SHEET}{EDGES}{}\n#921=PLANE('',#125);\n{around}",
            parabola(0.0, "LR_B_SPLINE")
        )
        .replace("'',(#13),#920", "'',(#13),#921");
        if around.is_empty() {
            data = data.replace("#919", "#920");
        }
        for edition in [1, 3] {
            let got = imported(&data, edition);
            assert_eq!(got.unbuilt, []);
            let [built] = &got.built[..] else { panic!() };
            let (area, found) = area_and_findings(built);
            assert_eq!(found, "");
            assert!((area - 100.0 / 3.0).abs() < 1e-8, "{area}");
            let lost = Note::CurveRefinementLost {
                user: 141,
                curve: 920,
                points: 4,
                moved: 0.0,
            };
            assert_eq!(built.notes.iter().filter(|n| **n == lost).count(), 1);
            let first: &[ImportWarning] = match edition {
                1 => &[ImportWarning::LocalCurveInFirstEdition { curve: 920 }],
                _ => &[],
            };
            assert_eq!(got.read.report.warnings, first);
        }
        let got = imported(&data.replace("LR_B", "TORN_B"), 3);
        assert_eq!(got.built.len(), 0);
        let why = &got.unbuilt[0].why;
        assert!(
            matches!(why, BuildError::LocalCurve {
                user: 141, curve: 920, form, cause: Fault::Unsupported, ..
            } if form == "TORN_B_SPLINE"),
            "{why}"
        );
    }
}

/// The piece that a chord cuts from the disc of a closed curve, over the curve's start and away from
/// it, the arc written either way round.
#[test]
fn an_edge_over_the_start_of_a_closed_curve() {
    let at = |a: f64| [5.0 * cos(a.to_radians()), 5.0 * sin(a.to_radians())];
    for closed in [".T.", ".F.", ".U."] {
        for (from, to) in [
            (350.0, 10.0),
            (300.0, 80.0),
            (0.0, 90.0),
            (200.0, 0.0),
            (80.0, 300.0),
        ] {
            for same in [true, false] {
                let (ends, sense) = if same {
                    ([from, to], ".T.")
                } else {
                    ([to, from], ".F.")
                };
                let [[ax, ay], [bx, by]] = ends.map(at);
                let (dx, dy) = (bx - ax, by - ay);
                // The arc runs from `from` to `to` in the loop, and the chord back.
                let (arc, chord) = if same { (".T.", ".F.") } else { (".F.", ".T.") };
                let data = format!(
                    "{SHEET}
#100=CARTESIAN_POINT('',({ax:?},{ay:?},0.));
#101=CARTESIAN_POINT('',({bx:?},{by:?},0.));
#110=VERTEX_POINT('',#100);
#111=VERTEX_POINT('',#101);
#120=DIRECTION('',(0.,0.,1.));
#121=DIRECTION('',({dx:?},{dy:?},0.));
#122=VECTOR('',#121,1.);
#125=AXIS2_PLACEMENT_3D('',#100,#120,#121);
#130=LINE('',#100,#122);
#140=EDGE_CURVE('',#110,#111,#130,.T.);
#141=EDGE_CURVE('',#110,#111,#920,{sense});
#150=ORIENTED_EDGE('',*,*,#140,{chord});
#151=ORIENTED_EDGE('',*,*,#141,{arc});
#14=EDGE_LOOP('',(#151,#150));
{}
#921=PLANE('',#125);",
                    circle(5.0, closed)
                )
                .replace("'',(#13),#920", "'',(#13),#921");
                let what = format!("{closed} {from} to {to}, {sense}");
                let turn = (to - from).rem_euclid(360.0).to_radians();
                let want = 12.5 * (turn - sin(turn));
                let (area, found) = area_of(&data).unwrap_or_else(|why| panic!("{what}: {why}"));
                assert_eq!(found, "", "{what}");
                assert!((area - want).abs() < 1e-7, "{what}: {area} for {want}");
            }
        }
    }
}

/// A whole disc, on one vertex that is where the curve starts.
#[test]
fn a_whole_closed_curve_is_an_edge() {
    let data = format!(
        "{SHEET}
#100=CARTESIAN_POINT('',(5.,0.,0.));
#110=VERTEX_POINT('',#100);
#120=DIRECTION('',(0.,0.,1.));
#121=DIRECTION('',(1.,0.,0.));
#125=AXIS2_PLACEMENT_3D('',#100,#120,#121);
#141=EDGE_CURVE('',#110,#110,#920,.T.);
#151=ORIENTED_EDGE('',*,*,#141,.T.);
#14=EDGE_LOOP('',(#151));
{}
#921=PLANE('',#125);",
        circle(5.0, ".T.")
    )
    .replace("'',(#13),#920", "'',(#13),#921");
    let (area, found) = area_of(&data).unwrap();
    assert_eq!(found, "");
    assert!((area - 25.0 * PI).abs() < 1e-7, "{area}");
}

/// The file of a part whose one shape representation, of the kind `kind`, has the items `items`.
fn part(kind: &str, items: &str, data: &str) -> String {
    let sheet = SHEET.replace(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#10),#20)",
        &format!("{kind}('',({items}),#20)"),
    );
    let kept: Vec<_> = sheet
        .split_inclusive(";\n")
        .filter(|r| {
            !["#10=", "#11=", "#12=", "#13="]
                .iter()
                .any(|id| r.starts_with(id))
        })
        .collect();
    kept.concat() + data
}

#[test]
fn free_curves_say_what_they_lost() {
    const KIND: &str = "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION";
    let around = "#930=GEOMETRIC_CURVE_SET('',(#920,#931,#932,#935));
#931=TRIMMED_CURVE('',#920,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(0.5)),.T.,.PARAMETER.);
#932=COMPOSITE_CURVE('',(#933,#934),.F.);
#933=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#931);
#934=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#931);
#935=POLYLINE('',(#911,#915));";
    let data = part(
        KIND,
        "#930",
        &format!("{}\n{around}", parabola(0.0, "LR_B_SPLINE")),
    );
    let got = imported(&data, 3);
    // The curves are all it holds, and none of them is left unused.
    assert_eq!(got.read.report.warnings, [ImportWarning::NoBodies]);
    let [set] = &got.curves[..] else { panic!() };
    assert_eq!(set.left_out, []);
    let ids: Vec<_> = set
        .curves
        .iter()
        .map(|c| (c.entity, c.pieces.len()))
        .collect();
    assert_eq!(ids, [(920, 1), (931, 1), (932, 2), (935, 1)]);
    let lost = |user| Note::CurveRefinementLost {
        user,
        curve: 920,
        points: 4,
        moved: 0.0,
    };
    assert_eq!(set.notes, [920, 931, 932].map(lost));
    let ends = |i: usize| set.curves[i].pieces[0].ends().map(Point3::to_array);
    assert_eq!(ends(0), [[0.0; 3], [10.0, 0.0, 0.0]]);
    assert_eq!(ends(1), [[0.0; 3], [5.0, 5.0, 0.0]]);

    let got = imported(&data.replace("LR_B", "TORN_B"), 3);
    let [set] = &got.curves[..] else { panic!() };
    assert_eq!((set.curves.len(), &set.notes[..]), (1, &[][..]));
    let left: Vec<_> = set.left_out.iter().map(|(id, _)| *id).collect();
    assert_eq!(left, [920, 931, 932]);
    for (_, why) in &set.left_out {
        assert!(
            matches!(why, BuildError::LocalCurve { curve: 920, .. }),
            "{why}"
        );
    }

    // Listed by itself, and in no part's shape: read, and left with its kind.
    let alone = part(KIND, "#920", &parabola(0.0, "LR_B_SPLINE"));
    let got = imported(&alone, 3);
    assert_eq!(got.curves.len(), 1);
    assert_eq!(got.curves[0].notes, [lost(920)]);
    let nobodys = alone.replace("#8=SHAPE_DEFINITION_REPRESENTATION(#7,#9);", "");
    let got = imported(&nobodys, 3);
    assert_eq!(got.curves.len(), 0);
    let unused = |w: &ImportWarning| matches!(w, ImportWarning::Unused { what, count: 1, first: 920 } if what == "curves");
    assert!(
        got.read.report.warnings.iter().any(unused),
        "{:?}",
        got.read.report.warnings
    );
}

/// The area under the parabola pushed 3 mm up, and the disc of the closed curve. What the curve lost is
/// said of the solid.
#[test]
fn a_swept_area_within_refined_curves() {
    const SEGMENTS: &str = "#975=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#920);
#976=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#977);
#977=POLYLINE('',(#911,#915));";
    let disc = "#975=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#920);";
    for (segments, curve, volume, points) in [
        (SEGMENTS, parabola(0.0, "LR_B_SPLINE"), 100.0, 4),
        (disc, circle(5.0, ".T."), 75.0 * PI, 10),
    ] {
        let ids = if points == 4 { "#975,#976" } else { "#975" };
        let data = part(
            "SHAPE_REPRESENTATION",
            "#940",
            &format!(
                "{curve}
{segments}
#940=EXTRUDED_AREA_SOLID('',#970,#943,3.);
#943=DIRECTION('',(0.,0.,1.));
#944=CARTESIAN_POINT('',(0.,0.,0.));
#945=DIRECTION('',(1.,0.,0.));
#946=AXIS2_PLACEMENT_3D('',#944,#943,#945);
#970=CURVE_BOUNDED_SURFACE('',#971,(#972),.F.);
#971=PLANE('',#946);
#972=OUTER_BOUNDARY_CURVE('',({ids}),.F.);"
            ),
        );
        let got = imported(&data, 3);
        assert_eq!(got.unbuilt, []);
        let [built] = &got.built[..] else {
            panic!("{:?}", got.read.report.warnings)
        };
        assert!(built.findings.is_clean());
        let made = scx_mass::volume(
            &built.body,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let made = made.unwrap().value;
        assert!((made - volume).abs() < 1e-6, "{made} for {volume}");
        assert!(
            built
                .notes
                .iter()
                .any(|n| matches!(n, Note::CurveRefinementLost {
            user: 940, curve: 920, points: p, ..
        } if *p == points))
        );

        let got = imported(&data.replace("LR_B", "TORN_B"), 3);
        assert!(matches!(
            got.unbuilt[0].why,
            BuildError::LocalCurve {
                curve: 920,
                cause: Fault::Unsupported,
                ..
            }
        ));
    }
}
