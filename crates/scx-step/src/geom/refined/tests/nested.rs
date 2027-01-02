// Written for solidcorex. Apache-2.0.
//! #939: what is trimmed from, offset from, a copy or a sweep of a locally refined one, next to the
//! same of the ordinary spline.

use super::*;
use scx_p21::part42::geom::Curve;

fn points(points: impl Iterator<Item = P3>, from: usize) -> (String, Vec<String>) {
    let mut data = String::new();
    let ids = points.enumerate().map(|(i, [x, y, z])| {
        writeln!(
            data,
            "#{}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));",
            from + i
        )
        .unwrap();
        format!("#{}", from + i)
    });
    let ids = ids.collect();
    (data, ids)
}

fn list<T: std::fmt::Debug>(items: &[T]) -> String {
    let all: Vec<_> = items.iter().map(|x| format!("{x:?}")).collect();
    format!("({})", all.join(","))
}

/// The ordinary spline `b` as the records of `#id`.
fn ordinary_surface(b: &BSplineSurface, id: u64) -> String {
    let (data, ids) = points(b.points.iter().flatten().copied(), 70_000);
    let rows: Vec<_> = ids
        .chunks(b.points[0].len())
        .map(|row| format!("({})", row.join(",")))
        .collect();
    let weights: Vec<_> = b.weights.iter().flatten().map(|w| list(w)).collect();
    let rational = if weights.is_empty() {
        String::new()
    } else {
        format!("RATIONAL_B_SPLINE_SURFACE(({}))", weights.join(","))
    };
    format!(
        "{data}#{id}=(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({}),.UNSPECIFIED.,.F.,.F.,.U.)
B_SPLINE_SURFACE_WITH_KNOTS({},{},{},{},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() {rational}
REPRESENTATION_ITEM('') SURFACE());",
        b.u_degree,
        b.v_degree,
        rows.join(","),
        list(&b.u_multiplicities),
        list(&b.v_multiplicities),
        list(&b.u_knots),
        list(&b.v_knots),
    )
}

fn ordinary_curve(b: &BSplineCurve, id: u64) -> String {
    let (data, ids) = points(b.points.iter().copied(), 80_000);
    let rational = b.weights.as_ref().map_or(String::new(), |w| {
        format!("RATIONAL_B_SPLINE_CURVE({})", list(w))
    });
    format!(
        "{data}#{id}=(BOUNDED_CURVE() B_SPLINE_CURVE({},({}),.UNSPECIFIED.,.F.,.U.)
B_SPLINE_CURVE_WITH_KNOTS({},{},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() {rational}
REPRESENTATION_ITEM(''));",
        b.degree,
        ids.join(","),
        list(&b.multiplicities),
        list(&b.knots),
    )
}

fn rec<'a>(budget: &'a mut Budget, stop: &'a Stop) -> Recognize<'a> {
    Recognize {
        accuracy: Accuracy::new(Length::from_mm(1e-7)).unwrap(),
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget,
        stop,
    }
}

const FRAMES: &str = "
#801=CARTESIAN_POINT('',(1.,-30.,2.));
#802=DIRECTION('',(0.6,0.,0.8));
#803=DIRECTION('',(0.,1.,0.));
#804=DIRECTION('',(-0.8,0.,0.6));
#805=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,'',#802,#803,#801,1.5,#804);
#806=VECTOR('',#804,7.);
#807=AXIS1_PLACEMENT('',#801,#802);";

/// The surfaces that can be made of the surface or curve `#920`, each as `#999`.
const SURFACES: [&str; 6] = [
    "#999=RECTANGULAR_TRIMMED_SURFACE('',#920,0.25,0.75,0.125,0.5,.T.,.T.);",
    "#999=OFFSET_SURFACE('',#920,1.5,.F.);",
    "#999=SURFACE_REPLICA('',#920,#805);",
    "#998=RECTANGULAR_TRIMMED_SURFACE('',#920,0.25,0.75,0.125,0.5,.T.,.T.);
#997=OFFSET_SURFACE('',#998,-2.,.F.);
#999=SURFACE_REPLICA('',#997,#805);",
    "#998=OFFSET_SURFACE('',#920,1.,.F.);
#999=RECTANGULAR_TRIMMED_SURFACE('',#998,0.,0.5,0.125,1.,.T.,.F.);",
    "#999=OFFSET_SURFACE('',#920,-0.5,.F.);",
];

#[test]
fn what_is_made_of_a_patch_is_what_is_made_of_the_ordinary_one() {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for scale in [0.0, 1.0] {
        let lifted = patch(scale, 0.0).replace("(10.,8.,0.0)", "(10.,8.,3.)");
        let ex = file(&lifted, 3);
        let mut reader = Reader::new(&ex, Units::default());
        let mut rec = rec(&mut budget, &stop);
        let (alone, _) = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap();
        let Surface::BSpline(b) = &*alone else {
            panic!()
        };
        for of in SURFACES {
            let files = [lifted.clone(), ordinary_surface(b, 920)]
                .map(|s| file(&format!("{FRAMES}{s}{of}"), 3));
            let mut local = Reader::new(&files[0], Units::default());
            // Asked for before it is there: that is not what is known of it later.
            assert!(local.surface(999).is_err());
            let (read, note) = on_face(&files[0], &mut local, 42, 999, &mut rec).unwrap();
            assert!(matches!(
                note,
                Some(Note::LocalRefinementLost {
                    face: 42,
                    surface: 920,
                    grid: [3, 3],
                    ..
                })
            ));
            let mut plain = Reader::new(&files[1], Units::default());
            let (want, none) = on_face(&files[1], &mut plain, 42, 999, &mut rec).unwrap();
            assert_eq!(none, None);
            // Written and read again, the ordinary one is the one of the file to the last digit.
            assert_eq!(read, want, "{of}");
        }
    }
}

/// A refused patch is named wherever it is, by its own number, to each face that needs it; and what is
/// not a patch at all says so as before.
#[test]
fn a_refused_patch_is_named_through_what_is_made_of_it() {
    let bad = patch(1.0, 0.0).replace("LR_B_SPLINE", "TORN");
    for of in SURFACES {
        let ex = file(&format!("{FRAMES}{bad}{of}"), 3);
        let mut reader = Reader::new(&ex, Units::default());
        let mut locals = Locals::default();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut rec = rec(&mut budget, &stop);
        // The one that only looks says nothing.
        locals
            .offer(&ex, &mut reader, 999, rec.budget, rec.stop)
            .unwrap();
        for face in [42, 43] {
            let why = locals.on_face(&ex, &mut reader, face, 999, &mut rec);
            assert!(matches!(why, Err(BuildError::LocalSpline {
                face: f, surface: 920, entity_name: RATIONAL, form, cause: Fault::Unsupported
            }) if f == face && form == "TORN"));
        }
    }
    // One that is made of itself, and one deeper than is read.
    let ex = file("#999=OFFSET_SURFACE('',#999,1.,.F.);", 3);
    assert!(matches!(read_at(&ex, 999), Err(BuildError::Malformed(_))));
    for (deep, reads) in [(5, true), (12, true), (13, false), (40, false)] {
        let mut data = patch(0.0, 0.0);
        for k in 0..deep {
            let of = if k == 0 { 920 } else { 1000 + k - 1 };
            writeln!(data, "#{}=OFFSET_SURFACE('',#{of},1.,.F.);", 1000 + k).unwrap();
        }
        let ex = file(&data, 3);
        assert_eq!(read_at(&ex, 1000 + deep - 1).is_ok(), reads, "{deep}");
    }
}

fn read_at(ex: &Exchange, id: u64) -> std::result::Result<Arc<Surface>, BuildError> {
    let mut reader = Reader::new(ex, Units::default());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    on_face(ex, &mut reader, 42, id, &mut rec(&mut budget, &stop)).map(|(s, _)| s)
}

/// A face of an offset patch whose sides have their lines on that surface: nothing is said of those, as
/// with a patch itself.
#[test]
fn the_curves_on_a_nested_patch_are_no_fault() {
    let flat = patch(1.0, 0.0).replace("#920=", "#919=");
    let corners = [
        ([0.0, 0.0, 2.0], [0.0, 0.0]),
        ([10.0, 0.0, 2.0], [1.0, 0.0]),
        ([10.0, 8.0, 2.0], [1.0, 1.0]),
        ([0.0, 8.0, 2.0], [0.0, 1.0]),
    ];
    let patches = [
        patch(1.0, 2.0),
        format!("{flat}\n#920=OFFSET_SURFACE('',#919,2.,.F.);"),
        format!(
            "{flat}\n#918=OFFSET_SURFACE('',#919,2.,.F.);
#920=RECTANGULAR_TRIMMED_SURFACE('',#918,0.,1.,0.,1.,.T.,.T.);"
        ),
    ];
    for surface in patches {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ex = file(&sheet(&surface, &corners, true), 3);
        let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
        assert_eq!(got.unbuilt, []);
        assert_eq!(got.read.report.warnings, []);
        let [built] = &got.built[..] else { panic!() };
        let (area, found) = area_and_findings(built);
        assert_eq!(found, "");
        close(area, 80.0);
        let unread = |n: &Note| matches!(n, Note::AssociatedUnread { .. });
        assert!(!built.notes.iter().any(unread), "{:?}", built.notes);
    }
}

/// Two faces on one patch have it made once, and each says what it lost. One made to a wide tolerance
/// is not good enough for a narrow one.
#[test]
fn a_patch_is_made_once_and_held_against_each_tolerance() {
    let data = patch(1.0, 0.0).replace("1.0,1.5,2.0", "0.1,0.3,2.0");
    let ex = file(
        &format!("{FRAMES}{data}{}", SURFACES[0].replace("#999=", "#998=")),
        3,
    );
    let mut reader = Reader::new(&ex, Units::default());
    let mut locals = Locals::default();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut used = Vec::new();
    for (face, surface) in [(42, 998), (43, 920), (44, 998)] {
        let mut rec = rec(&mut budget, &stop);
        let (_, given) = locals
            .on_face(&ex, &mut reader, face, surface, &mut rec)
            .unwrap();
        assert!(given.moved > 0.0);
        assert!(matches!(given.note, Some(Note::LocalRefinementLost {
            face: f, surface: 920, moved, ..
        }) if f == face && moved == given.moved));
        used.push(budget.used());
    }
    assert!(used[0] > 0 && used[0] == used[2], "{used:?}");
    let mut narrow = Recognize {
        accuracy: Accuracy::ZERO,
        kind: crate::geom::KIND,
        ..rec(&mut budget, &stop)
    };
    assert!(matches!(
        locals.on_face(&ex, &mut reader, 45, 998, &mut narrow),
        Err(BuildError::LocalSpline {
            face: 45,
            surface: 920,
            cause: Fault::Rounding,
            ..
        })
    ));
}

/// A curve refined at its middle, `#920`: the parabola through (0,0,z), (5,5,z) and (10,0,z).
pub(super) fn parabola(z: f64, kind: &str) -> String {
    format!(
        "#901=LOCAL_B_SPLINE('',2,(1,2),(3,1));
#902=LOCAL_B_SPLINE('',2,(1,2,3),(2,1,1));
#903=LOCAL_B_SPLINE('',2,(1,2,3),(1,1,2));
#904=LOCAL_B_SPLINE('',2,(1,3),(2,2));
#905=LOCAL_B_SPLINE('',2,(2,3),(1,3));
#911=CARTESIAN_POINT('',(0.,0.,{z:?}));
#912=CARTESIAN_POINT('',(2.5,5.,{z:?}));
#913=CARTESIAN_POINT('',(7.5,5.,{z:?}));
#915=CARTESIAN_POINT('',(10.,0.,{z:?}));
#920=LOCALLY_REFINED_SPLINE_CURVE('',(#901,#902,#903,#905),(0.,0.5,1.),(#911,#912,#913,#915),
(1.,1.,1.,1.),.F.,.{kind}.,.F.,(0.,1.));"
    )
}

/// The curves and the surfaces that can be made of a curve.
#[test]
fn what_is_made_of_a_curve_is_what_is_made_of_the_ordinary_one() {
    let sweeps = [
        "#999=SURFACE_OF_LINEAR_EXTRUSION('',#920,#806);",
        "#999=SURFACE_OF_REVOLUTION('',#920,#807);",
        "#998=TRIMMED_CURVE('',#920,(PARAMETER_VALUE(0.25)),(PARAMETER_VALUE(0.75)),.T.,.PARAMETER.);
#997=SURFACE_OF_LINEAR_EXTRUSION('',#998,#806);
#999=OFFSET_SURFACE('',#997,1.,.F.);",
    ];
    let curves = [
        "#999=TRIMMED_CURVE('',#920,(PARAMETER_VALUE(0.25)),(PARAMETER_VALUE(0.75)),.T.,.PARAMETER.);",
        "#999=CURVE_REPLICA('',#920,#805);",
        "#999=OFFSET_CURVE_3D('',#920,1.,.F.,#804);",
        "#998=TRIMMED_CURVE('',#920,(PARAMETER_VALUE(0.25)),(PARAMETER_VALUE(0.75)),.T.,.PARAMETER.);
#999=CURVE_REPLICA('',#998,#805);",
        "#999=SURFACE_CURVE('',#920,(#996),.CURVE_3D.);
#996=PLANE('',#995);
#995=AXIS2_PLACEMENT_3D('',#801,#803,$);",
    ];
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let local = parabola(0.0, "LR_B_SPLINE");
    let ex = file(&local, 3);
    let mut reader = Reader::new(&ex, Units::default());
    let mut rec = rec(&mut budget, &stop);
    let (alone, _) = Locals::default()
        .on_edge(&ex, &mut reader, 42, 920, &mut rec)
        .unwrap();
    let Curve::BSpline(b) = &*alone else { panic!() };
    let ordinary = ordinary_curve(b, 920);
    let made = |of: &str| [&local, &ordinary].map(|s| file(&format!("{FRAMES}{s}{of}"), 3));
    // The flags of the file, not the numbers, are what differs.
    let plain = |s: &str| s.replace("self_intersect: False", "self_intersect: Unknown");
    for of in curves {
        let files = made(of);
        let mut locals = Locals::default();
        let mut reader = Reader::new(&files[0], Units::default());
        assert!(reader.curve(999).is_err());
        let (read, given) = locals
            .on_edge(&files[0], &mut reader, 42, 999, &mut rec)
            .unwrap();
        assert!(matches!(
            given.note,
            Some(Note::CurveRefinementLost {
                user: 42,
                curve: 920,
                points: 4,
                moved: 0.0
            })
        ));
        let want = Reader::new(&files[1], Units::default()).curve(999).unwrap();
        let [read, want] = [read, want].map(|c| plain(&format!("{c:?}")));
        assert_eq!(read, want, "{of}");
    }
    for of in sweeps {
        let files = made(of);
        let mut reader = Reader::new(&files[0], Units::default());
        let (read, note) = on_face(&files[0], &mut reader, 42, 999, &mut rec).unwrap();
        assert!(matches!(
            note,
            Some(Note::CurveRefinementLost {
                user: 42,
                curve: 920,
                points: 4,
                moved: 0.0
            })
        ));
        let want = Reader::new(&files[1], Units::default())
            .surface(999)
            .unwrap();
        let [read, want] = [read, want].map(|s| plain(&format!("{s:?}")));
        assert_eq!(read, want, "{of}");

        let ex = file(&format!("{FRAMES}{}{of}", parabola(0.0, "TORN")), 3);
        let mut reader = Reader::new(&ex, Units::default());
        assert!(matches!(
            on_face(&ex, &mut reader, 42, 999, &mut rec),
            Err(BuildError::LocalCurve {
                user: 42, curve: 920, entity_name: LOCAL_CURVE, form, cause: Fault::Unsupported
            }) if form == "TORN"
        ));
    }
}

/// A copy is moved as many times farther by the rounding as it is larger: the bound says so, and it is
/// held against the tolerance.
#[test]
fn the_bound_grows_with_a_copy() {
    let patch = patch(1.0, 0.0).replace("1.0,1.5,2.0", "0.1,0.3,2.0");
    let curve = parabola(0.0, "LR_B_SPLINE").replace("(2.5,5.,0.0)", "(2.5,5.,0.1)");
    let curve = curve
        .replace("LOCALLY_REFINED_SPLINE_CURVE", RATIONAL_CURVE)
        .replace("(0.,1.));", "(0.,1.),(1.,0.3,1.,1.));");
    let by = |scale: &str| FRAMES.replace("#801,1.5,", &format!("#801,{scale},"));
    let read = |data: &str, face: bool, tol: f64| {
        let ex = file(data, 3);
        let mut reader = Reader::new(&ex, Units::default());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(tol)).unwrap(),
            kind: crate::geom::KIND,
            ..rec(&mut budget, &stop)
        };
        let mut locals = Locals::default();
        let given = if face {
            let made = locals.on_face(&ex, &mut reader, 42, 999, &mut rec);
            made.map(|(_, given)| given)
        } else {
            let made = locals.on_edge(&ex, &mut reader, 42, 999, &mut rec);
            made.map(|(_, given)| given)
        };
        given.map(|g| {
            let moved = match g.note {
                Some(
                    Note::LocalRefinementLost { moved, .. }
                    | Note::CurveRefinementLost { moved, .. },
                ) => moved,
                other => panic!("{other:?}"),
            };
            assert_eq!(moved, g.moved);
            moved
        })
    };
    for (of, face, times) in [
        ("#999=SURFACE_REPLICA('',#920,#805);", true, 1e3),
        (
            "#998=OFFSET_SURFACE('',#920,1.,.F.);#999=SURFACE_REPLICA('',#998,#805);",
            true,
            1e3,
        ),
        (
            "#998=SURFACE_REPLICA('',#920,#805);#999=SURFACE_REPLICA('',#998,#805);",
            true,
            1e6,
        ),
        ("#999=CURVE_REPLICA('',#920,#805);", false, 1e3),
        (
            "#998=CURVE_REPLICA('',#920,#805);#999=SURFACE_OF_LINEAR_EXTRUSION('',#998,#806);",
            true,
            1e3,
        ),
    ] {
        let local = if of.contains("CURVE") { &curve } else { &patch };
        let data = |scale: &str| format!("{}{local}{of}", by(scale));
        let one = read(&data("1."), face, 1e-7).unwrap();
        assert!(0.0 < one && one < 1e-13, "{of}: {one:e}");
        let large = read(&data("1000."), face, 1e-7).unwrap();
        assert!(
            (large / one / times - 1.0).abs() < 1e-9,
            "{of}: {large:e} of {one:e}"
        );
        assert!(read(&data("1000."), face, large).is_ok(), "{of}");
        assert!(
            matches!(
                read(&data("1000."), face, 0.5 * large),
                Err(BuildError::LocalSpline {
                    surface: 920,
                    cause: Fault::Rounding,
                    ..
                } | BuildError::LocalCurve {
                    curve: 920,
                    cause: Fault::Rounding,
                    ..
                })
            ),
            "{of}"
        );
        // A smaller one keeps the bound of the spline.
        assert_eq!(read(&data("0.001"), face, 1e-7).unwrap(), one, "{of}");
    }
}
