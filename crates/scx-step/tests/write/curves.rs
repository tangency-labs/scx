// Written for solidcorex. Apache-2.0.
//! Free curves keep their basis, interval, direction and owner across a write and read.

use super::*;
use scx_curve::{Circle, Curve, Ellipse, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_p21::protocol::Ap242Edition;
use scx_step::write::{Construction, CurveCause, CurveSet, CurveUse, FileNames, plan, write_files};

fn member<'a>(name: &'a str, curve: &'a Curve, low: f64, high: f64) -> CurveUse<'a> {
    CurveUse {
        name,
        curve,
        range: Extent1d::new(low, high).unwrap(),
        reversed: false,
    }
}

fn line() -> Curve {
    Curve::Line(Line::through(Point3::ORIGIN, Point3::new(3.0, 4.0, 0.0)).unwrap())
}

fn circle() -> Curve {
    Curve::Circle(Circle::new(at([3.0, 6.0, 0.0]), mm(2.0), Sense::Forward).unwrap())
}

fn spline() -> Curve {
    let knots = KnotVector::new(2, vec![2.0, 2.0, 2.0, 4.0, 6.0, 6.0, 6.0]).unwrap();
    let points = vec![[0.0; 3], [1.0, 2.0, 3.0], [1.0, 4.0, 2.0], [6.0, 2.0, 4.0]];
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(vec![1.0, 0.5, 2.0, 1.0])).unwrap(),
    ))
}

fn check(given: &CurveSet<'_>, got: &scx_step::CurveSet) {
    assert_eq!(got.name, given.name);
    assert_eq!(got.kind, scx_step::CurveSetKind::CurveSet);
    assert!(got.left_out.is_empty(), "{:?}", got.left_out);
    assert!(got.points.is_empty());
    assert_eq!(got.curves.len(), given.curves.len());
    for (a, b) in given.curves.iter().zip(&got.curves) {
        assert_eq!(b.name, a.name);
        let [piece] = &*b.pieces else {
            panic!("expected one exact piece")
        };
        assert_eq!(
            std::mem::discriminant(a.curve),
            std::mem::discriminant(&piece.curve)
        );
        for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let at = if a.reversed { 1.0 - fraction } else { fraction };
            let want = a.curve.point(a.range.min() + at * a.range.length());
            let actual = piece
                .curve
                .point(piece.range.min() + fraction * piece.range.length());
            assert!(
                (actual - want).length() < 1e-10,
                "{}: {actual:?} vs {want:?}",
                a.name
            );
        }
    }
}

fn roundtrip(parts: &[Part<'_>], edition: Ap242Edition) -> (Exchange, Import) {
    let opts = WriteOptions::default().in_edition(edition);
    let planned = run(|cx| plan(parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.edition, edition);
    assert!(planned.omitted.is_empty(), "{:?}", planned.omitted);
    let written = run(|cx| write(parts, 0, &opts, cx)).unwrap();
    assert_eq!(written.edition, edition);
    assert_eq!(planned.omitted, written.omitted);
    let file = written.into_parts().0;
    assert!(!file.text.contains("POLYLINE"));
    assert!(!file.text.contains("ANNOTATION"));
    read_back(&file.text)
}

#[test]
fn a_file_of_only_curves_keeps_their_intervals_and_names() {
    let (line, circle, spline) = (line(), circle(), spline());
    // The longer y axis becomes the file's first axis. Both trims must move with it.
    let ellipse = Curve::Ellipse(
        Ellipse::new(at([1.0, 2.0, 3.0]), mm(2.0), mm(7.0), Sense::Reversed).unwrap(),
    );
    let sets = vec![
        CurveSet {
            name: "path",
            curves: vec![
                member("line", &line, -0.5, 0.75),
                member("arc", &circle, 1.75 * PI, 2.25 * PI),
                member("whole", &circle, 0.5, 0.5 + TAU),
            ],
        },
        CurveSet {
            name: "guide",
            curves: vec![
                member("oval", &ellipse, -0.2, 1.3),
                CurveUse {
                    reversed: true,
                    ..member("rational", &spline, 2.5, 5.25)
                },
            ],
        },
    ];
    let parts = [Part {
        curves: sets,
        ..Part::default()
    }];
    let (ex, got) = roundtrip(&parts, Ap242Edition::First);
    assert!(got.built.is_empty());
    assert!(got.read.products.construction.is_empty());
    assert_eq!(got.curves.len(), 2);
    for (given, set) in parts[0].curves.iter().zip(&got.curves) {
        check(given, set);
    }
    let params = |curve: &scx_step::FreeCurve| get(&ex, curve.entity).params();
    let first = &got.curves[0].curves;
    let trim = |t| Param::List(vec![Param::typed("PARAMETER_VALUE", Param::Real(t))]);
    assert_eq!(params(&first[0])[2..4], [trim(-0.5), trim(0.75)]);
    assert_eq!(rid(&params(&first[1])[1]), rid(&params(&first[2])[1]));
    let reversed = params(&got.curves[1].curves[1]);
    assert_eq!(reversed[2..4], [trim(5.25), trim(2.5)]);
    assert_eq!(reversed[4].as_bool(), Some(false));
}

#[test]
fn each_placement_gets_the_wire_and_only_the_block_is_a_body() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let (line, arc) = (line(), circle());
    let wire = CurveSet {
        name: "path",
        curves: vec![
            member("lead", &line, 0.0, 1.0),
            member("bend", &arc, -PI / 2.0, 0.0),
        ],
    };
    let axis = at([2.0, 3.0, 0.0]);
    let parts = [
        Part {
            name: "assembly",
            children: vec![
                Child::new(1, at([0.0; 3])),
                Child::new(1, at([30.0, 0.0, 0.0])),
            ],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            curves: vec![wire],
            construction: vec![
                Construction::Plane {
                    name: "top",
                    frame: at([0.0, 0.0, 2.0]),
                },
                Construction::Axis {
                    name: "axis",
                    origin: axis.origin(),
                    direction: axis.z(),
                },
                Construction::Point {
                    name: "pin",
                    position: Point3::new(2.0, 3.0, 2.0),
                },
            ],
            ..Part::default()
        },
    ];
    let (ex, got) = roundtrip(&parts, Ap242Edition::Third);
    let tree = &got.read.products;
    assert_eq!(tree.placed.len(), 2);
    assert_eq!(got.built.len(), 1);
    close(2.0 * measure(&got.built[0].body).0, 480.0, 1e-9);
    assert_eq!(got.curves.len(), 1);
    let set = &got.curves[0];
    check(&parts[1].curves[0], set);
    let segment = &set.curves[0].pieces[0];
    let [start, end] = segment.ends();
    let bend = &set.curves[1].pieces[0];
    let Curve::Circle(c) = &bend.curve else {
        panic!("arc")
    };
    close(
        (end - start).length() + bend.range.length() * c.radius().mm(),
        5.0 + PI,
        1e-12,
    );
    let mut starts = Vec::new();
    for (i, instance) in tree.instances.iter().enumerate() {
        let placed: Vec<_> = tree.curves_of(i).collect();
        if tree.parts[instance.part].name != "plate" {
            assert!(placed.is_empty());
            continue;
        }
        assert_eq!(tree.construction_of(i).count(), 3);
        assert_eq!(placed.len(), 1);
        let (item, world) = placed[0];
        assert_eq!(item.entity, set.entity);
        assert_eq!(
            get(&ex, item.representation).name(),
            "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
        );
        starts.push(world.placed().unwrap().apply(start));
    }
    assert_eq!(starts, [Point3::ORIGIN, Point3::new(30.0, 0.0, 0.0)]);
}

fn check_middle_reference(ex: &Exchange, got: &Import, back: &scx_step::FreeCurve) {
    let tree = &got.read.products;
    let [item] = tree.construction.as_slice() else {
        panic!("expected one construction axis")
    };
    assert_eq!(item.part, Some(0));
    assert_eq!(tree.curves.len(), 2);
    for set in &tree.curves {
        assert_eq!(set.part, item.part);
        assert_ne!(set.representation, item.representation);
        assert_eq!(get(ex, set.entity).name(), "GEOMETRIC_CURVE_SET");
    }
    assert_eq!(item.name, "middle reference");
    assert_eq!(item.kind, scx_step::ConstructionKind::Placement);
    assert!(item.numbers.is_empty());
    assert!(got.built.is_empty() && got.construction.is_empty());
    assert_eq!(
        get(ex, item.representation).name(),
        "CONSTRUCTIVE_GEOMETRY_REPRESENTATION"
    );

    // The axis shares the line's origin and direction. Only the trim runs backwards.
    let axis = get(ex, item.entity);
    assert_eq!(axis.name(), "AXIS1_PLACEMENT");
    let trim = get(ex, back.entity);
    assert_eq!(trim.name(), "TRIMMED_CURVE");
    assert_eq!(trim.params()[4].as_bool(), Some(false));
    let line = get(ex, rid(&trim.params()[1]));
    assert_eq!(line.name(), "LINE");
    let vector = get(ex, rid(&line.params()[2]));
    assert_eq!(rid(&axis.params()[1]), rid(&line.params()[1]));
    assert_eq!(rid(&axis.params()[2]), rid(&vector.params()[1]));
    assert_eq!(coords(ex, rid(&axis.params()[1])), [0.0; 3]);
    assert_eq!(coords(ex, rid(&axis.params()[2])), [0.6, 0.8, 0.0]);
    assert_eq!(vector.params()[2].as_f64(), Some(5.0));
}

// Neither edition needs topology or a length constraint to write these two sets.
fn check_independent_trims(ex: &Exchange, expected: usize) {
    let mut trims = 0;
    for (id, entity) in ex.instances() {
        for record in entity.records() {
            match record.name.as_str() {
                "TRIMMED_CURVE" => trims += 1,
                "EDGE"
                | "EDGE_CURVE"
                | "ORIENTED_EDGE"
                | "PATH"
                | "ORIENTED_PATH"
                | "CURVE_BASED_PATH"
                | "EDGE_WITH_LENGTH"
                | "CONNECTED_EDGE_WITH_LENGTH_SET_REPRESENTATION"
                | "BOUNDED_CURVE_WITH_LENGTH"
                | "EDGE_BOUNDED_CURVE_WITH_LENGTH"
                | "EDGE_BASED_TOPOLOGICAL_REPRESENTATION_WITH_LENGTH_CONSTRAINT" => {
                    panic!("unexpected #{}={}", id, record.name)
                }
                _ => {}
            }
        }
    }
    assert_eq!(trims, expected);
}

fn line_or_arc_length(curve: &scx_step::FreeCurve) -> f64 {
    let piece = &curve.pieces[0];
    match &piece.curve {
        Curve::Line(_) => {
            let [a, b] = piece.ends();
            (b - a).length()
        }
        Curve::Circle(c) => c.radius().mm() * piece.range.length(),
        _ => panic!("expected a line or an arc"),
    }
}

#[test]
fn removing_a_use_leaves_a_gap_and_keeps_the_other_direction() {
    let before = Curve::Line(Line::through(Point3::new(-1.0, 0.0, 0.0), Point3::ORIGIN).unwrap());
    let (line, arc) = (line(), circle());
    let middle = member("middle", &line, 0.0, 1.0);
    let origin = line.point(middle.range.min());
    let reference = Construction::Axis {
        name: "middle reference",
        origin,
        direction: (line.point(middle.range.max()) - origin)
            .normalized()
            .unwrap(),
    };
    for edition in [Ap242Edition::Second, Ap242Edition::Third] {
        let mut path = vec![
            member("start", &before, 0.0, 1.0),
            middle,
            member("bend", &arc, -PI / 2.0, 0.0),
        ];
        for remove in [false, true] {
            if remove {
                path.remove(1);
            }
            let parts = [Part {
                construction: vec![reference],
                curves: vec![
                    CurveSet {
                        name: "out",
                        curves: path.clone(),
                    },
                    CurveSet {
                        name: "back",
                        curves: vec![CurveUse {
                            reversed: true,
                            ..middle
                        }],
                    },
                ],
                ..Part::default()
            }];
            let (ex, got) = roundtrip(&parts, edition);
            assert_eq!(got.curves.len(), 2);
            for (given, set) in parts[0].curves.iter().zip(&got.curves) {
                check(given, set);
            }
            let out = &got.curves[0].curves;
            let back = &got.curves[1].curves[0];
            check_middle_reference(&ex, &got, back);
            check_independent_trims(&ex, out.len() + 1);
            let length = out.iter().map(line_or_arc_length).sum::<f64>();
            if remove {
                close(length, 1.0 + PI, 1e-12);
                let gap = out[1].pieces[0].ends()[0] - out[0].pieces[0].ends()[1];
                close(gap.length(), 5.0, 1e-12);
            } else {
                close(length, 6.0 + PI, 1e-12);
                let basis = |id| rid(&get(&ex, id).params()[1]);
                assert_ne!(out[1].entity, back.entity);
                assert_eq!(basis(out[1].entity), basis(back.entity));
            }
        }
    }
}

#[test]
fn the_two_components_keep_their_own_sets_also_in_separate_files() {
    let b = block([0.0; 3], [2.0; 3]);
    let line = line();
    let segment = member("shared", &line, 0.0, 1.0);
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, at([9.0, 0.0, 0.0]))],
            curves: vec![CurveSet {
                name: "layout",
                curves: vec![segment],
            }],
            ..Part::default()
        },
        Part {
            name: "block",
            bodies: vec![Body::new("solid", &b)],
            curves: vec![CurveSet {
                name: "detail",
                curves: vec![segment, segment],
            }],
            ..Part::default()
        },
    ];
    let (_, got) = roundtrip(&parts, Ap242Edition::Fourth);
    let tree = &got.read.products;
    assert_eq!(tree.curves.len(), 2);
    for set in &tree.curves {
        let own = &tree.parts[set.part.unwrap()].name;
        let which = usize::from(own == "block");
        let found = got.curves.iter().find(|c| c.entity == set.entity).unwrap();
        check(&parts[which].curves[0], found);
    }
    let names = FileNames::of_parts("assembly.stp", &parts);
    let mut files = run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx)).unwrap();
    let (_, upper) = read_back(&files.structure.into_parts().0.text);
    assert_eq!(upper.curves.len(), 1);
    check(&parts[0].curves[0], &upper.curves[0]);
    let (_, lower) = read_back(&files.parts.pop().unwrap().written.into_parts().0.text);
    assert_eq!(lower.curves.len(), 1);
    check(&parts[1].curves[0], &lower.curves[0]);
}

#[test]
fn an_unwritable_member_is_refused_at_the_same_place_in_plan_and_write() {
    let opts = WriteOptions::default();
    let (line, circle, spline) = (line(), circle(), spline());
    let parabola = Curve::Parabola(Parabola::new(at([0.0; 3]), mm(2.0), Sense::Forward).unwrap());
    let good = member("valid", &line, 0.0, 1.0);
    for (bad, cause) in [
        (member("zero", &line, 1.0, 1.0), CurveCause::Interval),
        (member("outside", &spline, 1.0, 4.0), CurveCause::Interval),
        (
            member("a turn and a half", &circle, 1.0, 1.0 + 3.0 * PI),
            CurveCause::Interval,
        ),
        (
            member("other", &parabola, 0.0, 1.0),
            CurveCause::Unsupported,
        ),
    ] {
        let mut parts = [
            Part {
                children: vec![Child::new(1, at([0.0; 3]))],
                ..Part::default()
            },
            Part {
                curves: vec![CurveSet {
                    name: "guide",
                    curves: vec![good, bad],
                }],
                ..Part::default()
            },
        ];
        let error = WriteError::Curve {
            part: 1,
            set: 0,
            curve: Some(1),
            cause,
        };
        for target in [
            &opts,
            &WriteOptions::default().in_edition(Ap242Edition::Second),
            &WriteOptions::default().in_edition(Ap242Edition::Third),
        ] {
            assert_eq!(run(|cx| plan(&parts, 0, target, cx)).unwrap_err(), error);
        }
        assert_eq!(run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(), error);
        parts[1].curves[0].curves.clear();
        assert_eq!(
            run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(),
            WriteError::Curve {
                part: 1,
                set: 0,
                curve: None,
                cause: CurveCause::Empty
            }
        );
    }
}

/// The sets of the one part of `sets` after a write and a read.
fn reread(sets: Vec<CurveSet<'_>>) -> Vec<scx_step::CurveSet> {
    let parts = [Part {
        name: "sketch",
        curves: sets,
        ..Part::default()
    }];
    let (_, got) = roundtrip(&parts, Ap242Edition::Second);
    assert!(got.built.is_empty());
    for (given, set) in parts[0].curves.iter().zip(&got.curves) {
        check(given, set);
    }
    assert_eq!(got.curves.len(), parts[0].curves.len());
    got.curves
}

/// What is read has the intervals that were given, and written again from what was read it is
/// the same: whole turns from any start, a closed spline whole, a piece of a micrometre.
#[test]
fn the_intervals_read_are_those_given_and_stay_on_a_second_way() {
    let (line, circle, spline) = (line(), circle(), spline());
    let oval = Curve::Ellipse(
        Ellipse::new(at([1.0, 2.0, 3.0]), mm(7.0), mm(2.0), Sense::Reversed).unwrap(),
    );
    let tall = Curve::Ellipse(
        Ellipse::new(at([1.0, 2.0, 3.0]), mm(2.0), mm(7.0), Sense::Forward).unwrap(),
    );
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
    let corners = vec![[0.0; 3], [4.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0; 3]];
    let closed = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, corners, None).unwrap()));
    let given = vec![
        CurveSet {
            name: "one",
            curves: vec![
                member("line", &line, -0.5, 0.75),
                member("short", &line, 1.0, 1.0 + 2e-4),
                member("arc", &circle, 1.75 * PI, 2.25 * PI),
                member("arc below", &circle, -7.0, -6.5),
                member("whole", &circle, 0.1, 0.1 + TAU),
                member("oval", &oval, -0.2, 1.3),
            ],
        },
        CurveSet {
            name: "two",
            curves: vec![
                member("spline", &spline, 2.5, 5.25),
                member("closed", &closed, 0.0, 3.0),
            ],
        },
        CurveSet {
            name: "turned",
            curves: vec![
                member("tall", &tall, 0.4, 0.4 + TAU),
                CurveUse {
                    reversed: true,
                    ..member("back", &spline, 2.5, 5.25)
                },
            ],
        },
    ];
    let first = reread(given.clone());
    // A line is read by the millimetre along it, and this one's vector is 5 mm long. An
    // ellipse written by its longer axis is read by that one, and a reversed use along its own
    // way: the third set has the points given, and intervals of its own.
    for (a, b) in given.iter().zip(&first).take(2) {
        for (a, b) in a.curves.iter().zip(&b.curves) {
            let scale = if matches!(a.curve, Curve::Line(_)) {
                5.0
            } else {
                1.0
            };
            let (want, got) = (a.range, b.pieces[0].range);
            close(got.min(), scale * want.min(), 1e-15);
            close(got.max(), scale * want.max(), 1e-15);
        }
    }
    let again: Vec<_> = first
        .iter()
        .map(|set| CurveSet {
            name: &set.name,
            curves: set
                .curves
                .iter()
                .map(|c| CurveUse {
                    name: &c.name,
                    curve: &c.pieces[0].curve,
                    range: c.pieces[0].range,
                    reversed: false,
                })
                .collect(),
        })
        .collect();
    let second = reread(again);
    for (a, b) in first.iter().zip(&second) {
        assert_eq!(a.name, b.name);
        for (a, b) in a.curves.iter().zip(&b.curves) {
            assert_eq!(a.name, b.name);
            let (want, got) = (a.pieces[0].range, b.pieces[0].range);
            close(got.min(), want.min(), 1e-15);
            close(got.max(), want.max(), 1e-15);
        }
    }
}

fn ellipse(x: f64, y: f64, sense: Sense) -> Curve {
    Curve::Ellipse(Ellipse::new(at([1.0, 2.0, 3.0]), mm(x), mm(y), sense).unwrap())
}

/// What one use of `curve` over `low` to `high` reads as, or why it does not write.
fn one_way(
    curve: &Curve,
    [low, high]: [f64; 2],
    reversed: bool,
) -> Result<scx_step::CurvePiece, WriteError> {
    let parts = [Part {
        curves: vec![CurveSet {
            name: "one",
            curves: vec![CurveUse {
                reversed,
                ..member("use", curve, low, high)
            }],
        }],
        ..Part::default()
    }];
    let opts = WriteOptions::default();
    let planned = run(|cx| plan(&parts, 0, &opts, cx));
    let written = match run(|cx| write(&parts, 0, &opts, cx)) {
        Ok(written) => written,
        Err(e) => {
            assert_eq!(planned.unwrap_err(), e);
            return Err(e);
        }
    };
    assert!(planned.is_ok());
    let (_, got) = read_back(&written.into_parts().0.text);
    let left_out = &got.curves[0].left_out;
    assert!(left_out.is_empty(), "{low} {high}: {left_out:?}");
    let [piece] = &*got.curves[0].curves[0].pieces else {
        panic!("expected one exact piece")
    };
    Ok(piece.clone())
}

/// A double at 2^29 is 1.2e-7 rad from the next: a quarter turn taken from the angle alone would
/// move the end of an ellipse of 20 mm by 3e-7 mm. Its ends and its middle stay, either way round
/// and either way along, as those of one near zero do.
#[test]
fn an_ellipse_longer_along_y_keeps_its_places_at_large_angles() {
    let far = f64::from(1_u32 << 29);
    let ranges = [
        [0.4, 1.4],
        [-0.2, 5.8],
        [100.0, 101.0],
        [far, far + 1.0],
        [-far - 1.0, -far],
        [far + 2.0, far + 8.0],
        [999_999_996.0, 999_999_999.0],
    ];
    for (x, y) in [(10.0, 20.0), (20.0, 10.0)] {
        for sense in [Sense::Forward, Sense::Reversed] {
            let curve = ellipse(x, y, sense);
            for [low, high] in ranges {
                for reversed in [false, true] {
                    let piece = one_way(&curve, [low, high], reversed).unwrap();
                    let [mut first, mut last] = [low, high];
                    if reversed {
                        std::mem::swap(&mut first, &mut last);
                    }
                    let middle = 0.5 * (piece.range.min() + piece.range.max());
                    let [start, end] = piece.ends();
                    for (got, t) in [
                        (start, first),
                        (piece.curve.point(middle), 0.5 * (first + last)),
                        (end, last),
                    ] {
                        let off = (got - curve.point(t)).length();
                        assert!(off < 1e-10, "{x} {y} {low} {high} {reversed} {t}: {off:e}");
                    }
                    close(piece.range.length(), high - low, 1e-12);
                }
            }
        }
    }
}

/// A turn whose end is rounded is a turn, reckoned from either end; the next double is not.
#[test]
fn a_whole_turn_may_be_rounded_and_no_more() {
    let far = f64::from(1_u32 << 29);
    let circle = circle();
    let (wide, tall) = (
        ellipse(20.0, 10.0, Sense::Forward),
        ellipse(10.0, 20.0, Sense::Forward),
    );
    let refused = |curve: &Curve, range, reversed| {
        let error = one_way(curve, range, reversed).unwrap_err();
        let cause = CurveCause::Interval;
        assert!(matches!(error, WriteError::Curve { cause: c, .. } if c == cause));
    };
    for reversed in [false, true] {
        for curve in [&circle, &wide] {
            for low in [0.5, 100.0, far] {
                let high = low + TAU;
                let piece = one_way(curve, [low, high], reversed).unwrap();
                assert!(piece.range.length() == high - low);
                refused(curve, [low, high.next_up()], reversed);
            }
        }
        // Reckoned from the end: the start is rounded, and the end can be the double after
        // the start and a turn.
        let mut after = 0;
        for k in 1..30 {
            let high = 0.1 * f64::from(k);
            let low = high - TAU;
            after += i32::from(high > low + TAU);
            for curve in [&circle, &wide, &tall] {
                one_way(curve, [low, high], reversed).unwrap();
                refused(curve, [low.next_down().next_down(), high], reversed);
            }
        }
        assert!(after > 0);
        // Along the longer axis y a whole turn is one, and is written again as one.
        for low in [-7.0, 0.5, 100.0, 1e4] {
            let piece = one_way(&tall, [low, low + TAU], reversed).unwrap();
            let range = [piece.range.min(), piece.range.max()];
            let again = one_way(&piece.curve, range, false).unwrap();
            assert_eq!(again.range, piece.range);
            let [start, end] = piece.ends();
            close((start - end).length(), 0.0, 1e-12);
            close((start - tall.point(low)).length(), 0.0, 1e-10);
            refused(&tall, [low, low + TAU + 1e-10], reversed);
        }
        // Here the rounded turn is 5.6e-8 rad too long, and its end would not keep its place.
        refused(&tall, [far, far + TAU], reversed);
        refused(&tall, [far, (far + TAU).next_up()], reversed);
        // No reader of ours takes a trim of 1e9 or more.
        let further = 1024.0 * far;
        for curve in [&circle, &wide, &tall, &line()] {
            refused(curve, [further, further + 1.0], reversed);
            refused(curve, [further, (further + TAU).next_up()], reversed);
            refused(curve, [1e9 - 1.0, 1e9], reversed);
            refused(curve, [-1e9, 1.0 - 1e9], reversed);
        }
    }
}
