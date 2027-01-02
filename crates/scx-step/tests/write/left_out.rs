// Written for solidcorex. Apache-2.0.
//! PMI records that do not write, left out of the file and listed
//! ([`OnUnwritable::LeaveOut`]), and the same list asked for without a file ([`plan`]).

use super::edition::{plate, plate_text};
use super::*;
use scx_p21::protocol::Ap242Edition;
use scx_step::write::{Material as Substance, Omitted, OnUnwritable, plan};

/// `bodies` as one part with `pmi`, written with the default options (so with validation
/// properties, which state the counts) and with its unwritable records left out.
fn left_out(bodies: &[Brep], pmi: &Pmi<On>) -> Written {
    let opts = WriteOptions::default();
    run(|cx| write(&[one_part(bodies, pmi)], 0, &opts, cx)).unwrap()
}

/// The same, refused for the first record that does not write.
fn refused(bodies: &[Brep], pmi: &Pmi<On>) -> Result<Written, WriteError> {
    let opts = WriteOptions::default().refusing_unwritable();
    run(|cx| write(&[one_part(bodies, pmi)], 0, &opts, cx))
}

fn planned(bodies: &[Brep], pmi: &Pmi<On>, opts: &WriteOptions) -> Vec<(usize, Omitted)> {
    run(|cx| plan(&[one_part(bodies, pmi)], 0, opts, cx))
        .unwrap()
        .omitted
}

fn one_part<'a>(bodies: &'a [Brep], pmi: &Pmi<On>) -> Part<'a> {
    Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        children: Vec::new(),
        pmi: pmi.clone(),
        ..Part::default()
    }
}

fn text(w: Written) -> String {
    w.into_parts().0.text
}

/// The PMI of the file's one part, everything in it read.
fn reread(w: &Written) -> Pmi<FileItem> {
    let got = read_pmi(&w.clone().into_parts().0.exchange);
    assert_eq!(got.skipped, vec![]);
    let [part] = &got.parts[..] else {
        panic!("one part with PMI, not {}", got.parts.len());
    };
    part.pmi.clone()
}

/// The figure the file states for `count`.
fn stated(w: &Written, count: Count) -> u64 {
    let all = counts::stated(&w.clone().into_parts().0.exchange).stated;
    let [one] = all.iter().filter(|s| s.count == count).collect::<Vec<_>>()[..] else {
        panic!("{count:?} stated once: {all:?}");
    };
    one.value
}

fn pmi_left(record: Record, cause: PmiCause) -> (usize, Omitted) {
    (0, Omitted::Pmi { record, cause })
}

/// The entry for a set of datum targets that got smaller.
fn set_left(datum: &str, given: usize, written: usize) -> (usize, Omitted) {
    let datum = datum.into();
    (
        0,
        Omitted::TargetSet {
            datum,
            given,
            written,
        },
    )
}

/// `pmi` without the records `omitted` names, taken out by hand.
fn without(pmi: &Pmi<On>, omitted: &[(usize, Omitted)]) -> Pmi<On> {
    let gone = |r: Record| {
        omitted
            .iter()
            .any(|(_, o)| matches!(o, Omitted::Pmi { record, .. } if *record == r))
    };
    fn keep<T: Clone>(list: &[T], gone: impl Fn(usize) -> bool) -> Vec<T> {
        let kept = list.iter().enumerate().filter(|(k, _)| !gone(*k));
        kept.map(|(_, x)| x.clone()).collect()
    }
    Pmi {
        standard: pmi.standard.clone(),
        datums: keep(&pmi.datums, |k| gone(Record::Datum(k))),
        dimensions: keep(&pmi.dimensions, |k| gone(Record::Dimension(k))),
        tolerances: keep(&pmi.tolerances, |k| gone(Record::Tolerance(k))),
        targets: keep(&pmi.targets, |k| gone(Record::Target(k))),
        ..Pmi::default()
    }
}

/// Three distances on a block, the third of 0 mm: refused as before for that record and cause;
/// left out, the file has the other two, says two, and the one entry names the third.
#[test]
fn a_dimension_of_nothing_is_left_out_of_three_and_named() {
    let b = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let across = |axis: usize, value: f64| {
        let (near, far) = (
            plane(&b[0], axis, 0.0),
            plane(&b[0], axis, [40.0, 30.0, 10.0][axis]),
        );
        dim(
            Measured::Distance {
                location: Location::Linear,
                from: vec![on(0, Item::Face(near))],
                to: vec![on(0, Item::Face(far))],
            },
            value,
            None,
            None,
            None,
        )
    };
    let pmi = Pmi {
        dimensions: vec![across(0, 40.0), across(1, 30.0), across(2, 0.0)],
        ..Pmi::default()
    };
    let cause = PmiCause::NotALength { value: 0.0 };
    assert_eq!(
        refused(&b, &pmi).unwrap_err(),
        WriteError::Pmi {
            part: 0,
            record: Record::Dimension(2),
            cause: cause.clone(),
        }
    );
    let w = left_out(&b, &pmi);
    assert_eq!(w.omitted, [pmi_left(Record::Dimension(2), cause)]);
    let read = reread(&w);
    let values: Vec<f64> = read.dimensions.iter().filter_map(|d| d.value).collect();
    assert_eq!(values, [40.0, 30.0]);
    assert_eq!(stated(&w, Count::Locations), 2);
    assert_eq!(stated(&w, Count::Elements), 2);
}

/// Datum A names no face, so it does not write; the two tolerances to it are other
/// requirements without it and go too, the one that needs no datum stays.
#[test]
fn a_tolerance_to_a_datum_left_out_is_left_out_too() {
    let b = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let side = on(0, Item::Face(plane(&b[0], 0, 40.0)));
    let frame = |kind, name, datums| {
        tol(
            kind,
            name,
            0.1,
            Zone::Width,
            None,
            datums,
            vec![side.clone()],
        )
    };
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![],
        }],
        tolerances: vec![
            frame(ToleranceKind::Position, "F1", vec![to("A", None)]),
            frame(ToleranceKind::Flatness, "F2", vec![]),
            frame(ToleranceKind::Perpendicularity, "F3", vec![to("A", None)]),
        ],
        ..Pmi::default()
    };
    let w = left_out(&b, &pmi);
    let its_datum = || PmiCause::DatumLeftOut {
        letters: "A".into(),
    };
    assert_eq!(
        w.omitted,
        [
            pmi_left(Record::Datum(0), PmiCause::NoItems),
            pmi_left(Record::Tolerance(0), its_datum()),
            pmi_left(Record::Tolerance(2), its_datum()),
        ]
    );
    assert_eq!(its_datum().name(), "step_pmi_datum_left_out");
    assert_eq!(its_datum().to_string(), "its datum `A` was left out");
    let got = reread(&w);
    assert_eq!((got.datums.len(), got.tolerances.len()), (0, 1));
    assert_eq!(got.tolerances[0].name, "F2");
    assert_eq!(stated(&w, Count::Tolerances), 1);
    assert_eq!(stated(&w, Count::Datums), 0);
}

/// The plate's PMI with one record spoilt at a time: what rests on it goes with it, through a
/// size that establishes a datum, a common datum, a lower frame of a composite tolerance and a
/// datum target; what does not, stays.
#[test]
fn what_rests_on_a_record_left_out_goes_with_it() {
    let (b, good) = plate();
    let b = [b];
    let lost = |letters: &str| PmiCause::DatumLeftOut {
        letters: letters.into(),
    };
    let reduced = PmiCause::DatumTargetLeftOut {
        letters: "A".into(),
    };
    assert_eq!(reduced.name(), "step_pmi_datum_target_left_out");
    assert_eq!(
        reduced.to_string(),
        "a datum target of its datum `A` was left out"
    );
    let not_a_length = |value| PmiCause::NotALength { value };

    // The size that establishes C, which the common datum A-C of the profile names.
    let mut pmi = good.clone();
    pmi.dimensions[0].value = Some(f64::NAN);
    let w = left_out(&b, &pmi);
    let [size, profile] = &w.omitted[..] else {
        panic!("{:?}", w.omitted);
    };
    assert!(
        matches!(size, (0, Omitted::Pmi { record: Record::Dimension(0), cause: PmiCause::NotALength { value } }) if value.is_nan())
    );
    assert_eq!(*profile, pmi_left(Record::Tolerance(2), lost("C")));

    // B, which the upper frame of the composite position names and its lower frame does not:
    // the tolerance is one record.
    let mut pmi = good.clone();
    pmi.datums[1].items.clear();
    assert_eq!(
        left_out(&b, &pmi).omitted,
        [
            pmi_left(Record::Datum(1), PmiCause::NoItems),
            pmi_left(Record::Tolerance(0), lost("B")),
        ]
    );
    // The lower frame's own fault takes the upper with it.
    let mut pmi = good.clone();
    pmi.tolerances[0].lower[0].value_mm = -1.0;
    let w = left_out(&b, &pmi);
    assert_eq!(
        w.omitted,
        [pmi_left(Record::Tolerance(0), not_a_length(-1.0))]
    );
    assert_eq!(stated(&w, Count::CompositeTolerances), 0);

    // A: its targets go, and both frames that name it.
    let mut pmi = good.clone();
    pmi.datums[0].items.clear();
    assert_eq!(
        left_out(&b, &pmi).omitted,
        [
            pmi_left(Record::Datum(0), PmiCause::NoItems),
            pmi_left(Record::Target(0), lost("A")),
            pmi_left(Record::Target(1), lost("A")),
            pmi_left(Record::Tolerance(0), lost("A")),
            pmi_left(Record::Tolerance(2), lost("A")),
            set_left("A", 2, 0),
        ]
    );

    // One target of A: the datum and its other target stay, with the smaller set listed; the
    // frames to A do not, since they would rest on fewer targets than they were given.
    let mut pmi = good.clone();
    pmi.targets[1] = target(&pmi, "A", "2", TargetShape::Circle { diameter: 0.0 });
    let w = left_out(&b, &pmi);
    assert_eq!(
        w.omitted,
        [
            pmi_left(Record::Target(1), not_a_length(0.0)),
            pmi_left(Record::Tolerance(0), reduced.clone()),
            pmi_left(Record::Tolerance(2), reduced),
            set_left("A", 2, 1),
        ]
    );
    let got = reread(&w);
    assert_eq!((got.datums.len(), got.targets.len()), (2, 1));

    // Letters given twice: which A a frame or a target means is not known, and the A that
    // would be written has none of its targets.
    let mut pmi = good;
    pmi.datums[1].letters = "A".into();
    pmi.tolerances[0].datums.truncate(1);
    let letters = || "A".into();
    assert_eq!(
        left_out(&b, &pmi).omitted,
        [
            pmi_left(
                Record::Datum(0),
                PmiCause::NoTargetLeft { letters: letters() }
            ),
            pmi_left(Record::Datum(1), PmiCause::Letters { letters: letters() }),
            pmi_left(Record::Target(0), lost("A")),
            pmi_left(Record::Target(1), lost("A")),
            pmi_left(Record::Tolerance(0), lost("A")),
            pmi_left(Record::Tolerance(2), lost("A")),
            set_left("A", 2, 0),
        ]
    );
}

/// A datum that has lost every target it was given is another datum in the file, the whole
/// feature, so it goes too, with the frames to it; so does a size that establishes one.
#[test]
fn a_datum_with_no_target_left_is_left_out() {
    let (b, good) = plate();
    let b = [b];
    let none = |letters: &str| PmiCause::NoTargetLeft {
        letters: letters.into(),
    };
    let lost = |letters: &str| PmiCause::DatumLeftOut {
        letters: letters.into(),
    };
    assert_eq!(none("A").name(), "step_pmi_no_target_left");
    assert_eq!(
        none("A").to_string(),
        "every datum target of the datum `A` was left out"
    );
    let face = good.datums[0].items.clone();
    let area = |datum: &str, id: &str| Target {
        datum: datum.into(),
        id: id.into(),
        kind: TargetKind::Area(face.clone()),
    };
    let mut pmi = good.clone();
    pmi.targets = vec![area("A", "1"), area("A", "2")];
    let w = left_out(&b, &pmi);
    assert_eq!(
        w.omitted,
        [
            pmi_left(Record::Datum(0), none("A")),
            pmi_left(Record::Target(0), PmiCause::TargetGeometry),
            pmi_left(Record::Target(1), PmiCause::TargetGeometry),
            pmi_left(Record::Tolerance(0), lost("A")),
            pmi_left(Record::Tolerance(2), lost("A")),
            set_left("A", 2, 0),
        ]
    );
    let letters: Vec<String> = reread(&w).datums.into_iter().map(|d| d.letters).collect();
    assert_eq!(letters, ["B"]);
    // The refusal names the record at fault, not the first that would go because of it.
    assert_eq!(
        refused(&b, &pmi).unwrap_err(),
        WriteError::Pmi {
            part: 0,
            record: Record::Target(0),
            cause: PmiCause::TargetGeometry,
        }
    );

    let mut pmi = good;
    pmi.targets = vec![area("C", "1")];
    assert_eq!(
        left_out(&b, &pmi).omitted,
        [
            pmi_left(Record::Dimension(0), none("C")),
            pmi_left(Record::Target(0), PmiCause::TargetGeometry),
            pmi_left(Record::Tolerance(2), lost("C")),
            set_left("C", 1, 0),
        ]
    );
}

/// A datum its targets alone establish has a `DATUM` and no feature, whose targets relate to it, and
/// the file counts it among its datums. With one of them gone it is another datum, and with all of
/// them there is none: what names it goes too. Letters nobody declares so stay unknown.
#[test]
fn a_datum_of_targets_alone_is_there_as_long_as_one_of_them_is() {
    let b = [block([0.0; 3], [10.0, 8.0, 3.0])];
    let top = on(0, Item::Face(plane(&b[0], 2, 3.0)));
    let point = |id: &str, x, on: On| Target {
        datum: "A".into(),
        id: id.into(),
        kind: TargetKind::Placed {
            shape: TargetShape::Point,
            at: at([x, 3.0, 3.0]),
            on: vec![on],
            movable: None,
        },
    };
    let frame = |name: &str, datums| {
        let items = vec![top.clone()];
        let kind = ToleranceKind::Parallelism;
        tol(kind, name, 0.05, Zone::Width, None, datums, items)
    };
    let given = |first: &On, second: &On| Pmi {
        tolerances: vec![frame("F1", vec![to("A", None)])],
        targets: vec![
            point("1", 1.0, first.clone()),
            point("2", 8.0, second.clone()),
        ],
        on_targets: vec!["A".into()],
        ..Pmi::default()
    };
    let w = left_out(&b, &given(&top, &top));
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    assert_eq!(stated(&w, Count::Datums), 1);
    assert_eq!(stated(&w, Count::DatumTargets), 2);
    let ex = &w.clone().into_parts().0.exchange;
    let [(datum, _)] = named(ex, "DATUM")[..] else {
        panic!("one datum")
    };
    assert!(named(ex, "DATUM_FEATURE").is_empty());
    let relating = named(ex, "SHAPE_ASPECT_RELATIONSHIP").into_iter();
    let relating = relating.filter(|(_, r)| rid(&r.params()[3]) == datum);
    let relating: Vec<u64> = relating.map(|(_, r)| rid(&r.params()[2])).collect();
    let targets = named(ex, "PLACED_DATUM_TARGET_FEATURE").into_iter();
    assert_eq!(relating, targets.map(|t| t.0).collect::<Vec<_>>());
    let read = read_pmi(ex);
    assert_eq!(counts::check(ex, &read).mismatches, []);
    let got = reread(&w);
    assert_eq!((got.datums.len(), got.targets.len()), (0, 2));
    assert_eq!(got.on_targets, ["A"]);
    assert_eq!(got.tolerances[0].datums, [to("A", None)]);

    let gone = on(7, top.item.clone());
    let not_written = |k| {
        let item = gone.clone();
        pmi_left(Record::Target(k), PmiCause::NotWritten { item })
    };
    let letters = || "A".to_owned();
    let cause = PmiCause::DatumTargetLeftOut { letters: letters() };
    let one = left_out(&b, &given(&top, &gone));
    let want = [
        not_written(1),
        pmi_left(Record::Tolerance(0), cause),
        set_left("A", 2, 1),
    ];
    assert_eq!(one.omitted, want);
    assert_eq!(stated(&one, Count::Datums), 1);
    // One without a datum keeps the file from being empty of PMI.
    let mut pmi = given(&gone, &gone);
    pmi.tolerances.push(Tolerance {
        kind: ToleranceKind::Flatness,
        ..frame("F2", vec![])
    });
    let none = left_out(&b, &pmi);
    let cause = PmiCause::DatumLeftOut { letters: letters() };
    let want = [
        not_written(0),
        not_written(1),
        pmi_left(Record::Tolerance(0), cause),
        set_left("A", 2, 0),
    ];
    assert_eq!(none.omitted, want);
    assert_eq!(stated(&none, Count::Datums), 0);

    // Not declared: a target and a frame name letters nobody gives. Declared without a target:
    // so does the frame.
    let unknown = |record| pmi_left(record, PmiCause::UnknownDatum { letters: letters() });
    let mut undeclared = given(&top, &top);
    undeclared.on_targets.clear();
    let whole = |records| (0, Omitted::WholePmi { records });
    let want = [
        whole(3),
        unknown(Record::Target(0)),
        unknown(Record::Target(1)),
        unknown(Record::Tolerance(0)),
        set_left("A", 2, 0),
    ];
    assert_eq!(left_out(&b, &undeclared).omitted, want);
    let mut bare = given(&top, &top);
    bare.targets.clear();
    let want = [whole(1), unknown(Record::Tolerance(0))];
    assert_eq!(left_out(&b, &bare).omitted, want);
}

/// Every edge and vertex of a body can be asked for: a record on one either is in the file, on
/// the entity the write gives for it, or is listed. A collapsed edge has none; a whole sphere's
/// seam has one for the record alone.
#[test]
fn a_record_on_any_edge_or_vertex_is_written_or_listed() {
    let (mut cx, doc) = (PlainCx::new(), doc());
    let bodies = [
        block([0.0; 3], [40.0, 30.0, 10.0]),
        pin(0.0),
        scx_make::sphere(&at([0.0; 3]), mm(10.0), &mut cx.cx(&doc))
            .unwrap()
            .body,
        scx_make::cone(
            &at([0.0; 3]),
            [mm(10.0), mm(0.0)],
            mm(20.0),
            &mut cx.cx(&doc),
        )
        .unwrap()
        .body,
        plate().0,
    ];
    let mut listed = 0;
    for b in bodies {
        let items: Vec<Item> = b
            .edges()
            .map(|e| Item::Edge(e.id()))
            .chain(b.vertices().map(|v| Item::Vertex(v.id())))
            .collect();
        for item in items {
            let pmi = Pmi {
                datums: vec![Datum {
                    letters: "A".into(),
                    items: vec![on(0, item.clone())],
                }],
                ..Pmi::default()
            };
            let w = left_out(core::slice::from_ref(&b), &pmi);
            let written = match item {
                Item::Edge(e) => w.edges[0][0].iter().any(|x| x.0 == e),
                Item::Vertex(v) => w.vertices[0][0].iter().any(|x| x.0 == v),
                _ => unreachable!(),
            };
            let not = PmiCause::NotWritten { item: on(0, item) };
            let all = (0, Omitted::WholePmi { records: 1 });
            let expected = if written {
                vec![]
            } else {
                listed += 1;
                vec![all, pmi_left(Record::Datum(0), not)]
            };
            assert_eq!(w.omitted, expected);
        }
    }
    assert!(listed > 0, "a collapsed edge among them");
}

/// For every way a record can fail: the refusal's record and cause are in the list, the file is byte for byte the one of the PMI with the listed records taken out by hand (so no
/// entity of a record left out is in it, and every count is of what is in it), and `plan`
/// gives the same list, or the same refusal, without a file.
#[test]
fn the_file_is_the_one_without_the_records_listed_and_the_plan_is_that_list() {
    let (bodies, good) = every_kind();
    for (edit, _, name) in refusals() {
        let mut pmi = good.clone();
        edit(&mut pmi);
        let error = refused(&bodies, &pmi).unwrap_err();
        let WriteError::Pmi {
            part: 0,
            record,
            cause,
        } = error.clone()
        else {
            panic!("{name}: {error}");
        };
        let w = left_out(&bodies, &pmi);
        assert!(w.omitted.contains(&pmi_left(record, cause)), "{name}");
        let by_hand = refused(&bodies, &without(&pmi, &w.omitted)).unwrap();
        assert!(by_hand.omitted.is_empty(), "{name}");
        assert!(text(w.clone()) == text(by_hand), "{name}");

        let leave = WriteOptions::default();
        let refuse = leave.clone().refusing_unwritable();
        assert_eq!(planned(&bodies, &pmi, &leave), w.omitted, "{name}");
        let parts = [one_part(&bodies, &pmi)];
        assert_eq!(
            run(|cx| plan(&parts, 0, &refuse, cx)).unwrap_err(),
            error,
            "{name}"
        );
    }
}

/// Everything can be written: with either setting nothing is listed and the bytes are the
/// same, those of the file written before there was a setting.
#[test]
fn a_part_that_writes_whole_is_the_same_file_with_either_setting() {
    let leave = WriteOptions::default();
    assert_eq!(leave.unwritable, OnUnwritable::LeaveOut);
    let refuse = leave.clone().refusing_unwritable();
    let before = include_str!("../data/plate_pmi.step");
    assert_eq!(plate_text(refuse.clone()), before);
    assert_eq!(plate_text(leave.clone()), before);

    let (bodies, pmi) = every_kind();
    let (a, b) = (refused(&bodies, &pmi).unwrap(), left_out(&bodies, &pmi));
    assert_eq!((a.omitted.len(), b.omitted.len()), (0, 0));
    assert!(text(a) == text(b));
    for opts in [refuse, leave] {
        assert_eq!(planned(&bodies, &pmi, &opts), []);
    }
}

/// A part none of whose records write is the part without PMI: no context, no standard and no
/// counts of nothing. The list says so before it names them.
#[test]
fn a_part_left_with_no_record_has_no_pmi() {
    let (b, good) = plate();
    let b = [b];
    let mut pmi = Pmi {
        standard: good.standard,
        dimensions: good.dimensions,
        ..Pmi::default()
    };
    for d in &mut pmi.dimensions {
        d.value = Some(0.0);
    }
    let w = left_out(&b, &pmi);
    let zero = |k| pmi_left(Record::Dimension(k), PmiCause::NotALength { value: 0.0 });
    assert_eq!(
        w.omitted,
        [
            (0, Omitted::WholePmi { records: 3 }),
            zero(0),
            zero(1),
            zero(2)
        ]
    );
    assert!(text(w) == text(refused(&b, &Pmi::default()).unwrap()));
}

/// In an assembly an entry names its own part, and the validation properties not stated are
/// listed beside the records: both in the plan as in the write.
#[test]
fn the_entries_name_their_part_and_stand_beside_the_validation_properties() {
    let (b, mut pmi) = plate();
    pmi.dimensions[1].value = Some(0.0);
    let bare = |part| Child::new(part, at([0.0; 3]));
    let b = [b];
    let mut parts = [
        Part {
            children: vec![bare(1), bare(2)],
            ..Part::default()
        },
        one_part(&b, &Pmi::default()),
        one_part(&b, &pmi),
    ];
    let mut opts = WriteOptions::default();
    let entry = Omitted::Pmi {
        record: Record::Dimension(1),
        cause: PmiCause::NotALength { value: 0.0 },
    };
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, [(2, entry.clone())]);
    let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);

    // An accuracy the integrator's estimate of a curved face is not within.
    opts.validation = Some(RelAccuracy::new(1e-30).unwrap());
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert!(w.omitted.contains(&(2, entry)));
    let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);

    // A fault that is not a PMI record's refuses the file all the same.
    parts[0].children.push(bare(3));
    let error = WriteError::BadReference { part: 0 };
    assert_eq!(run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(), error);
    assert_eq!(run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(), error);
}

/// The plan says which edition the file will be in and what needs it, as the write does: the
/// second where none is named, for the validation properties of the tolerances, and the one that is
/// otherwise. In the first these properties are left out, and the plan lists them too.
#[test]
fn the_plan_says_the_edition() {
    let (b, mut pmi) = plate();
    pmi.dimensions[1].value = Some(0.0);
    let b = [b];
    let parts = [one_part(&b, &pmi)];
    let leave = WriteOptions::default();
    let [first, third] =
        [Ap242Edition::First, Ap242Edition::Third].map(|e| leave.clone().in_edition(e));
    for (opts, edition, needing, omitted) in [
        (leave, Ap242Edition::Second, 3, 1),
        (third, Ap242Edition::Third, 3, 1),
        (first, Ap242Edition::First, 0, 4),
    ] {
        let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!((planned.edition, w.edition), (edition, edition));
        assert_eq!(w.needing.len(), needing);
        assert_eq!(w.omitted.len(), omitted);
        assert_eq!((planned.needing, planned.omitted), (w.needing, w.omitted));
    }
}

/// A fault in a body is no PMI record's: it refuses the file and the plan with either setting.
#[test]
fn a_fault_in_a_body_refuses_the_file_with_either_setting() {
    let (b, pmi) = plate();
    let lead = Substance {
        name: "Lead".into(),
        density: 0.0,
    };
    let mut body = Body::new("Plate", &b);
    body.material = Some(&lead);
    let part = Part {
        bodies: vec![body],
        pmi,
        ..Part::default()
    };
    let parts = [part];
    let leave = WriteOptions::default();
    for opts in [leave.clone(), leave.refusing_unwritable()] {
        let error = WriteError::Body {
            part: 0,
            body: 0,
            cause: BodyCause::Density,
        };
        assert_eq!(run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(), error);
        assert_eq!(run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(), error);
    }
}

/// A composite tolerance nested past what a recursion over its frames has stack for is written
/// beside a record left out as it is without that record: the writer sweeps the frames and
/// copies none of them.
#[test]
fn a_deep_composite_tolerance_stays_when_another_record_is_left_out() {
    const DEPTH: usize = 50_000;
    let b = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let top = on(0, Item::Face(plane(&b[0], 2, 10.0)));
    let frame = || {
        tol(
            ToleranceKind::Flatness,
            "",
            0.1,
            Zone::Width,
            None,
            vec![],
            vec![top.clone()],
        )
    };
    let mut deep = frame();
    for _ in 1..DEPTH {
        let mut upper = frame();
        upper.lower.push(deep);
        deep = upper;
    }
    let mut parts = [one_part(&b, &Pmi::default())];
    parts[0].pmi.tolerances.push(deep);
    // Without the properties, which would measure the face once for each frame.
    let mut leave = WriteOptions::default();
    leave.validation = None;
    let whole = run(|cx| write(&parts, 0, &leave, cx)).unwrap();

    parts[0].pmi.dimensions.push(dim(
        Measured::Size {
            size: Size::Diameter,
            items: vec![top],
        },
        0.0,
        None,
        None,
        None,
    ));
    let left = [pmi_left(
        Record::Dimension(0),
        PmiCause::NotALength { value: 0.0 },
    )];
    let w = run(|cx| write(&parts, 0, &leave, cx)).unwrap();
    assert_eq!(w.omitted, left);
    assert!(text(w) == text(whole));
    let planned = run(|cx| plan(&parts, 0, &leave, cx)).unwrap();
    assert_eq!(planned.omitted, left);

    // Taken apart frame by frame: dropping the nest whole recurses into it.
    let mut frames = core::mem::take(&mut parts[0].pmi.tolerances);
    while let Some(mut t) = frames.pop() {
        frames.append(&mut t.lower);
    }
}

/// A target whose area or length is past the largest number: its validation property has no
/// form for it, so with these properties the target is left out with what rests on it, or
/// refused by name where the options refuse. It is written where no property is asked for.
#[test]
fn a_target_whose_area_or_length_is_not_finite_is_left_out() {
    assert_eq!(PmiCause::TargetExtent.name(), "step_pmi_target_extent");
    let (b, good) = plate();
    let b = [b];
    for shape in [
        TargetShape::Circle { diameter: 1e200 },
        TargetShape::Rectangle {
            length: 1e200,
            width: 1e200,
        },
        TargetShape::CircularCurve { diameter: 1e308 },
    ] {
        let mut pmi = good.clone();
        pmi.targets[1] = target(&pmi, "A", "2", shape);

        assert_eq!(
            refused(&b, &pmi).unwrap_err(),
            WriteError::Pmi {
                part: 0,
                record: Record::Target(1),
                cause: PmiCause::TargetExtent,
            }
        );

        let w = left_out(&b, &pmi);
        let reduced = || PmiCause::DatumTargetLeftOut {
            letters: "A".into(),
        };
        assert_eq!(
            w.omitted,
            [
                pmi_left(Record::Target(1), PmiCause::TargetExtent),
                pmi_left(Record::Tolerance(0), reduced()),
                pmi_left(Record::Tolerance(2), reduced()),
                set_left("A", 2, 1),
            ]
        );
        let by_hand = refused(&b, &without(&pmi, &w.omitted)).unwrap();
        assert!(text(w.clone()) == text(by_hand));
        let leave = WriteOptions::default();
        assert_eq!(planned(&b, &pmi, &leave), w.omitted);

        let mut bare = WriteOptions::default();
        bare.validation = None;
        for opts in [bare.clone(), bare.refusing_unwritable()] {
            let w = run(|cx| write(&[one_part(&b, &pmi)], 0, &opts, cx)).unwrap();
            assert_eq!(w.omitted, []);
            assert_eq!(reread(&w).targets.len(), 2);
        }
    }
}
