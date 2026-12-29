// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Author, import and edit the filters of three otherwise equal flatness tolerances.
//! Reparse the text, including records that no tolerance points at.

use super::*;
use scx_step::pmi::{FilterKind, FilterLength, FilterParameter, Filtration, GpsFilter};
use scx_step::write::FilterLoss;

fn length(mm: f64) -> FilterParameter {
    FilterParameter::Length(FilterLength::from_mm(mm).unwrap())
}

fn gaussian(mm: f64) -> GpsFilter {
    GpsFilter::new(FilterKind::Gaussian, vec![length(mm)])
}

fn three(b: &Brep) -> Part<'_> {
    let mut part = Part {
        bodies: vec![Body::new("Box", b)],
        ..Part::default()
    };
    for (axis, name) in ["A", "B", "C"].into_iter().enumerate() {
        let face = on(0, Item::Face(plane(b, axis, SIZE[axis])));
        let mut t = Tolerance::new(ToleranceKind::Flatness, 0.020, vec![face]);
        t.name = name.to_owned();
        part.pmi.tolerances.push(t);
    }
    part
}

fn typed(b: &Brep) -> Part<'_> {
    let mut part = three(b);
    part.pmi.tolerances[0].filtration = Filtration::Filters(vec![gaussian(0.8)]);
    part.pmi.tolerances[1].filtration = Filtration::Filters(vec![gaussian(2.5)]);
    part
}

fn options() -> WriteOptions {
    WriteOptions::default().without_validation()
}

fn text(part: &Part<'_>, opts: &WriteOptions) -> String {
    let strict = opts.clone().refusing_unwritable();
    let w = run(|cx| write(std::slice::from_ref(part), 0, &strict, cx)).unwrap();
    assert!(w.omitted.is_empty());
    w.into_parts().0.text
}

/// Check the owner by name and face, regardless of record or specification order.
fn check(ex: &Exchange, want: [Option<f64>; 3]) {
    let read = read_pmi(ex);
    assert!(read.skipped.is_empty());
    let part = &read.parts[0];
    assert_eq!(part.pmi.tolerances.len(), 3);
    let mut faces = BTreeSet::new();
    for (name, value) in ["A", "B", "C"].into_iter().zip(want) {
        let mut all = part.pmi.tolerances.iter();
        let k = all.position(|t| t.name == name).unwrap();
        let t = &part.pmi.tolerances[k];
        assert_eq!((t.kind, t.value_mm), (ToleranceKind::Flatness, 0.020));
        let [FileItem::Face(face)] = t.items.as_slice() else {
            panic!("{t:?}");
        };
        assert!(faces.insert(*face));
        let frame = &part.ids.tolerances[k];
        let Some(mm) = value else {
            assert!(frame.filters.is_empty());
            continue;
        };
        let [f] = frame.filters.as_slice() else {
            panic!("{frame:?}");
        };
        assert_eq!(f.kind, FilterKind::Gaussian);
        let [FilterParameter::Length(l)] = f.parameters.as_slice() else {
            panic!("{f:?}");
        };
        assert_eq!((l.value(), l.mm_per_unit(), l.mm()), (mm, 1.0, mm));
        let spec = ex.get(f.specification).unwrap();
        let params = spec.record("GPS_FILTRATION_SPECIFICATION").unwrap();
        assert_eq!(params[0].as_ref_id(), Some(frame.entity));
        assert_eq!(params[1].as_list().unwrap()[0].as_ref_id(), f.filter);
    }
    let count = want.into_iter().flatten().count();
    assert_eq!(all_of(ex, "GPS_FILTRATION_SPECIFICATION").len(), count);
}

/// Look through *all* length records, including any orphaned by replacing a filter.
fn no_stale_length(ex: &Exchange) {
    for (_, e) in ex.instances() {
        if let Some(params) = e.record("LENGTH_MEASURE_WITH_UNIT") {
            assert_ne!(params[0].as_f64(), Some(0.8));
        }
    }
}

#[test]
fn gps_filters_follow_the_edited_frame_in_either_order() {
    let b = block([0.0; 3], SIZE);
    for reverse in [false, true] {
        let mut part = typed(&b);
        if reverse {
            part.pmi.tolerances.reverse();
        }
        let source = text(&part, &options());
        let was = Was::new(parse(&source).unwrap().exchange);
        check(&was.ex, [Some(0.8), Some(2.5), None]);
        let read = read_pmi(&was.ex);
        let mut next = was.part();
        let ids = &read.parts[0].ids.tolerances;
        for (t, frame) in next.pmi.tolerances.iter_mut().zip(ids) {
            let mut filters = frame.filters.clone();
            if t.name == "A" {
                filters[0].parameters[0] = length(1.0);
            }
            if !filters.is_empty() {
                t.filtration = Filtration::Filters(filters);
            }
        }
        // Swap A and B on output. Offer the original nets with their anchors
        // mapped to the new positions, even though neither may be replayed.
        let a = if reverse { 2 } else { 0 };
        let mut order = [0, 1, 2];
        order.swap(a, 1);
        next.pmi.tolerances.swap(a, 1);
        let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| {
            let mut item = was.now(anchor)?;
            if let NewItem::Record {
                record: Record::Tolerance(k),
                ..
            } = &mut item
            {
                *k = order[*k];
            }
            Some(item)
        });
        let opts = keeping(kept);
        let parts = std::slice::from_ref(&next);
        let planned = run(|cx| plan(parts, 0, &opts, cx)).unwrap();
        assert_eq!(planned.edition, Ap242Edition::Fourth);
        assert!(planned.omitted.is_empty());
        let output = text(&next, &opts);
        let ex = parse(&output).unwrap().exchange;
        check(&ex, [Some(1.0), Some(2.5), None]);
        assert_eq!(all_of(&ex, "GPS_FILTER").len(), 2);
        no_stale_length(&ex);
        let after = Was::new(ex);
        let mapped = after.part();
        for (axis, name) in ["A", "B", "C"].into_iter().enumerate() {
            let mut all = mapped.pmi.tolerances.iter();
            let t = all.find(|t| t.name == name).unwrap();
            let face = plane(mapped.bodies[0].body, axis, SIZE[axis]);
            assert_eq!(t.items, [on(0, Item::Face(face))]);
        }
    }
}

#[test]
fn gps_filters_sharing_one_source_can_diverge() {
    let b = block([0.0; 3], SIZE);
    let mut equal = typed(&b);
    equal.pmi.tolerances[1].filtration = Filtration::Filters(vec![gaussian(0.8)]);
    let authored = text(&equal, &options());
    let ex = parse(&authored).unwrap().exchange;
    check(&ex, [Some(0.8), Some(0.8), None]);
    equal.pmi.tolerances[0].filtration = Filtration::Filters(vec![gaussian(1.0)]);
    let edited = text(&equal, &options());
    let ex = parse(&edited).unwrap().exchange;
    check(&ex, [Some(1.0), Some(0.8), None]);

    let source = text(&three(&b), &options());
    let was = Was::new(beside(
        &source,
        "#900001=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE,(#900003));
#900002=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE.1,(#900003));
#900003=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#900004));
#900004=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),@LENGTH_UNIT);",
    ));
    let read = read_pmi(&was.ex);
    let ids = &read.parts[0].ids.tolerances;
    assert_eq!(ids[0].filters[0].filter, ids[1].filters[0].filter);
    for replace_both in [false, true] {
        let mut next = was.part();
        let mut first = ids[0].filters.clone();
        first[0].parameters[0] = length(1.0);
        next.pmi.tolerances[0].filtration = Filtration::Filters(first);
        if replace_both {
            next.pmi.tolerances[1].filtration = Filtration::Filters(ids[1].filters.clone());
        }
        let output = text(&next, &keeping(was.kept()));
        let ex = parse(&output).unwrap().exchange;
        check(&ex, [Some(1.0), Some(0.8), None]);
    }
}

fn loses(k: usize, reason: FilterLoss) -> (usize, Omitted) {
    let cause = PmiCause::Filter {
        frame: PmiEntity::Own,
        reason,
    };
    let record = Record::Tolerance(k);
    (0, Omitted::Filter { record, cause })
}

fn loss(part: &Part<'_>, opts: &WriteOptions, want: &[(usize, Omitted)]) -> Exchange {
    let parts = std::slice::from_ref(part);
    let planned = run(|cx| plan(parts, 0, opts, cx)).unwrap();
    assert_eq!(planned.omitted, want);
    let written = run(|cx| write(parts, 0, opts, cx)).unwrap();
    assert_eq!(written.omitted, want);
    let strict = opts.clone().refusing_unwritable();
    let before = run(|cx| plan(parts, 0, &strict, cx)).unwrap_err();
    let writing = run(|cx| write(parts, 0, &strict, cx)).unwrap_err();
    for e in [before, writing] {
        let WriteError::Pmi {
            part,
            record,
            cause,
        } = e
        else {
            panic!("{e:?}");
        };
        assert_eq!((part, Omitted::Filter { record, cause }), want[0]);
    }
    parse(&written.into_parts().0.text).unwrap().exchange
}

#[test]
fn gps_filters_removed_or_unread_are_not_replayed() {
    let b = block([0.0; 3], SIZE);
    let source = text(&typed(&b), &options());
    let unknown = source.replacen(".GAUSSIAN.", ".NOT_IN_SCHEMA.", 1);
    assert_ne!(source, unknown);
    let was = Was::new(parse(&unknown).unwrap().exchange);
    let read = read_pmi(&was.ex);
    let bad = read.parts[0].ids.tolerances[0].filters.clone();
    assert_eq!(bad[0].kind, FilterKind::Unread);
    let mut truncated = gaussian(0.8);
    truncated.truncated = true;
    let missing = beside(
        &text(&three(&b), &options()),
        "#900001=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE,(#900002));
#900002=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#900003,#900004));
#900003=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),@LENGTH_UNIT);",
    );
    let broken = read_pmi(&missing).parts[0].ids.tolerances[0].filters[0].clone();
    assert_eq!(broken.parameters[1], FilterParameter::Unread(Some(900_004)));
    for (filters, reason) in [
        (vec![], FilterLoss::Missing),
        (bad, FilterLoss::Unread),
        (vec![gaussian(0.8), broken], FilterLoss::Unread),
        (vec![truncated], FilterLoss::Truncated),
    ] {
        let mut next = was.part();
        next.pmi.tolerances[0].filtration = Filtration::Filters(filters);
        let ex = loss(&next, &keeping(was.kept()), &[loses(0, reason)]);
        check(&ex, [None, Some(2.5), None]);
        no_stale_length(&ex);
    }
}

#[test]
fn gps_filters_are_an_edition_need_of_their_own() {
    use Ap242Edition::{First, Fourth, Second, Third};
    let b = block([0.0; 3], SIZE);
    let part = typed(&b);
    let both = [0, 1].map(|k| loses(k, FilterLoss::Edition));
    // Editions 2 and 3 have GPS_FILTER, but gps_filtration_type is there
    // SELECT (geometric_tolerance_modifier): GAUSSIAN is no word of theirs.
    for edition in [First, Second, Third] {
        let ex = loss(&part, &options().in_edition(edition), &both);
        check(&ex, [None; 3]);
        assert!(all_of(&ex, "GPS_FILTER").is_empty());
        no_stale_length(&ex);
    }
    for opts in [options(), options().in_edition(Fourth)] {
        let w = run(|cx| write(std::slice::from_ref(&part), 0, &opts, cx)).unwrap();
        assert_eq!((w.edition, &w.omitted[..]), (Fourth, &[][..]));
        let ex = parse(&w.into_parts().0.text).unwrap().exchange;
        check(&ex, [Some(0.8), Some(2.5), None]);
    }
}

/// `gps_filter` WR1. The tolerance and its filter are written, and the rule is listed; a strict
/// export refuses. An edition without the filter has nothing to keep the rule.
#[test]
fn a_filter_beside_modifiers_needs_one_that_names_its_reference() {
    use scx_step::pmi::ToleranceModifier::{FreeState, Other, PeakHeight, ReferenceLeastSquares};
    let b = block([0.0; 3], SIZE);
    for (modifiers, keeps) in [
        (vec![FreeState], false),
        (vec![FreeState, PeakHeight], true),
        (vec![ReferenceLeastSquares], true),
        (vec![Other("MY_WORD".into())], true),
    ] {
        let mut part = typed(&b);
        part.pmi.tolerances[0].modifiers = modifiers.clone();
        let parts = std::slice::from_ref(&part);
        let rule = |o: &(usize, Omitted)| match o {
            (0, Omitted::Rule { record, cause }) => {
                assert_eq!(*record, Record::Tolerance(0));
                let frame = PmiEntity::Own;
                assert_eq!(*cause, PmiCause::FilterRule { frame });
                true
            }
            _ => false,
        };
        let w = run(|cx| write(parts, 0, &options(), cx)).unwrap();
        let count = usize::from(!keeps);
        assert_eq!(w.omitted.iter().filter(|o| rule(o)).count(), count);
        let planned = run(|cx| plan(parts, 0, &options(), cx)).unwrap();
        assert_eq!(planned.omitted, w.omitted, "{modifiers:?}");
        let ex = parse(&w.into_parts().0.text).unwrap().exchange;
        check(&ex, [Some(0.8), Some(2.5), None]);
        let strict = options().refusing_unwritable();
        let refused = run(|cx| write(parts, 0, &strict, cx)).err();
        let by_rule = matches!(
            refused,
            Some(WriteError::Pmi {
                cause: PmiCause::FilterRule { .. },
                ..
            })
        );
        assert_eq!(by_rule, !keeps, "{modifiers:?}: {refused:?}");
        let third = options().in_edition(Ap242Edition::Third);
        let w = run(|cx| write(parts, 0, &third, cx)).unwrap();
        assert!(!w.omitted.iter().any(rule));
    }
}

#[test]
fn gps_filter_in_a_kept_net_is_supplied_even_when_edition_one_rejects_it() {
    let b = block([0.0; 3], SIZE);
    let mut part = three(&b);
    part.pmi.tolerances[0].filtration = Filtration::Filters(vec![gaussian(0.8)]);
    let source = text(&part, &options());
    let was = Was::new(parse(&source).unwrap().exchange);
    let next = was.part();
    let first = options().in_edition(Ap242Edition::First);
    loss(&next, &first, &[loses(0, FilterLoss::Missing)]);
    let cause = NetCause::Edition {
        first: Ap242Edition::Fourth,
        last: Ap242Edition::Fourth,
    };
    let net_loss = (0, Omitted::Net { at: net(0), cause });
    let want = [loses(0, FilterLoss::Edition), net_loss];
    let ex = loss(&next, &first.keeping(was.kept()), &want);
    check(&ex, [None; 3]);
    no_stale_length(&ex);
}

#[test]
fn gps_filters_keep_both_list_orders_and_normalise_units() {
    let b = block([0.0; 3], SIZE);
    let source = text(&three(&b), &options());
    let ex = beside(
        &source,
        "#900001=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE,(#900002,#900003));
#900002=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#900004,#900005));
#900003=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#900005));
#900004=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(800.),#900006);
#900005=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.5),@LENGTH_UNIT);
#900006=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MICRO.,.METRE.));",
    );
    let filters = read_pmi(&ex).parts[0].ids.tolerances[0].filters.clone();
    let mut part = three(&b);
    part.pmi.tolerances[0].filtration = Filtration::Filters(filters);
    let output = text(&part, &options());
    let ex = parse(&output).unwrap().exchange;
    let read = read_pmi(&ex);
    let [first, second] = read.parts[0].ids.tolerances[0].filters.as_slice() else {
        panic!("{read:?}");
    };
    assert_eq!(first.specification, second.specification);
    assert_eq!(first.kind, FilterKind::CutoffLength);
    assert_eq!(second.kind, FilterKind::Gaussian);
    let values = first.parameters.iter().map(|p| match p {
        FilterParameter::Length(l) => (l.value(), l.mm_per_unit()),
        _ => panic!("{p:?}"),
    });
    assert_eq!(values.collect::<Vec<_>>(), [(0.8, 1.0), (2.5, 1.0)]);
    assert!(FilterLength::from_mm(f64::NAN).is_none());
}

#[test]
fn gps_filters_missing_after_import_are_listed_by_tolerance() {
    let b = block([0.0; 3], SIZE);
    let source = text(&typed(&b), &options());
    let was = Was::new(parse(&source).unwrap().exchange);
    let mut next = was.part();
    // Only the bound tolerances, no source nets and no typed values.
    let both = [0, 1].map(|k| loses(k, FilterLoss::Missing));
    let ex = loss(&next, &options(), &both);
    check(&ex, [None; 3]);
    // Clear just A while offering all the old records, including A's.
    next.pmi.tolerances[0].filtration = Filtration::None;
    let ex = loss(&next, &keeping(was.kept()), &both[..1]);
    check(&ex, [None, Some(2.5), None]);
    no_stale_length(&ex);
}

#[test]
fn keeping_only_one_specification_loses_a_filter_on_that_frame() {
    let b = block([0.0; 3], SIZE);
    let mut part = three(&b);
    part.pmi.tolerances.truncate(1);
    let top = &mut part.pmi.tolerances[0];
    let mut lower = top.clone();
    lower.name = "lower".into();
    // Two filters in the first specification, one in the second.
    let mut last = gaussian(2.5);
    last.specification = 1;
    top.filtration = Filtration::Filters(vec![gaussian(0.8), gaussian(1.0), last]);
    lower.filtration = top.filtration.clone();
    top.lower.push(lower);
    let was = Was::new(parse(&text(&part, &options())).unwrap().exchange);
    let next = was.part();
    let read = read_pmi(&was.ex);
    let frame = &read.parts[0].ids.tolerances[0];
    let both = [0.8, 1.0, 2.5];
    for (owner, source) in [
        (PmiEntity::Own, frame),
        (PmiEntity::Lower(0), &frame.lower[0]),
    ] {
        let [a, b, c] = source.filters.as_slice() else {
            panic!("{source:?}");
        };
        assert_eq!(a.specification, b.specification);
        assert_ne!(a.specification, c.specification);
        for (first, second, want) in [
            (true, true, &both[..]),
            (true, false, &both[..2]),
            (false, true, &both[2..]),
            (false, false, &both[..0]),
        ] {
            let opts = keeping(was.kept().only(|net| match net.root() {
                id if id == a.specification => first,
                id if id == c.specification => second,
                _ => true,
            }));
            let ex = if first && second {
                let strict = opts.clone().refusing_unwritable();
                let parts = std::slice::from_ref(&next);
                assert!(
                    run(|cx| plan(parts, 0, &strict, cx))
                        .unwrap()
                        .omitted
                        .is_empty()
                );
                parse(&text(&next, &opts)).unwrap().exchange
            } else {
                let record = Record::Tolerance(0);
                let cause = PmiCause::Filter {
                    frame: owner,
                    reason: FilterLoss::Missing,
                };
                loss(&next, &opts, &[(0, Omitted::Filter { record, cause })])
            };
            let read = read_pmi(&ex);
            let top = &read.parts[0].ids.tolerances[0];
            for (at, frame) in [(PmiEntity::Own, top), (PmiEntity::Lower(0), &top.lower[0])] {
                let expected = if at == owner { want } else { &both[..] };
                let values = frame.filters.iter().map(|f| match f.parameters.as_slice() {
                    [FilterParameter::Length(l)] => l.mm(),
                    _ => panic!("{f:?}"),
                });
                assert_eq!(values.collect::<Vec<_>>(), expected);
            }
        }
    }
}

#[test]
fn gps_filters_on_a_lower_frame_have_their_own_owner_and_loss() {
    let b = block([0.0; 3], SIZE);
    let mut part = three(&b);
    let top = &mut part.pmi.tolerances[0];
    let mut lower = top.clone();
    lower.name = "lower".into();
    lower.filtration = Filtration::Filters(vec![gaussian(0.8)]);
    top.lower.push(lower);
    let ex = parse(&text(&part, &options())).unwrap().exchange;
    let read = read_pmi(&ex);
    let frame = &read.parts[0].ids.tolerances[0];
    assert!(frame.filters.is_empty());
    assert_eq!(frame.lower[0].filters[0].kind, FilterKind::Gaussian);
    let cause = PmiCause::Filter {
        frame: PmiEntity::Lower(0),
        reason: FilterLoss::Edition,
    };
    let record = Record::Tolerance(0);
    let want = [(0, Omitted::Filter { record, cause })];
    let ex = loss(&part, &options().in_edition(Ap242Edition::First), &want);
    assert!(all_of(&ex, "GPS_FILTRATION_SPECIFICATION").is_empty());
}

/// A tolerance's name, its value, and the numbers its filters' lengths have, in which unit.
type Stated = (String, f64, Vec<(f64, f64)>);

fn stated(ex: &Exchange) -> Vec<Stated> {
    let read = read_pmi(ex);
    assert!(read.skipped.is_empty());
    let [part] = read.parts.as_slice() else {
        panic!("{read:?}");
    };
    let both = part.pmi.tolerances.iter().zip(&part.ids.tolerances);
    let mut all: Vec<_> = both
        .map(|(t, frame)| {
            let lengths = frame.filters.iter().flat_map(|f| &f.parameters);
            let lengths = lengths.map(|p| match p {
                FilterParameter::Length(l) => (l.value(), l.mm_per_unit()),
                _ => panic!("{p:?}"),
            });
            (t.name.clone(), t.value_mm, lengths.collect())
        })
        .collect();
    all.sort_by(|a, b| a.0.cmp(&b.0));
    all
}

/// A plate used twice, in a file in inches. The filter of A is edited in millimetres: B's goes
/// back with the inches it was read with, and of all other records not one byte is another. The
/// same holds with a file for each part, and for what is read from the result.
#[test]
fn an_edited_filter_changes_one_record_of_a_placed_part_in_inches() {
    const INCH: f64 = 25.4;
    fn twice(plate: Part<'_>) -> [Part<'_>; 2] {
        let place = |x| Child::new(1, at([x, 0.0, 0.0]));
        let top = Part {
            name: "Top",
            children: vec![place(0.0), place(1500.0)],
            ..Part::default()
        };
        [top, plate]
    }
    let b = block([0.0; 3], SIZE);
    let parts = twice(typed(&b));
    let w = run(|cx| write(&parts, 0, &options(), cx)).unwrap();
    let source = ball_rims::in_inches(&w.into_parts().0.text);
    let was = Was::new(parse(&source).unwrap().exchange);
    let mm = 0.020 * INCH;
    let want = |a: (f64, f64), b_mm: f64| {
        let name = |s: &str| s.to_owned();
        [
            (name("A"), mm, vec![a]),
            (name("B"), b_mm, vec![(2.5, INCH)]),
            (name("C"), mm, vec![]),
        ]
    };
    assert_eq!(stated(&was.ex), want((0.8, INCH), mm));

    let read = read_pmi(&was.ex);
    let was_a = was.part().pmi.tolerances.iter().position(|t| t.name == "A");
    let was_a = was_a.unwrap();
    let filters = &read.parts[0].ids.tolerances[was_a].filters;
    let of = |a: Option<f64>, b_mm: f64| {
        let mut plate = was.part();
        if let Some(a) = a {
            let mut filters = filters.clone();
            filters[0].parameters[0] = length(a);
            plate.pmi.tolerances[was_a].filtration = Filtration::Filters(filters);
        }
        let mut all = plate.pmi.tolerances.iter_mut();
        all.find(|t| t.name == "B").unwrap().value_mm = b_mm;
        twice(plate)
    };
    let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| match was.now(anchor)? {
        NewItem::Record { record, .. } => Some(NewItem::Record { part: 1, record }),
        _ => None,
    });
    let opts = keeping(kept).refusing_unwritable();
    let whole = |parts: &[Part<'_>]| {
        let w = run(|cx| write(parts, 0, &opts, cx)).unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        w.into_parts().0.text
    };
    let split = |parts: &[Part<'_>]| {
        let names = FileNames::of_parts("top.stp", parts);
        let files = run(|cx| write_files(parts, 0, &names, &opts, cx)).unwrap();
        assert!(files.structure.omitted.is_empty());
        let [plate] = <[_; 1]>::try_from(files.parts).unwrap();
        assert!(plate.written.omitted.is_empty());
        plate.written.into_parts().0.text
    };
    for in_one in [true, false] {
        let text = |parts: &[Part<'_>]| if in_one { whole(parts) } else { split(parts) };
        // As it was read, all from the file's own records.
        let ex = parse(&text(&of(None, mm))).unwrap().exchange;
        assert_eq!(stated(&ex), want((0.8, INCH), mm));

        let before = text(&of(Some(2.0), mm));
        let after = text(&of(Some(1.0), mm));
        assert_eq!(before.lines().count(), after.lines().count());
        let lines = before.lines().zip(after.lines());
        let changed: Vec<_> = lines.filter(|(a, b)| a != b).collect();
        let [(old, new)] = changed.as_slice() else {
            panic!("{changed:?}");
        };
        assert!(old.contains("=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),"));
        assert_eq!(old.replace("(2.)", "(1.)"), *new);
        let ex = parse(&after).unwrap().exchange;
        assert_eq!(stated(&ex), want((1.0, 1.0), mm));
        no_stale_length(&ex);

        // Another value of B alone keeps the filter that B was read with.
        let ex = parse(&text(&of(Some(1.0), 0.3))).unwrap().exchange;
        assert_eq!(stated(&ex), want((1.0, 1.0), 0.3));
    }

    // Both uses are there, and what was written is read and written once more.
    let next = Was::new(parse(&whole(&of(Some(1.0), mm))).unwrap().exchange);
    assert_eq!(next.imp.read.products.placed.len(), 2);
    let (w, last) = next.again();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    assert_eq!(stated(&last.ex), want((1.0, 1.0), mm));

    // Without the records of the file the split file says the same as the whole one.
    let names = FileNames::of_parts("top.stp", &of(None, mm));
    let files = run(|cx| write_files(&of(None, mm), 0, &names, &options(), cx)).unwrap();
    let lost = files.parts[0].written.omitted.iter();
    let lost: Vec<_> = lost.map(|(_, o)| o.clone()).collect();
    let w = run(|cx| write(&of(None, mm), 0, &options(), cx)).unwrap();
    assert_eq!(lost.len(), 2);
    assert_eq!(
        lost,
        w.omitted.into_iter().map(|(_, o)| o).collect::<Vec<_>>()
    );
    let strict = options().refusing_unwritable();
    let refused = run(|cx| write_files(&of(None, mm), 0, &names, &strict, cx)).unwrap_err();
    assert!(matches!(
        refused,
        WriteError::Pmi {
            cause: PmiCause::Filter { .. },
            ..
        }
    ));
}

/// Each way that a frame of [`typed`] can have its filter: the file's own record in a net, or the
/// same values as a list.
fn both_ways(was: &Was) -> [Part<'_>; 2] {
    let kept = was.part();
    let mut listed = was.part();
    let read = read_pmi(&was.ex);
    let ids = &read.parts[0].ids.tolerances;
    for (t, frame) in listed.pmi.tolerances.iter_mut().zip(ids) {
        if !frame.filters.is_empty() {
            t.filtration = Filtration::Filters(frame.filters.clone());
        }
    }
    [kept, listed]
}

fn is_rule(e: &WriteError) -> bool {
    let WriteError::Pmi { cause, .. } = e else {
        return false;
    };
    matches!(cause, PmiCause::FilterRule { .. })
}

/// `gps_filter` WR1 is held against the modifiers that go out, whether the filter does so by its
/// own record or by its values: the file it was read from had none, or a peak height.
#[test]
fn a_kept_filter_keeps_the_rule_with_the_modifiers_that_go_out() {
    use scx_step::pmi::ToleranceModifier::{FreeState, PeakHeight};
    let b = block([0.0; 3], SIZE);
    for read_with in [vec![], vec![PeakHeight]] {
        let mut source = typed(&b);
        source.pmi.tolerances[0].modifiers = read_with;
        let was = Was::new(parse(&text(&source, &options())).unwrap().exchange);
        for (modifiers, keeps) in [
            (vec![], true),
            (vec![FreeState], false),
            (vec![FreeState, PeakHeight], true),
        ] {
            for mut next in both_ways(&was) {
                next.pmi.tolerances[0].modifiers = modifiers.clone();
                let parts = std::slice::from_ref(&next);
                let opts = keeping(was.kept());
                let w = run(|cx| write(parts, 0, &opts, cx)).unwrap();
                let rule = Omitted::Rule {
                    record: Record::Tolerance(0),
                    cause: PmiCause::FilterRule {
                        frame: PmiEntity::Own,
                    },
                };
                let want = if keeps { vec![] } else { vec![(0, rule)] };
                assert_eq!(w.omitted, want, "{modifiers:?}");
                let ex = parse(&w.into_parts().0.text).unwrap().exchange;
                check(&ex, [Some(0.8), Some(2.5), None]);
                let strict = opts.refusing_unwritable();
                let refused = run(|cx| write(parts, 0, &strict, cx)).err();
                assert_eq!(refused.is_some(), !keeps);
                assert!(refused.iter().all(is_rule), "{refused:?}");
            }
        }
    }
}

/// Two specifications on the first tolerance: `#900001` has a list of `first` references to one
/// filter, `#900002` one other filter.
fn two_specifications(first: usize) -> Was {
    let b = block([0.0; 3], SIZE);
    let list = vec!["#900003"; first].join(",");
    Was::new(beside(
        &text(&three(&b), &options()),
        &format!(
            "#900001=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE,({list}));
#900002=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE,(#900004));
#900003=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#900005));
#900004=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#900005));
#900005=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),@LENGTH_UNIT);"
        ),
    ))
}

/// A list past the reader's room does not hide the specification after it: with that one left
/// out the frame has lost a filter, however long the first is. The one that stays is held
/// against the rule all the same.
#[test]
fn a_long_list_hides_no_specification_after_it() {
    use scx_step::pmi::ToleranceModifier::FreeState;
    for first in [2, 48_000] {
        let was = two_specifications(first);
        let read = read_pmi(&was.ex);
        let frame = &read.parts[0].ids.tolerances[0];
        assert_eq!(frame.filters_truncated(), first > 2);
        let mut next = was.part();
        let Filtration::FromFile { specifications, .. } = &next.pmi.tolerances[0].filtration else {
            panic!("{:?}", next.pmi.tolerances[0].filtration);
        };
        assert_eq!(*specifications, [900_001, 900_002].into());

        let whole = parse(&text(&next, &keeping(was.kept()))).unwrap().exchange;
        assert_eq!(all_of(&whole, "GPS_FILTRATION_SPECIFICATION").len(), 2);
        for stays in [900_001, 900_002] {
            let opts = keeping(was.kept().only(|net| net.root() == stays));
            let ex = loss(&next, &opts, &[loses(0, FilterLoss::Missing)]);
            assert_eq!(all_of(&ex, "GPS_FILTRATION_SPECIFICATION").len(), 1);
        }
        next.pmi.tolerances[0].modifiers = vec![FreeState];
        let opts = keeping(was.kept().only(|net| net.root() == 900_001));
        let w = run(|cx| write(std::slice::from_ref(&next), 0, &opts, cx)).unwrap();
        let is = |rule: fn(&Omitted) -> bool| w.omitted.iter().filter(|o| rule(&o.1)).count();
        assert_eq!(is(|o| matches!(o, Omitted::Rule { .. })), 1);
        assert_eq!(is(|o| matches!(o, Omitted::Filter { .. })), 1);
    }
}

/// Two files with the same numbers for other filters. A frame of the first takes the records of
/// the first alone, also where the caller leads both files' anchors to it, and only once.
#[test]
fn a_filter_of_another_file_is_not_taken_for_this_one() {
    let b = block([0.0; 3], SIZE);
    let mut other = typed(&b);
    other.pmi.tolerances[0].filtration = Filtration::Filters(vec![gaussian(4.0)]);
    let [first, second] = [typed(&b), other].map(|part| {
        let source = text(&part, &options());
        Was::new(parse(&source).unwrap().exchange)
    });
    let roots = |was: &Was| was.nets.iter().map(Net::root).collect::<Vec<_>>();
    assert_eq!(roots(&first), roots(&second));
    assert_ne!(first.nets.file(), second.nets.file());
    let mut next = first.part();
    next.pmi.tolerances[0].value_mm = 0.07;
    let parts = std::slice::from_ref(&next);
    let strangers = |kept: usize| {
        [0, 1].map(|net| {
            let cause = NetCause::OtherFilter {
                specification: roots(&first)[net],
            };
            let at = NetPlace { kept, net };
            (0, Omitted::Net { at, cause })
        })
    };
    let missing = [0, 1].map(|k| loses(k, FilterLoss::Missing));
    for (kept, want, a, b) in [
        (vec![&first], vec![], Some(0.8), Some(2.5)),
        (
            vec![&second],
            [&missing[..], &strangers(0)].concat(),
            None,
            None,
        ),
        (
            vec![&first, &second],
            strangers(1).to_vec(),
            Some(0.8),
            Some(2.5),
        ),
        (
            vec![&second, &first],
            strangers(0).to_vec(),
            Some(0.8),
            Some(2.5),
        ),
        // The same records a second time.
        (
            vec![&first, &first],
            strangers(1).to_vec(),
            Some(0.8),
            Some(2.5),
        ),
    ] {
        let opts = kept.iter().fold(options(), |o, was| o.keeping(was.kept()));
        let w = run(|cx| write(parts, 0, &opts, cx)).unwrap();
        assert_eq!(w.omitted, want);
        let ex = parse(&w.into_parts().0.text).unwrap().exchange;
        let read = read_pmi(&ex);
        let of = |k: usize| read.parts[0].ids.tolerances[k].filters.as_slice();
        for (k, mm) in [a, b, None].into_iter().enumerate() {
            let lengths = of(k).iter().map(|f| f.parameters[0]);
            let lengths: Vec<_> = lengths
                .map(|p| match p {
                    FilterParameter::Length(l) => l.mm(),
                    _ => panic!("{p:?}"),
                })
                .collect();
            assert_eq!(lengths, Vec::from_iter(mm));
        }
        let strict = opts.refusing_unwritable();
        let refused = run(|cx| write(parts, 0, &strict, cx)).is_err();
        assert_eq!(refused, !want.is_empty());
    }
}

/// A copy of a tolerance asks for the filter of the one it was made from, which a net has once.
/// It says so until the caller clears that or gives it a filter of its own.
#[test]
fn a_copied_tolerance_still_asks_for_its_filter() {
    let b = block([0.0; 3], SIZE);
    let was = Was::new(parse(&text(&typed(&b), &options())).unwrap().exchange);
    let opts = keeping(was.kept());
    let mut next = was.part();
    let copy = next.pmi.tolerances[0].clone();
    next.pmi.tolerances[2].filtration = copy.filtration;
    let ex = loss(&next, &opts, &[loses(2, FilterLoss::Missing)]);
    check(&ex, [Some(0.8), Some(2.5), None]);
    next.pmi.tolerances[2].filtration = Filtration::None;
    let ex = parse(&text(&next, &opts)).unwrap().exchange;
    check(&ex, [Some(0.8), Some(2.5), None]);
    next.pmi.tolerances[2].filtration = Filtration::Filters(vec![gaussian(0.8)]);
    let ex = parse(&text(&next, &opts)).unwrap().exchange;
    check(&ex, [Some(0.8), Some(2.5), Some(0.8)]);
}

/// A length that holds a type of another kind is no length: the filter has a measure that is not
/// read, and is not written again as so many millimetres.
#[test]
fn a_filter_length_with_another_type_in_it_is_unread() {
    let b = block([0.0; 3], SIZE);
    let source = text(&typed(&b), &options());
    let nested = source.replacen("(0.8)", "(PLANE_ANGLE_MEASURE(0.8))", 1);
    assert_ne!(source, nested);
    let ex = parse(&nested).unwrap().exchange;
    let read = read_pmi(&ex);
    let filters = &read.parts[0].ids.tolerances[0].filters;
    assert!(matches!(
        filters[0].parameters[..],
        [FilterParameter::Unread(Some(_))]
    ));
    let mut part = three(&b);
    part.pmi.tolerances[0].filtration = Filtration::Filters(filters.clone());
    loss(&part, &options(), &[loses(0, FilterLoss::Unread)]);
}
