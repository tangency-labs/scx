// Written for solidcorex. Apache-2.0.
//! What the binding reads and copies is paid for before it is read: each count here is of the reads
//! themselves, not of the budget.

#![allow(clippy::unwrap_used)]

use scx_p21::Header;

use super::*;

/// What was read: names looked up, records, parameters and bytes of text.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Reads {
    sources: u64,
    records: u64,
    params: u64,
    bytes: usize,
    sizes: u64,
}

impl Reads {
    fn add(&mut self, seen: Seen) {
        match seen {
            Seen::Source => self.sources += 1,
            Seen::Record => self.records += 1,
            Seen::Param => self.params += 1,
            Seen::Text(n) => self.bytes += n,
            Seen::Size => self.sizes += 1,
        }
    }
}

/// Binds the points `root` takes from `part`, with `limit` units: what was read, the units used,
/// and whether it came to an end.
fn bound(root: &Exchange, part: &Exchange, limit: u64) -> (Reads, u64, bool) {
    bound_to(Targets::Points, root, part, limit)
}

fn bound_to(targets: Targets, root: &Exchange, part: &Exchange, limit: u64) -> (Reads, u64, bool) {
    let files = BTreeMap::from([("root", root), ("part", part)]);
    let delivery = Delivery::new("root", files).unwrap();
    let (mut reads, mut budget) = (Reads::default(), Budget::new(limit));
    let got = delivery.bind(targets, &mut budget, &Stop::new(), |s| reads.add(s));
    (reads, budget.used(), got.is_ok())
}

fn point(name: String) -> Instance {
    let at = Param::List(vec![Param::Real(1.); 3]);
    Instance::simple("CARTESIAN_POINT", vec![Param::Str(name), at])
}

fn data(instances: Vec<(u64, Instance)>) -> Exchange {
    Exchange::new(Header::default(), DataSection::new(None, instances).0)
}

/// A file of `count` references to the one point of another, named `name`.
fn pair(count: u64, name: String) -> (Exchange, Exchange) {
    let mut root = data(Vec::new());
    let names: Vec<_> = (1..=count).map(|id| format!("#{id}=<part#p>;")).collect();
    root.reference = Some(names.concat());
    let mut part = data(vec![(7, point(name))]);
    part.anchor = Some("<p>=#7;".to_owned());
    (root, part)
}

#[test]
fn each_copy_of_a_direction_pays_for_its_name_and_can_be_stopped() {
    let (root, _) = pair(2, String::new());
    let stop = Stop::new();
    let bind = |bytes, limit| -> Result<u64, Unbound> {
        let name = Param::Str("x".repeat(bytes));
        let ratios = Param::List(vec![Param::Int(1), Param::Int(0)]);
        let direction = Instance::simple("DIRECTION", vec![name, ratios]);
        let mut part = data(vec![(7, direction)]);
        part.anchor = Some("<p>=#7;".to_owned());
        let files = BTreeMap::from([("root", &root), ("part", &part)]);
        let delivery = Delivery::new("root", files).unwrap();
        let mut budget = Budget::new(limit);
        let bound = delivery.bind_points_and_directions(&mut budget, &stop)?;
        assert!(bound.findings.is_empty());
        assert_eq!(bound.exchange.len(), 2);
        Ok(budget.used())
    };
    // At 32 parts of 64 bytes per unit, each 4096-byte name adds exactly two units.
    let used = bind(4096, u64::MAX).unwrap();
    assert_eq!(used, bind(0, u64::MAX).unwrap() + 4);
    assert!(matches!(bind(4096, used - 1), Err(Unbound::Exhausted(_))));
    assert_eq!(bind(4096, used), Ok(used));
    stop.set();
    assert!(matches!(bind(4096, used), Err(Unbound::Stopped(_))));
}

#[test]
fn a_short_grant_reads_no_more_than_it_pays_for() {
    let (mut root, part) = pair(5000, String::new());
    root.sections = data((6000..9000).map(|id| (id, point(String::new()))).collect()).sections;
    assert_eq!(bound(&root, &part, 0), (Reads::default(), 1, false));
    let (all, used, done) = bound(&root, &part, u64::MAX);
    assert!(done);
    assert_eq!((all.sources, all.records), (5000, 8000));
    for limit in [1, 10, 777, used - 1] {
        let (reads, _, done) = bound(&root, &part, limit);
        assert!(!done);
        assert!(reads.sources + reads.records <= limit, "{limit}: {reads:?}");
        assert!(reads.params <= limit * PARTS_PER_UNIT, "{limit}: {reads:?}");
    }
    assert_eq!(bound(&root, &part, used), (all, used, true));
}

#[test]
fn a_stop_ends_even_an_empty_file_and_the_middle_of_a_list() {
    let empty = Exchange::default();
    let delivery = Delivery::new("root", BTreeMap::from([("root", &empty)])).unwrap();
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    assert!(matches!(
        delivery.bind_points(&mut budget, &stop),
        Err(Unbound::Stopped(_))
    ));
    assert_eq!(budget.used(), 0);

    let list = Param::List(vec![Param::Real(1.); 64_000]);
    let root = data(vec![(9, Instance::simple("COORDINATES_LIST", vec![list]))]);
    let delivery = Delivery::new("root", BTreeMap::from([("root", &root)])).unwrap();
    let (stop, mut reads) = (Stop::new(), Reads::default());
    let got = delivery.bind(Targets::Points, &mut Budget::unlimited(), &stop, |s| {
        reads.add(s);
        if reads.params == 1000 {
            stop.set();
        }
    });
    assert!(matches!(got, Err(Unbound::Stopped(_))));
    assert!(reads.params < 1000 + PARTS_PER_UNIT, "{reads:?}");
    // The same by the grant: the list isn't gone through to learn its price.
    let (reads, _, done) = bound(&root, &root, 10);
    assert!(!done && reads.params <= 10 * PARTS_PER_UNIT, "{reads:?}");
}

/// Of `count` names of one placement, each is looked up with the three it names and gets a record,
/// but the point and the directions are copied once. No grant reads more than it pays for, and a
/// stop between two copies ends it.
#[test]
fn a_placement_pays_for_each_lookup_and_copy() {
    let long = "x".repeat(4096);
    let ratios = |x, z| Param::List(vec![Param::Int(x), Param::Int(0), Param::Int(z)]);
    let direction =
        |x, z| Instance::simple("DIRECTION", vec![Param::Str(long.clone()), ratios(x, z)]);
    let names = [Param::Ref(8), Param::Ref(9), Param::Ref(10)];
    let params = core::iter::once(Param::Str(String::new())).chain(names);
    let place = Instance::simple("AXIS2_PLACEMENT_3D", params.collect());
    let data = vec![
        (7, place),
        (8, point(long.clone())),
        (9, direction(0, 1)),
        (10, direction(1, 0)),
    ];
    let part = |data| {
        let mut part = self::data(data);
        part.anchor = Some("<p>=#7;".to_owned());
        part
    };
    let part = part(data);
    let all = |count, limit| {
        bound_to(
            Targets::Placements,
            &pair(count, String::new()).0,
            &part,
            limit,
        )
    };
    for count in [1, 2, 500] {
        let (reads, used, done) = all(count, u64::MAX);
        assert!(done);
        assert_eq!((reads.sources, reads.records), (4 * count, 3 + count));
        // Three names of 4096 bytes, and the keywords.
        let keywords = 15 + 9 + 9 + 18 * usize::try_from(count).unwrap();
        assert_eq!(reads.bytes, 3 * 4096 + keywords);
        assert_eq!(all(count, used), (reads, used, true));
        for limit in [0, 3, 10, used / 2, used - 1] {
            let (reads, _, done) = all(count, limit);
            assert!(
                !done && reads.sources + reads.records <= limit,
                "{limit}: {reads:?}"
            );
        }
    }

    let (root, _) = pair(1, String::new());
    let files = BTreeMap::from([("root", &root), ("part", &part)]);
    let delivery = Delivery::new("root", files).unwrap();
    for after in 1..4 {
        let (stop, mut reads) = (Stop::new(), Reads::default());
        let got = delivery.bind(Targets::Placements, &mut Budget::unlimited(), &stop, |s| {
            reads.add(s);
            if reads.records == after {
                stop.set();
            }
        });
        assert!(matches!(got, Err(Unbound::Stopped(_))));
        assert_eq!(reads.records, after);
    }
}

/// Every text that is copied has its price: `long` bytes of it cost `long / 2048` units.
#[test]
fn a_long_text_costs_its_length_wherever_it_stands() {
    let long = 1 << 20;
    let text = "n".repeat(long);
    let (root, part) = pair(1, String::new());
    let (_, plain, _) = bound(&root, &part, u64::MAX);
    let record = |name: &str, value: Param| data(vec![(9, Instance::simple(name, vec![value]))]);
    let typed = Param::Typed {
        name: text.clone(),
        value: Box::new(Param::Int(1)),
    };
    let mut cases = vec![("a point's name", pair(1, text.clone()))];
    let local = [
        ("a record's keyword", record(&text, Param::Unset)),
        ("a typed keyword", record("A", typed)),
        ("an enumeration", record("A", Param::Enum(text.clone()))),
        ("a binary", record("A", Param::Binary(text.clone()))),
    ];
    for (what, data) in local {
        let mut root = root.clone();
        root.sections = data.sections;
        cases.push((what, (root, part.clone())));
    }
    let mut header = root.clone();
    header.header.records = vec![Record::new("FILE_NAME", vec![Param::Str(text.clone())])];
    cases.push(("the header", (header, part.clone())));
    let mut anchor = root.clone();
    anchor.anchor = Some(text);
    cases.push(("the anchors", (anchor, part.clone())));
    for (what, (root, part)) in cases {
        let (reads, used, done) = bound(&root, &part, u64::MAX);
        assert!(done && reads.bytes >= long, "{what}: {reads:?}");
        let price = long as u64 / (BYTES_PER_PART as u64 * PARTS_PER_UNIT);
        assert!(
            (plain + price - 1..=plain + price + 6).contains(&used),
            "{what}: {used}"
        );
        // Refused before it is copied.
        let (reads, _, done) = bound(&root, &part, price);
        assert!(!done && reads.bytes < long, "{what}: {reads:?}");
    }
}

const CONTEXT: &str = "GLOBAL_UNIT_ASSIGNED_CONTEXT";

/// A context #99 that lists `units`.
fn context(units: impl IntoIterator<Item = Param>) -> (u64, Instance) {
    let list = Param::List(units.into_iter().collect());
    (99, Instance::simple(CONTEXT, vec![list]))
}

/// The point #7 that `<p>` names, and beside it a context #99 that lists `more` and, from #1000 on,
/// a unit of each of `sizes` in millimetres.
fn stating(sizes: &[f64], more: &[Param]) -> Exchange {
    let text = |s: &str| Param::Str(s.to_owned());
    let word = |s: &str| Param::Enum(s.to_owned());
    let mm = vec![Param::Derived, word("MILLI"), word("METRE")];
    let ids = || (1000..).step_by(2);
    let listed = ids().take(sizes.len()).map(Param::Ref);
    let mut all = vec![
        (7, point(String::new())),
        context(more.iter().cloned().chain(listed)),
        (100, Instance::simple("SI_UNIT", mm)),
    ];
    for (id, size) in ids().zip(sizes) {
        let unit = vec![Param::Derived, text("U"), Param::Ref(id + 1)];
        let measure = vec![Param::Real(*size), Param::Ref(100)];
        all.push((id, Instance::simple("CONVERSION_BASED_UNIT", unit)));
        all.push((
            id + 1,
            Instance::simple("LENGTH_MEASURE_WITH_UNIT", measure),
        ));
    }
    let mut file = data(all);
    file.anchor = Some("<p>=#7;".to_owned());
    file
}

/// 1, 2, 3 and so on, `count` of them.
fn sizes(count: u32) -> Vec<f64> {
    (1..=count).map(f64::from).collect()
}

/// Has `with` do its work on the delivery of a root that states `root` and takes a point from each
/// of `parts`.
fn delivered<T>(root: &[f64], parts: &[Exchange], with: impl FnOnce(&Delivery<'_>) -> T) -> T {
    let names: Vec<_> = (0..parts.len()).map(|k| format!("part{k:03}")).collect();
    let mut file = stating(root, &[]);
    let links = names.iter().zip(1_000_000..);
    let links: Vec<_> = links.map(|(n, id)| format!("#{id}=<{n}#p>;")).collect();
    file.reference = Some(links.concat());
    let files = names.iter().map(String::as_str).zip(parts);
    let files = files.chain([("root", &file)]).collect();
    let delivery = Delivery::new("root", files).unwrap();
    with(&delivery)
}

/// The notes, each with its document and its units, and the units of budget used.
fn noted(root: &[f64], parts: &[Exchange]) -> (Vec<(String, Vec<f64>)>, u64) {
    delivered(root, parts, |delivery| {
        let mut budget = Budget::unlimited();
        let bound = delivery.bind_points(&mut budget, &Stop::new()).unwrap();
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        let note = |o: &OtherUnits<'_>| {
            assert_eq!(*o.root, *root);
            (o.document.to_owned(), o.units.clone())
        };
        (bound.other_units.iter().map(note).collect(), budget.used())
    })
}

/// However many files state another unit than a root with a long list, there is that list once, and
/// each file costs the same as beside a root with two units.
#[test]
fn many_notes_share_one_list_of_the_roots_units() {
    let parts = |count| vec![stating(&[25.4], &[]); count];
    let long = sizes(400);
    delivered(&long, &parts(60), |delivery| {
        let bound = delivery.bind_points(&mut Budget::unlimited(), &Stop::new());
        let notes = bound.unwrap().other_units;
        assert_eq!(notes.len(), 60);
        for note in &notes {
            assert_eq!((&*note.root, &note.units[..]), (&long[..], &[25.4][..]));
            assert!(core::ptr::eq(note.root.as_ptr(), notes[0].root.as_ptr()));
        }
    });
    let each = |root: &[f64]| noted(root, &parts(60)).1 - noted(root, &parts(20)).1;
    let (two, many) = (each(&[1., 2.]), each(&long));
    // The parts that are left of a unit can shift it.
    assert!(two.abs_diff(many) <= 2, "{two}, {many}");
}

/// Files with as many units as the root, all but the last the same: each size held to the root's is
/// paid for, a grant that ends there ends the binding, and so does a stop.
#[test]
fn holding_long_lists_to_the_roots_is_paid_for_and_can_be_stopped() {
    let (count, files) = (200, 5);
    let root = sizes(count);
    let mut other = root.clone();
    *other.last_mut().unwrap() += 0.5;
    let parts = vec![stating(&other, &[]); files];
    let run = |limit, stop_at| {
        delivered(&root, &parts, |delivery| {
            let (stop, mut reads) = (Stop::new(), Reads::default());
            let mut budget = Budget::new(limit);
            let got = delivery.bind(Targets::Points, &mut budget, &stop, |s| {
                reads.add(s);
                if s == Seen::Size && reads.sizes == stop_at {
                    stop.set();
                }
            });
            (got.map(|b| b.other_units.len()), reads.sizes, budget.used())
        })
    };
    let (count, files) = (u64::from(count), files as u64);
    let (notes, all, used) = run(u64::MAX, 0);
    // The list of each file and the root's are made, and then each file's is held to the root's.
    let made = (files + 1) * count;
    assert_eq!((notes, all), (Ok(5), made + files * count));
    assert_eq!(run(used, 0), (Ok(5), all, used));
    let held = files * count / PARTS_PER_UNIT;
    for short in [1, 2, held / 2, held] {
        let limit = used - short;
        let (got, read, _) = run(limit, 0);
        assert_eq!(got, Err(Unbound::Exhausted(Exhausted { limit })));
        assert!(
            read <= all && all - read <= (short + 1) * PARTS_PER_UNIT,
            "{short}: {read}"
        );
    }
    for at in [1, made, made + 1, all - count] {
        let (got, read, _) = run(u64::MAX, at);
        assert_eq!(got, Err(Unbound::Stopped(Stopped)), "{at}");
        assert!((at..at + PARTS_PER_UNIT).contains(&read), "{at}: {read}");
    }
    // Where the first size differs, no other is held to it.
    let far: Vec<_> = root.iter().map(|size| size + 0.5).collect();
    let near = noted(&root, &parts).1;
    let far = noted(&root, &vec![stating(&far, &[]); parts.len()]).1;
    assert!(
        (held - 5..=held + 2).contains(&(near - far)),
        "{near}, {far}"
    );
}

/// What a context lists beside its units, a number that nothing has, a point and a text, states no
/// unit. Each is paid for before it is kept, and no more are looked up than the budget holds or
/// than the stop lets.
#[test]
fn a_listed_reference_to_no_unit_is_paid_for_and_left_out() {
    let nowhere = Param::Ref(5000);
    let no_unit = [nowhere.clone(), Param::Ref(7), Param::Str("mm".to_owned())];
    let inch = || vec![("part000".to_owned(), vec![25.4])];
    assert_eq!(noted(&[1.], &[stating(&[25.4], &no_unit)]).0, inch());
    assert_eq!(noted(&[1.], &[stating(&[], &no_unit)]).0, []);
    assert_eq!(noted(&[1.], &[stating(&[1.], &no_unit)]).0, []);
    // Two readings of an inch are one.
    let twice = stating(&[25.4, 25.4 * (1. + 1e-13)], &[]);
    assert_eq!(noted(&[1.], &[twice]).0, inch());

    for to in [nowhere, Param::Ref(7)] {
        let many = |count| stating(&[25.4], &vec![to.clone(); count]);
        let (few, lots) = (many(10), many(5010));
        let more = noted(&[1.], core::slice::from_ref(&lots)).1 - noted(&[1.], &[few]).1;
        // One to look each up, and what a parameter costs.
        let params = 5000 / PARTS_PER_UNIT;
        assert!((5000 + params..=5002 + params).contains(&more), "{more}");
    }

    let long = stating(&sizes(100), &[]);
    let looked = |limit, stop: &Stop| {
        let paid = Paid {
            exchange: &long,
            budget: Budget::new(limit),
            stop,
            used: AtomicU64::new(0),
        };
        let units = listed(&paid, 99).len();
        (units, paid.used.into_inner())
    };
    let stop = Stop::new();
    // The context, and for each unit itself, its measure and what that is in.
    assert_eq!(looked(301, &stop), (100, 301));
    assert_eq!(looked(31, &stop).0, 10);
    assert_eq!(looked(0, &stop), (0, 1));
    stop.set();
    assert_eq!(looked(301, &stop), (0, 1));
}

/// Of a context that several sections define, the first is read, and once.
#[test]
fn a_context_defined_again_is_not_read_again() {
    let once = stating(&[25.4], &vec![Param::Ref(5000); 1000]);
    let again = |count| {
        let mut file = once.clone();
        let mut sections = file.sections.to_vec();
        let second = DataSection::new(None, vec![context([Param::Ref(100)])]).0;
        sections.extend(vec![second; count]);
        file.sections = sections.into();
        noted(&[1.], &[file])
    };
    let (notes, used) = again(0);
    assert_eq!(notes, [("part000".to_owned(), vec![25.4])]);
    // A section and a record each.
    assert_eq!(again(50), (notes, used + 100));
}
