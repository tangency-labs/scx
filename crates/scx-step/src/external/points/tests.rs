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
}

impl Reads {
    fn add(&mut self, seen: Seen) {
        match seen {
            Seen::Source => self.sources += 1,
            Seen::Record => self.records += 1,
            Seen::Param => self.params += 1,
            Seen::Text(n) => self.bytes += n,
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
