// Written for solidcorex. Apache-2.0.
//! The whole catalogue through one door: every row and every column of `catalogue/threads.csv` from the
//! families' rows chained (`catalogue::oracle`), the public view of `crate::catalogue` against the file, every
//! row of every limits file through the catalogue, the forms' angles against the families' depth constants,
//! the items' facts, sizes by their numbers and the size a cylinder takes, and hostile input to every public
//! function of the module. (The reading of designations is in `catalogue_read`, the grooves and tapped holes'
//! drills in `catalogue_groove`.)

use super::common;

use std::collections::{HashMap, HashSet};

use scx_num::fmath;
use scx_num::units::Length;

use crate::catalogue::{
    self, Class, Distance, Family, FamilyThread, Group, Item, Pitch, Profile, Standing,
    TapDrillFrom, Thread, Unit, oracle,
};
use crate::oracle::Row;
use crate::types::{Inches, Side};
use crate::{
    ThreadError, acme, buttress, hose, knuckle, metric, pg, pipe, square, sti, tap_drills,
    trapezoidal, unified, unj, whitworth,
};
use common::{
    Comparison, Covered, HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, Table, compare, failure, read_csv,
};

const FILE: &str = "catalogue/threads.csv";

/// The catalogue's rows and columns.
const ROWS: usize = 2176;
const COLUMNS: usize = 29;

fn key(t: &Table, r: &[String]) -> String {
    format!("{}|{}", t.cell(r, "item"), t.cell(r, "designation"))
}

// ---------------------------------------------------------------------------------------------------------------
// Groups and items
// ---------------------------------------------------------------------------------------------------------------

/// The first 29 items of `Item::ALL` are the file's, in its order, each in its group, each holding the file's
/// number of rows; the names are those the families' oracles give the catalogue. The library's own items follow:
/// `CameraFilter` (ISO 1948, in the speciality group, whose threads are no row of the file) and `Custom`, which
/// comes last, alone in its own last group, and holds no row.
#[test]
fn items_and_groups_are_the_catalogues() {
    let table = read_csv(FILE);
    let mut items: Vec<(String, String, usize)> = Vec::new();
    for r in &table.records {
        let (g, i) = (table.cell(r, "group"), table.cell(r, "item"));
        match items.last_mut() {
            Some(last) if last.1 == i => last.2 += 1,
            _ => items.push((g.to_string(), i.to_string(), 1)),
        }
    }
    assert_eq!(items.len(), 29, "each item stands in one run of rows");
    assert_eq!(Item::ALL.len(), 31);
    let (database, extra) = Item::ALL.split_at(29);
    assert_eq!(extra, [Item::CameraFilter, Item::Custom]);
    assert_eq!(Item::CameraFilter.name(), "Camera filter (ISO 1948)");
    assert_eq!(Item::CameraFilter.group(), Group::Speciality);
    assert_eq!(Item::CameraFilter.family(), Family::CameraFilter);
    assert_eq!(
        Item::CameraFilter.threads().len(),
        crate::camera_filter::SIZES.len()
    );
    assert_eq!(
        Item::from_name("  camera filter (iso 1948)  "),
        Some(Item::CameraFilter)
    );
    assert_eq!(Item::Custom.group(), Group::Custom);
    assert_eq!(Group::Custom.items(), [Item::Custom]);
    assert!(Item::Custom.threads().is_empty());
    for (item, (g, i, n)) in database.iter().zip(&items) {
        assert_eq!(item.name(), i);
        assert_eq!(item.group().name(), g, "{item}");
        assert_eq!(item.threads().len(), *n, "{item}");
        assert_eq!(Item::from_name(i), Some(*item));
        assert_eq!(
            Item::from_name(&format!("  {}  ", i.to_lowercase())),
            Some(*item)
        );
        assert_eq!(Group::from_name(g), Some(item.group()));
        assert!(item.group().items().contains(item));
        assert!(item.family().items().contains(item));
    }
    let groups: Vec<&str> = Group::ALL.iter().map(|g| g.name()).collect();
    let mut seen: Vec<&str> = Vec::new();
    for (g, _, _) in &items {
        if seen.last() != Some(&g.as_str()) {
            seen.push(g);
        }
    }
    assert_eq!(
        groups.split_last(),
        Some((&Group::Custom.name(), seen.as_slice()))
    );
    assert_eq!(
        Group::ALL.iter().map(|g| g.items().len()).sum::<usize>(),
        31
    );
    assert_eq!(
        Family::ALL.iter().map(|f| f.items().len()).sum::<usize>(),
        31
    );

    // The names the families' oracles give their items and groups.
    let mut family_names: Vec<(&str, &str)> = Vec::new();
    family_names.extend(
        metric::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, metric::oracle::CATALOGUE_GROUP)),
    );
    family_names.extend(
        unified::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, unified::oracle::CATALOGUE_GROUP)),
    );
    family_names.push((unj::oracle::CATALOGUE_ITEM, unj::oracle::CATALOGUE_GROUP));
    family_names.extend(
        pipe::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, pipe::oracle::CATALOGUE_GROUP)),
    );
    family_names.push((hose::oracle::CATALOGUE_ITEM, hose::oracle::CATALOGUE_GROUP));
    family_names.push((pg::oracle::CATALOGUE_ITEM, pg::oracle::CATALOGUE_GROUP));
    family_names.extend(
        acme::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, acme::oracle::CATALOGUE_GROUP)),
    );
    family_names.push((
        trapezoidal::oracle::CATALOGUE_ITEM,
        trapezoidal::oracle::CATALOGUE_GROUP,
    ));
    family_names.push((
        square::oracle::CATALOGUE_ITEM,
        square::oracle::CATALOGUE_GROUP,
    ));
    family_names.extend(
        buttress::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, buttress::oracle::CATALOGUE_GROUP)),
    );
    family_names.extend(
        whitworth::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, whitworth::oracle::CATALOGUE_GROUP)),
    );
    family_names.push((
        knuckle::oracle::CATALOGUE_ITEM,
        knuckle::oracle::CATALOGUE_GROUP,
    ));
    family_names.extend(
        sti::oracle::CATALOGUE_ITEMS
            .iter()
            .map(|(i, _)| (*i, sti::oracle::CATALOGUE_GROUP)),
    );
    assert_eq!(family_names.len(), 29);
    for (i, g) in family_names {
        let item = Item::from_name(i).unwrap();
        assert_eq!(item.name(), i);
        assert_eq!(item.group().name(), g, "{i}");
    }
    let names: Vec<&str> = database.iter().map(|i| i.name()).collect();
    assert_eq!(names, tap_drills::oracle::CATALOGUE_ORDER);
}

// ---------------------------------------------------------------------------------------------------------------
// Every row, every column
// ---------------------------------------------------------------------------------------------------------------

/// Why the catalogue leaves a cell to another part of the comparison or to no rule.
const TAP_DRILL_COLLECTED: &str = "a publisher's tap drill the collection holds (tap_drill_from `collected`, not Pg): the library gives no such drill, and build_catalogue.drill_from labels it collected";
const EVIDENCE: &str = "the collection's evidence for the size, free text (the STI family gives it, compared in the STI part)";
const PUBLISHERS: &str = "the collection's sources, not a property of the thread (the STI family gives them, compared in the STI part)";
const GRADE_PUBLISHERS: &str = "grade B or C counts the collection's publishers, which no rule gives; grade_a_is_exactly_the_threads_with_class_limits checks it is not A";
const IN_ANOTHER_PART: &str = "compared in another part of this comparison";

/// One part of the comparison: the rows it takes (by the file's cells), the columns it compares and the columns it
/// names with a reason. Every other column is compared in another part.
struct Part {
    name: &'static str,
    selects: fn(&Table, &[String]) -> bool,
    compares: &'static [&'static str],
    names: &'static [(&'static str, &'static str)],
}

fn is_sti(t: &Table, r: &[String]) -> bool {
    matches!(t.cell(r, "item"), "STI, inch" | "STI, metric")
}

/// A drill the library does not give: a collected figure on a row other than Pg's (the same rule as the tap drill
/// tests', `src/threads/tests/tap_drills.rs`).
fn collected(t: &Table, r: &[String]) -> bool {
    t.cell(r, "tap_drill_from") == tap_drills::oracle::FROM_COLLECTED
        && !tap_drills::oracle::ITEMS_WITH_A_RULE_DRILL.contains(&t.cell(r, "item"))
}

const RULE_COLUMNS: [&str; 23] = [
    "group",
    "item",
    "designation",
    "nominal",
    "major_diameter_mm",
    "pitch_mm",
    "tpi",
    "pitch_diameter_mm",
    "minor_diameter_internal_mm",
    "root_diameter_external_mm",
    "minor_diameter_mm",
    "major_diameter_internal_mm",
    "thread_depth_mm",
    "crest_clearance_mm",
    "root_radius_external_min_mm",
    "root_radius_external_max_mm",
    "pitch_diameter_at_small_end_E0_mm",
    "effective_thread_length_L2_mm",
    "thread_height_mm",
    "dimensions_from",
    "class_limits_in",
    "source_family",
    "series",
];

const PARTS: [Part; 6] = [
    Part {
        name: "the families' columns",
        selects: |_, _| true,
        compares: &RULE_COLUMNS,
        names: &[],
    },
    Part {
        name: "tap drills of a rule",
        selects: |t, r| !collected(t, r),
        compares: &["tap_drill_mm", "tap_drill_from", "tap_drills_in"],
        names: &[],
    },
    Part {
        name: "tap drills collected",
        selects: collected,
        compares: &["tap_drills_in"],
        names: &[
            ("tap_drill_mm", TAP_DRILL_COLLECTED),
            ("tap_drill_from", TAP_DRILL_COLLECTED),
        ],
    },
    Part {
        name: "STI grades",
        selects: is_sti,
        compares: &["grade", "evidence", "publishers"],
        names: &[],
    },
    Part {
        name: "grade A",
        selects: |t, r| !is_sti(t, r) && t.cell(r, "grade") == oracle::GRADE_STANDARD,
        compares: &["grade"],
        names: &[("evidence", EVIDENCE), ("publishers", PUBLISHERS)],
    },
    Part {
        name: "grades B and C",
        selects: |t, r| !is_sti(t, r) && t.cell(r, "grade") != oracle::GRADE_STANDARD,
        compares: &[],
        names: &[
            ("grade", GRADE_PUBLISHERS),
            ("evidence", EVIDENCE),
            ("publishers", PUBLISHERS),
        ],
    },
];

/// Every row and every column of `catalogue/threads.csv`: the rows of all the families chained in the file's order
/// (`catalogue::oracle::catalogue_rows`), compared in six parts that together cover each of the 2,176 rows x 29
/// columns exactly once, each cell either compared or named with its reason. A row that no family produces, a row
/// two families produce or a row out of order fails the first part, which takes every row.
#[test]
fn catalogue_every_row_every_column() {
    let table = read_csv(FILE);
    assert_eq!(table.records.len(), ROWS);
    assert_eq!(table.header.len(), COLUMNS);
    let rows = oracle::catalogue_rows().unwrap();

    let mut coverage: HashMap<(String, &str), usize> = HashMap::new();
    let mut counts: Vec<(&str, Covered, usize)> = Vec::new();
    for part in &PARTS {
        let keys: HashSet<String> = table
            .records
            .iter()
            .filter(|r| (part.selects)(&table, r))
            .map(|r| key(&table, r))
            .collect();
        let produced: Vec<Row> = rows
            .iter()
            .filter(|r| keys.contains(&r.key))
            .map(|r| {
                let mut p = Row::new(r.key.clone());
                for c in part.compares {
                    if let Some(cell) = r.get(c) {
                        p.push(c, cell.clone());
                    }
                }
                p
            })
            .collect();
        let mut names: Vec<(&str, &str)> = part.names.to_vec();
        for h in &table.header {
            if !part.compares.contains(&h.as_str()) && !part.names.iter().any(|(c, _)| c == h) {
                names.push((h.as_str(), IN_ANOTHER_PART));
            }
        }
        let covered = compare(
            &table,
            &produced,
            &Comparison {
                selects: &part.selects,
                key_columns: &["item", "designation"],
                not_compared: &names,
                in_order: true,
            },
        );
        for k in &keys {
            for c in part
                .compares
                .iter()
                .chain(part.names.iter().map(|(c, _)| c))
            {
                *coverage.entry((k.clone(), c)).or_insert(0) += 1;
            }
        }
        counts.push((part.name, covered, part.names.len() * keys.len()));
    }

    // Each cell of the file is compared or named exactly once.
    assert!(
        coverage.values().all(|&n| n == 1),
        "a cell is covered twice"
    );
    assert_eq!(coverage.len(), ROWS * COLUMNS);
    for r in &table.records {
        for h in &table.header {
            assert!(
                coverage.contains_key(&(key(&table, r), h.as_str())),
                "{} {h} not covered",
                key(&table, r)
            );
        }
    }

    // The counts: (part, rows and cells compared, cells named).
    let summary: Vec<(&str, usize, usize, usize)> = counts
        .iter()
        .map(|(n, c, named)| (*n, c.rows, c.cells, *named))
        .collect();
    assert_eq!(
        summary,
        vec![
            ("the families' columns", 2176, 2176 * 23, 0),
            ("tap drills of a rule", 1844, 1844 * 3, 0),
            ("tap drills collected", 332, 332, 332 * 2),
            ("STI grades", 91, 91 * 3, 0),
            ("grade A", 1762, 1762, 1762 * 2),
            ("grades B and C", 323, 0, 323 * 3),
        ]
    );
    let compared: usize = counts.iter().map(|(_, c, _)| c.cells).sum();
    let named: usize = counts.iter().map(|(_, _, n)| n).sum();
    assert_eq!((compared, named), (57_947, 5_157));
    assert_eq!(compared + named, ROWS * COLUMNS);
}

/// The catalogue's grade A is exactly the threads the library gives class limits for: the rows whose
/// `class_limits_in` names a file, the threads whose `classes()` is not empty, the threads whose standing is
/// `Standard`. Every other row is graded B or C, with the counts pinned.
#[test]
fn grade_a_is_exactly_the_threads_with_class_limits() {
    let table = read_csv(FILE);
    let mut grades: HashMap<String, usize> = HashMap::new();
    for r in &table.records {
        let grade = table.cell(r, "grade");
        let t = catalogue::find(table.cell(r, "designation")).unwrap();
        let a = grade == "A";
        assert_eq!(
            a,
            !table.cell(r, "class_limits_in").is_empty(),
            "{}",
            key(&table, r)
        );
        assert_eq!(a, !t.classes().is_empty(), "{}", key(&table, r));
        assert_eq!(a, t.standing() == Standing::Standard, "{}", key(&table, r));
        if !a {
            assert!(grade == "B" || grade == "C", "{}", key(&table, r));
        }
        *grades.entry(grade.to_string()).or_insert(0) += 1;
    }
    assert_eq!(grades.get("A"), Some(&1814));
    assert_eq!(grades.get("B"), Some(&297));
    assert_eq!(grades.get("C"), Some(&65));
    // The families that say why they rest on publishers.
    for (d, family) in [
        ("Rd 40 x 1/6", knuckle::STANDING),
        ("PG 7", pg::STANDING),
        ("Sq 22x5", square::STANDING),
    ] {
        assert_eq!(
            catalogue::find(d).unwrap().standing(),
            Standing::Publishers(Some(family)),
            "{d}"
        );
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The public view against the file
// ---------------------------------------------------------------------------------------------------------------

/// What the public dimensions give for a column of the catalogue, in millimetres.
fn public_mm(d: &catalogue::Dimensions<Length>, column: &str) -> Option<f64> {
    let mm = |x: Option<Length>| x.map(Length::mm);
    match column {
        "major_diameter_mm" => Some(d.major.mm()),
        "pitch_mm" => Some(d.pitch.mm()),
        "pitch_diameter_mm" => mm(d.pitch_diameter),
        "minor_diameter_internal_mm" | "minor_diameter_mm" => mm(d.minor_internal),
        "root_diameter_external_mm" => mm(d.root_external),
        "major_diameter_internal_mm" => mm(d.major_internal),
        "thread_depth_mm" | "thread_height_mm" => mm(d.thread_height),
        "crest_clearance_mm" => mm(d.crest_clearance),
        "root_radius_external_min_mm" => d.root_radius.map(|r| r.0.mm()),
        "root_radius_external_max_mm" => d.root_radius.map(|r| r.1.mm()),
        "pitch_diameter_at_small_end_E0_mm" => mm(d.pitch_diameter_at_small_end),
        "effective_thread_length_L2_mm" => mm(d.effective_thread_length),
        _ => None,
    }
}

/// The catalogue's millimetre columns.
const MM_COLUMNS: [&str; 15] = [
    "major_diameter_mm",
    "pitch_mm",
    "pitch_diameter_mm",
    "minor_diameter_internal_mm",
    "root_diameter_external_mm",
    "minor_diameter_mm",
    "major_diameter_internal_mm",
    "thread_depth_mm",
    "crest_clearance_mm",
    "root_radius_external_min_mm",
    "root_radius_external_max_mm",
    "pitch_diameter_at_small_end_E0_mm",
    "effective_thread_length_L2_mm",
    "thread_height_mm",
    "tpi",
];

/// The cells of the file the public dimensions do not give, by item and column, with the reason.
const NOT_GIVEN: [(&str, &str, &str); 2] = [
    ("STI, inch", "root_diameter_external_mm", STI_ROOT),
    ("STI, metric", "root_diameter_external_mm", STI_ROOT),
];

const STI_ROOT: &str = "the STI family gives the tapped hole's diameters only (sti::Basic); the catalogue applies the 60 degree root formula d - 1.226869 P to the hole's major diameter, for an external thread no STI source defines";

/// For every row of the catalogue: [`catalogue::find`] of its designation gives the thread that [`catalogue::all`]
/// has at the row's position, with the row's item, and the thread's public dimensions in millimetres agree with
/// the row's numbers. `tpi` must be equal; every other number agrees within the tolerance of its column, and the
/// largest difference of each column and the number of rows that differ at all are pinned:
///
/// - the file rounds every diameter to four places: up to 5e-5 mm;
/// - it computes inch diameters from a pitch the collection stored to four or five places of a millimetre
///   (`unified::oracle::catalogue_pitch_places`), so 0.649519 to 1.226869 times up to 5e-5 more;
/// - for G and R it computes h = 0.640327 P from the pitch and rounds, where the standard (the library) prints h to
///   0.001 mm: up to 5e-4 on the height and the pitch diameter, twice that on the minor diameter;
/// - for NPT and NPTF the library's E0 and L2 are the handbook's five- and four-place inch values, the file's are
///   worked in millimetres from the stored pitch;
/// - for STI inch the file's major diameter is the tapped hole's smallest major diameter (class 2B, printed to
///   four places of an inch), the library's the basic one.
#[test]
fn public_view_against_the_file() {
    let table = read_csv(FILE);
    let all = catalogue::all();
    assert_eq!(all.len(), ROWS + crate::camera_filter::SIZES.len());
    let mut worst: HashMap<&str, (f64, usize, String)> = HashMap::new();
    let mut by_item: HashMap<(&str, &str), f64> = HashMap::new();
    let mut not_given = 0;
    for (i, r) in table.records.iter().enumerate() {
        let k = key(&table, r);
        let t =
            catalogue::find(table.cell(r, "designation")).unwrap_or_else(|e| panic!("{k}: {e}"));
        assert_eq!(all[i], t, "{k}: not at its position in all()");
        assert_eq!(t.item().name(), table.cell(r, "item"), "{k}");
        assert_eq!(t.group().name(), table.cell(r, "group"), "{k}");
        let d = t.dimensions_mm().unwrap();
        for c in MM_COLUMNS {
            let text = table.cell(r, c);
            if c == "tpi" {
                let want: Option<f64> = if text.is_empty() {
                    None
                } else {
                    Some(text.parse().unwrap())
                };
                assert_eq!(d.tpi, want, "{k}: tpi");
                continue;
            }
            if text.is_empty() {
                continue;
            }
            let want: f64 = text.parse().unwrap();
            let Some(got) = public_mm(&d, c) else {
                assert!(
                    NOT_GIVEN
                        .iter()
                        .any(|(item, col, _)| *item == t.item().name() && *col == c),
                    "{k}: {c} is in the file ({want}) but not in the public dimensions"
                );
                not_given += 1;
                continue;
            };
            if c == "minor_diameter_mm" {
                assert_eq!(
                    d.root_external, d.minor_internal,
                    "{k}: one minor diameter for both sides"
                );
            }
            let diff = (got - want).abs();
            let e = by_item.entry((t.item().name(), c)).or_insert(0.0_f64);
            *e = e.max(diff);
            let w = worst.entry(c).or_insert((0.0, 0, String::new()));
            if diff > 0.0 {
                w.1 += 1;
            }
            if diff > w.0 {
                *w = (diff, w.1, k.clone());
            }
        }
    }
    assert_eq!(not_given, 91, "the STI rows' external root");

    // Where the two must be equal: the item's numbers and the file's are the same arithmetic.
    let mut exact: Vec<(&str, &str)> = by_item
        .iter()
        .filter(|(_, d)| **d == 0.0)
        .map(|(k, _)| *k)
        .collect();
    exact.sort_unstable();
    let mut want_exact: Vec<(&str, &str)> = EXACT.to_vec();
    want_exact.sort_unstable();
    assert_eq!(exact, want_exact);

    // Elsewhere: the largest difference of each column (pinned), the rows that differ at all, and the bound.
    for (c, d, n, bound) in PINNED {
        let (got, count, at) = worst.get(c).cloned().unwrap_or((0.0, 0, String::new()));
        assert!(
            (got - d).abs() < 1e-12,
            "{c}: largest difference {got:e} at {at}, pinned {d:e}"
        );
        assert_eq!(count, n, "{c}: rows that differ");
        assert!(got <= bound, "{c}: {got:e} beyond the bound {bound:e}");
    }
    assert_eq!(worst.len(), PINNED.len());
}

/// The (item, column) pairs where the public millimetres and the catalogue's are the same number: the metric
/// standards' own diameters and pitches, the trapezoidal construction (whole micrometres), the Pg and BA rules,
/// the knuckle diameters the chart's rounding fixes, the metric buttress formulas.
const EXACT: [(&str, &str); 32] = [
    ("BA", "major_diameter_mm"),
    ("BA", "minor_diameter_mm"),
    ("BA", "pitch_diameter_mm"),
    ("BA", "pitch_mm"),
    ("BA", "thread_depth_mm"),
    ("BSPP (G)", "major_diameter_mm"),
    ("BSPT (R, Rp, Rc)", "major_diameter_mm"),
    ("Buttress, metric (DIN 513)", "major_diameter_mm"),
    ("Buttress, metric (DIN 513)", "minor_diameter_internal_mm"),
    ("Buttress, metric (DIN 513)", "pitch_diameter_mm"),
    ("Buttress, metric (DIN 513)", "pitch_mm"),
    ("ISO metric coarse (M)", "major_diameter_mm"),
    ("ISO metric coarse (M)", "pitch_mm"),
    ("ISO metric fine (M)", "major_diameter_mm"),
    ("ISO metric fine (M)", "pitch_mm"),
    ("Knuckle (Rd, DIN 405)", "major_diameter_mm"),
    ("Knuckle (Rd, DIN 405)", "minor_diameter_internal_mm"),
    ("MJ", "major_diameter_mm"),
    ("MJ", "pitch_mm"),
    ("Pg", "major_diameter_mm"),
    ("Pg", "minor_diameter_mm"),
    ("Pg", "pitch_diameter_mm"),
    ("STI, metric", "pitch_mm"),
    ("Square", "major_diameter_mm"),
    ("Square", "pitch_mm"),
    ("Trapezoidal (Tr)", "crest_clearance_mm"),
    ("Trapezoidal (Tr)", "major_diameter_internal_mm"),
    ("Trapezoidal (Tr)", "major_diameter_mm"),
    ("Trapezoidal (Tr)", "minor_diameter_internal_mm"),
    ("Trapezoidal (Tr)", "pitch_diameter_mm"),
    ("Trapezoidal (Tr)", "pitch_mm"),
    ("Trapezoidal (Tr)", "root_diameter_external_mm"),
];

/// See [`public_view_against_the_file`]: (column, the largest difference, the rows that differ at all, the bound
/// derived for it). The bounds, in millimetres: 5e-5 is the file's rounding to four places; 1.27e-3 is half a
/// ten-thousandth of an inch, the rounding of a four-place inch value; 1.27e-4 that of a five-place one.
///
/// - major: Whitworth's D printed to four places of an inch, 1.27e-3 + 5e-5; the STI hole's smallest major
///   diameter, three four-place inch roundings from the basic one (`sti::limits`), 3 x 1.27e-3 + 5e-5: 3.9e-3;
/// - pitch: the Pg pitch the collection stored to three places, 5e-4 (G's printed pitch 0.001 mm, against the
///   exact 25.4/n, is inside);
/// - pitch diameter: the STI hole as for the major diameter, 3.9e-3 (Whitworth: D and h each to four places of an
///   inch, 2 x 1.27e-3 + 5e-5);
/// - internal minor diameter: the STI hole, 3.9e-3 (elsewhere 5e-5 + 1.226869 x 5e-5 from a four-place stored
///   pitch);
/// - minor diameter: Whitworth's D - 2h, 3 x 1.27e-3 + 5e-5 = 3.86e-3;
/// - external root: 5e-5 + 1.226869 x 5e-5 = 1.12e-4;
/// - internal major, external root radius, thread height (NPT's 0.8 P): 5e-5 and a small part of a stored pitch's
///   rounding, 6e-5;
/// - thread depth: Whitworth's h to four places of an inch, 1.27e-3 + 5e-5;
/// - E0: the handbook's five places of an inch, 1.27e-4 + 5e-5; L2: four places, 1.27e-3 + 5e-5.
const PINNED: [(&str, f64, usize, f64); 14] = [
    ("crest_clearance_mm", 0.0, 0, 0.0),
    (
        "effective_thread_length_L2_mm",
        1.2599999999993727e-3,
        29,
        1.33e-3,
    ),
    (
        "major_diameter_internal_mm",
        4.466666666758101e-5,
        263,
        6e-5,
    ),
    ("major_diameter_mm", 1.3199999999997658e-3, 518, 3.9e-3),
    (
        "minor_diameter_internal_mm",
        1.2373800000009538e-3,
        1353,
        3.9e-3,
    ),
    ("minor_diameter_mm", 3.3799999999997166e-3, 126, 3.9e-3),
    (
        "pitch_diameter_at_small_end_E0_mm",
        1.5200000001414082e-4,
        33,
        1.8e-4,
    ),
    ("pitch_diameter_mm", 2.2999999999995246e-3, 1536, 3.9e-3),
    ("pitch_mm", 5.00000000000167e-4, 659, 5.0001e-4),
    (
        "root_diameter_external_mm",
        9.391111111511918e-5,
        1551,
        1.15e-4,
    ),
    (
        "root_radius_external_max_mm",
        4.999999999999449e-5,
        299,
        6e-5,
    ),
    (
        "root_radius_external_min_mm",
        4.999999999999449e-5,
        300,
        6e-5,
    ),
    ("thread_depth_mm", 1.2999999999996348e-3, 103, 1.33e-3),
    ("thread_height_mm", 4.347826086958939e-5, 20, 6e-5),
];

/// Every thread converts to its family's thread and back, and is found by its item and numbers.
#[test]
fn conversions_and_find_by_numbers() {
    let mut by_family: HashMap<Family, usize> = HashMap::new();
    for t in catalogue::all() {
        let f: FamilyThread = t.into();
        assert_eq!(f, t.family_thread());
        assert_eq!(f.family(), t.family());
        assert_eq!(t.item().family(), t.family());
        assert_eq!(Thread::try_from(f).unwrap(), t);
        *by_family.entry(t.family()).or_insert(0) += 1;
        let back = match f {
            FamilyThread::Acme(x) => Thread::try_from(x)
                .ok()
                .filter(|_| acme::Thread::try_from(t) == Ok(x)),
            FamilyThread::Buttress(x) => Thread::try_from(x)
                .ok()
                .filter(|_| buttress::Thread::try_from(t) == Ok(x)),
            FamilyThread::CameraFilter(x) => Thread::try_from(x)
                .ok()
                .filter(|_| crate::camera_filter::Thread::try_from(t) == Ok(x)),
            FamilyThread::Hose(x) => Thread::try_from(x)
                .ok()
                .filter(|_| hose::Thread::try_from(t) == Ok(x)),
            FamilyThread::Knuckle(x) => Thread::try_from(x)
                .ok()
                .filter(|_| knuckle::Thread::try_from(t) == Ok(x)),
            FamilyThread::Metric(x) => Thread::try_from(x)
                .ok()
                .filter(|_| metric::Thread::try_from(t) == Ok(x)),
            FamilyThread::Pg(x) => Thread::try_from(x)
                .ok()
                .filter(|_| pg::Thread::try_from(t) == Ok(x)),
            FamilyThread::Pipe(x) => Thread::try_from(x)
                .ok()
                .filter(|_| pipe::Thread::try_from(t) == Ok(x)),
            FamilyThread::Square(x) => Thread::try_from(x)
                .ok()
                .filter(|_| square::Thread::try_from(t) == Ok(x)),
            FamilyThread::Sti(x) => Thread::try_from(x)
                .ok()
                .filter(|_| sti::Thread::try_from(t) == Ok(x)),
            FamilyThread::Trapezoidal(x) => Thread::try_from(x)
                .ok()
                .filter(|_| trapezoidal::Thread::try_from(t) == Ok(x)),
            FamilyThread::Unified(x) => Thread::try_from(x)
                .ok()
                .filter(|_| unified::Thread::try_from(t) == Ok(x)),
            FamilyThread::Unj(x) => Thread::try_from(x)
                .ok()
                .filter(|_| unj::Thread::try_from(t) == Ok(x)),
            FamilyThread::Whitworth(x) => Thread::try_from(x)
                .ok()
                .filter(|_| whitworth::Thread::try_from(t) == Ok(x)),
            // The catalogue lists no custom thread and no size off its lists.
            FamilyThread::Custom(_) | FamilyThread::Special(_) => None,
        };
        assert_eq!(back, Some(t), "{t}");
        // A thread of another family is refused.
        if t.family() != Family::Unified {
            assert!(unified::Thread::try_from(t).is_err());
        }
        let d = t.dimensions().unwrap();
        let of = |x: f64| match d.unit() {
            Unit::Inch => Distance::Inch(Inches::new(x)),
            Unit::Millimetre => Distance::Millimetre(Length::from_mm(x)),
        };
        let pitch = if t.item().counts_tpi() {
            Pitch::Tpi(d.tpi().unwrap())
        } else {
            Pitch::Length(of(d.pitch_value()))
        };
        assert_eq!(t.item().find(of(d.major_value()), pitch), Ok(t), "{t}");
        assert_eq!(d.tpi().is_some(), t.item().counts_tpi(), "{t}");
        assert_eq!(t.unit(), d.unit());
    }
    let mut counts: Vec<(Family, usize)> = by_family.into_iter().collect();
    counts.sort();
    assert_eq!(
        counts,
        vec![
            (Family::Acme, 46),
            (Family::Buttress, 411),
            (Family::CameraFilter, 28),
            (Family::Hose, 10),
            (Family::Knuckle, 62),
            (Family::Metric, 431),
            (Family::Pg, 10),
            (Family::Pipe, 108),
            (Family::Square, 22),
            (Family::Sti, 91),
            (Family::Trapezoidal, 185),
            (Family::Unified, 487),
            (Family::Unj, 221),
            (Family::Whitworth, 92),
        ]
    );
    // Threads the families know and the catalogue does not list.
    let outside: [FamilyThread; 6] = [
        FamilyThread::Acme(acme::Series::SanitaryFitting.threads()[0]),
        FamilyThread::Hose(hose::Series::Nh.threads()[0]),
        FamilyThread::Pipe(pipe::Series::Rp.threads()[0]),
        FamilyThread::Pipe(pipe::Series::Npsc.threads()[0]),
        FamilyThread::Knuckle(knuckle::Thread::new(14).unwrap()),
        FamilyThread::Knuckle(knuckle::Thread::new(135).unwrap()),
    ];
    for f in outside {
        assert!(Thread::try_from(f).is_err(), "{f:?}");
    }
    assert!(catalogue::find("Rd 14 x 1/8").is_err());
    // Rp stands in the item BSPT (R, Rp, Rc), which lists the R thread of each size: `find` reads it, unlisted.
    let rp = catalogue::find("Rp 1/2").unwrap();
    assert_eq!((rp.item(), rp.is_listed()), (Item::BsptR, false));
}

/// Every class a thread offers gives its limits (or, for a taper pipe thread, its taper tolerances), equal to the
/// family's own; a class the thread does not offer is refused. The numbers of classes are pinned.
#[test]
fn every_offered_class_gives_its_limits() {
    let (mut limits, mut tapers) = (0, 0);
    for t in catalogue::all() {
        let classes = t.classes();
        for c in &classes {
            let shown = if c.name() == c.side().as_csv() {
                c.name()
            } else {
                format!("{} {}", c.name(), c.side())
            };
            assert_eq!(c.to_string(), shown);
            if t.form().taper.is_some() {
                assert!(t.limits(*c).is_err());
                t.taper(*c).unwrap();
                tapers += 1;
            } else {
                let l = t.limits(*c).unwrap();
                assert_eq!((l.class, l.side), (*c, c.side()));
                assert_eq!(l.limits_mm, l.limits.to_mm_as_written().unwrap());
                assert!(t.taper(*c).is_err());
                limits += 1;
            }
        }
        // A class of another thread is refused.
        for other in [
            Class::Unified(unified::Class::A2),
            Class::Metric(metric::Class::from_name("6g").unwrap()),
        ] {
            if !classes.contains(&other) {
                assert!(t.limits(other).is_err());
                assert!(t.taper(other).is_err());
            }
        }
    }
    assert_eq!((limits, tapers), (15_280, 87));
}

/// The rows of every limits file through the catalogue: `catalogue::find` finds the row's thread, the thread
/// offers the row's class (by name and side; a row with no class names the one class of its side), and
/// `limits(class)` equals the family's own result exactly (for a taper pipe thread `taper(class)` equals the pipe
/// family's). The rows of threads the catalogue does not list are named by file, with the reason, and counted.
#[test]
fn every_limits_file_through_the_catalogue() {
    // (file, rows through the catalogue, rows of threads the catalogue does not list, the file's series of those
    // rows, why the catalogue does not list them).
    let files: [(&str, usize, usize, &[&str], &str); 13] = [
        (
            "all/limits-acme.csv",
            374,
            12,
            &["sanitary_fitting"],
            "the dairy sanitary fitting threads (acme::Series::SanitaryFitting): the catalogue's items Acme and Stub Acme do not take them",
        ),
        // 3/4-20 BUTT, a publisher's pair off the handbook's preferred series (buttress::oracle::COLLECTED_INCH),
        // which the catalogue does not list: `find` reads it in the item `Buttress, inch (ANSI B1.9)`, whose rules
        // give its limits.
        ("all/limits-buttress.csv", 1428, 0, &[], ""),
        (
            "all/limits-hose.csv",
            12,
            24,
            &["garden_hose_nh", "nh_nst_fire_hose", "other_nh"],
            "the NH and NST hose threads: the catalogue's item NPSH takes the NPSH threads only",
        ),
        ("all/limits-metric.csv", 9298, 0, &[], ""),
        ("all/limits-pipe-g.csv", 72, 0, &[], ""),
        ("all/limits-pipe-npt.csv", 72, 0, &[], ""),
        (
            "all/limits-pipe-r.csv",
            15,
            30,
            &["taper_r"],
            "the internal threads Rc and Rp of each size (column thread): the catalogue's item BSPT (R, Rp, Rc) lists the R thread of each size only",
        ),
        (
            "all/limits-pipe-straight.csv",
            66,
            27,
            &["npsc", "npsf", "npsi"],
            "the internal straight pipe threads NPSC, NPSF and NPSI: no catalogue item takes them",
        ),
        ("all/limits-sti.csv", 104, 0, &[], ""),
        ("all/limits-trapezoidal.csv", 520, 0, &[], ""),
        ("all/limits-unified.csv", 2024, 0, &[], ""),
        ("all/limits-unj.csv", 442, 0, &[], ""),
        ("all/limits-whitworth.csv", 328, 0, &[], ""),
    ];
    // The thread and the classes of each designation, worked out once (a metric thread's classes are those whose
    // limits the tables give).
    let mut seen: HashMap<String, Option<(Thread, Vec<Class>)>> = HashMap::new();
    for (file, want_in, want_out, outside_series, why) in files {
        let table = read_csv(file);
        let (mut inside, mut outside) = (0, 0);
        for r in &table.records {
            let des = table.cell(r, "designation");
            let side = match table.cell(r, "side") {
                "external" => Side::External,
                "internal" => Side::Internal,
                s => panic!("{file}: {des}: side {s}"),
            };
            let pipe_r = file.ends_with("pipe-r.csv");
            let entry = seen
                .entry(des.to_string())
                .or_insert_with(|| catalogue::find(des).ok().map(|t| (t, t.classes())))
                .clone();
            let found = entry.filter(|_| !pipe_r || table.cell(r, "thread") == des);
            let Some((t, classes)) = found else {
                assert!(
                    outside_series.contains(&table.cell(r, "series")),
                    "{file}: {des} is not in the catalogue"
                );
                outside += 1;
                continue;
            };
            let class_name = if pipe_r { "" } else { table.cell(r, "class") };
            let on_side: Vec<Class> = classes.into_iter().filter(|c| c.side() == side).collect();
            let class = if class_name.is_empty() {
                assert_eq!(
                    on_side.len(),
                    1,
                    "{file}: {des}: one class on the {side} side"
                );
                on_side[0]
            } else {
                *on_side
                    .iter()
                    .find(|c| c.name() == class_name)
                    .unwrap_or_else(|| panic!("{file}: {des}: {class_name}"))
            };
            if t.form().taper.is_some() {
                let p = pipe::Thread::try_from(t).unwrap();
                let Class::Pipe(pc) = class else {
                    panic!("{file}: {des}: not a pipe class")
                };
                assert_eq!(
                    t.taper(class).unwrap(),
                    p.taper(pc).unwrap(),
                    "{file}: {des}"
                );
            } else {
                assert_eq!(
                    t.limits(class).unwrap().limits,
                    family_limits(t, class),
                    "{file}: {des} {class}"
                );
            }
            inside += 1;
        }
        assert_eq!((inside, outside), (want_in, want_out), "{file} ({why})");
    }
}

/// The family's own limits of a catalogue thread in a class, through the family's API.
fn family_limits(t: Thread, class: Class) -> catalogue::MeasuredLimits {
    use catalogue::MeasuredLimits::{Inch, Millimetre};
    match (t.family_thread(), class) {
        (FamilyThread::Acme(x), Class::Acme(c, s)) => Inch(x.limits(c, s).unwrap().limits),
        (FamilyThread::Buttress(x), Class::Buttress(c, s)) => Inch(x.limits(c, s).unwrap().limits),
        (FamilyThread::Hose(x), Class::Hose(c)) => Inch(x.limits(c).unwrap().limits),
        (FamilyThread::Metric(x), Class::Metric(c)) => Millimetre(x.limits(c).unwrap().limits),
        (FamilyThread::Pipe(x), Class::Pipe(c)) => match x.limits(c).unwrap() {
            pipe::ThreadLimits::Iso(l) => Millimetre(l.limits),
            pipe::ThreadLimits::American(l) => Inch(l.limits),
        },
        (FamilyThread::Sti(x), Class::Sti(c)) => Inch(x.limits(c).unwrap().limits),
        (FamilyThread::Trapezoidal(x), Class::Trapezoidal(c)) => {
            Millimetre(x.limits(c).unwrap().limits)
        }
        (FamilyThread::Unified(x), Class::Unified(c)) => Inch(x.limits(c).unwrap().limits),
        (FamilyThread::Unj(x), Class::Unj(c)) => Inch(x.limits(c).unwrap().limits),
        (FamilyThread::Whitworth(x), Class::Whitworth(c)) => Inch(x.limits(c).unwrap().limits),
        other => panic!("{t}: no family limits for {other:?}"),
    }
}

/// The public tap drills against the catalogue's tap drill columns: a row whose `tap_drills_in` names the ISO file
/// has an ISO 2306 drill, one that names the handbook's file a handbook drill, and no other row has either; a row
/// whose drill is ISO 2306's (`tap_drill_from`) has that drill, and the Pg rows the Pg rule's drill. Counts pinned.
#[test]
fn tap_drills_against_the_file() {
    let table = read_csv(FILE);
    let (mut iso, mut handbook, mut pg_rule, mut none) = (0, 0, 0, 0);
    for r in &table.records {
        let k = key(&table, r);
        let t = catalogue::find(table.cell(r, "designation")).unwrap();
        let drills = t.tap_drill().unwrap();
        let in_files = table.cell(r, "tap_drills_in");
        let is_iso = |d: &&catalogue::TapDrill| matches!(d.from, TapDrillFrom::Table(s) if s.iso_table().is_some());
        let is_handbook =
            |d: &&catalogue::TapDrill| d.from == TapDrillFrom::Table(tap_drills::Series::Handbook);
        assert_eq!(
            drills.iter().any(|d| is_iso(&d)),
            in_files.contains(tap_drills::oracle::ISO_FILE),
            "{k}"
        );
        assert_eq!(
            drills.iter().any(|d| is_handbook(&d)),
            in_files.contains(tap_drills::oracle::UNIFIED_FILE),
            "{k}"
        );
        if table.cell(r, "tap_drill_from") == tap_drills::oracle::FROM_ISO {
            let want: f64 = table.cell(r, "tap_drill_mm").parse().unwrap();
            assert!(
                drills.iter().any(|d| is_iso(&d) && d.diameter.mm() == want),
                "{k}"
            );
        }
        if t.item() == Item::Pg {
            let want: f64 = table.cell(r, "tap_drill_mm").parse().unwrap();
            assert_eq!(drills.len(), 1);
            assert_eq!(
                (
                    drills[0].from,
                    drills[0].diameter.mm(),
                    drills[0].drill.is_none()
                ),
                (TapDrillFrom::PgRule, want, true)
            );
            pg_rule += 1;
        }
        iso += usize::from(drills.iter().any(|d| is_iso(&d)));
        handbook += usize::from(drills.iter().any(|d| is_handbook(&d)));
        none += usize::from(drills.is_empty());
    }
    assert_eq!((iso, handbook, pg_rule, none), (198, 247, 10, 1770));
}

// ---------------------------------------------------------------------------------------------------------------
// Forms
// ---------------------------------------------------------------------------------------------------------------

fn round(x: f64, places: i32) -> f64 {
    let s = fmath::powi(10f64, places);
    (x * s).round() / s
}

/// The height of a symmetric V of this included angle, per unit pitch: 1 / (2 tan(angle / 2)).
fn sharp_v(included: f64) -> f64 {
    0.5 / fmath::tan((included / 2.0).to_radians())
}

/// The height left of a symmetric V rounded at crest and root by a radius r (per unit pitch): H less twice the
/// distance from the sharp apex to the arc, r / sin(half angle) - r.
fn rounded_v(included: f64, r: f64) -> f64 {
    let half = (included / 2.0).to_radians();
    sharp_v(included) - 2.0 * (r / fmath::sin(half) - r)
}

/// Each item's form, and each angle tied to a depth constant of its family that follows from it by geometry, to
/// the constant's printed places. The item `Custom` has the form of a symmetric 60 degree V (`Custom 10x1.5x60`;
/// each custom thread its own profile's, `threads/tests/custom.rs`).
#[test]
fn forms_and_their_angles() {
    let mut profiles: HashMap<Profile, usize> = HashMap::new();
    for item in Item::ALL {
        *profiles.entry(item.form().profile).or_insert(0) += 1;
    }
    let angle = |i: Item| i.form().included_angle();
    for i in [
        Item::IsoMetricCoarse,
        Item::Unc,
        Item::Unj,
        Item::Mj,
        Item::Npt,
        Item::Npsm,
        Item::Npsh,
        Item::StiInch,
        Item::Custom,
    ] {
        assert_eq!(angle(i), Some(60.0), "{i}");
        assert_eq!(i.form().flanks, Some((30.0, 30.0)), "{i}");
    }
    for i in [
        Item::WhitworthBsw,
        Item::WhitworthBsf,
        Item::BsppG,
        Item::BsptR,
    ] {
        assert_eq!(angle(i), Some(55.0), "{i}");
    }
    assert_eq!(angle(Item::Ba), Some(47.5));
    assert_eq!(angle(Item::Acme), Some(29.0));
    assert_eq!(angle(Item::StubAcme), Some(29.0));
    assert_eq!(angle(Item::Trapezoidal), Some(30.0));
    assert_eq!(Item::ButtressInch.form().flanks, Some((7.0, 45.0)));
    assert_eq!(Item::ButtressMetric.form().flanks, Some((3.0, 30.0)));
    assert_eq!(angle(Item::Knuckle), Some(30.0));
    assert_eq!(angle(Item::Pg), Some(80.0));
    assert_eq!(Item::Square.form().flanks, None);
    assert_eq!(Item::Square.form().profile, Profile::Square);
    for i in Item::ALL {
        let taper = matches!(i, Item::Npt | Item::Nptf | Item::BsptR);
        assert_eq!(i.form().taper, taper.then_some(0.0625), "{i}");
    }
    assert_eq!(
        pipe::american::TAPER_BASIC_IN_PER_FT / 12.0,
        catalogue::pipe_taper()
    );

    // 60 degrees: the basic pitch-diameter offset 0.649519 = 3/4 H and H = 0.866025 (unified, metric, UNJ, STI, the
    // hose and the American pipe threads).
    let h60 = sharp_v(60.0);
    assert_eq!(round(h60, 6), 0.866025);
    assert_eq!(round(h60, 6), pipe::american::H_MILLIONTHS as f64 / 1e6);
    for k in [
        unified::K_PITCH,
        metric::K_PITCH,
        unj::K_PITCH,
        sti::STI_RULE.1,
    ] {
        assert_eq!(round(0.75 * h60, 6), k);
    }
    assert_eq!(
        round(0.75 * h60, 6),
        hose::HEIGHT_FACTOR_MILLIONTHS as f64 / 1e6
    );
    assert_eq!(round(1.25 * h60, 6), unified::K_MINOR_INTERNAL);
    assert_eq!(round(1.5 * h60, 6), sti::STI_RULE.0);
    // 55 degrees: the Whitworth depth 0.640327 = 2/3 H (whitworth, G and R).
    let h55 = sharp_v(55.0);
    assert_eq!(round(2.0 / 3.0 * h55, 6), whitworth::DEPTH_FACTOR);
    assert_eq!(
        round(2.0 / 3.0 * h55, 6),
        pipe::iso::H_FACTOR_MILLIONTHS as f64 / 1e6
    );
    // 47.5 degrees with the radius 2/11 p: the BA depth 0.6, to its one place.
    let (n, d) = catalogue::BA_RADIUS;
    assert_eq!(
        round(rounded_v(47.5, f64::from(n) / f64::from(d)), 1),
        whitworth::BA_RULE.depth_factor
    );
    // 80 degrees with the radius 0.107 P: the Pg depth 0.477 (rule_noformula: "the geometric 0.476952 P (an 80
    // degree form with r = 0.107 P)").
    let pg_depth = rounded_v(80.0, f64::from(pg::RADIUS_FACTOR) / 1000.0);
    assert_eq!(round(pg_depth, 6), 0.476952);
    assert_eq!(round(pg_depth, 3), f64::from(pg::DEPTH_FACTOR) / 1000.0);
    // 7 and 45 degrees: the sharp V height of the inch buttress 1 / (tan 7 + tan 45) = 0.89064.
    let h_buttress = 1.0 / (fmath::tan(7f64.to_radians()) + fmath::tan(45f64.to_radians()));
    assert_eq!(round(h_buttress, 5), buttress::SHARP_V_HEIGHT);
    let mut p: Vec<(&str, usize)> = profiles.into_iter().map(|(k, v)| (k.name(), v)).collect();
    p.sort_unstable();
    assert_eq!(
        p,
        vec![
            ("V", 18),
            ("buttress", 2),
            ("round", 1),
            ("rounded V", 6),
            ("square", 1),
            ("trapezoidal", 3)
        ]
    );
}

// ---------------------------------------------------------------------------------------------------------------
// Hostile input
// ---------------------------------------------------------------------------------------------------------------

/// Every public function of the catalogue takes hostile text and numbers without a panic, and no long text is
/// read at all.
#[test]
fn hostile_input() {
    let long_a = "M".repeat(100_000);
    let long_b = format!("{}1/4-20 UNC", " ".repeat(1_000_000));
    let long_c = "1/".repeat(50_000);
    let mut texts: Vec<String> = HOSTILE_TEXT.iter().map(|s| (*s).to_string()).collect();
    texts.extend([
        long_a,
        long_b,
        long_c,
        "M8x1.25".repeat(10),
        "\u{1F600}".repeat(16),
    ]);
    for n in HOSTILE_U64 {
        texts.push(n.to_string());
        texts.push(format!("M{n}"));
        texts.push(format!("{n}-20 UNC"));
    }
    for s in &texts {
        if let Ok(t) = catalogue::find(s) {
            assert!(s.len() <= catalogue::MAX_DESIGNATION_BYTES);
            assert!(t.dimensions().is_ok());
        }
        let _ = Item::from_name(s);
        let _ = Group::from_name(s);
        let _ = oracle::readings_of(s);
    }
    for t in [
        catalogue::find("M8").unwrap(),
        catalogue::find("1/4-20 UNC").unwrap(),
    ] {
        let _ = (
            t.designation(),
            t.form(),
            t.standing(),
            t.dimensions(),
            t.dimensions_mm(),
            t.tap_drill(),
        );
    }
    for item in Item::ALL {
        for &a in &HOSTILE_F64 {
            for &b in &HOSTILE_F64 {
                for pitch in [Pitch::Length(dm(b)), Pitch::Tpi(b)] {
                    if let Ok(t) = item.find(dm(a), pitch) {
                        assert_eq!(t.item(), item);
                    }
                }
            }
        }
    }
}

/// The bounds of `Item::find` and `find`: each number is accepted from just above 0 up to 100 000 (then it is no
/// thread, `NotFound`) and refused beyond with `OutOfRange`; the numbers must agree within `FIND_TOLERANCE` (a
/// millionth) and not more; a designation is read up to `MAX_DESIGNATION_BYTES` (64) bytes and not beyond.
#[test]
fn the_bounds_of_find() {
    let not_found =
        |r: crate::Result<Thread>| matches!(failure(&r), Some(ThreadError::NotFound { .. }));
    let out =
        |r: crate::Result<Thread>| matches!(failure(&r), Some(ThreadError::OutOfRange { .. }));
    let m = Item::IsoMetricCoarse;
    let u = Item::Unc;
    for x in [100_000.0, 1e-9] {
        assert!(not_found(m.find(dm(x), Pitch::Length(dm(1.25)))), "{x}");
        assert!(not_found(m.find(dm(8.0), Pitch::Length(dm(x)))), "{x}");
        assert!(not_found(u.find(di(0.25), Pitch::Tpi(x))), "{x}");
    }
    for x in [100_000.000_001, 0.0, -1e-9] {
        assert!(out(m.find(dm(x), Pitch::Length(dm(1.25)))), "{x}");
        assert!(out(m.find(dm(8.0), Pitch::Length(dm(x)))), "{x}");
        assert!(out(u.find(di(0.25), Pitch::Tpi(x))), "{x}");
    }
    assert_eq!(catalogue::FIND_TOLERANCE, 1e-6);
    let m8 = catalogue::find("M8").unwrap();
    for e in [0.0, 0.9e-6, -0.9e-6] {
        assert_eq!(
            m.find(dm(8.0 + e), Pitch::Length(dm(1.25))).unwrap(),
            m8,
            "{e}"
        );
        assert_eq!(
            m.find(dm(8.0), Pitch::Length(dm(1.25 + e))).unwrap(),
            m8,
            "{e}"
        );
    }
    for e in [1.1e-6, -1.1e-6] {
        assert!(
            not_found(m.find(dm(8.0 + e), Pitch::Length(dm(1.25)))),
            "{e}"
        );
        assert!(
            not_found(m.find(dm(8.0), Pitch::Length(dm(1.25 + e)))),
            "{e}"
        );
        assert!(not_found(u.find(di(0.25), Pitch::Tpi(20.0 + e))), "{e}");
    }
    assert_eq!(catalogue::MAX_DESIGNATION_BYTES, 64);
    let padded = |n: usize| format!("M8{}", " ".repeat(n - 2));
    assert_eq!(padded(64).len(), 64);
    assert_eq!(catalogue::find(&padded(64)).unwrap(), m8);
    assert!(not_found(catalogue::find(&padded(65))));
}

// ---------------------------------------------------------------------------------------------------------------
// Reading the tools' designations
// ---------------------------------------------------------------------------------------------------------------

/// Whether two numbers agree within `tolerance`.
fn near(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance
}
// ---------------------------------------------------------------------------------------------------------------

/// Each item's facts are its threads': its unit is each thread's, its kind of profile each listed thread's, and it
/// makes threads on the sides its sizes are made on (`Item::threads_on`): ISO 7-1's series both, its R threads
/// outside and the Rc and Rp threads of its sizes inside; the STI inch threads, the tapped holes of MS33537E in
/// classes 2B and 3B, inside alone; every other item both, a size with no class made both ways. The families of
/// series are ISO 261's two series and ASME B1.1's five, and ISO 4753 gives the chamfered tip of ISO 261's alone.
#[test]
fn an_items_facts_are_its_threads() {
    for item in Item::ALL {
        for t in item.threads() {
            assert_eq!(t.unit(), item.unit(), "{t}");
            assert_eq!(t.form().profile, item.form().profile, "{t}");
        }
        let sides = item.sides();
        if item != Item::Custom {
            let made = |side: Side| !item.threads_on(side).is_empty();
            assert_eq!(
                (sides.external, sides.internal),
                (made(Side::External), made(Side::Internal)),
                "{item}"
            );
        }
        let inside_alone = item == Item::StiInch;
        assert_eq!(
            (sides.external, sides.internal),
            (!inside_alone, true),
            "{item}"
        );
        let iso_metric = matches!(
            item,
            Item::IsoMetricCoarse | Item::IsoMetricFine | Item::CameraFilter
        );
        let tip = iso_metric.then_some(catalogue::Tip::Iso4753);
        assert_eq!(item.tip(), tip, "{item}");
    }
    assert_eq!(
        catalogue::SeriesFamily::IsoMetric.items(),
        [
            Item::IsoMetricCoarse,
            Item::IsoMetricFine,
            Item::CameraFilter
        ]
    );
    assert_eq!(
        catalogue::SeriesFamily::Unified.items(),
        [
            Item::Unc,
            Item::Unf,
            Item::Unef,
            Item::UnConstantPitch,
            Item::Uns
        ]
    );
    let in_a_family = Item::ALL
        .into_iter()
        .filter(|i| i.series_family().is_some())
        .count();
    assert_eq!(in_a_family, 8);
    assert_eq!(
        (Item::Unc.unit(), Item::BsptR.unit(), Item::Custom.unit()),
        (Unit::Inch, Unit::Millimetre, Unit::Millimetre)
    );
    // The sizes `read` gives off an item's lists by its family's rule stand in the items that say they have them.
    for text in [
        "M8.5x1",
        "MJ7x0.9",
        "1/4-21 UNS",
        "Tr 25x5",
        "S25x5",
        "1-7 BUTT",
        "1 1/4-6 ACME",
        "1 1/4-6 stub acme",
    ] {
        let t = catalogue::find(text).unwrap();
        assert!(!t.is_listed() && t.item().off_list_sizes(), "{text}");
    }
    let off_list: Vec<Item> = Item::ALL
        .into_iter()
        .filter(|i| i.off_list_sizes())
        .collect();
    assert_eq!(
        off_list,
        [
            Item::IsoMetricCoarse,
            Item::IsoMetricFine,
            Item::Mj,
            Item::Uns,
            Item::Acme,
            Item::StubAcme,
            Item::Trapezoidal,
            Item::ButtressMetric,
            Item::ButtressInch
        ]
    );
}

/// ISO 7-1's sizes as each side takes them (ISO 7-1 table 1: 15 sizes, 1/16 to 6, each an external taper thread R
/// with its internal taper thread Rc and its internal parallel thread Rp): a shaft takes the R list the catalogue
/// has, a hole each size's Rc and then its Rp, 30 threads, each made inside alone and none listed. ISO metric,
/// unified and G sizes are made on both sides as listed; the STI inch threads in a hole alone.
#[test]
fn iso_7_1_sizes_on_each_side() {
    let shaft = Item::BsptR.designations_on(Side::External);
    let listed: Vec<String> = Item::BsptR
        .threads()
        .into_iter()
        .map(Thread::designation)
        .collect();
    assert_eq!(shaft, listed);
    assert_eq!(shaft.len(), 15);
    assert_eq!(
        (
            shaft.first().map(String::as_str),
            shaft.last().map(String::as_str)
        ),
        (Some("R 1/16"), Some("R 6"))
    );
    let hole = Item::BsptR.designations_on(Side::Internal);
    let mates: Vec<String> = shaft
        .iter()
        .flat_map(|r| {
            let size = r.strip_prefix("R ").unwrap();
            [format!("Rc {size}"), format!("Rp {size}")]
        })
        .collect();
    assert_eq!(hole, mates);
    assert_eq!(hole.len(), 30);
    for t in Item::BsptR.threads_on(Side::Internal) {
        assert!(t.takes_side(Side::Internal), "{t}");
        assert!(!t.takes_side(Side::External) && !t.is_listed(), "{t}");
    }
    for t in Item::BsptR.threads() {
        assert!(
            t.takes_side(Side::External) && !t.takes_side(Side::Internal),
            "{t}"
        );
    }
    for item in [Item::IsoMetricCoarse, Item::Unc, Item::BsppG] {
        let all: Vec<String> = item
            .threads()
            .into_iter()
            .map(Thread::designation)
            .collect();
        for side in [Side::External, Side::Internal] {
            assert_eq!(item.designations_on(side), all, "{item} {side}");
        }
    }
    assert!(Item::StiInch.designations_on(Side::External).is_empty());
    assert_eq!(
        Item::StiInch.designations_on(Side::Internal).len(),
        Item::StiInch.threads().len()
    );
    assert!(Item::Custom.designations_on(Side::Internal).is_empty());
}

/// Sizes by their numbers, millimetres. `size_of` finds the size an item lists (ISO 261: 8 x 1.25 is the coarse
/// series' M8, 8 x 1 the fine series' M8x1; ASME B1.1: 6.35 x 1.27 is 1/4-20 UNC), `sizes_at` the sizes at a
/// diameter from the coarsest pitch (ISO 261's fine pitches at 8 mm, 1 and 0.75), `largest_major` the largest
/// (ISO 261's coarse series ends at M68 and its fine series at M300; UNC at 4 in, 101.6 mm). `write_size` writes a
/// listed size's designation, else its family's spelling of a size off the lists: ISO metric `M<d>x<P>` (the
/// coarse series too, `M8.5x1` and `M8x1`), MJ, trapezoidal and metric buttress alike (`MJ7x0.9`, `Tr 25x5`,
/// `S25x5`), and an inch size of whole ten-thousandths of an inch and hundredths of a thread per inch as its family
/// writes it (`1/4-21 UNS`, `1 1/4-6 ACME`, `1-7 BUTT`); each reads back. A series that has its listed sizes alone
/// writes no other, and numbers that are no length are refused.
#[test]
fn sizes_by_their_numbers() {
    let name = |t: Option<Thread>| t.map(Thread::designation);
    let coarse = Item::IsoMetricCoarse;
    assert_eq!(
        name(coarse.size_of(mm(8.0), mm(1.25))).as_deref(),
        Some("M8")
    );
    assert_eq!(name(coarse.size_of(mm(8.0), mm(1.0))), None);
    let fine = name(Item::IsoMetricFine.size_of(mm(8.0), mm(1.0)));
    assert_eq!(fine.as_deref(), Some("M8x1"));
    let quarter = name(Item::Unc.size_of(mm(6.35), mm(1.27)));
    assert_eq!(quarter.as_deref(), Some("1/4-20 UNC"));
    assert_eq!(name(Item::Unc.size_of(mm(f64::NAN), mm(1.27))), None);
    let at = |item: Item, d: f64| -> Vec<String> {
        item.sizes_at(mm(d))
            .into_iter()
            .map(Thread::designation)
            .collect()
    };
    assert_eq!(at(Item::IsoMetricFine, 8.0), ["M8x1", "M8x0.75"]);
    assert_eq!(at(coarse, 8.0), ["M8"]);
    assert!(at(coarse, 8.5).is_empty() && at(coarse, f64::INFINITY).is_empty());
    assert_eq!(coarse.largest_major(), Some(mm(68.0)));
    assert_eq!(Item::IsoMetricFine.largest_major(), Some(mm(300.0)));
    let unc = Item::Unc.largest_major().unwrap().mm();
    assert!(near(unc, 4.0 * 25.4, 1e-9), "{unc}");
    assert_eq!(Item::Custom.largest_major(), None);
    for (item, d, p, written) in [
        (coarse, 8.0, 1.25, "M8"),
        (coarse, 8.5, 1.0, "M8.5x1"),
        (coarse, 8.0, 1.0, "M8x1"),
        (Item::IsoMetricFine, 8.0, 1.0, "M8x1"),
        (Item::IsoMetricFine, 8.0, 1.25, "M8x1.25"),
        (Item::Mj, 7.0, 0.9, "MJ7x0.9"),
        (Item::Trapezoidal, 25.0, 5.0, "Tr 25x5"),
        (Item::ButtressMetric, 25.0, 5.0, "S25x5"),
        (Item::Uns, 6.35, 25.4 / 21.0, "1/4-21 UNS"),
        (Item::Acme, 31.75, 25.4 / 6.0, "1 1/4-6 ACME"),
        (Item::ButtressInch, 25.4, 25.4 / 7.0, "1-7 BUTT"),
        (Item::BsppG, 20.955, 25.4 / 14.0, "G 1/2"),
    ] {
        let made = item.write_size(mm(d), mm(p));
        assert_eq!(made.as_deref(), Ok(written), "{item} {d} {p}");
        assert!(catalogue::find(written).is_ok(), "{written}");
    }
    for (item, d, p) in [
        (Item::Unc, 6.35, 25.4 / 21.0),
        (Item::BsppG, 21.0, 1.8),
        (Item::Custom, 10.0, 1.5),
        (Item::Uns, 6.0, 1.0),
    ] {
        let refused = item.write_size(mm(d), mm(p));
        let not_found = matches!(failure(&refused), Some(ThreadError::NotFound { .. }));
        assert!(not_found, "{item} {d} {p}: {refused:?}");
    }
    for (d, p) in [
        (f64::NAN, 1.0),
        (8.0, f64::INFINITY),
        (-1.0, 1.0),
        (8.0, 0.0),
        (8.0, 9.0),
        (1e9, 1.0),
    ] {
        let refused = coarse.write_size(mm(d), mm(p));
        let why = failure(&refused);
        let numbers = matches!(
            why,
            Some(ThreadError::NotFinite { .. } | ThreadError::OutOfRange { .. })
        );
        assert!(numbers, "{d} {p}: {refused:?}");
    }
}

/// A millimetre size off the lists is held to six decimals, whole nanometres, as a custom thread's numbers are:
/// `write_size` writes it so, and `read` reads the designation back as the size written, with four decimals (8.5001
/// mm) or six (a pitch a nanometre off ISO 261's coarse 1.25 mm, so no longer M8). Numbers that are no whole number
/// of nanometres are refused, naming the precision, not rounded: a seventh decimal, 25.4 / 21 mm. A size its
/// family's rule makes no thread of, which `read` refuses, is not written either (a trapezoidal pitch off ISO
/// 2902's list).
#[test]
fn a_size_off_the_lists_reads_back_as_written() {
    for (item, d, p, written) in [
        (Item::IsoMetricFine, 8.5001, 1.0, "M8.5001x1"),
        (Item::IsoMetricCoarse, 8.0, 1.25 + 1e-6, "M8x1.250001"),
        (Item::Mj, 7.0001, 0.9, "MJ7.0001x0.9"),
        (Item::Trapezoidal, 25.0001, 5.0, "Tr 25.0001x5"),
        (Item::ButtressMetric, 25.0001, 5.0, "S25.0001x5"),
    ] {
        let made = item.write_size(mm(d), mm(p));
        assert_eq!(made.as_deref(), Ok(written), "{item} {d} {p}");
        let back = catalogue::find(written).unwrap().dimensions_mm().unwrap();
        assert_eq!((back.major, back.pitch), (mm(d), mm(p)), "{written}");
    }
    for (item, d, p) in [
        (Item::IsoMetricFine, 8.0 + 1e-7, 1.0),
        (Item::IsoMetricFine, 8.0, 25.4 / 21.0),
        (Item::Mj, 7.5, 0.9 + 1e-7),
    ] {
        let refused = item.write_size(mm(d), mm(p));
        let precision = matches!(
            failure(&refused),
            Some(ThreadError::NotFound {
                what: crate::Sought::SizeToSixDecimals
            })
        );
        assert!(precision, "{item} {d} {p}: {refused:?}");
    }
    assert!(catalogue::read("Tr 25x4.3").is_err());
    let off_plan = Item::Trapezoidal.write_size(mm(25.0), mm(4.3));
    assert!(off_plan.is_err(), "{off_plan:?}");
}

/// The size a cylinder takes, by ISO 261, ISO 2306, ASME B1.1, the handbook's drills and ISO 7-1, the cases of the
/// Thread tool's automatic sizing with their values: a shaft by its major diameter (8 mm M8; 6.35 mm 1/4-20 UNC, and
/// among the coarse sizes M6; 10 mm 3/8-16 UNC; 20.955 mm R 1/2), a hole by its nominal (12 mm M12; 20.955 mm ISO
/// 7-1's Rc 1/2, its taper thread first), else by its drill (6.8 mm, ISO 2306's drill of M8; 5.1054 mm, the
/// handbook's No. 7 drill of 1/4-20 UNC; 18.4 mm Rc 1/2, the taper series' own internal thread of the size, though
/// ISO 2306's drill of the parallel Rp 1/2, 18.5 mm, is nearer), and by the drill alone under the old rule (12 mm:
/// ISO 2306 drills M14 at 12 mm). Past the coarse series' last size, M68, it goes on as ISO 261's sizes at their
/// coarsest pitch: a 100 mm shaft or hole takes M100x6, 150 mm M150x8, 75 mm M75x4 (ISO 261 lists no 75 x 6) and
/// 300 mm M300x8; at 69 mm M68 and M70x6 are both 1 mm off and the series' own size comes first. Past UNC's last
/// size, 4 in, the unified series go on alike: 5 in is 5-4 UN (ASME B1.1's 4UN series). Past M300, and for a
/// diameter that is no length, there is none, nor for the Custom series.
#[test]
fn the_size_a_cylinder_takes() {
    use catalogue::FitRule::{DrillOnly, Nominal};
    let pick = |item: Item, d: f64, side: Side, rule: catalogue::FitRule| {
        item.fit(mm(d), side, rule).map(Thread::designation)
    };
    let (shaft, hole) = (Side::External, Side::Internal);
    let coarse = Item::IsoMetricCoarse;
    for (item, d, side, rule, size) in [
        (coarse, 8.0, shaft, Nominal, "M8"),
        (coarse, 12.0, hole, Nominal, "M12"),
        (coarse, 12.0, hole, DrillOnly, "M14"),
        (coarse, 6.8, hole, Nominal, "M8"),
        (coarse, 6.35, shaft, Nominal, "M6"),
        (Item::Unc, 6.35, shaft, Nominal, "1/4-20 UNC"),
        (Item::Unc, 0.201 * 25.4, hole, Nominal, "1/4-20 UNC"),
        (Item::Unc, 10.0, shaft, Nominal, "3/8-16 UNC"),
        (Item::BsptR, 20.955, shaft, Nominal, "R 1/2"),
        (Item::BsptR, 20.955, hole, Nominal, "Rc 1/2"),
        (Item::BsptR, 18.4, hole, Nominal, "Rc 1/2"),
        (coarse, 100.0, shaft, Nominal, "M100x6"),
        (coarse, 100.0, hole, Nominal, "M100x6"),
        (coarse, 150.0, shaft, Nominal, "M150x8"),
        (coarse, 75.0, shaft, Nominal, "M75x4"),
        (coarse, 300.0, shaft, Nominal, "M300x8"),
        (coarse, 69.0, shaft, Nominal, "M68"),
        (Item::Unc, 127.0, shaft, Nominal, "5-4 UN"),
    ] {
        let found = pick(item, d, side, rule);
        assert_eq!(found.as_deref(), Some(size), "{item} {d} {side}");
    }
    for (item, d) in [
        (coarse, 301.0),
        (coarse, 1e5),
        (Item::Custom, 10.0),
        (Item::Custom, 8.4),
    ] {
        for side in [shaft, hole] {
            assert_eq!(pick(item, d, side, Nominal), None, "{item} {d} {side}");
        }
    }
    for bad in [0.0, -3.0, f64::NAN, f64::INFINITY] {
        assert_eq!(pick(coarse, bad, shaft, Nominal), None, "{bad}");
        assert_eq!(pick(coarse, bad, hole, DrillOnly), None, "{bad}");
    }
}

/// A thread's span and whether a face takes it, by its basic dimensions: an M8 hole from D1 = 8 - 1.082532 x 1.25 =
/// 6.646835 mm to 8 mm and an M8 shaft from d3 = 8 - 1.226869 x 1.25 = 6.466414 mm to 8 mm (ISO 724); the knuckle
/// thread Rd 40 x 1/6 (P = 25.4/6 mm) outside from d - P to d, inside from d - 0.9 P to d + 0.1 P (DIN 405); 1/2
/// NPT, whose dimensions give no minor diameter, by its basic form about E1 = 0.77843 in, h = 0.8/14 in (handbook
/// H28 table VII.2). A face takes a thread within its span, or where the series' size for it is the thread: a
/// 14.6 mm shaft takes M14, the coarse size nearest it; a 9 mm shaft takes M9, not M8; a 6.3 mm hole takes M7,
/// whose drill (6.0 mm, ISO 2306) is nearer than M8's (6.8 mm), not M8. A groove given spans its crest to its root.
#[test]
fn a_face_takes_a_thread_its_series_fits_to_it() {
    let (shaft, hole) = (Side::External, Side::Internal);
    let m8 = catalogue::find("M8").unwrap();
    let (lo, hi) = m8.span(hole).unwrap();
    let (lo, hi) = (lo.mm(), hi.mm());
    assert!(
        near(2.0 * lo, 8.0 - 1.082532 * 1.25, 1e-9) && hi == 4.0,
        "{lo} {hi}"
    );
    let (lo, hi) = m8.span(shaft).unwrap();
    let (lo, hi) = (lo.mm(), hi.mm());
    assert!(
        near(2.0 * lo, 8.0 - 1.226869 * 1.25, 1e-9) && hi == 4.0,
        "{lo} {hi}"
    );
    for (d, side, takes) in [
        (6.8, hole, true),
        (6.647, hole, true),
        (8.0, hole, true),
        (6.3, hole, true),
        (8.0, shaft, true),
        // A shaft within one pitch (1.25 mm) of M8's 8 mm major takes it: 6.75 to 9.25 mm.
        (9.0, shaft, true),
        (6.75, shaft, true),
        (6.5, shaft, false),
        (9.5, shaft, false),
        // A hole from D1 - P = 6.646835 - 1.25 = 5.396835 mm to D + P = 9.25 mm.
        (5.5, hole, true),
        (9.25, hole, true),
        (5.3, hole, false),
        (9.3, hole, false),
        (f64::NAN, hole, false),
        (-8.0, shaft, false),
    ] {
        assert_eq!(m8.fits(side, mm(d)), Ok(takes), "{d} {side}");
    }
    // 14.6 mm is nearer M14 than M16 (ISO 261 gives 15 mm no coarse pitch).
    let m14 = catalogue::find("M14").unwrap();
    assert_eq!(m14.fits(shaft, mm(14.6)), Ok(true));
    // A size off the lists takes its own face: M8.5x1 on an 8.5 mm shaft.
    let off_list = catalogue::find("M8.5x1").unwrap();
    assert_eq!(off_list.fits(shaft, mm(8.5)), Ok(true));
    let p = 25.4 / 6.0;
    let knuckle = catalogue::find("Rd 40 x 1/6").unwrap();
    let (lo, hi) = knuckle.span(shaft).unwrap();
    let (lo, hi) = (lo.mm(), hi.mm());
    assert!(
        near(lo, (40.0 - p) / 2.0, 1e-6) && near(hi, 20.0, 1e-9),
        "{lo} {hi}"
    );
    let (lo, hi) = knuckle.span(hole).unwrap();
    let (lo, hi) = (lo.mm(), hi.mm());
    let inside = (
        near(lo, (40.0 - 0.9 * p) / 2.0, 1e-6),
        near(hi, (40.0 + 0.1 * p) / 2.0, 1e-6),
    );
    assert_eq!(inside, (true, true), "{lo} {hi}");
    let npt = catalogue::find("1/2 NPT").unwrap();
    let (e1, h) = (0.77843, 0.8 / 14.0);
    let (lo, hi) = npt.span(shaft).unwrap();
    let (lo, hi) = (lo.mm(), hi.mm());
    let outside = (
        near(lo, (e1 - h) * 12.7, 1e-6),
        near(hi, (e1 + h) * 12.7, 1e-6),
    );
    assert_eq!(outside, (true, true), "{lo} {hi}");
}

/// A thread's nominal, as its standard writes its size without the pitch, the threads per inch or the series'
/// symbol: ISO 261's `M6` of M6 and M6x0.75, ASME B1.1's `1/4` of 1/4-20 UNC, `#10` of #10-24 UNC and `1 1/8` of
/// 1 1/8-7 UNC, ISO 228-1's `G 1/2`, ISO 7-1's `Rc 1/2`, ASME B1.20.1's `1/2` of 1/2-14 NPT, ISO 2902's `Tr 40` of
/// Tr 40x7, and a custom thread's profile and diameter. A thread's full spelling adds a class and a left hand
/// after its designation, as a thread kept with them writes it.
#[test]
fn a_threads_nominal_and_full_spelling() {
    for (text, nominal) in [
        ("M6", "M6"),
        ("M6x0.75", "M6"),
        ("M1.6", "M1.6"),
        ("1/4-20 UNC", "1/4"),
        ("#10-24 UNC", "#10"),
        ("1-1/8-7 UNC", "1 1/8"),
        ("G 1/2", "G 1/2"),
        ("Rc 1/2", "Rc 1/2"),
        ("1/2-14 NPT", "1/2"),
        ("Tr 40x7", "Tr 40"),
        ("S40x7", "S40"),
        ("1 1/4-5 ACME", "1 1/4"),
        ("Pg 7", "Pg 7"),
        ("Custom 10x1.5x60", "Custom 10"),
        ("Custom Tr20x2.5", "Custom Tr20"),
    ] {
        let t = catalogue::find(text).unwrap();
        assert_eq!(t.nominal(), nominal, "{text}");
    }
    // Every catalogue thread's designation starts with its nominal.
    for t in catalogue::all() {
        let (nominal, designation) = (t.nominal(), t.designation());
        assert!(
            !nominal.is_empty() && designation.starts_with(nominal.as_str()),
            "{t}: {nominal}"
        );
    }
    let t = catalogue::find("M8x1").unwrap();
    assert_eq!(t.spelled(Some("6g"), true).as_deref(), Ok("M8x1-6g-LH"));
    assert_eq!(t.spelled(None, false).as_deref(), Ok("M8x1"));
    let u = catalogue::find("1/4-20 unc").unwrap();
    assert_eq!(
        u.spelled(Some("2A"), true).as_deref(),
        Ok("1/4-20 UNC-2A-LH")
    );
    let long = "6g".repeat(40);
    let refused = t.spelled(Some(&long), false);
    assert!(
        matches!(failure(&refused), Some(ThreadError::NotFound { .. })),
        "{refused:?}"
    );
}

/// A length in millimetres.
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A distance in millimetres.
fn dm(x: f64) -> Distance {
    Distance::Millimetre(mm(x))
}

/// A distance in inches.
fn di(x: f64) -> Distance {
    Distance::Inch(Inches::new(x))
}

/// A number in a designation is written in digits: no family reads one with a plus before it, whichever number
/// of the designation it is. Every designation of the catalogue, a size over an inch in either spelling
/// (`1 1/8-7 UNC`, `1-1/8-7 UNC`), and sizes that no list has.
#[test]
fn a_plus_before_a_number_names_no_thread() {
    // the space inside a number as a hyphen, where that names a thread too
    let hyphened = |text: &str| {
        let b = text.as_bytes();
        let at = (1..b.len().saturating_sub(1))
            .find(|&i| b[i] == b' ' && b[i - 1].is_ascii_digit() && b[i + 1].is_ascii_digit())?;
        let other = format!("{}-{}", &text[..at], &text[at + 1..]);
        catalogue::read(&other).is_ok().then_some(other)
    };
    let mut texts: Vec<String> = catalogue::all().iter().map(|t| t.designation()).collect();
    let other: Vec<String> = texts.iter().filter_map(|t| hyphened(t)).collect();
    assert!(other.len() > 100, "{}", other.len());
    texts.extend(other);
    let unlisted = ["1/4-21 UNS", "1 1/8-7.5 UNS", "1 1/4-6 ACME", "Tr41x7"];
    texts.extend(unlisted.map(String::from));
    let mut read = Vec::new();
    for text in &texts {
        assert!(catalogue::read(text).is_ok(), "{text}");
        let b = text.as_bytes();
        for at in (0..b.len())
            .filter(|&i| b[i].is_ascii_digit() && (i == 0 || !b[i - 1].is_ascii_digit()))
        {
            let signed = format!("{}+{}", &text[..at], &text[at..]);
            if catalogue::read(&signed).is_ok() {
                read.push(signed);
            }
        }
    }
    assert!(read.is_empty(), "{} read: {read:?}", read.len());
}
