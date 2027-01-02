// Written for solidcorex. Apache-2.0.
//! The tap drills against the database: every row of `all/tap-drills-iso.csv` and `all/tap-drills-unified.csv`,
//! the ties and the kept cells by name, the source checks, and hostile input to every public function. (The tap
//! drill columns of `catalogue/threads.csv` and the catalogue's default tap drill come with the catalogue, row
//! `LP2-A6`.)

use scx_num::units::Length;

use super::common::{Comparison, Covered, HOSTILE_F64, HOSTILE_TEXT, compare, failure, read_csv};
use crate::error::{Broken, ThreadError};
use crate::tap_drills::{
    self, Class, Editions, HANDBOOK, KEPT_AS_PRINTED, KeptCell, Measured, Numbers, Of, Quantity,
    Series, Thread, Unit, find, iso_metric_drill, oracle, percent_of_thread, probable_hole,
    probable_oversize,
};
use crate::types::{Inches, Side};
use crate::{metric, pipe, unified};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn inches(x: f64) -> Inches {
    Inches::new(x)
}

/// A thread of a metric table by its numbers in millimetres.
fn find_mm(series: Series, d: f64, p: f64) -> crate::Result<Thread> {
    find(
        series,
        Numbers::Metric {
            diameter: mm(d),
            pitch: mm(p),
        },
    )
}

/// A thread of an inch table by its diameter in inches and threads per inch.
fn find_in(series: Series, d: f64, tpi: f64) -> crate::Result<Thread> {
    find(
        series,
        Numbers::Inch {
            nominal: inches(d),
            tpi,
        },
    )
}

fn drill_mm(d: f64, p: f64) -> crate::Result<f64> {
    iso_metric_drill(mm(d), mm(p)).map(Length::mm)
}

fn percent(a: f64, b: f64, c: f64) -> crate::Result<f64> {
    percent_of_thread(mm(a), mm(b), mm(c))
}

fn oversize(d: f64) -> crate::Result<Option<f64>> {
    probable_oversize(inches(d)).map(|o| o.map(Inches::inches))
}

fn hole(d: f64) -> crate::Result<Option<f64>> {
    probable_hole(inches(d)).map(|o| o.map(Inches::inches))
}

fn oversize_of(d: &tap_drills::Drill) -> Option<f64> {
    d.probable.map(|h| h.oversize.inches())
}

fn hole_of(d: &tap_drills::Drill) -> Option<f64> {
    d.probable.map(|h| h.hole.inches())
}

fn hole_mm_of(d: &tap_drills::Drill) -> Option<f64> {
    d.probable.map(|h| h.hole_mm.mm())
}

fn at_hole_of(d: &tap_drills::Drill) -> Option<i64> {
    d.probable.map(|h| h.percent)
}

/// The value the rule gives for a kept cell: a percentage, or an oversize in inches.
fn rule_of(c: &KeptCell) -> f64 {
    match *c {
        KeptCell::Percent { rule, .. } => rule as f64,
        KeptCell::Oversize { rule, .. } => rule.inches(),
    }
}

fn dia(d: &tap_drills::Drill) -> f64 {
    d.diameter.value()
}

fn not_found<T>(r: &crate::Result<T>) -> bool {
    matches!(failure(r), Some(ThreadError::NotFound { .. }))
}

fn not_a_thread<T>(r: &crate::Result<T>, why: Broken) -> bool {
    failure(r) == Some(&ThreadError::NotAThread { why })
}

fn out_of_range<T>(r: &crate::Result<T>) -> bool {
    matches!(failure(r), Some(ThreadError::OutOfRange { .. }))
}

/// Every record and every column of `all/tap-drills-iso.csv`: the numbers exactly, the system, designation,
/// nominal size, table and source exactly, and the note (the standard's mark of a drill not in ISO/R 235, and the
/// database's two notes on cells printed oddly) exactly.
#[test]
fn iso_file_every_row() {
    let table = read_csv("all/tap-drills-iso.csv");
    let rows = oracle::iso_file_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["thread_system", "designation"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 198,
            cells: 198 * 11
        }
    );
}

/// Every record and every column of `all/tap-drills-unified.csv`: the numbers exactly, the label, series, classes,
/// fraction, the readings and the notes exactly.
#[test]
fn unified_file_every_row() {
    let table = read_csv("all/tap-drills-unified.csv");
    let rows = oracle::unified_file_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["thread", "classes", "drill_in"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 719,
            cells: 719 * 15
        }
    );
}

// ---------------------------------------------------------------------------------------------------------------
// The tables' threads are the other families' series, by the rules of the module
// ---------------------------------------------------------------------------------------------------------------

/// Tables 1 and 2 are every coarse thread from 1 to 56 mm and every fine thread from a pitch of 0.35 mm up to
/// 52 mm; tables 3 and 4 every UNC thread to 2 in and every UNF thread; the drill lists of tables 3 to 6 name
/// exactly the threads of their tables, and table 5 leaves out G 1 1/8.
#[test]
fn the_iso_tables_hold_these_threads() {
    assert_eq!(Series::MetricCoarse.threads().len(), 37);
    assert_eq!(Series::MetricFine.threads().len(), 91);
    let first_fine: Vec<String> = Series::MetricFine
        .threads()
        .iter()
        .take(4)
        .map(|t| t.designation())
        .collect();
    assert_eq!(first_fine, ["M2.5x0.35", "M3x0.35", "M3.5x0.35", "M4x0.5"]);
    assert_eq!(
        Series::MetricFine.threads().last().unwrap().designation(),
        "M52x4"
    );
    assert_eq!(
        Series::MetricCoarse.threads().last().unwrap().designation(),
        "M56"
    );
    let unc: Vec<u32> = Series::Unc
        .threads()
        .iter()
        .map(|t| inch_size(*t))
        .collect();
    assert_eq!(
        unc,
        tap_drills::ISO_UNC_DRILLS
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>()
    );
    let unf: Vec<u32> = Series::Unf
        .threads()
        .iter()
        .map(|t| inch_size(*t))
        .collect();
    assert_eq!(
        unf,
        tap_drills::ISO_UNF_DRILLS
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>()
    );
    assert_eq!(unf.len(), unified::Series::Unf.threads().len());
    let g: Vec<u32> = pipe::Series::G
        .sizes()
        .iter()
        .map(|s| s.in_sixteenths())
        .filter(|&n| (2..=32).contains(&n))
        .collect();
    let mut table5: Vec<u32> = tap_drills::ISO_G_DRILLS.iter().map(|x| x.0).collect();
    table5.push(tap_drills::G_SIZE_LEFT_OUT);
    table5.sort_unstable();
    assert_eq!(g, table5);
    let rp: Vec<u32> = pipe::Series::Rp
        .sizes()
        .iter()
        .map(|s| s.in_sixteenths())
        .filter(|&n| (2..=32).contains(&n))
        .collect();
    assert_eq!(
        rp,
        tap_drills::ISO_RP_DRILLS
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>()
    );
    assert!(find_in(Series::G, 1.125, 11.0).is_err());
    assert!(pipe::find(pipe::Series::G, inches(1.125), 11.0).is_ok());
}

fn inch_size(t: Thread) -> u32 {
    match t.of() {
        Of::Unified(u) => u.size().ten_thousandths(),
        _ => panic!("not a unified thread"),
    }
}

/// Every thread of the handbook's tables is a thread of the unified family; 12 are in one table only; the lines
/// add up to the counts of the two readings (689 in the 1969 handbook's, 487 in the 1991 standard's, 719 in all).
#[test]
fn the_handbook_lines() {
    let threads = Series::Handbook.threads();
    assert_eq!(threads.len(), 247);
    assert_eq!(
        threads.iter().filter(|t| t.classes().len() == 1).count(),
        12
    );
    let all: Vec<Editions> = HANDBOOK
        .iter()
        .flat_map(|h| h.table_a3_1.iter().chain(h.table_a3_2).map(|x| x.1))
        .collect();
    assert_eq!(all.len(), 719);
    assert_eq!(all.iter().filter(|e| e.in_1969()).count(), 689);
    assert_eq!(all.iter().filter(|e| e.in_1991()).count(), 487);
    assert_eq!(all.iter().filter(|e| **e == Editions::Only1991).count(), 30);
    for h in &HANDBOOK {
        for list in [h.table_a3_1, h.table_a3_2] {
            assert!(list.windows(2).all(|w| w[0].0 < w[1].0), "drills in order");
        }
    }
    let largest = threads.last().unwrap();
    assert_eq!(largest.designation(), "3 3/4-4 UNC");
    let specials: Vec<String> = threads
        .iter()
        .filter(|t| matches!(t.of(), Of::Unified(u) if u.series() == unified::Series::Uns))
        .map(|t| t.designation())
        .collect();
    assert_eq!(
        specials,
        [
            "1/2-12 UNS",
            "1-14 UNS",
            "2 1/16-16 UNS",
            "2 3/16-16 UNS",
            "2 5/16-16 UNS",
            "2 7/16-16 UNS"
        ]
    );
}

// ---------------------------------------------------------------------------------------------------------------
// The rules by name
// ---------------------------------------------------------------------------------------------------------------

fn iso(series: Series, d: f64, p: f64) -> f64 {
    find_mm(series, d, p).unwrap().drills(Class::Iso).unwrap()[0]
        .diameter
        .value()
}

/// The ISO metric drill: D - P below a pitch of 0.5 mm, D minus the pitch rounded to 0.1 mm from there, a pitch
/// ending in 5 going to the even tenth. M4.5 (pitch 0.75, printed 3.70) is the one row that tells "the even tenth
/// of the pitch" from "the even tenth of D - P" (which would give 3.8).
#[test]
fn the_metric_drill_and_its_ties() {
    assert_eq!(iso(Series::MetricCoarse, 4.5, 0.75), 3.7);
    assert_eq!(iso(Series::MetricCoarse, 8.0, 1.25), 6.8);
    assert_eq!(iso(Series::MetricCoarse, 12.0, 1.75), 10.2);
    assert_eq!(iso(Series::MetricFine, 10.0, 0.75), 9.2);
    assert_eq!(iso(Series::MetricCoarse, 2.2, 0.45), 1.75);
    assert_eq!(iso(Series::MetricCoarse, 1.6, 0.35), 1.25);
    assert_eq!(iso(Series::MetricCoarse, 3.0, 0.5), 2.5);
    assert_eq!(iso(Series::MetricCoarse, 3.5, 0.6), 2.9);
    assert_eq!(iso(Series::MetricCoarse, 56.0, 5.5), 50.5);
    assert_eq!(drill_mm(4.5, 0.75).unwrap(), 3.7);
    assert_eq!(drill_mm(64.0, 6.0).unwrap(), 58.0);
    assert_eq!(drill_mm(1.0, 0.2).unwrap(), 0.8);
    assert_eq!(drill_mm(10.0, 1.35).unwrap(), 8.6);
    assert_eq!(drill_mm(10.0, 1.45).unwrap(), 8.6);
    assert!(not_a_thread(&drill_mm(1.0, 1.0), Broken::PitchTooCoarse));
    assert!(not_a_thread(
        &drill_mm(1.001, 0.25),
        Broken::NotWholeHundredths
    ));
    // The marked drill of table 2.
    let d = &find_mm(Series::MetricFine, 3.5, 0.35)
        .unwrap()
        .drills(Class::Iso)
        .unwrap()[0];
    assert!(d.not_in_iso_r_235);
    assert_eq!(dia(d), 3.15);
}

/// The drills of tables 3 to 6 are the printed ones, the four marked drills among them; the database's
/// percentage of thread is (D - drill) / (1.299038 P), and empty for the pipe threads.
#[test]
fn the_inch_and_pipe_drills() {
    let t = Thread::from_designation("1/4-20 UNC").unwrap();
    assert_eq!(Thread::from_designation("1/4 - 20 UNC"), Ok(t));
    assert_eq!(t.series(), Series::Unc);
    let d = &t.drills(Class::Iso).unwrap()[0];
    assert_eq!(
        (
            dia(d),
            d.diameter.unit(),
            d.percent_of_thread,
            d.not_in_iso_r_235
        ),
        (5.1, Unit::Millimetre, Some(76), false)
    );
    assert!(
        Thread::from_designation("7/8-14 UNF")
            .unwrap()
            .drills(Class::Iso)
            .unwrap()[0]
            .not_in_iso_r_235
    );
    assert!(
        Thread::from_designation("1 3/8-12 UNF")
            .unwrap()
            .drills(Class::Iso)
            .unwrap()[0]
            .not_in_iso_r_235
    );
    let rp2 = Thread::from_designation("Rp 2").unwrap();
    let d = &rp2.drills(Class::Iso).unwrap()[0];
    assert_eq!(
        (dia(d), d.percent_of_thread, d.not_in_iso_r_235),
        (56.5, None, true)
    );
    let g = Thread::from_designation("G 3/8").unwrap();
    assert_eq!(g.drills(Class::Iso).unwrap()[0].diameter.value(), 15.25);
    assert_eq!(g.basic().unwrap().major.value(), 16.662);
    let marked = Series::ALL
        .iter()
        .flat_map(|s| s.threads())
        .filter(|t| {
            t.series() != Series::Handbook && t.drills(Class::Iso).unwrap()[0].not_in_iso_r_235
        })
        .count();
    assert_eq!(marked, 4);
    assert_eq!(
        Thread::from_designation("2-4 1/2 UNC")
            .unwrap()
            .basic()
            .unwrap()
            .major
            .value(),
        50.8
    );
    assert_eq!(
        Thread::from_designation("#1-64 UNC")
            .unwrap()
            .drills(Class::Iso)
            .unwrap()[0]
            .percent_of_thread,
        Some(59)
    );
}

fn handbook(d: f64, tpi: f64) -> Thread {
    find_in(Series::Handbook, d, tpi).unwrap()
}

fn line(t: Thread, class: Class, drill: f64) -> tap_drills::Drill {
    t.drills(class)
        .unwrap()
        .into_iter()
        .find(|x| dia(x) == drill)
        .unwrap()
}

/// The cells kept as printed, each with the rule's value beside it, in both tables.
#[test]
fn kept_cells_by_name() {
    for class in [Class::B1And2B, Class::B3] {
        let d = line(handbook(0.19, 24.0), class, 0.154);
        assert_eq!(d.percent_of_thread, Some(66));
        assert_eq!(rule_of(&d.kept_as_printed[0]), 67.0);
        let d = line(handbook(0.216, 24.0), class, 0.1719);
        assert_eq!(d.percent_of_thread, Some(82));
        assert_eq!(rule_of(&d.kept_as_printed[0]), 81.0);
        assert_eq!(d.fraction.as_deref(), Some("11/64"));
        let d = line(handbook(0.099, 48.0), class, 0.081);
        assert_eq!((hole_of(&d), at_hole_of(&d)), (Some(0.0829), Some(60)));
        assert_eq!(
            d.kept_as_printed[0].quantity(),
            Quantity::PercentAtProbableHole
        );
        assert_eq!(rule_of(&d.kept_as_printed[0]), 59.0);
        let d = line(handbook(0.875, 16.0), class, 0.8125);
        assert_eq!(
            (oversize_of(&d), hole_of(&d), at_hole_of(&d)),
            (Some(0.0053), Some(0.8178), Some(70))
        );
        assert_eq!(rule_of(&d.kept_as_printed[0]), 0.0052);
        assert_eq!(hole(0.8125).unwrap(), Some(0.8177));
        for drill in [0.8594, 0.875] {
            assert_eq!(
                oversize_of(&line(handbook(1.0, 8.0), class, drill)),
                Some(0.0059)
            );
        }
        assert_eq!(
            oversize_of(&line(handbook(1.125, 7.0), class, 0.9688)),
            Some(0.0062)
        );
    }
    assert_eq!(KEPT_AS_PRINTED.len(), 7);
    // Every kept cell is used, on both tables' lines of its thread and drill.
    let mut used = 0;
    for t in Series::Handbook.threads() {
        for c in t.classes() {
            used += t
                .drills(c)
                .unwrap()
                .iter()
                .map(|d| d.kept_as_printed.len())
                .sum::<usize>();
        }
    }
    assert_eq!(used, 14);
}

/// The oversize and the hole: by the step table, to 1-1/8-16 in the tables' order. The 1969 text layer, lines
/// 17961 to 17965: "16 UN ... 1.0625 77 .0074 1.0699 68", then "18 UNEF ... 1.0625 87" and "1.0781 65" with no
/// oversize or hole.
#[test]
fn the_hole_columns_end_at_one_and_an_eighth_16() {
    let d = line(handbook(1.125, 16.0), Class::B1And2B, 1.0625);
    assert_eq!(
        (
            d.percent_of_thread,
            oversize_of(&d),
            hole_of(&d),
            at_hole_of(&d)
        ),
        (Some(77), Some(0.0074), Some(1.0699), Some(68))
    );
    let d = line(handbook(1.125, 18.0), Class::B1And2B, 1.0625);
    assert_eq!(
        (d.percent_of_thread, oversize_of(&d), hole_of(&d)),
        (Some(87), None, None)
    );
    let d = line(handbook(1.125, 18.0), Class::B1And2B, 1.0781);
    assert_eq!(
        (d.percent_of_thread, hole_of(&d), d.fraction.as_deref()),
        (Some(65), None, Some("1-5/64"))
    );
    // The 1969 text layer, the first line of table A3.1 (text line 17518): ".0465 83 0.0015 0.0480 74".
    let d = line(handbook(0.06, 80.0), Class::B1And2B, 0.0465);
    assert_eq!(
        (
            d.percent_of_thread,
            oversize_of(&d),
            hole_of(&d),
            at_hole_of(&d)
        ),
        (Some(83), Some(0.0015), Some(0.048), Some(74))
    );
    assert_eq!(d.diameter_mm, mm(1.1811));
    assert_eq!(d.fraction, None);
    // The three lines only the 1991 reading has, found without a hole.
    for (d, n, drill) in [
        (0.4375, 16.0, 0.375),
        (0.5, 12.0, 0.4219),
        (0.5625, 16.0, 0.5),
    ] {
        let x = line(handbook(d, n), Class::B3, drill);
        assert_eq!((hole_of(&x), x.editions), (None, Some(Editions::Only1991)));
    }
    assert_eq!(oversize(0.0625).unwrap(), Some(0.0015));
    assert_eq!(oversize(0.0626).unwrap(), Some(0.0017));
    assert_eq!(oversize(1.0625).unwrap(), Some(0.0074));
    assert_eq!(oversize(1.0626).unwrap(), None);
    assert_eq!(hole(0.081).unwrap(), Some(0.0829));
}

/// The percentage of thread: 100 per cent is 1.299038 p on the diameter, and the handbook rounds half up.
#[test]
fn percent_of_thread_arithmetic() {
    let v = percent(0.19, 0.154, 1.0 / 24.0).unwrap();
    assert!((v - 66.51).abs() < 0.01);
    assert!(not_a_thread(
        &percent(1.0, 1.0, 0.1),
        Broken::HoleNotBelowMajor
    ));
    // 1/4-20, drill #7 (.201): (0.25 - 0.201) / 0.0649519 = 75.4
    assert_eq!(
        line(handbook(0.25, 20.0), Class::B1And2B, 0.201).percent_of_thread,
        Some(75)
    );
}

#[test]
fn names_and_api() {
    for s in Series::ALL {
        assert_eq!(Series::from_name(s.name()), Some(s));
        assert_eq!(s.to_string(), s.name());
    }
    for c in Class::ALL {
        assert_eq!(Class::from_name(c.name()), Some(c));
        assert_eq!(c.side(), Side::Internal);
        assert_eq!(c.to_string(), c.name());
    }
    assert_eq!(Class::from_name("2B"), Some(Class::B1And2B));
    assert_eq!(Series::Handbook.unit(), Unit::Inch);
    assert_eq!(Series::Rp.iso_table(), Some(6));
    let u = unified::find(inches(0.25), 20.0).unwrap();
    let h = Thread::new(Series::Handbook, Of::Unified(u)).unwrap();
    assert_eq!(h.classes(), [Class::B1And2B, Class::B3]);
    assert!(not_found(&h.drills(Class::Iso)));
    let b = h.basic().unwrap();
    assert_eq!(b.major.unit(), Unit::Inch);
    assert_eq!(
        (b.major, b.tpi),
        (Measured::Inches(inches(0.25)), Some(20.0))
    );
    let iso_t = Thread::from_designation("M8x1").unwrap();
    assert_eq!(
        (iso_t.series(), iso_t.to_string()),
        (Series::MetricFine, "M8x1".to_string())
    );
    assert!(not_found(&iso_t.drills(Class::B3)));
    assert_eq!(
        Thread::from_designation("1-1/16-12 UN").unwrap().series(),
        Series::Handbook
    );
    assert!(Thread::from_designation("M60").is_err());
    assert!(Thread::from_designation("MJ6x1").is_err());
    assert!(Thread::from_designation("1/2 NPT").is_err());
    let m = metric::find_in(metric::Series::Coarse, mm(64.0), mm(6.0)).unwrap();
    assert!(Thread::new(Series::MetricCoarse, Of::Metric(m)).is_none());
    assert!(Thread::new(Series::Unc, Of::Metric(m)).is_none());
    // A thread in only one table: the drills of the other are NotFound.
    let one = Series::Handbook
        .threads()
        .into_iter()
        .find(|t| t.classes().len() == 1)
        .unwrap();
    let other = if one.classes()[0] == Class::B3 {
        Class::B1And2B
    } else {
        Class::B3
    };
    assert!(not_found(&one.drills(other)));
}

// ---------------------------------------------------------------------------------------------------------------
// Hostile input
// ---------------------------------------------------------------------------------------------------------------

fn finite_drill(d: &tap_drills::Drill) {
    assert!(dia(d).is_finite() && dia(d) > 0.0);
    assert!(d.diameter_mm.mm().is_finite());
    for v in [oversize_of(d), hole_of(d), hole_mm_of(d)]
        .into_iter()
        .flatten()
    {
        assert!(v.is_finite());
    }
}

#[test]
fn hostile_input_never_panics() {
    let mut answered = 0;
    for a in HOSTILE_F64 {
        if let Ok(v) = oversize(a) {
            assert!(v.is_none_or(f64::is_finite));
        }
        if let Ok(v) = hole(a) {
            assert!(v.is_none_or(f64::is_finite));
        }
        for b in HOSTILE_F64 {
            if let Ok(v) = drill_mm(a, b) {
                assert!(v.is_finite());
                answered += 1;
            }
            for s in Series::ALL {
                if let Ok(t) = find_mm(s, a, b).or_else(|_| find_in(s, a, b)) {
                    for c in Class::ALL {
                        if let Ok(ds) = t.drills(c) {
                            ds.iter().for_each(finite_drill);
                        }
                        if let Ok(ds) = t.drills_by_rule(c) {
                            ds.iter().for_each(finite_drill);
                        }
                    }
                }
            }
            for c in HOSTILE_F64 {
                if let Ok(v) = percent(a, b, c) {
                    assert!(v.is_finite());
                }
            }
        }
    }
    assert!(answered > 0);
    assert!(matches!(
        failure(&drill_mm(f64::NAN, 1.0)),
        Some(ThreadError::NotFinite { .. })
    ));
    assert!(out_of_range(&find_in(Series::Handbook, -1.0, 20.0)));
}

/// Every thread of every table through every class, and every thread of the other families offered to every
/// table.
#[test]
fn sweep_never_panics() {
    let mut drills = 0;
    for s in Series::ALL {
        for t in s.threads() {
            assert!(t.basic().unwrap().major.value().is_finite());
            for c in Class::ALL {
                match t.drills(c) {
                    Ok(ds) => {
                        drills += ds.len();
                        ds.iter().for_each(finite_drill);
                    }
                    Err(e) => assert!(matches!(Some(&e), Some(ThreadError::NotFound { .. }))),
                }
            }
        }
    }
    assert_eq!(drills, 198 + 719);
    let others: Vec<Of> = metric::all_threads()
        .into_iter()
        .map(Of::Metric)
        .chain(unified::all_threads().into_iter().map(Of::Unified))
        .chain(pipe::all_threads().into_iter().map(Of::Pipe))
        .collect();
    let mut tables = 0;
    for of in others {
        for s in Series::ALL {
            if let Some(t) = Thread::new(s, of) {
                tables += 1;
                assert!(!t.classes().is_empty());
            }
        }
    }
    assert_eq!(tables, 198 + 247);
    let mut d = 0.01;
    while d < 20000.0 {
        for p in [
            0.01, 0.2, 0.25, 0.5, 0.55, 0.75, 1.0, 1.25, 3.0, 7.95, 100.0,
        ] {
            let _ = drill_mm(d, p);
            let _ = percent(d, d * 0.8, p);
        }
        let _ = hole(d);
        d *= 1.37;
    }
}

#[test]
fn hostile_text_never_panics() {
    for s in HOSTILE_TEXT {
        let _ = Series::from_name(s);
        let _ = Class::from_name(s);
        if let Ok(t) = Thread::from_designation(s) {
            assert!(!t.classes().is_empty(), "{s:?}");
        }
    }
    let long = "M".repeat(10_000);
    assert!(Thread::from_designation(&long).is_err());
}

/// The review's findings L1 and L2: a pitch below 1e-9 mm read as a pitch of 0, and absurd magnitudes were
/// answered with a confident number. Now refused, or no oversize where the handbook gives none.
#[test]
fn absurd_drill_input_is_refused() {
    assert!(not_a_thread(
        &drill_mm(10.0, 1e-10),
        Broken::NotWholeHundredths
    ));
    assert!(not_a_thread(
        &drill_mm(10.0, 5e-10),
        Broken::NotWholeHundredths
    ));
    assert!(not_a_thread(
        &drill_mm(10.0, 1e-7),
        Broken::NotWholeHundredths
    ));
    // no thread: 1 - 1.226869 x 0.82 < 0
    assert!(not_a_thread(&drill_mm(1.0, 0.82), Broken::PitchTooCoarse));
    assert_eq!(drill_mm(10.0, 1.5), Ok(8.5));
    assert!(not_a_thread(
        &percent(10.0, 1e-9, 1.5),
        Broken::HoleBelowRoot
    ));
    assert!(not_a_thread(
        &percent(10.0, 9.0, 1e-9),
        Broken::HoleBelowRoot
    ));
    assert!(not_a_thread(
        &percent(1e-12, 5e-13, 1e-6),
        Broken::PitchTooCoarseForDiameter
    ));
    let full = 0.25 - tap_drills::FULL_THREAD / 20.0;
    assert!(percent(0.25, full, 1.0 / 20.0).is_ok_and(|v| (v - 100.0).abs() < 1e-9));
    assert!(not_a_thread(
        &percent(0.25, full - 1e-6, 1.0 / 20.0),
        Broken::HoleBelowRoot
    ));
    assert_eq!(oversize(1e-9), Ok(None));
    assert_eq!(hole(1e-9), Ok(None));
    assert_eq!(oversize(0.0465), Ok(Some(0.0015)));
    assert_eq!(oversize(0.0464), Ok(None));
}

/// The values the database's rule gives for the three handbook lines that no edition prints with a hole
/// (`all/rule-predictions.csv`, module `rule_tapdrills`: the probable oversize, and the probable hole in inches and
/// millimetres with the percentage of thread at it, of each). `Thread::drills_by_rule` gives every one exactly;
/// `Thread::drills` leaves those lines without a hole, and every other line is the same through both.
#[test]
fn predictions_beyond_the_tables() {
    let table = read_csv("all/rule-predictions.csv");
    let mut n = 0;
    for r in table
        .records
        .iter()
        .filter(|r| table.cell(r, "module") == "rule_tapdrills")
    {
        let cell = table.cell(r, "cell");
        let value = table.cell(r, "value");
        let (name, rest) = cell.split_once(" class 3B drill ").unwrap();
        let (drill, what) = rest.split_once(" in: ").unwrap();
        let drill: f64 = drill.parse().unwrap();
        let (size, tpi) = name.rsplit_once('-').unwrap();
        let inches = f64::from(crate::num::parse_fraction(size, 10_000).unwrap()) / 10_000.0;
        let t = handbook(inches, tpi.parse().unwrap());
        let as_read = line(t, Class::B3, drill);
        assert_eq!(
            (oversize_of(&as_read), hole_of(&as_read)),
            (None, None),
            "{cell}"
        );
        let by_rule = t
            .drills_by_rule(Class::B3)
            .unwrap()
            .into_iter()
            .find(|x| dia(x) == drill)
            .unwrap();
        assert!(by_rule.kept_as_printed.is_empty(), "{cell}");
        match (table.cell(r, "table"), what) {
            ("tapdrills_h28_oversize", "probable oversize") => {
                assert_eq!(
                    oversize_of(&by_rule),
                    Some(value.parse().unwrap()),
                    "{cell}"
                );
                assert_eq!(oversize(drill).unwrap(), oversize_of(&by_rule), "{cell}");
            }
            ("tapdrills_h28_hole", "probable hole") => {
                let (inches, rest) = value.split_once(" in (").unwrap();
                let (mm, pct) = rest
                    .split_once(" mm), percent of thread at the probable hole ")
                    .unwrap();
                assert_eq!(hole_of(&by_rule), Some(inches.parse().unwrap()), "{cell}");
                assert_eq!(hole(drill).unwrap(), hole_of(&by_rule), "{cell}");
                assert_eq!(hole_mm_of(&by_rule), Some(mm.parse().unwrap()), "{cell}");
                assert_eq!(at_hole_of(&by_rule), Some(pct.parse().unwrap()), "{cell}");
            }
            other => panic!("unknown prediction {other:?}"),
        }
        n += 1;
    }
    assert_eq!(n, 6);
    let mut same = 0;
    for t in Series::Handbook.threads() {
        for c in t.classes() {
            let (read, rule) = (t.drills(c).unwrap(), t.drills_by_rule(c).unwrap());
            assert_eq!(read.len(), rule.len());
            for (a, b) in read.iter().zip(&rule) {
                if a == b {
                    same += 1;
                } else {
                    assert!(hole_of(a).is_none() && hole_of(b).is_some(), "{t} {c}");
                }
            }
        }
    }
    assert_eq!(
        same,
        HANDBOOK
            .iter()
            .map(|h| h.table_a3_1.len() + h.table_a3_2.len())
            .sum::<usize>()
            - 3
    );
}

/// The basic numbers of every thread of every table: the handbook's in inches with the pitch 1/n, the ISO 2306
/// inch threads in millimetres with the pitch 25.4/n, the metric threads with their own pitch, the pipe threads
/// with 25.4/n.
#[test]
fn basic_numbers_of_every_table() {
    let mut n = 0;
    for s in Series::ALL {
        for t in s.threads() {
            let b = t.basic().unwrap();
            match (s, b.tpi) {
                (Series::Handbook, Some(tpi)) => {
                    assert_eq!(b.pitch, Measured::Inches(inches(1.0 / tpi)), "{t}");
                    assert_eq!(b.major.unit(), Unit::Inch, "{t}");
                }
                (Series::MetricCoarse | Series::MetricFine, None) => {
                    assert_eq!(b.major.unit(), Unit::Millimetre, "{t}");
                    assert!(
                        b.pitch.value() > 0.0 && b.pitch.value() < b.major.value(),
                        "{t}"
                    );
                }
                (_, Some(tpi)) => {
                    assert_eq!(b.pitch, Measured::Millimetres(mm(25.4 / tpi)), "{t}");
                    assert_eq!(b.major.unit(), Unit::Millimetre, "{t}");
                }
                _ => panic!("{t}: no threads per inch"),
            }
            n += 1;
        }
    }
    assert!(n > 300, "{n}");
    let b = handbook(0.25, 20.0).basic().unwrap();
    assert_eq!(
        (b.major, b.pitch, b.tpi),
        (
            Measured::Inches(inches(0.25)),
            Measured::Inches(inches(0.05)),
            Some(20.0)
        )
    );
    let m = Thread::from_designation("M8x1").unwrap().basic().unwrap();
    assert_eq!(
        (m.major, m.pitch, m.tpi),
        (
            Measured::Millimetres(mm(8.0)),
            Measured::Millimetres(mm(1.0)),
            None
        )
    );
}

/// The accepted ranges end at `MAX_DIAMETER`: at the bound a number is accepted, just beyond it is `OutOfRange`.
#[test]
fn the_accepted_ranges_end_at_their_bounds() {
    let max = 10_000.0; // the documented bound, as a number
    assert_eq!(tap_drills::MAX_DIAMETER, max);
    assert!(drill_mm(max, 6.0).is_ok());
    assert!(out_of_range(&drill_mm(max + 1e-9, 6.0)));
    assert!(out_of_range(&drill_mm(8.0, max + 1e-9)));
    // (a handbook thread's diameter is refused above 1000 in by the unified family first)
    assert!(!out_of_range(&find_mm(Series::MetricCoarse, max, 6.0)));
    assert!(out_of_range(&find_mm(
        Series::MetricCoarse,
        max + 1e-9,
        6.0
    )));
    assert!(out_of_range(&find_in(Series::Handbook, 1000.0 + 1e-9, 4.0)));
    assert!(percent(max, max - 1.0, 1.0).is_ok());
    assert!(out_of_range(&percent(max + 1e-9, 1.0, 1.0)));
    assert!(oversize(max).unwrap().is_none());
    assert!(out_of_range(&oversize(max + 1e-9)));
}
