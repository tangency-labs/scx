// Written for solidcorex. Apache-2.0.
//! The Whitworth family (BSW, BSF, BA) against the database: every row of `all/limits-whitworth.csv`, the crest
//! table and the predictions beyond the tables as cross-checks, the ties, the misprint and the kept BA cell by
//! name, and hostile input to every public function. (The BSW, BSF and BA rows of `catalogue/threads.csv` come
//! with the catalogue, row `LP2-A6`.)

use super::common::{
    Comparison, Covered, HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, compare, failure, read_csv,
};
use crate::error::{Broken, ThreadError};
use crate::types::{Inches, Provenance, Side};
use crate::whitworth::{
    self, BA_KEPT_AS_STORED, BSF_SIZES, BSW_SIZES, Class, Fit, MISPRINTS_NOT_FOLLOWED, Series,
    Thread, ThreadBasic, oracle,
};
use scx_num::units::Length;

fn inches(x: f64) -> Inches {
    Inches::new(x)
}

fn inch_basic(t: Thread) -> whitworth::Basic<Inches> {
    match t.basic().unwrap() {
        ThreadBasic::Inch(b) => b,
        ThreadBasic::Ba(_) => panic!("{t} is a BA thread"),
    }
}

fn ba_basic(t: Thread) -> whitworth::BaBasic {
    match t.basic().unwrap() {
        ThreadBasic::Ba(b) => b,
        ThreadBasic::Inch(_) => panic!("{t} is not a BA thread"),
    }
}

/// Every record and every column of `all/limits-whitworth.csv`: the numbers exactly (inches and millimetres), the
/// text columns (family, series, designation, class, side, length of engagement basis) exactly, and `note`
/// exactly too: it is free text, but the database writes it by a rule (one text for the screw, one for the nut,
/// a sentence added for class 1), which `oracle::note` reproduces.
#[test]
fn limits_file_every_row() {
    let table = read_csv("all/limits-whitworth.csv");
    let rows = oracle::limits_file_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["series", "designation", "class", "side"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(table.header.len(), 20);
    assert_eq!(
        covered,
        Covered {
            rows: 328,
            cells: 328 * 20
        }
    );
}

/// The crest table the database stores from tables 149 and 150 (`all/tables-all.csv`,
/// `whitworth_crest_diameters_h28_1944`, 41 rows of ten columns): every number regenerated. The screw's major
/// diameter and the nut's smallest minor diameter are the American truncated form's
/// (`Thread::american_truncated_crests`); the other three are the basic diameters.
#[test]
fn crest_table_every_cell() {
    let table = read_csv("all/tables-all.csv");
    let mut rows = 0;
    let mut cells = 0;
    for r in table
        .records
        .iter()
        .filter(|r| table.cell(r, "table") == "whitworth_crest_diameters_h28_1944")
    {
        let parts: Vec<(&str, &str)> = table
            .cell(r, "row")
            .split(" | ")
            .filter_map(|kv| kv.split_once(": "))
            .collect();
        let get = |k: &str| {
            parts
                .iter()
                .find(|(a, _)| *a == k)
                .map(|(_, v)| *v)
                .unwrap()
        };
        let t = Thread::from_designation(&format!("{} {}", get("size"), get("series"))).unwrap();
        assert!(t.in_handbook_tables());
        let c = t.american_truncated_crests().unwrap();
        let b = inch_basic(t);
        assert_eq!(c.provenance, Provenance::HandbookTable);
        for (k, v) in [
            ("threads per inch", t.tpi().unwrap()),
            (
                "screw major diameter max (truncated form)",
                c.screw_major_max.inches(),
            ),
            (
                "its tolerance (minus, all classes)",
                c.screw_major_tolerance.inches(),
            ),
            ("screw minor diameter max", b.minor.inches()),
            ("nut major diameter min", b.major.inches()),
            (
                "nut minor diameter min (truncated form)",
                c.nut_minor_min.inches(),
            ),
            (
                "its tolerance (plus, all classes)",
                c.nut_minor_tolerance.inches(),
            ),
            ("nut minor diameter max", c.nut_minor_max.inches()),
        ] {
            assert_eq!(get(k).parse::<f64>().unwrap(), v, "{t} {k}");
            cells += 1;
        }
        rows += 1;
    }
    assert_eq!((rows, cells), (41, 41 * 8));
}

/// The values the database's rule gives for the 25 BSW and BSF sizes beyond the handbook's tables
/// (`all/rule-predictions.csv`, module `rule_whitworth`: 11 cells per size). The library gives the same through
/// `Thread::limits_by_rule`, `Thread::basic` and `Thread::american_truncated_crests`, each saying that it is the
/// rule beyond the tables.
#[test]
fn predictions_beyond_the_tables() {
    let table = read_csv("all/rule-predictions.csv");
    let mut n = 0;
    let mut sizes = std::collections::HashSet::new();
    for r in table
        .records
        .iter()
        .filter(|r| table.cell(r, "module") == "rule_whitworth")
    {
        let cell = table.cell(r, "cell");
        let (name, what) = cell.split_once(" threads per inch) ").unwrap();
        let (des, tpi) = name.split_once(" (").unwrap();
        let t = Thread::from_designation(des).unwrap();
        assert_eq!(t.tpi().unwrap(), tpi.parse::<f64>().unwrap());
        assert!(!t.in_handbook_tables() && t.classes().is_empty(), "{t}");
        assert!(t.limits(Class::new(Fit::Medium, Side::External)).is_err());
        sizes.insert(t);
        let ext = |f: Fit| t.limits_by_rule(Class::new(f, Side::External)).unwrap();
        let c = t.american_truncated_crests().unwrap();
        assert_eq!(c.provenance, Provenance::HandbookConstruction);
        assert_eq!(
            ext(Fit::Medium).provenance,
            Provenance::HandbookConstruction
        );
        let b = inch_basic(t);
        let v = match what {
            "basic pitch diameter" => b.pitch_diameter,
            "basic minor diameter" => b.minor,
            "pitch diameter tolerance, free and loose" => ext(Fit::Free).pitch_tolerance,
            "pitch diameter tolerance, medium" => ext(Fit::Medium).pitch_tolerance,
            "pitch diameter tolerance, close" => ext(Fit::Close).pitch_tolerance,
            "class 1 screw maximum pitch diameter" => ext(Fit::Loose).limits.pitch_max.unwrap(),
            "screw major diameter max (truncated form)" => c.screw_major_max,
            "screw major diameter tolerance (minus)" => c.screw_major_tolerance,
            "nut minor diameter min (truncated form)" => c.nut_minor_min,
            "nut minor diameter tolerance (plus)" => c.nut_minor_tolerance,
            "nut minor diameter max" => c.nut_minor_max,
            other => panic!("unknown prediction {other}"),
        };
        assert_eq!(
            table.cell(r, "value").parse::<f64>().unwrap(),
            v.inches(),
            "{cell}"
        );
        n += 1;
    }
    assert_eq!((sizes.len(), n), (25, 25 * 11));
    // The nut's largest minor diameter beyond the tables agrees with the crest figure.
    for t in &sizes {
        let nut = t
            .limits_by_rule(Class::new(Fit::Close, Side::Internal))
            .unwrap();
        assert_eq!(
            nut.limits.minor_max,
            Some(t.american_truncated_crests().unwrap().nut_minor_max)
        );
    }
}

/// The only ties of the tables: the size to four places of 7/32 BSF (0.21875 gives 0.2188) and 9/32 BSF
/// (0.28125 gives 0.2812), one each way, so the even digit is pinned. 3/32 BSW (beyond the tables) gives 0.0938.
#[test]
fn ties_go_to_the_even_digit() {
    for (des, d4) in [
        ("7/32 BSF", 0.2188),
        ("9/32 BSF", 0.2812),
        ("3/32 BSW", 0.0938),
    ] {
        let t = Thread::from_designation(des).unwrap();
        assert_eq!(inch_basic(t).major, inches(d4), "{des}");
        let nut = t
            .limits_by_rule(Class::new(Fit::Medium, Side::Internal))
            .unwrap();
        assert_eq!(nut.limits.major_min, Some(inches(d4)));
    }
    assert_eq!(
        whitworth::basic(inches(0.21875), 28.0).unwrap().major,
        inches(0.2188)
    );
}

/// The misprint of table 149 is not followed: 2-1/4 BSW class 1 screw, printed 2.0818, given 2.0828 (E 2.0899
/// less the allowance 0.0071). The database's file has 2.0828 too, and its note of that row, and of no other,
/// names the misprint (README, "Rules for a number": "the formula stands and the row says that").
#[test]
fn the_misprint_is_not_followed() {
    assert_eq!(MISPRINTS_NOT_FOLLOWED.len(), 1);
    let t = Thread::from_designation("2-1/4 BSW").unwrap();
    let l = t.limits(Class::new(Fit::Loose, Side::External)).unwrap();
    assert_eq!(l.limits.pitch_max, Some(inches(2.0828)));
    assert_eq!(l.allowance, Some(inches(0.0071)));
    assert_eq!(inch_basic(t).pitch_diameter, inches(2.0899));
    assert_eq!(
        l.misprint_not_followed
            .map(|m| (m.printed, m.printed_value, m.given, m.given_value)),
        Some(("2.0818", 2.0818, "2.0828", 2.0828))
    );
    let table = read_csv("all/limits-whitworth.csv");
    let mut named = Vec::new();
    for r in &table.records {
        if table.cell(r, "note").contains("misprint") {
            named.push(format!(
                "{}|{}|{}",
                table.cell(r, "designation"),
                table.cell(r, "class"),
                table.cell(r, "side")
            ));
            assert!(
                table.cell(r, "note").contains("2.0818")
                    && table.cell(r, "note").contains("2.0828")
            );
        }
    }
    assert_eq!(
        named,
        vec!["2-1/4 BSW|loose (class 1)|external".to_string()]
    );
    let mut ours = 0;
    for th in oracle::limits_file_threads() {
        for c in th.classes() {
            let l = th.limits(c).unwrap();
            assert_eq!(
                oracle::note(&l).contains("misprint"),
                l.misprint_not_followed.is_some(),
                "{th} {c:?}"
            );
            ours += usize::from(l.misprint_not_followed.is_some());
        }
    }
    assert_eq!(ours, 1);
}

/// 23 BA keeps the stored pitch 0.09 mm where the rule gives 0.089; its other cells follow from it. Every other BA
/// number follows the rule.
#[test]
fn ba_kept_cell() {
    assert_eq!(BA_KEPT_AS_STORED.printed, "0.09");
    let t = Thread::from_designation("23BA").unwrap();
    let k = ba_basic(t);
    let b = k.basic;
    let mm = Length::from_mm;
    assert_eq!(
        (b.major, b.pitch, b.pitch_diameter, b.minor, b.depth),
        (mm(0.33), mm(0.09), mm(0.276), mm(0.222), mm(0.054))
    );
    assert_eq!(k.kept_as_stored, Some(BA_KEPT_AS_STORED));
    assert_eq!(whitworth::ba_rule_pitch(23).unwrap(), mm(0.089));
    for t in Series::Ba.threads() {
        let n = t.ba_number().unwrap();
        let k = ba_basic(t);
        assert_eq!(k.kept_as_stored.is_some(), n == 23);
        if n != 23 {
            assert_eq!(k.basic.pitch, whitworth::ba_rule_pitch(n).unwrap());
        }
        assert!(t.classes().is_empty());
        assert!(t.limits_by_rule(Class::ALL[0]).is_err());
        assert_eq!(whitworth::find_ba(k.basic.major, k.basic.pitch).unwrap(), t);
    }
    let zero = ba_basic(Thread::ba(0).unwrap()).basic;
    assert_eq!(
        (zero.major, zero.pitch, zero.pitch_diameter, zero.minor),
        (mm(6.0), mm(1.0), mm(5.4), mm(4.8))
    );
}

/// The rule's tolerances against the 66 values of table 149 that the database holds as read by eye (loose and
/// free, medium, close; ten-thousandths), and the 57 of table 150. These are page readings, typed here only as a
/// test.
#[test]
fn printed_tolerances() {
    const COARSE: &str = "43 29 19 | 52 35 23 | 58 39 26 | 63 42 28 | 68 45 30 | 73 48 32 | 77 52 34 | 80 53 36 | 84 56 37 | 86 58 38 | 90 60 40 | 96 64 43 | 102 68 45 | 107 72 48 \
                          | 111 74 49 | 120 80 53 | 129 86 57 | 137 91 61 | 144 96 64 | 149 100 66 | 157 104 70 | 161 108 72";
    const FINE: &str = "50 33 22 | 53 36 24 | 56 37 25 | 58 39 26 | 62 41 27 | 66 44 29 | 70 47 31 | 74 50 33 | 77 52 34 | 81 54 36 | 84 56 37 \
                        | 88 59 39 | 90 60 40 | 93 62 42 | 99 66 44 | 104 69 46 | 108 72 48 | 113 75 50 | 116 77 52";
    let mut n = 0;
    for (series, text) in [(Series::Bsw, COARSE), (Series::Bsf, FINE)] {
        let threads: Vec<Thread> = series
            .threads()
            .into_iter()
            .filter(|t| t.in_handbook_tables())
            .collect();
        let read: Vec<&str> = text.split('|').collect();
        assert_eq!(threads.len(), read.len());
        for (t, row) in threads.iter().zip(read) {
            let v: Vec<f64> = row
                .split_whitespace()
                .map(|x| x.parse::<f64>().unwrap() / 10000.0)
                .collect();
            for (fit, want) in [(Fit::Free, v[0]), (Fit::Medium, v[1]), (Fit::Close, v[2])] {
                let tol = whitworth::pitch_tolerance(t.diameter().unwrap(), t.tpi().unwrap(), fit)
                    .unwrap();
                assert!(
                    (tol.inches() - want).abs() < 1e-9,
                    "{t} {fit}: {tol:?} against {want}"
                );
                n += 1;
            }
            assert_eq!(
                t.limits(Class::new(Fit::Loose, Side::Internal))
                    .unwrap()
                    .pitch_tolerance,
                inches(v[0])
            );
        }
    }
    assert_eq!(n, 123);
}

/// Class 1 screw maximum pitch diameters of tables 149 and 150 (column 6), as the database holds them; 40 of 41
/// are the rule's, the 41st is the misprint.
#[test]
fn printed_class_1_screw_pitch_max() {
    const BSW: [u32; 22] = [
        1083, 1596, 2166, 2753, 3332, 3898, 4442, 5067, 5642, 6267, 6832, 8008, 9165, 10295, 11545,
        13886, 16162, 18514, 20818, 23328, 25589, 28089,
    ];
    const BSF: [u32; 19] = [
        1666, 1949, 2243, 2555, 2821, 3416, 4003, 4582, 5207, 5773, 6398, 6942, 7567, 8142, 9332,
        10508, 11758, 12915, 14165,
    ];
    let mut differ = Vec::new();
    for (series, read) in [(Series::Bsw, &BSW[..]), (Series::Bsf, &BSF[..])] {
        let threads: Vec<Thread> = series
            .threads()
            .into_iter()
            .filter(|t| t.in_handbook_tables())
            .collect();
        assert_eq!(threads.len(), read.len());
        for (t, &v) in threads.iter().zip(read) {
            let l = t.limits(Class::new(Fit::Loose, Side::External)).unwrap();
            if l.limits.pitch_max != Some(inches(f64::from(v) / 10000.0)) {
                differ.push(t.designation());
                assert!(l.misprint_not_followed.is_some());
            }
        }
    }
    assert_eq!(differ, vec!["2-1/4 BSW".to_string()]);
}

#[test]
fn series_and_names() {
    assert_eq!(BSW_SIZES.len(), 36);
    assert_eq!(BSF_SIZES.len(), 30);
    assert_eq!(whitworth::all_threads().len(), 92);
    assert_eq!(oracle::limits_file_threads().len(), 41);
    for s in Series::ALL {
        assert_eq!(Series::from_name(s.name()), Some(s));
        assert_eq!(Series::from_name(s.title()), Some(s));
    }
    for c in Class::ALL {
        // The name is the fit's, as the limits file's column `class` writes it; the side is asked for apart.
        assert_eq!(c.name(), c.fit().name());
        assert_eq!(Class::from_name_and_side(c.name(), c.side()), Some(c));
        assert_eq!(c.to_string(), format!("{} {}", c.name(), c.side()));
        assert_eq!(Class::from_name(&c.to_string()), Some(c));
    }
    for f in Fit::ALL {
        assert_eq!(Fit::from_name(f.name()), Some(f));
        assert_eq!(Fit::from_name(&format!("class {}", f.number())), Some(f));
    }
    assert_eq!(
        Class::from_name("1-1/2 nut"),
        Some(Class::new(Fit::Free, Side::Internal))
    );
    for t in whitworth::all_threads() {
        assert_eq!(Thread::from_designation(&t.designation()).unwrap(), t);
        assert_eq!(t.to_string(), t.designation());
        if let (Some(d), Some(n)) = (t.diameter(), t.tpi()) {
            assert_eq!(whitworth::find(d, n).unwrap(), t);
            let spaced = t.designation().replace('-', " ");
            assert_eq!(Thread::from_designation(&spaced).unwrap(), t);
            let with_tpi = format!("{}-{} {}", t.nominal(), n, t.series());
            assert_eq!(
                Thread::from_designation(&with_tpi).unwrap(),
                t,
                "{with_tpi}"
            );
            assert_eq!(
                Thread::inch(t.series(), t.thirty_seconds().unwrap()),
                Some(t)
            );
        }
    }
    assert_eq!(
        Thread::from_designation("1 1/8in bsw")
            .unwrap()
            .designation(),
        "1-1/8 BSW"
    );
    assert_eq!(
        Thread::from_designation("BA 2").unwrap().designation(),
        "2BA"
    );
    assert_eq!(Thread::from_designation("2 BA").unwrap().nominal(), "2");
    assert!(Thread::from_designation("1/4-26 BSW").is_err());
    assert!(Thread::from_designation("5/32 BSW").is_err());
    assert!(Thread::from_designation("26BA").is_err());
    // threads per inch after the size, in digits alone
    assert_eq!(
        Thread::from_designation("2-4 1/2 BSW")
            .unwrap()
            .designation(),
        "2 BSW"
    );
    for bad in [
        "2-+4 1/2 BSW",
        "2-4 +1/2 BSW",
        "2-4 1/+2 BSW",
        "+2-4 1/2 BSW",
    ] {
        assert!(Thread::from_designation(bad).is_err(), "{bad}");
    }
    assert!(whitworth::find(inches(0.25), 19.0).is_err());
    assert_eq!(
        whitworth::find(inches(0.2188), 28.0).unwrap().designation(),
        "7/32 BSF"
    );
}

/// A thread of a table size by the free function is the table's (with its misprint named); any other size is the
/// rule beyond the tables, never as if printed.
#[test]
fn the_free_function_says_where_its_limits_stand() {
    let c = Class::new(Fit::Loose, Side::External);
    let table = whitworth::limits_by_rule(inches(2.25), 4.0, c).unwrap();
    assert_eq!(table.provenance, Provenance::HandbookTable);
    assert!(table.misprint_not_followed.is_some());
    let other = whitworth::limits_by_rule(inches(2.25), 5.0, c).unwrap();
    assert_eq!(other.provenance, Provenance::HandbookConstruction);
    let big = Thread::from_designation("6 BSW")
        .unwrap()
        .limits_by_rule(c)
        .unwrap();
    assert_eq!(big.provenance, Provenance::HandbookConstruction);
    assert!(whitworth::limits_by_rule(inches(0.1), 4.0, c).is_err());
    assert!(matches!(
        failure(&whitworth::limits_by_rule(inches(1.0), 7.3, c)),
        Some(ThreadError::NotAThread {
            why: Broken::TpiNotAMultipleOfEighth
        })
    ));
    assert!(matches!(
        failure(&whitworth::limits_by_rule(inches(f64::NAN), 7.0, c)),
        Some(ThreadError::NotFinite { .. })
    ));
    assert!(matches!(
        failure(&whitworth::limits_by_rule(inches(1.0), 0.0, c)),
        Some(ThreadError::OutOfRange { .. })
    ));
}

/// Hostile numbers to every public function: an error or a finite answer, never a panic.
#[test]
fn hostile_input_never_panics() {
    let mut answered = 0;
    for &d in &HOSTILE_F64 {
        for &n in &HOSTILE_F64 {
            let _ = whitworth::find(inches(d), n);
            let _ = whitworth::find_ba(Length::from_mm(d), Length::from_mm(n));
            if let Ok(b) = whitworth::basic(inches(d), n) {
                assert!(b.pitch_diameter.inches().is_finite() && b.minor.inches() > 0.0);
            }
            if let Ok(c) = whitworth::american_truncated_crests(inches(d), n) {
                assert!(c.nut_minor_max.inches().is_finite());
            }
            for f in Fit::ALL {
                if let Ok(t) = whitworth::pitch_tolerance(inches(d), n, f) {
                    assert!(t.inches().is_finite());
                }
            }
            for c in Class::ALL {
                match whitworth::limits_by_rule(inches(d), n, c) {
                    Ok(l) => {
                        answered += 1;
                        for (_, v) in l.limits.named() {
                            assert!(v.is_none_or(|x| x.inches().is_finite()));
                        }
                        let _ = l.limits.to_mm_as_written();
                    }
                    Err(e) => assert!(!e.to_string().is_empty()),
                }
            }
        }
    }
    assert!(answered > 0);
}

/// A sweep of ordinary and odd diameters and pitches through every class.
#[test]
fn sweep_never_panics() {
    let mut d = 0.01;
    let mut answered = 0;
    while d < 1000.0 {
        for n in [
            0.125, 1.0, 2.875, 3.25, 4.0, 4.5, 26.0, 40.0, 60.0, 200.0, 999.875, 1000.0,
        ] {
            for c in Class::ALL {
                if let Ok(l) = whitworth::limits_by_rule(inches(d), n, c) {
                    answered += 1;
                    assert!(l.pitch_tolerance.inches() > 0.0);
                    let p = l.limits;
                    assert!(p.pitch_max >= p.pitch_min);
                }
            }
        }
        d *= 1.37;
    }
    assert!(answered > 0);
}

#[test]
fn hostile_text_never_panics() {
    for s in HOSTILE_TEXT {
        let _ = Series::from_name(s);
        let _ = Class::from_name(s);
        let _ = Fit::from_name(s);
        assert!(Thread::from_designation(s).is_err(), "{s:?}");
        for suffix in [" BSW", " BSF", "BA", " BA"] {
            let _ = Thread::from_designation(&format!("{s}{suffix}"));
            let _ = Thread::from_designation(&format!("{s}-{s}{suffix}"));
        }
    }
    for n in HOSTILE_U64 {
        if let Ok(n) = u8::try_from(n) {
            if let Some(t) = Thread::ba(n) {
                assert!(t.basic().is_ok());
            }
            let _ = whitworth::ba_rule_pitch(n);
        }
        if let Ok(n) = u16::try_from(n) {
            for s in Series::ALL {
                if let Some(t) = Thread::inch(s, n) {
                    assert!(t.basic().is_ok());
                    let _ = t.american_truncated_crests();
                }
            }
        }
    }
}

/// The review's finding W1: from about 135 threads per inch the nut's largest minor diameter reached its largest
/// pitch diameter. Now refused.
#[test]
fn a_nut_minor_reaching_its_pitch_diameter_is_refused() {
    let close_nut = Class::new(Fit::Close, Side::Internal);
    for (d, n) in [(0.3, 1000.0), (0.01, 135.0)] {
        assert!(
            matches!(
                failure(&whitworth::limits_by_rule(inches(d), n, close_nut)),
                Some(ThreadError::NotAThread { .. })
            ),
            "{d} {n}"
        );
    }
    // The class column of the limits file is the fit's name; the side is asked for apart.
    assert_eq!(close_nut.name(), "close (class 3)");
    assert_eq!(
        Class::from_name_and_side("close (class 3)", Side::Internal),
        Some(close_nut)
    );
}

/// The review's finding on the truncated crests: `american_truncated_crests(0.0013, 1000.0)` gave the screw's
/// largest major diameter 0.0012 in with the minus tolerance 0.0031 in (0.052 p + 0.0030), a smallest of -0.0019
/// in, while the minor diameter was positive. Now refused: at 1000 threads per inch 0.0032 in is refused (a
/// smallest of 0) and 0.0033 in given (0.0032 less 0.0031); every answer of a sweep has a smallest above zero.
/// The sizes of the tables keep their crests (`crest_table_every_cell`).
#[test]
fn a_screw_major_tolerance_passing_the_largest_major_diameter_is_refused() {
    let refused = |d: f64| {
        matches!(
            failure(&whitworth::american_truncated_crests(inches(d), 1000.0)),
            Some(ThreadError::NotAThread {
                why: Broken::ScrewMajorNotPositive
            })
        )
    };
    assert!(whitworth::basic(inches(0.0013), 1000.0).is_ok());
    assert!(refused(0.0013) && refused(0.0032));
    let c = whitworth::american_truncated_crests(inches(0.0033), 1000.0).unwrap();
    assert_eq!(
        (c.screw_major_max, c.screw_major_tolerance),
        (inches(0.0032), inches(0.0031))
    );
    let mut answered = 0;
    for k in 1..=400 {
        let d = f64::from(k) / 10000.0;
        for n in [40.0, 135.0, 360.0, 1000.0] {
            if let Ok(c) = whitworth::american_truncated_crests(inches(d), n) {
                answered += 1;
                assert!(c.screw_major_max > c.screw_major_tolerance, "{d} {n}");
            }
        }
    }
    assert!(answered > 0);
}

/// The accepted ranges end at `MAX_DIAMETER_IN` and `MAX_TPI` (and the BA numbers at `MAX_DIAMETER_IN` too): at
/// the bound a number is not out of range, just beyond it is.
#[test]
fn the_accepted_ranges_end_at_their_bounds() {
    let out =
        |r: crate::Result<Thread>| matches!(failure(&r), Some(ThreadError::OutOfRange { .. }));
    let (d, n) = (1000.0, 1000.0); // the documented bounds, as numbers
    assert_eq!((whitworth::MAX_DIAMETER_IN, whitworth::MAX_TPI), (d, n));
    let mm = Length::from_mm;
    assert!(!out(whitworth::find(inches(d), 4.0)) && out(whitworth::find(inches(d + 1e-9), 4.0)));
    assert!(!out(whitworth::find(inches(1.0), n)) && out(whitworth::find(inches(1.0), n + 1e-9)));
    assert!(
        !out(whitworth::find_ba(mm(d), mm(0.5))) && out(whitworth::find_ba(mm(d + 1e-9), mm(0.5)))
    );
    assert!(
        !out(whitworth::find_ba(mm(6.0), mm(d))) && out(whitworth::find_ba(mm(6.0), mm(d + 1e-9)))
    );
    assert!(whitworth::basic(inches(d), 4.0).is_ok());
    assert!(whitworth::basic(inches(d + 1e-9), 4.0).is_err());
}

/// The standards' worked values: the basic dimensions of BS 84 for 1/4 and 1 in BSW and 1/2 in BSF (effective and
/// core diameters, which the 1944 handbook's tables 149 and 150 print to four places), and BS 93's BA numbers
/// (major diameter and pitch).
#[test]
fn the_standards_worked_values() {
    for (des, major, pitch_diameter, minor) in [
        ("1/4 BSW", 0.25, 0.218, 0.186),
        ("1 BSW", 1.0, 0.92, 0.84),
        ("1/2 BSF", 0.5, 0.46, 0.42),
    ] {
        let b = inch_basic(Thread::from_designation(des).unwrap());
        assert_eq!(
            (b.major, b.pitch_diameter, b.minor),
            (inches(major), inches(pitch_diameter), inches(minor)),
            "{des}"
        );
    }
    let mm = Length::from_mm;
    for (n, major, pitch) in [
        (0, 6.0, 1.0),
        (2, 4.7, 0.81),
        (4, 3.6, 0.66),
        (6, 2.8, 0.53),
        (10, 1.7, 0.35),
    ] {
        let b = ba_basic(Thread::ba(n).unwrap()).basic;
        assert_eq!((b.major, b.pitch), (mm(major), mm(pitch)), "{n} BA");
    }
}
