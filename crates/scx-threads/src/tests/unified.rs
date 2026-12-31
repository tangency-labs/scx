// Written for solidcorex. Apache-2.0.
//! The unified family against the database: every row of `all/limits-unified.csv`, the ties and the kept cells
//! by name, and hostile input to every public function. (The unified rows of `catalogue/threads.csv` come with
//! the catalogue, row `LP2-A6`.)

use super::common::{
    Comparison, Covered, HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, compare, failure, read_csv,
};
use crate::catalogue;
use crate::error::{Broken, ThreadError};
use crate::num::{Decimal, Rounding};
use crate::types::{Inches, Provenance, Side};
use crate::unified::{
    self, Class, ClassLimits, Engagement, KEPT_AS_PRINTED, MISPRINTS_NOT_FOLLOWED, Options,
    Quantity, Series, Size, Tpi, oracle,
};

fn inch(x: f64) -> Inches {
    Inches::new(x)
}

/// A limit in inches, as the results hold them (`Some`, for `map` and for comparing with a limit).
#[allow(clippy::unnecessary_wraps)]
fn some(x: f64) -> Option<Inches> {
    Some(inch(x))
}

fn find(d: f64, n: f64) -> crate::Result<unified::Thread> {
    unified::find(inch(d), n)
}

fn find_in(s: Series, d: f64, n: f64) -> crate::Result<unified::Thread> {
    unified::find_in(s, inch(d), n)
}

fn limits(d: f64, n: f64, s: Series, c: Class, o: Options) -> crate::Result<ClassLimits> {
    unified::limits(inch(d), n, s, c, o)
}

fn thread(d: f64, tpi: f64) -> unified::Thread {
    find(d, tpi).unwrap()
}

fn plain() -> Options {
    Options {
        as_printed: false,
        ..Options::default()
    }
}

fn own(le: f64) -> Options {
    Options {
        length_of_engagement: some(le),
        ..Options::default()
    }
}

fn is_not_a_thread<T>(r: &crate::Result<T>) -> bool {
    matches!(failure(r), Some(ThreadError::NotAThread { .. }))
}

/// Every record and every column of `all/limits-unified.csv`. Every column is compared: the numbers exactly, the
/// text columns (family, series, designation, class, side, length of engagement basis) exactly, `limits_from`
/// through `Provenance`, and `note`, which is free text, only for being present (a row has a note exactly when a
/// cell of it is kept as printed or a misprint in it is not followed). `limits_from` is the library's own
/// provenance; the test `the_sizes_table_2_21_leaves_out_are_the_constructions` counts the rows it concerns.
#[test]
fn limits_file_every_row() {
    let table = read_csv("all/limits-unified.csv");
    let rows = oracle::limits_file_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["series", "designation", "class"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 2024,
            cells: 2024 * 23
        }
    );
}

/// The class 2A tolerance of 13/16-16 and 7/8-16 is the tie T = 0.004850 (based on 3/4 in): the construction
/// takes it to the even digit, 0.0048; the handbook prints 0.0049 and builds the smallest pitch diameter on it.
#[test]
fn the_two_ties_the_handbook_rounds_up_are_kept_as_printed() {
    for (d, pmin_printed, pmin_constructed) in [(0.8125, 0.7655, 0.7656), (0.875, 0.8280, 0.8281)] {
        let t = thread(d, 16.0);
        assert_eq!(t.series(), Series::Un16);
        let kept = t.limits(Class::A2).unwrap();
        assert_eq!(kept.pitch_tolerance, inch(0.0049));
        assert_eq!(kept.limits.pitch_min, some(pmin_printed));
        assert_eq!(kept.kept_as_printed.len(), 2);
        assert!(kept.kept_as_printed.iter().any(|k| {
            k.quantity == Quantity::PitchTolerance && k.printed_so && k.construction == inch(0.0048)
        }));
        assert!(
            kept.kept_as_printed
                .iter()
                .any(|k| k.quantity == Quantity::PitchMin && !k.printed_so)
        );
        let constructed = limits(d, 16.0, Series::Un16, Class::A2, plain()).unwrap();
        assert_eq!(constructed.pitch_tolerance, inch(0.0048));
        assert_eq!(constructed.limits.pitch_min, some(pmin_constructed));
        assert!(constructed.kept_as_printed.is_empty());
        assert_eq!(constructed.provenance, Provenance::HandbookConstruction);
    }
}

/// Ties go to the even digit everywhere else. The six-place T of 13/16-16 is a tie at four places; and every
/// three-place minor diameter whose four-place value ends in 5 is the even one, except the cells kept as printed.
#[test]
fn ties_go_to_the_even_digit() {
    let t = Decimal::parse("0.004850").unwrap();
    assert_eq!(
        t.quantize(4, Rounding::HalfEven).unwrap(),
        Decimal::parse("0.0048").unwrap()
    );

    let mut ties = 0;
    for th in oracle::limits_file_threads() {
        for class in th.classes() {
            let l = th.limits(class).unwrap();
            for (four, three, quantity) in [
                (
                    l.minor_min_four_places,
                    l.limits.minor_min,
                    Quantity::MinorMin,
                ),
                (
                    l.minor_max_four_places,
                    l.limits.minor_max,
                    Quantity::MinorMax,
                ),
            ] {
                let (Some(four), Some(three)) = (four, three) else {
                    continue;
                };
                let (four, three) = (four.inches(), three.inches());
                let digits = Decimal::from_f64_repr(four)
                    .unwrap()
                    .quantize(4, Rounding::Down)
                    .unwrap()
                    .coefficient();
                if digits % 10 != 5 {
                    continue;
                }
                if l.kept_as_printed.iter().any(|k| k.quantity == quantity) {
                    continue;
                }
                ties += 1;
                let at_three = |rounding| {
                    Decimal::from_f64_repr(four)
                        .unwrap()
                        .quantize(3, rounding)
                        .unwrap()
                        .to_f64()
                        .unwrap()
                };
                let (even, up) = (at_three(Rounding::HalfEven), at_three(Rounding::HalfUp));
                assert_eq!(three, even, "{} {}", th.designation(), class.name());
                if even != up {
                    assert_ne!(three, up);
                }
            }
        }
    }
    assert_eq!(ties, 47, "three-place ties");
}

/// Every cell kept as printed, by name, with the construction's value beside it.
#[test]
fn kept_cells_by_name() {
    // (diameter, tpi, class, quantity, printed, construction)
    let cases = [
        (0.625, 11.0, Class::A1, Quantity::Allowance, 0.0016, 0.0017),
        (0.625, 11.0, Class::A2, Quantity::Allowance, 0.0016, 0.0017),
        (
            0.8125,
            16.0,
            Class::A2,
            Quantity::PitchTolerance,
            0.0049,
            0.0048,
        ),
        (
            0.875,
            16.0,
            Class::A2,
            Quantity::PitchTolerance,
            0.0049,
            0.0048,
        ),
        (2.1875, 16.0, Class::A3, Quantity::PitchMin, 2.1428, 2.1429),
        (0.19, 36.0, Class::B2, Quantity::MinorMax, 0.166, 0.167),
        (1.5, 18.0, Class::B2, Quantity::MinorMax, 1.452, 1.453),
        (2.375, 6.0, Class::B2, Quantity::MinorMax, 2.226, 2.225),
    ];
    assert_eq!(cases.len(), KEPT_AS_PRINTED.len());
    for (d, n, class, q, printed, construction) in cases {
        let l = thread(d, n).limits(class).unwrap();
        let k = l.kept_as_printed.iter().find(|k| k.quantity == q).unwrap();
        assert!(k.printed_so);
        assert_eq!(
            (k.value, k.construction),
            (inch(printed), inch(construction)),
            "{d}-{n} {}",
            class.name()
        );
    }
    // 5/8-11: every limit of classes 1A and 2A is built on the printed allowance.
    let l = thread(0.625, 11.0).limits(Class::A2).unwrap();
    assert_eq!(l.limits.major_max, some(0.6234));
    assert_eq!(l.limits.major_min, some(0.6113));
    assert_eq!(l.limits.pitch_max, some(0.5644));
    // #10-36: the four-place value beside the kept three-place cell is the construction's.
    let l = thread(0.19, 36.0).limits(Class::B2).unwrap();
    assert_eq!(
        (l.limits.minor_max, l.minor_max_four_places),
        (some(0.166), some(0.1669))
    );
}

/// The misprints of the handbook are not followed: the construction's value is given and the row says so.
#[test]
fn misprints_are_not_followed() {
    assert_eq!(MISPRINTS_NOT_FOLLOWED.len(), 2);
    let l = thread(6.0, 4.0).limits(Class::A2).unwrap();
    assert_eq!(l.limits.pitch_max, some(5.8339));
    assert_eq!(l.misprint_not_followed.map(|m| m.printed), Some("5.8338"));
    let l = thread(0.4375, 36.0).limits(Class::A2).unwrap();
    assert_eq!(l.allowance, some(0.001));
    assert_eq!(l.misprint_not_followed.map(|m| m.printed), Some("0.0011"));
}

/// A thread in no series is a special thread by the same construction.
#[test]
fn a_special_thread_in_no_series() {
    assert!(find(0.3, 30.0).is_err());
    let l = limits(0.3, 30.0, Series::Uns, Class::A2, Options::default()).unwrap();
    assert_eq!(l.provenance, Provenance::HandbookConstruction);
    assert_eq!(
        l.engagement,
        Engagement::NinePitches {
            based_on: inch(0.25)
        }
    );
    assert_eq!(l.side, Side::External);
    let pmax = l.limits.pitch_max.unwrap();
    let pmin = l.limits.pitch_min.unwrap();
    assert!(pmax > pmin && pmin > inch(0.0));
    // Beyond the ranges the tolerance is based on the diameter itself.
    let big = limits(20.0, 4.0, Series::Uns, Class::B3, Options::default()).unwrap();
    assert_eq!(
        big.engagement,
        Engagement::NinePitches {
            based_on: inch(20.0)
        }
    );
    assert_eq!(
        oracle::engagement_basis(big.engagement).unwrap(),
        "nine pitches; tolerance based on a diameter of 20 in"
    );
    // A length of engagement of one's own changes the tolerance and keeps no printed cell.
    let long = limits(
        0.8125,
        16.0,
        Series::Un16,
        Class::A2,
        Options {
            length_of_engagement: some(2.0),
            as_printed: true,
        },
    )
    .unwrap();
    assert!(long.pitch_tolerance > inch(0.0049));
    assert!(long.kept_as_printed.is_empty());
    // A thread of a series in a class the database does not list is worked out by the construction.
    let l = thread(1.5, 8.0).limits(Class::A1).unwrap();
    assert_eq!(l.provenance, Provenance::HandbookConstruction);
}

/// A length of engagement of one's own is the one the result names, with the diameter the series puts in the
/// formula: 1/4-20 UNC over 0.5 in takes 0.5 in into its tolerance, a wider one than over its one diameter, and
/// 13/16-16 over 2 in keeps the 3/4 in its range bases the tolerance on. Without one, the series' own.
#[test]
fn a_length_of_engagement_of_ones_own_is_the_one_named() {
    let given = |length, based_on| Engagement::Given {
        length: inch(length),
        based_on: inch(based_on),
    };
    let one = limits(0.25, 20.0, Series::Unc, Class::A2, Options::default()).unwrap();
    assert_eq!(one.engagement, Engagement::OneDiameter);
    let long = limits(0.25, 20.0, Series::Unc, Class::A2, own(0.5)).unwrap();
    assert_eq!(long.engagement, given(0.5, 0.25));
    assert!(long.pitch_tolerance > one.pitch_tolerance);
    let l = limits(0.8125, 16.0, Series::Un16, Class::A2, own(2.0)).unwrap();
    assert_eq!(l.engagement, given(2.0, 0.75));
    assert_eq!(
        unified::engagement(inch(0.8125), 16.0, Series::Un16).unwrap(),
        Engagement::NinePitches {
            based_on: inch(0.75)
        }
    );
}

/// The provenance and the cells kept as printed pick the handbook's row by one test: 0.62501 in, which `find` takes
/// for 5/8 in, is worked out with that diameter, keeps no printed cell and is the construction's; 5/8-11 UNC itself
/// keeps the printed allowance and is the handbook's table.
#[test]
fn a_diameter_near_a_size_is_the_constructions() {
    assert_eq!(find(0.62501, 11.0).unwrap(), thread(0.625, 11.0));
    let near = limits(0.62501, 11.0, Series::Unc, Class::A2, Options::default()).unwrap();
    assert_eq!(near.provenance, Provenance::HandbookConstruction);
    assert!(near.kept_as_printed.is_empty());
    assert_eq!(near.allowance, some(0.0017));
    let exact = thread(0.625, 11.0).limits(Class::A2).unwrap();
    assert_eq!(exact.provenance, Provenance::HandbookTable);
    assert_eq!(exact.allowance, some(0.0016));
}

/// The handbook's own series tables list the standard-series pairs too (`primary/h28_unified.json`, `series`).
#[test]
fn handbook_series_tables() {
    let counts: Vec<usize> = [
        Series::Un4,
        Series::Un6,
        Series::Un8,
        Series::Un12,
        Series::Un16,
        Series::Un20,
        Series::Un28,
        Series::Un32,
    ]
    .iter()
    .map(|s| s.table_pairs().len())
    .collect();
    assert_eq!(counts, vec![29, 43, 49, 56, 59, 37, 22, 17]);
    assert_eq!(Series::Unc.table_pairs().len(), 33);
    assert!(Series::Uns.table_pairs().is_empty());
    let t = unified::pitch_tolerance_2a(inch(0.8125), 16.0, Series::Un16).unwrap();
    assert_eq!(t, Decimal::parse("0.004850").unwrap());
    assert_eq!(
        unified::engagement(inch(1.0), 14.0, Series::Uns).unwrap(),
        Engagement::OneDiameter
    );
    assert!(unified::pitch_tolerance_2a(inch(f64::NAN), 16.0, Series::Un16).is_err());
    assert!(unified::engagement(inch(1.0), f64::INFINITY, Series::Uns).is_err());
}

#[test]
fn basic_dimensions() {
    let b = thread(0.25, 20.0).basic().unwrap();
    assert_eq!(b.pitch, inch(0.05));
    assert_eq!(b.pitch_diameter, inch(0.25 - 0.649519 * 0.05));
    assert_eq!(b.major, inch(0.25));
}

#[test]
fn names_round_trip() {
    for s in Series::ALL {
        assert_eq!(Series::from_name(s.name()), Some(s));
    }
    for c in Class::ALL {
        assert_eq!(Class::from_name(c.name()), Some(c));
    }
    for t in unified::all_threads() {
        assert_eq!(
            Size::parse(&t.nominal()),
            Some(t.size()),
            "{}",
            t.designation()
        );
        assert_eq!(
            unified::Thread::new(t.series(), t.size(), t.tpi_exact()),
            Some(t)
        );
        for sp in [unified::Spelling::Spaced, unified::Spelling::Hyphenated] {
            let written = t.designation_spelled(sp);
            assert_eq!(unified::Thread::from_designation(&written), Ok(t));
            let (size, tpi) = (t.size().label(sp), t.tpi_exact().label(sp));
            let spaced = format!("{size} - {tpi} {}", t.series().symbol());
            assert_eq!(spaced.replace(" - ", "-"), written);
            assert_eq!(
                unified::Thread::from_designation(&spaced),
                Ok(t),
                "{spaced}"
            );
            assert_eq!(
                catalogue::read(&spaced).map(|r| r.thread.designation()),
                Ok(t.designation()),
                "{spaced}"
            );
        }
        assert_eq!(
            unified::Thread::from_designation(&oracle::designation(t)),
            Ok(t)
        );
    }
    assert_eq!(unified::all_threads().len(), 487);
}

/// Hostile numbers to every public function: an error or a finite answer, never a panic.
#[test]
fn hostile_input_never_panics() {
    let mut answered = 0;
    for &d in &HOSTILE_F64 {
        for &n in &HOSTILE_F64 {
            let _ = find(d, n);
            let _ = unified::pitch_tolerance_2a(inch(d), n, Series::Un16);
            let _ = unified::engagement(inch(d), n, Series::Uns);
            for s in Series::ALL {
                let _ = find_in(s, d, n);
            }
            match unified::basic(inch(d), n) {
                Ok(b) => {
                    assert!(b.pitch_diameter.inches().is_finite() && b.minor_external > inch(0.0));
                }
                Err(e) => assert!(!e.to_string().is_empty()),
            }
            for s in [Series::Unc, Series::Unef, Series::Uns] {
                for c in Class::ALL {
                    for le in [None, Some(f64::NAN), Some(0.0), Some(0.5), Some(1e300)] {
                        for as_printed in [true, false] {
                            let o = Options {
                                length_of_engagement: le.map(inch),
                                as_printed,
                            };
                            if let Ok(l) = limits(d, n, s, c, o) {
                                answered += 1;
                                for (_, v) in l.limits.named() {
                                    assert!(v.is_none_or(|v| v.inches().is_finite()));
                                }
                                let _ = oracle::engagement_basis(l.engagement);
                                let _ = l.limits.to_mm_as_written();
                                assert!(l.pitch_tolerance.inches().is_finite());
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(answered > 0);
    let refused = |r: crate::Result<ClassLimits>| failure(&r).copied();
    assert!(matches!(
        refused(limits(
            f64::NAN,
            20.0,
            Series::Uns,
            Class::A2,
            Options::default()
        )),
        Some(ThreadError::NotFinite { .. })
    ));
    assert!(matches!(
        refused(limits(1.0, 0.0, Series::Uns, Class::A2, Options::default())),
        Some(ThreadError::OutOfRange { .. })
    ));
    assert_eq!(
        refused(limits(
            0.05,
            4.0,
            Series::Uns,
            Class::A2,
            Options::default()
        )),
        Some(ThreadError::NotAThread {
            why: Broken::PitchTooCoarse
        })
    );
    assert!(matches!(
        failure(&find(0.3, 30.0)),
        Some(ThreadError::NotFound { .. })
    ));
}

/// A sweep of ordinary and odd diameters and pitches through every class.
#[test]
fn sweep_never_panics() {
    let mut d = 0.03;
    while d < 40.0 {
        for n in [
            0.5, 1.0, 3.9, 4.0, 4.5, 12.9, 13.0, 27.0, 80.0, 200.0, 999.0,
        ] {
            // The series sets only the length of engagement and the printed cells: one of each kind.
            for s in [Series::Unc, Series::Unef, Series::Uns] {
                for c in Class::ALL {
                    if let Ok(l) = limits(d, n, s, c, Options::default()) {
                        assert!(l.pitch_tolerance.inches().is_finite());
                    }
                }
            }
        }
        d *= 1.37;
    }
}

#[test]
fn hostile_text_never_panics() {
    for s in HOSTILE_TEXT {
        let _ = Size::parse(s);
        let _ = Series::from_name(s);
        let _ = Class::from_name(s);
        let _ = Decimal::parse(s);
        assert!(unified::Thread::from_designation(s).is_err(), "{s:?}");
    }
    assert_eq!(Size::sixteenths(u32::MAX), None);
    assert_eq!(Size::number(13), None);
    assert_eq!(Tpi::whole(40000).value(), 40000.0);
    for n in HOSTILE_U64 {
        if let Ok(n) = u8::try_from(n) {
            let _ = Size::number(n).map(|s| s.label(unified::Spelling::Spaced));
        }
        if let Ok(n) = u16::try_from(n) {
            assert_eq!(Tpi::whole(n).value(), f64::from(n));
        }
        if let Ok(n) = u32::try_from(n) {
            let odd = Size::from_ten_thousandths(n);
            let _ = odd.label(unified::Spelling::Spaced);
            let _ = odd.label(unified::Spelling::Hyphenated);
            let _ = Size::sixteenths(n);
            let tpi = Tpi::from_halves(n);
            let _ = tpi.label(unified::Spelling::Spaced);
            for s in Series::ALL {
                let _ = unified::Thread::new(s, odd, tpi);
                let _ = unified::Thread::new(s, odd, Tpi::whole(20));
            }
        }
    }
}

/// The 38 threads that table 2.21 leaves out (handbook sec. 2 par. 11, text lines 3450-3456;
/// `unified::OMITTED_FROM_TABLE_2_21`) are worked out by the handbook's construction, not printed in its table:
/// 152 rows of the limits file, each class of those threads. The database's file says the same since its label
/// was corrected (`limits_file_every_row` compares the column), and its label is the library's provenance.
#[test]
fn the_sizes_table_2_21_leaves_out_are_the_constructions() {
    let mut left_out = 0;
    for t in oracle::limits_file_threads() {
        for class in t.classes() {
            let l = t.limits(class).unwrap();
            assert_eq!(
                oracle::limits_from(t, class, &l),
                l.provenance,
                "{t} {class}"
            );
            if t.omitted_from_table_2_21() {
                left_out += 1;
                assert_eq!(
                    l.provenance,
                    Provenance::HandbookConstruction,
                    "{t} {class}"
                );
            } else if t.series() != Series::Uns {
                assert_eq!(l.provenance, Provenance::HandbookTable, "{t} {class}");
            }
        }
    }
    assert_eq!(left_out, 152);
}

/// A coarse pitch just above the smallest diameter it takes gave a largest minor diameter of zero or below once
/// the allowance was taken off, and a pitch finer than about 370 threads per inch gave crossing limits and an
/// external thread that did not fit the internal one. Now refused.
#[test]
fn limits_that_are_no_thread_are_refused() {
    let invalid = |d: f64, n: f64, s: Series, c: Class| {
        let got = limits(d, n, s, c, Options::default());
        assert!(is_not_a_thread(&got), "{d} {n} {s:?} {c}: {got:?}");
    };
    invalid(1.23, 1.0, Series::Uns, Class::A2);
    invalid(0.41, 3.0, Series::Uns, Class::A2);
    invalid(0.06, 20.5, Series::Uns, Class::A2);
    invalid(0.002, 640.0, Series::Uns, Class::A2);
    invalid(0.01, 128.0, Series::Uns, Class::A2);
    invalid(0.154, 675.0, Series::Uns, Class::B3);
    invalid(0.275, 4.5, Series::Uns, Class::A2);
    invalid(0.0013, 1000.0, Series::Unc, Class::A1);
    invalid(0.27384196342643613, 4.5, Series::Unc, Class::A1);
    invalid(0.27384196342643613, 4.5, Series::Unc, Class::A2);
    invalid(0.1778279410038923, 1000.0, Series::Unc, Class::B3);
    invalid(0.2985382618917959, 1000.0, Series::Unc, Class::B2);
    // The fit of 3A with 3B at 370 threads per inch: refused for every class, external and internal.
    for c in Class::ALL {
        let got = limits(0.13837, 370.0, Series::Uns, c, Options::default());
        assert_eq!(
            failure(&got),
            Some(&ThreadError::NotAThread {
                why: Broken::MinorDiametersCross
            })
        );
    }
    // basic() still gives the basic dimensions of 1.23 in at 1 thread per inch.
    assert!(unified::basic(inch(1.23), 1.0).is_ok_and(|b| b.minor_external > inch(0.0)));
    // Up to 80 threads per inch, the handbook's range, the external classes fit the internal ones from 0.06 in.
    for k in (600..=60000).step_by(251) {
        let d = f64::from(k) / 10000.0;
        for n in [80.0, 64.0, 32.0, 20.0, 8.0] {
            if 1.5 / n > d {
                continue;
            }
            let a = limits(d, n, Series::Uns, Class::A3, Options::default()).unwrap();
            let b = limits(d, n, Series::Uns, Class::B3, Options::default()).unwrap();
            assert!(a.limits.minor_max <= b.limits.minor_min, "{d} {n}");
        }
    }
}

/// The accepted ranges end at `MAX_DIAMETER_IN` and `MAX_TPI`: at the bound a number is not out of range, just
/// beyond it is.
#[test]
fn the_accepted_ranges_end_at_their_bounds() {
    let out = |r: crate::Result<unified::Thread>| {
        matches!(failure(&r), Some(ThreadError::OutOfRange { .. }))
    };
    let (d, n) = (1000.0, 1000.0); // the documented bounds, as numbers
    assert_eq!((unified::MAX_DIAMETER_IN, unified::MAX_TPI), (d, n));
    assert!(!out(find(d, 4.0)) && out(find(d + 1e-9, 4.0)));
    assert!(!out(find(1.0, n)) && out(find(1.0, n + 1e-9)));
    assert!(!out(find_in(Series::Uns, d, 4.0)) && out(find_in(Series::Uns, d + 1e-9, 4.0)));
    assert!(unified::basic(inch(d), 4.0).is_ok());
    assert!(matches!(
        failure(&unified::basic(inch(d + 1e-9), 4.0)),
        Some(ThreadError::OutOfRange { .. })
    ));
    assert!(matches!(
        failure(&unified::basic(inch(1.0), n + 1e-9)),
        Some(ThreadError::OutOfRange { .. })
    ));
}

// ---------------------------------------------------------------------------------------------------------------
// The module's own checks
// ---------------------------------------------------------------------------------------------------------------

#[test]
fn series_have_the_database_counts() {
    let counts: Vec<usize> = Series::ALL.iter().map(|s| s.threads().len()).collect();
    assert_eq!(
        counts,
        vec![33, 24, 25, 22, 41, 48, 50, 57, 29, 18, 10, 130]
    );
}

/// `Thread::new` agrees with the listing, over every size of the grids and beyond, at every whole and half
/// number of threads per inch up to 100.
#[test]
fn membership_agrees_with_the_lists() {
    let lists: Vec<Vec<unified::Thread>> = Series::ALL.iter().map(|s| s.threads()).collect();
    let mut sizes: Vec<u32> = (0..=12)
        .map(|n| Size::number(n).unwrap().ten_thousandths())
        .collect();
    sizes.extend((1..=200).map(|k| 625 * k));
    sizes.extend(unified::UNS_EXTRA.iter().map(|(u, _)| *u));
    sizes.extend([3900, 1, 6249, 6251]);
    sizes.sort_unstable();
    sizes.dedup(); // #5 is 2/16 in, and the extra special sizes are on the grid
    let mut found = 0;
    for (s, list) in Series::ALL.iter().zip(&lists) {
        for &u in &sizes {
            for h in 1..=200 {
                let (size, tpi) = (Size::from_ten_thousandths(u), Tpi::from_halves(h));
                let t = unified::Thread::new(*s, size, tpi);
                assert_eq!(
                    t.is_some(),
                    list.iter()
                        .any(|x| x.size() == size && x.tpi_exact() == tpi),
                    "{s} {u} {h}"
                );
                found += usize::from(t.is_some());
            }
        }
    }
    assert_eq!(found, 487);
}

#[test]
fn tpi_is_exact_for_every_value() {
    assert_eq!(Tpi::whole(40000).value(), 40000.0);
    assert_eq!(Tpi::whole(u16::MAX).value(), 65535.0);
    assert_eq!(Tpi::from_halves(65535).value(), 32767.5);
    assert_eq!(Tpi::from_halves(u32::MAX).value(), 2147483647.5);
    assert_eq!(Tpi::whole(4).label(unified::Spelling::Spaced), "4");
    assert_eq!(
        Tpi::from_halves(9).label(unified::Spelling::Spaced),
        "4 1/2"
    );
}

#[test]
fn designations_parse_in_either_spelling() {
    assert_eq!(
        unified::Thread::from_designation("  1/4-20   unc ").map(unified::Thread::designation),
        Ok("1/4-20 UNC".to_string())
    );
    // spaces round the hyphen before the threads per inch
    for (text, want) in [
        ("1/4 - 20 UNC", "1/4-20 UNC"),
        ("#10 -24 unc", "#10-24 UNC"),
        ("1 1/8- 7 UNC", "1 1/8-7 UNC"),
        ("1-1/8\t-\u{a0}7 UNC", "1 1/8-7 UNC"),
        ("2 - 4 1/2 UNC", "2-4 1/2 UNC"),
        ("0.390 - 27 UNS", "0.390-27 UNS"),
    ] {
        assert_eq!(
            unified::Thread::from_designation(text).map(unified::Thread::designation),
            Ok(want.to_string()),
            "{text}"
        );
    }
    for bad in [
        "",
        "UNC",
        "1/4-20UNC",
        "1/4 20 UNC",
        "1/ 4-20 UNC",
        "1/4 - - 20 UNC",
        "1/4 - 21 UNC",
        // four holes of 1/2-16 as well as 4 1/2-16
        "4 - 1/2-16 UN",
        "1 - 1/8 - 7 UNC",
        "1 -1/8-7 UNC",
        "2-4 - 1/2 UNC",
        "2-4 -1/2 UNC",
        "1/4-21 UNC",
        "1/4-20 UNF",
        "1/4-20",
        "#10-24 UN",
        "\u{0}",
        "1/4-20 UNC-2A",
    ] {
        assert!(unified::Thread::from_designation(bad).is_err(), "{bad:?}");
    }
    assert!(catalogue::read("4 - 1/2-16 UN").is_err());
}

/// The handbook's sentence on table 2.21: 14 secondary 4UN sizes over 2.5 in, 8 6UN sizes over 5 in, 16 8UN
/// sizes over 4 in.
#[test]
fn sizes_omitted_from_table_2_21() {
    let omitted: Vec<unified::Thread> = unified::all_threads()
        .into_iter()
        .filter(|t| t.omitted_from_table_2_21())
        .collect();
    let count = |s: Series| omitted.iter().filter(|t| t.series() == s).count();
    assert_eq!(
        (count(Series::Un4), count(Series::Un6), count(Series::Un8)),
        (14, 8, 16)
    );
    assert_eq!(omitted.len(), 38);
    let t = thread(5.625, 4.0);
    assert!(t.omitted_from_table_2_21() && !t.printed_in(Class::B2));
    assert_eq!(
        t.limits(Class::B2).unwrap().provenance,
        Provenance::HandbookConstruction
    );
    for (d, n) in [(2.5, 4.0), (2.75, 4.0), (5.0, 6.0), (4.0, 8.0)] {
        let t = thread(d, n);
        assert!(
            !t.omitted_from_table_2_21() && t.printed_in(Class::A2),
            "{t}"
        );
    }
}

#[test]
fn labels() {
    let t = thread(1.125, 7.0);
    assert_eq!(t.designation(), "1 1/8-7 UNC");
    assert_eq!(thread(2.0, 4.5).designation(), "2-4 1/2 UNC");
    assert_eq!(thread(1.1875, 18.0).designation(), "1 3/16-18 UNEF");
    assert_eq!(
        thread(1.1875, 18.0).designation_spelled(unified::Spelling::Hyphenated),
        "1-3/16-18 UNEF"
    );
    assert_eq!(
        thread(2.0, 4.5).designation_spelled(unified::Spelling::Hyphenated),
        "2-4-1/2 UNC"
    );
    assert_eq!(thread(0.39, 27.0).designation(), "0.390-27 UNS");
    assert_eq!(thread(1.0625, 12.0).designation(), "1 1/16-12 UN");
    assert_eq!(thread(1.375, 24.0).nominal(), "1 3/8");
    assert_eq!(thread(1.125, 10.0).nominal(), "1 1/8");
    assert_eq!(thread(1.125, 10.0).to_string(), "1 1/8-10 UNS");
    assert_eq!(oracle::designation(thread(1.1875, 18.0)), "1-3/16-18 UNEF");
    assert_eq!(Series::Un16.to_string(), "16UN");
    assert_eq!(Class::B3.to_string(), "3B");
    assert_eq!(Size::parse("1 1/8"), Size::sixteenths(18));
    assert_eq!(Size::parse("1-1/8"), Size::sixteenths(18));
    assert_eq!(Size::parse("#10"), Size::number(10));
    assert_eq!(Size::parse("0.390"), Some(Size::from_ten_thousandths(3900)));
    assert_eq!(Size::parse("1/0"), None);
    assert_eq!(Size::parse("x"), None);
}

/// Limits the federal handbook (H28, 1969, table 2.21) prints for two sizes everyone machines, written here from
/// the handbook and not read from the database's file: 1/4-20 UNC in the four classes (the 2A allowance .0011, the
/// 3A and 3B limits to .2175 on the pitch diameter) and 1/2-13 UNC classes 2A and 3B.
#[test]
fn the_handbooks_printed_limits_of_two_common_threads() {
    // (d, n, class, allowance, major max, major min, pitch max, pitch min, minor max, minor min)
    type Row = (
        f64,
        f64,
        Class,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        f64,
        f64,
        f64,
        Option<f64>,
    );
    let rows: [Row; 6] = [
        (
            0.25,
            20.0,
            Class::A2,
            Some(0.0011),
            Some(0.2489),
            Some(0.2408),
            0.2164,
            0.2127,
            0.1876,
            None,
        ),
        (
            0.25,
            20.0,
            Class::A3,
            Some(0.0),
            Some(0.25),
            Some(0.2419),
            0.2175,
            0.2147,
            0.1887,
            None,
        ),
        (
            0.25,
            20.0,
            Class::B2,
            None,
            None,
            Some(0.25),
            0.2224,
            0.2175,
            0.207,
            Some(0.196),
        ),
        (
            0.25,
            20.0,
            Class::B3,
            None,
            None,
            Some(0.25),
            0.2211,
            0.2175,
            0.2067,
            Some(0.196),
        ),
        (
            0.5,
            13.0,
            Class::A2,
            Some(0.0015),
            Some(0.4985),
            Some(0.4876),
            0.4485,
            0.4435,
            0.4041,
            None,
        ),
        (
            0.5,
            13.0,
            Class::B3,
            None,
            None,
            Some(0.5),
            0.4548,
            0.45,
            0.4284,
            Some(0.417),
        ),
    ];
    for (
        d,
        n,
        class,
        allowance,
        major_max,
        major_min,
        pitch_max,
        pitch_min,
        minor_max,
        minor_min,
    ) in rows
    {
        let l = thread(d, n).limits(class).unwrap();
        let o = |x: Option<f64>| x.map(inch);
        assert_eq!(l.allowance, o(allowance), "{d}-{n} {class}");
        assert_eq!(
            [
                l.limits.major_max,
                l.limits.major_min,
                l.limits.pitch_max,
                l.limits.pitch_min,
                l.limits.minor_max,
                l.limits.minor_min
            ],
            [
                o(major_max),
                o(major_min),
                some(pitch_max),
                some(pitch_min),
                some(minor_max),
                o(minor_min)
            ],
            "{d}-{n} {class}"
        );
    }
}
