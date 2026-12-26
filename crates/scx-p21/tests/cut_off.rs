// Written for solidcorex.
//! A text without its end, read as far as its records are whole
//! (`ParseOptions::taking_cut_off`). The truth is the list of pieces each text is put together
//! from: which instances end before the cut, and which ids their references name.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::sync::atomic::{AtomicU32, Ordering};

use scx_p21::error::{Counted, Limit};
use scx_p21::{
    EndsEarly, Exchange, Limits, P21Error, ParseOptions, Parsed, Progress, Refusal, Syntax,
    Unwatched, Warning, parse, parse_as, parse_with, write,
};

const HEAD: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('a; b'),'2;1');\n\
                    FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('S'));\nENDSEC;\n";

/// `text`, taken without its end.
fn cut(text: &str) -> Result<Parsed, P21Error> {
    parse_as(text, &ParseOptions::default().taking_cut_off(), &Unwatched)
}

/// The ids of `ex`, section by section.
fn ids(ex: &Exchange) -> Vec<u64> {
    ex.instances().map(|(id, _)| id).collect()
}

/// Every token of the grammar that a cut can fall in: a string with a semicolon and a doubled
/// apostrophe, one with a lone apostrophe, escapes, a comment with a semicolon, numbers in each
/// form, enumerations, a binary, typed and nested parameters, a complex instance and a
/// user-defined name. Each with the ids it names.
const RECORDS: [(u64, &str, &[u64]); 9] = [
    (1, "#1=POINT('a;b''c',(1.,-2.5E-3,.5));", &[]),
    (2, "#2=NAMED('Brut d'usinage',$,*);", &[]),
    (3, "#3 = ESCAPED('\\X2\\00E4\\X0\\ \\S\\d', #1);", &[1]),
    (4, "/* c; #9=X(); */ #4=FLAGS(.T.,.U_1.,\"0FA\",17);", &[]),
    (
        5,
        "#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));",
        &[],
    ),
    (6, "#6=!OWN((#1,(#2,#7)),T(#8));", &[1, 2, 7, 8]),
    (7, "#7=LATE(#6,#6);", &[6, 6]),
    (8, "#8=\nFOLDED(\n#7 /* ; */,\n'x'\n)\n;", &[7]),
    (9, "#9=LAST(#1,#8);", &[1, 8]),
];

/// The count of references of the instances `read` that name none of them, and of the ids those
/// name.
fn dangling(read: &[u64]) -> (usize, usize) {
    let named: Vec<u64> = RECORDS
        .iter()
        .filter(|(id, ..)| read.contains(id))
        .flat_map(|(_, _, refs)| refs.iter().copied())
        .filter(|r| !read.contains(r))
        .collect();
    (
        named.len(),
        named.iter().copied().collect::<BTreeSet<_>>().len(),
    )
}

/// A file cut after each of its bytes gives the instances that end before the cut, no more and
/// no fewer, and the count of what they name that is missing. With no whole instance it is
/// refused, as every cut is without the option.
#[test]
fn a_file_cut_anywhere_gives_its_whole_records() {
    let mut text = format!("{HEAD}DATA;\n");
    let mut ends = Vec::new();
    for (k, (id, record, _)) in RECORDS.iter().enumerate() {
        if k == 6 {
            // A second DATA section, with its parameters.
            text.push_str("ENDSEC;\nDATA('two',('S'));\n");
        }
        text.push_str(record);
        ends.push((text.len(), *id));
        text.push('\n');
    }
    text.push_str("ENDSEC;\nEND-ISO-10303-21;");
    let whole = text.len();
    assert_eq!(cut(&text).unwrap(), parse(&text).unwrap());
    assert_eq!(parse(&text).unwrap().exchange.ends_early, None);
    for at in 0..whole {
        let t = &text[..at];
        assert!(parse(t).is_err(), "{at}: read without the option");
        let read: Vec<u64> = ends
            .iter()
            .filter(|(end, _)| *end <= at)
            .map(|(_, id)| *id)
            .collect();
        let got = cut(t);
        if read.is_empty() {
            let e = got.unwrap_err();
            assert!(
                matches!(
                    e,
                    P21Error::Refused(
                        Refusal::MissingEnd | Refusal::NotStep | Refusal::Syntax { .. }
                    )
                ),
                "{at}: {e:?}"
            );
            continue;
        }
        let got = got.unwrap_or_else(|e| panic!("{at}: {e:?} at {:?}", &t[t.len() - 9..]));
        assert_eq!(ids(&got.exchange), read, "{at}");
        let (references, records) = dangling(&read);
        let early = EndsEarly {
            line: t.matches('\n').count() + 1,
            references,
            records,
        };
        assert_eq!(got.exchange.ends_early, Some(early), "{at}");
        assert_eq!(got.warnings, vec![Warning::EndsEarly(early)], "{at}");
        // What is read is what the whole file gives for the same ids.
        let full = parse(&text).unwrap().exchange;
        for id in read {
            assert_eq!(got.exchange.get(id), full.get(id), "{at} #{id}");
        }
    }
}

/// A file that lacks only its last two lines: every record is there and nothing is missing.
#[test]
fn a_file_without_its_last_lines_is_whole_but_for_them() {
    let text = format!("{HEAD}DATA;\n#1=A(#2);\n#2=B();\n");
    assert_eq!(
        parse(&text).unwrap_err(),
        P21Error::Refused(Refusal::MissingEnd)
    );
    assert_eq!(
        parse_with(&text, Limits::default(), &Unwatched).unwrap_err(),
        P21Error::Refused(Refusal::MissingEnd)
    );
    let got = cut(&text).unwrap();
    assert_eq!(
        got.exchange.ends_early,
        Some(EndsEarly {
            line: 10,
            references: 0,
            records: 0
        })
    );
    assert_eq!(
        got.warnings[0].to_string(),
        "line 10: the file ends early; 0 reference(s) name 0 missing record(s)"
    );
    // Written out, it has its end.
    let again = parse(&write(&got.exchange).unwrap()).unwrap().exchange;
    assert_eq!(again.ends_early, None);
    assert_eq!(again.sections, got.exchange.sections);
}

/// Only the end may be missing: what breaks the grammar before it is refused with the option
/// as without, also where the file has no end either.
#[test]
fn an_error_before_the_end_is_refused_with_the_option_too() {
    for (record, cause) in [
        ("#2=A(1,,2);", Syntax::Unexpected(',')),
        ("#2=A(T(1.,2.));", Syntax::TypedArity("T".to_owned())),
        ("#2=A(.);", Syntax::BadNumber(".".to_owned())),
        ("#2=A();junk;", Syntax::UnexpectedKeyword("JUNK".to_owned())),
        ("#2=!;", Syntax::ExpectedKeyword),
        ("#2=A(/);", Syntax::Unexpected('/')),
        ("#=A();", Syntax::BadReference),
    ] {
        for end in ["ENDSEC;\nEND-ISO-10303-21;\n", "", "#3=B(#1"] {
            let text = format!("{HEAD}DATA;\n#1=A();\n{record}\n{end}");
            let e = cut(&text).unwrap_err();
            assert_eq!(e, parse(&text).unwrap_err(), "{text}");
            assert_eq!(
                e,
                P21Error::Refused(Refusal::Syntax {
                    line: 9,
                    cause: cause.clone()
                }),
                "{text}"
            );
        }
    }
}

/// An error no further text could mend is refused where it stands last in the file too: the
/// end of the file is not what is wrong with it.
#[test]
fn an_error_no_ending_mends_is_refused_at_the_end_too() {
    for (tail, cause) in [
        ("#2=()", Syntax::ExpectedKeyword),
        ("#2=A(T()", Syntax::TypedArity("T".to_owned())),
        ("#2=A(1E--2", Syntax::BadNumber("1E--2".to_owned())),
        ("#2=A(1..", Syntax::BadNumber("1..".to_owned())),
        ("#2=A(+E", Syntax::BadNumber("+E".to_owned())),
        ("#2=A(\"9", Syntax::Expected('"')),
        ("#2=A(#/", Syntax::BadReference),
        ("#2=A(#99999999999999999999", Syntax::BadReference),
        ("#2=A!", Syntax::Expected('(')),
        ("#2=A(T(1!", Syntax::TypedArity("T".to_owned())),
        ("!", Syntax::ExpectedKeyword),
        ("JUNK", Syntax::UnexpectedKeyword("JUNK".to_owned())),
        ("ENDSEC;JUNK", Syntax::UnexpectedKeyword("JUNK".to_owned())),
        (
            "ENDSEC;HEADERS",
            Syntax::UnexpectedKeyword("HEADERS".to_owned()),
        ),
    ] {
        let text = format!("{HEAD}DATA;\n#1=A();\n{tail}");
        let refused = P21Error::Refused(Refusal::Syntax { line: 9, cause });
        assert_eq!(cut(&text).unwrap_err(), refused, "{tail}");
        assert_eq!(parse(&text).unwrap_err(), refused, "{tail}");
    }
}

/// Of every text of up to three of the grammar's characters after `#2=A(`, exactly those are
/// taken as cut off that some ending makes a whole record; the others are refused. The endings
/// tried close whatever such a text can leave open: a token, a comment, up to four lists.
#[test]
fn exactly_the_texts_some_ending_mends_are_taken() {
    // What ends a comment the text began, or began to begin.
    const COMMENTS: [&str; 3] = ["", "*/", "**/"];
    const TOKENS: [&str; 13] = [
        "", "0", "0)", ".0", "A", "A(0)", "A(0", "(0)", "(0", ".", "'", "\"", "0\"",
    ];
    // Long enough before the record that its few bytes are no record too many (`Limits`).
    let start = format!("{HEAD}DATA;\n#1=PADDED_RECORD();\n#2=PADDED_RECORD(");
    let endings: Vec<String> = COMMENTS
        .iter()
        .flat_map(|comment| TOKENS.map(|token| format!("{comment}{token}")))
        .flat_map(|e| (0..=4).map(move |lists| format!("{e}{}", ")".repeat(lists))))
        .collect();
    let mends = |tail: &str| {
        endings.iter().any(|ending| {
            let text = format!("{start}{tail}{ending};ENDSEC;END-ISO-10303-21;");
            parse(&text).is_ok_and(|p| p.exchange.len() == 2)
        })
    };
    let (mut taken, mut refused) = (0, 0);
    let mut tails = vec![String::new()];
    for length in 0..=3 {
        let mut longer = Vec::new();
        for tail in &tails {
            let got = cut(&format!("{start}{tail}"));
            assert_eq!(got.is_ok(), mends(tail), "{tail:?}: {got:?}");
            if got.is_ok() {
                taken += 1;
            } else {
                refused += 1;
            }
            if length < 3 {
                for c in "()',.\"#$/*!-1EA".chars() {
                    longer.push(format!("{tail}{c}"));
                }
            }
        }
        tails = longer;
    }
    assert!(taken > 500 && refused > 500, "{taken} {refused}");
    // An integer beyond the range may be the start of a real.
    assert!(cut(&format!("{start}9223372036854775808")).is_ok());
}

/// A record as deep, or an instance of as many parts, as the parser takes is cut short like any
/// other; one that goes past that is refused, for no ending brings it back.
#[test]
fn a_cut_at_the_deepest_nesting_and_the_last_part_is_taken() {
    // Enough text that its parameters are not too many for its size (`Limits`).
    let head = format!("ISO-10303-21;DATA;/*{}*/#1=A();", " ".repeat(4000));
    let end = ";ENDSEC;END-ISO-10303-21;";
    let lists = "(".repeat(64);
    let parts = "A()".repeat(64);
    let deep = Syntax::NestedTooDeeply { limit: 64 };
    let many = Syntax::TooManyParts { limit: 64 };
    // The text, what makes it whole, and what it is refused for without the option.
    for (cut_short, rest, cause) in [
        (format!("#2=A({lists}"), ")".repeat(65), &deep),
        (
            format!("#2=A({lists}/"),
            format!("**/{}", ")".repeat(65)),
            &deep,
        ),
        (format!("#2=A(1,{lists}"), ")".repeat(65), &deep),
        (format!("#2=({parts}"), ")".to_owned(), &many),
        (format!("#2=({parts} /"), "**/)".to_owned(), &many),
    ] {
        let text = format!("{head}{cut_short}");
        assert_eq!(
            parse(&format!("{text}{rest}{end}")).unwrap().exchange.len(),
            2
        );
        assert_eq!(ids(&cut(&text).unwrap().exchange), [1], "{cut_short}");
        let refused = P21Error::Refused(Refusal::Syntax {
            line: 1,
            cause: cause.clone(),
        });
        assert_eq!(parse(&text).unwrap_err(), refused, "{cut_short}");
    }
    let one_less = "(".repeat(63);
    for (past, cause) in [
        (format!("#2=A({lists}1"), deep.clone()),
        (format!("#2=A({lists}("), deep.clone()),
        (format!("#2=A({lists}'"), deep.clone()),
        (format!("#2=({parts}A"), many.clone()),
        (format!("#2=({parts}!"), many.clone()),
        // A typed parameter holds one a level deeper, which is past the limit whatever it is.
        (format!("#2=A({one_less}T"), Syntax::Expected('(')),
        (format!("#2=A({one_less}T("), deep.clone()),
        (format!("#2=A({one_less}!"), Syntax::ExpectedKeyword),
    ] {
        let text = format!("{head}{past}");
        let refused = P21Error::Refused(Refusal::Syntax { line: 1, cause });
        assert_eq!(cut(&text).unwrap_err(), refused, "{past}");
        assert_eq!(parse(&text).unwrap_err(), refused, "{past}");
    }
}

/// The references of all that was read count: those of the header, of the ANCHOR section and
/// of a DATA section's own parameters as those of its instances. In a string, a binary, a
/// resource or a comment there are none.
#[test]
fn references_outside_the_instances_count() {
    let counts = |text: &str| {
        let early = cut(text).unwrap().exchange.ends_early.unwrap();
        (early.references, early.records)
    };
    let header = "HEADER;ODD_HEADER_RECORD(#7,(#1,T(#8)));ENDSEC;";
    let data = "DATA('a',(#7,#9));#1=PADDED_RECORD(#7);#2=B(";
    assert_eq!(counts(&format!("ISO-10303-21;{header}{data}")), (5, 3));
    let anchor = "ANCHOR;<root>=#99;<b>=(#1,#99,(#7)){t:#98};<it>='it''s #1000';\
                  <x>=<y.stp#1001>;/*/ #1002 */<z>=\"0#1003\";<c>=#PI;<v>=@1004;ENDSEC;";
    assert_eq!(counts(&format!("ISO-10303-21;{anchor}{data}")), (7, 4));
    assert_eq!(
        counts("ISO-10303-21;ANCHOR;<root>=#99;ENDSEC;DATA;#1=PADDED_RECORD();"),
        (1, 1)
    );
}

/// An ANCHOR section is passed over once, however many digits, signs and openings it holds.
#[test]
fn a_long_anchor_section_is_read_in_one_pass() {
    let long = 1_000_000;
    for filler in ["7", "#", "/", "#/*/", "''"] {
        let anchor = filler.repeat(long / filler.len());
        // What a filler opens ends here; then one reference.
        let text = format!(
            "ISO-10303-21;ANCHOR;<root>={anchor} */;<b>=#99;ENDSEC;DATA;#1=PADDED_RECORD();"
        );
        let early = cut(&text).unwrap().exchange.ends_early.unwrap();
        assert_eq!((early.references, early.records), (1, 1), "{filler}");
    }
}

/// A name the REFERENCE section gives stands for an instance of another file: what refers to it
/// refers to nothing that is missing here.
#[test]
fn a_reference_to_another_file_is_not_missing() {
    let text = "ISO-10303-21;ANCHOR;<root>=#9;ENDSEC;REFERENCE;#9=<x.stp#77>;/* #5 */ENDSEC;\
                DATA;#1=PADDED_RECORD(#9,#5,#77);";
    let early = cut(text).unwrap().exchange.ends_early.unwrap();
    assert_eq!((early.references, early.records), (2, 2));
}

/// A REFERENCE section the text ends in is not kept, but the entries whole before that name
/// what they name.
#[test]
fn a_cut_reference_section_names_its_whole_entries() {
    let data = "ISO-10303-21;DATA;#1=PADDED_RECORD(#5,#6,#7);ENDSEC;";
    let section = "REFERENCE;#5=<x;.stp#6>;/* ; #6 */#6=<y.stp#7>;ENDSEC;";
    let first = section.find("/*").unwrap();
    let second = section.find("ENDSEC").unwrap();
    for at in 0..section.len() {
        let got = cut(&format!("{data}{}", &section[..at])).unwrap().exchange;
        let missing = 3 - usize::from(at >= first) - usize::from(at >= second);
        let early = got.ends_early.unwrap();
        assert_eq!(
            (early.references, early.records),
            (missing, missing),
            "{at}"
        );
        assert_eq!(got.reference, None, "{at}");
    }
    // Of two REFERENCE sections the exchange keeps the last, also where that names nothing.
    let other = "REFERENCE;#5=<x>;ENDSEC;";
    for (last, missing) in [
        ("REFERENCE;#6=<y>;ENDSEC;", 2),
        ("REFERENCE;ENDSEC;", 3),
        ("REFERENCE;/* #6=<y>; */ENDSEC;", 3),
        // One the text ends in is not kept: the exchange has the one before it.
        ("REFERENCE;", 2),
        ("REFERENCE;#6=<y>;", 1),
    ] {
        let got = cut(&format!("{data}{other}{last}")).unwrap().exchange;
        assert_eq!(got.ends_early.unwrap().references, missing, "{last}");
    }
    // The entries are those of a REFERENCE section, not of an ANCHOR section before it.
    for (text, missing) in [
        ("ANCHOR;<a>=#5;ENDSEC;REFERENCE", 4),
        ("ANCHOR;<a>=#5;ENDSEC;REFERENCE;", 4),
        ("ANCHOR;<a>=#5;<b", 3),
    ] {
        let got = cut(&format!("{data}{text}")).unwrap().exchange;
        assert_eq!(got.ends_early.unwrap().references, missing, "{text}");
    }
}

/// Where the records or parameters read are as many as the limits allow, the end is still the
/// end: only one more of them is too many.
#[test]
fn the_end_is_no_record_or_parameter_too_many() {
    // Enough text that its records and parameters are not too many for its size (`Limits`).
    let head = format!("ISO-10303-21;DATA;/*{}*/", " ".repeat(1000));
    let at = |records: usize, params: usize, text: &str| {
        let mut limits = Limits::default();
        (limits.records, limits.params) = (records, params);
        let options = ParseOptions::default().taking_cut_off().within(limits);
        parse_as(&format!("{head}{text}"), &options, &Unwatched).map(|p| ids(&p.exchange))
    };
    for end in ["#2=A(", "#2=A( ", "#2=A(/", "#2=A(/* a */", "#2=A(/* a"] {
        assert_eq!(at(2, 1, &format!("#1=A(1);{end}")), Ok(vec![1]), "{end}");
    }
    assert_eq!(at(2, 2, "#1=A(1);#2=A(1,"), Ok(vec![1]));
    for end in ["#2=", "#2= ", "#2=/", "#2=(", "#2"] {
        assert_eq!(at(1, 1, &format!("#1=A(1);{end}")), Ok(vec![1]), "{end}");
    }
    assert_eq!(at(3, 1, "#1=A(1);#2=(A()B()"), Ok(vec![1]));
    for (records, params, text, what) in [
        (2, 1, "#1=A(1);#2=A(1", Counted::Params),
        (2, 1, "#1=A(1);#2=A('", Counted::Params),
        (1, 1, "#1=A(1);#2=A", Counted::Records),
        (2, 1, "#1=A(1);#2=(A()B", Counted::Records),
    ] {
        let limit = if what == Counted::Params {
            params
        } else {
            records
        };
        let refused = P21Error::Exhausted(Limit::TooMany { what, limit });
        assert_eq!(at(records, params, text), Err(refused), "{text}");
    }
}

/// Without the option a limit is met where it always was: before the comment the text ends
/// within, not after it.
#[test]
fn a_limit_comes_before_the_end_without_the_option() {
    let pad = " ".repeat(1000);
    let mut limits = Limits::default();
    (limits.records, limits.params) = (2, 2);
    let options = ParseOptions::default().within(limits);
    for end in ["", " ", "/", "/*", "/* a */", " /* a"] {
        let text = format!("ISO-10303-21;DATA;/*{pad}*/#1=A(1);#2=A(1,{end}");
        assert_eq!(
            parse_as(&text, &options, &Unwatched).unwrap_err(),
            P21Error::Exhausted(Limit::TooMany {
                what: Counted::Params,
                limit: 2
            }),
            "{end}"
        );
        let got = parse_as(&text, &options.taking_cut_off(), &Unwatched).unwrap();
        assert_eq!(ids(&got.exchange), [1], "{end}");
    }
}

/// With no whole instance before the end there is nothing to take.
#[test]
fn a_file_with_no_whole_record_is_refused() {
    for text in [
        "ISO-10303-21;",
        "ISO-10303-21;HEADER;FILE_NAME('",
        "ISO-10303-21;ANCHOR;<a>=#1",
        "ISO-10303-21;DATA",
        "ISO-10303-21;DATA;",
        "ISO-10303-21;DATA;#1=A(",
        "ISO-10303-21;DATA;ENDSEC;",
        "ISO-10303-21;DATA;/* #1=A();",
    ] {
        let e = cut(text).unwrap_err();
        assert!(matches!(e, P21Error::Refused(_)), "{text}: {e:?}");
    }
    assert_eq!(
        cut("garbage").unwrap_err(),
        P21Error::Refused(Refusal::NotStep)
    );
}

/// A file cut in a section after the data, or in what follows its end, keeps the data.
#[test]
fn a_cut_after_the_data_keeps_it() {
    for tail in [
        "ENDS",
        "ENDSEC",
        "ENDSEC;REFERENCE;#5=<x",
        "ENDSEC;END-ISO-10303-2",
        "ENDSEC;END-ISO-10303-21",
    ] {
        let text = format!("ISO-10303-21;DATA;#1=A();{tail}");
        assert!(parse(&text).is_err(), "{tail}");
        let got = cut(&text).unwrap();
        assert_eq!(ids(&got.exchange), [1], "{tail}");
        assert!(got.exchange.ends_early.is_some(), "{tail}");
        assert!(got.exchange.reference.is_none() && got.exchange.signatures.is_empty());
    }
}

/// After the end keyword no record can be missing: a signature or a comment the file ends
/// within is text after the end, and the file does not end early.
#[test]
fn a_cut_after_the_end_keyword_is_no_early_end() {
    let whole = "ISO-10303-21;\nDATA;\n#1=A(#2);\nENDSEC;\nEND-ISO-10303-21;\n";
    let signed = format!("{whole}SIGNATURE;ab;ENDSEC;\n");
    for (before, line) in [(whole, 6), (signed.as_str(), 7)] {
        for tail in [
            "SIGNATURE;abc",
            "SIGNATURE",
            "SIGNATURE;'x",
            "/* and",
            "/* a */ /*",
        ] {
            let text = format!("{before}{tail}");
            assert!(parse(&text).is_err(), "{tail}");
            let got = cut(&text).unwrap();
            assert_eq!(got.exchange.ends_early, None, "{tail}");
            assert_eq!(got.warnings, [Warning::TextAfterEnd { line }], "{tail}");
            assert_eq!(got.exchange, parse(before).unwrap().exchange, "{tail}");
        }
    }
}

/// The limits and the watcher's stop hold for a file without its end, and neither is taken for
/// the end.
#[test]
fn limits_and_a_stop_are_not_the_end() {
    let data: String = (1..=9000)
        .map(|i| format!("#{i}=PADDED_RECORD(1);"))
        .collect();
    let text = format!("ISO-10303-21;DATA;{data}#9001=A(");
    let mut few = Limits::default();
    few.instances = 100;
    let options = ParseOptions::default().taking_cut_off().within(few);
    assert!(matches!(
        parse_as(&text, &options, &Unwatched).unwrap_err(),
        P21Error::Exhausted(Limit::TooMany {
            what: Counted::Instances,
            limit: 100
        })
    ));
    struct Second(AtomicU32);
    impl Progress for Second {
        fn stop(&self) -> bool {
            self.0.fetch_add(1, Ordering::Relaxed) == 1
        }
        fn read(&self, _: usize, _: usize) {}
    }
    let options = ParseOptions::default().taking_cut_off();
    assert_eq!(
        parse_as(&text, &options, &Second(AtomicU32::new(0))).unwrap_err(),
        P21Error::Cancelled
    );
    assert_eq!(cut(&text).unwrap().exchange.len(), 9000);
}
