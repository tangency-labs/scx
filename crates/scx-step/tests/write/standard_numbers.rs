// Written for solidcorex. Apache-2.0.
//! The dimensioning standard of a file does not hang on its entity numbers (#2344).

use super::*;

const DIMENSIONS: &str = "geometrical dimensioning and tolerancing representation";
const PRESENTATION: &str = "model based 3D annotation presentation";
const DESIGN: &str = "mechanical design";

fn edition(product: &str, edition: &str) -> Standard {
    Standard::Other {
        product: product.into(),
        edition: Some(edition.into()),
    }
}

/// A context of the product definition #`pd`, and on it the documents `list`, each a product and
/// its edition: #`at` the context, #`at + 10 k + 5` the document `k`.
fn context(pd: u64, at: u64, application: &str, list: &[(&str, &str)]) -> String {
    let mut out = format!(
        "#{}=APPLICATION_CONTEXT('{application}');
#{at}=PRODUCT_DEFINITION_CONTEXT('',#{},'design');
#{}=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#{pd},#{at},$);\n",
        at + 1,
        at + 1,
        at + 2,
    );
    for (k, (product, edition)) in (0..).zip(list) {
        let [p, f, d, e, a] = [3, 4, 5, 6, 7].map(|n| at + 10 * k + n);
        out.push_str(&format!(
            "#{p}=PRODUCT('{product}','',$,());
#{f}=PRODUCT_DEFINITION_FORMATION('{edition}',$,#{p});
#{d}=DOCUMENT('','',$,$);
#{e}=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#{d},#{f});
#{a}=APPLIED_DOCUMENT_REFERENCE(#{d},'',(#{at}));\n"
        ));
    }
    out
}

/// The inch file with a flatness of 0.002 in on its first face, its part #800, and `more`.
fn inch_text(more: &str) -> String {
    let part = "PRODUCT_DEFINITION_SHAPE('','',$)";
    assert!(dimensions::INCHES.contains(part));
    let data = dimensions::INCHES.replacen(part, "PRODUCT_DEFINITION_SHAPE('','',#800)", 1);
    format!(
        "{data}#70=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.002),#7);
#71=FLATNESS_TOLERANCE('','',#70,#20);
#800=PRODUCT_DEFINITION('','',$,$);
{more}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// `text` with every entity number `n` made `to(n)`, the lines in the order they had.
fn renumbered(text: &str, to: impl Fn(u64) -> u64) -> String {
    let mut parts = text.split('#');
    let mut out = parts.next().unwrap().to_owned();
    for part in parts {
        let digits = part.bytes().take_while(u8::is_ascii_digit).count();
        let (id, rest) = part.split_at(digits);
        out.push_str(&format!("#{}{rest}", to(id.parse().unwrap())));
    }
    out
}

/// `text` with the lines of its data in the opposite order.
pub(super) fn reversed(text: &str) -> String {
    let (head, rest) = text.split_once("DATA;\n").unwrap();
    let (data, end) = rest.split_once("ENDSEC;").unwrap();
    let lines: Vec<_> = data.lines().rev().collect();
    format!("{head}DATA;\n{}\nENDSEC;{end}", lines.join("\n"))
}

/// Two standards in conflict, each with its document and context.
type Two = [(Standard, u64, u64); 2];

/// Stands for a standard in conflict whose text is too long to keep.
fn too_long() -> Standard {
    edition("too long", "too long")
}

/// What a file says of its parts' standards.
#[derive(Debug, Default, PartialEq)]
struct Said {
    /// Of each part.
    standards: Vec<Option<Standard>>,
    /// The documents passed over, each with its context.
    passed: Vec<(u64, u64)>,
    /// The two standards in conflict of a part's shape.
    conflicts: Vec<(u64, Two)>,
    /// The documents whose text is too long to keep, each with its context.
    long: Vec<(u64, u64)>,
}

/// What is said of `text`, whose parts have one flatness of 0.002 in each.
fn said(text: &str) -> Said {
    let got = read_pmi(&parse(text).unwrap().exchange);
    let mut out = Said::default();
    for p in &got.parts {
        assert_eq!(p.pmi.tolerances.len(), 1);
        dimensions::near(Some(p.pmi.tolerances[0].value_mm), 0.0508);
        out.standards.push(p.pmi.standard.clone());
    }
    for s in &got.skipped {
        match &s.why {
            Skip::Standard { context } => out.passed.push((s.entity, *context)),
            Skip::StandardTooLong { context } => out.long.push((s.entity, *context)),
            Skip::StandardConflict(two) => {
                let two = two.each_ref();
                let of = |s: &Option<Standard>| s.clone().unwrap_or_else(too_long);
                let two = two.map(|s| (of(&s.standard), s.document, s.context));
                out.conflicts.push((s.entity, two));
            }
            _ => panic!("{s:?}"),
        }
    }
    out
}

/// `text` says `want` in three numberings, the lines in either order; the contexts are at #1000
/// and #2000.
fn check(text: &str, want: &Said) {
    let swap = |n: u64| match n / 1000 {
        1 => n + 1000,
        2 => n - 1000,
        _ => n,
    };
    let (same, back) = (|n: u64| n, |n: u64| 5000 - n);
    for to in [&same as &dyn Fn(u64) -> u64, &swap, &back] {
        let mut want = Said {
            standards: want.standards.clone(),
            passed: want.passed.iter().map(|&(d, c)| (to(d), to(c))).collect(),
            conflicts: want.conflicts.clone(),
            long: want.long.iter().map(|&(d, c)| (to(d), to(c))).collect(),
        };
        want.passed.sort_by_key(|&(d, c)| (c, d));
        for (shape, two) in &mut want.conflicts {
            *shape = to(*shape);
            for (_, d, c) in two {
                (*d, *c) = (to(*d), to(*c));
            }
        }
        let text = renumbered(text, to);
        assert_eq!(said(&text), want, "{text}");
        assert_eq!(said(&reversed(&text)), want, "{text}");
    }
}

type Docs<'a> = &'a [(&'a str, &'a str)];

const ISO: (&str, &str) = ("ISO 1101", "");
const OLD: (&str, &str) = ("ASME Y14.5", "ASME Y14.5M-1994");
const ASME: (&str, &str) = ("ASME Y14.5", "ASME Y14.5-2009");
const COLON: (&str, &str) = ("ASME Y14.5", " ASME Y14.5:2009");
const NEW: (&str, &str) = ("ASME Y14.5", "ASME Y14.5-2018");
const NEWER: (&str, &str) = ("ASME Y14.5", "ASME Y14.5-2022");
const UNDATED: (&str, &str) = ("ASME Y14.5", " ");
const SHOWN: (&str, &str) = ("ASME Y14.41", "ASME Y14.41-2003");
const FITS: (&str, &str) = ("ANSI B4.2", "ANSI B4.2:1978");
const SYMBOLS: (&str, &str) = ("Y14.36M", "Y14.36M:1996");
const STEEL: (&str, &str) = ("EN 10025", "EN 10025-2");
/// Rule books the reader does not know, the second by its blanks.
const JIS: (&str, &str) = ("JIS B 0021", "JIS B 0021:1998");
const BLANKS: (&str, &str) = ("ISO  1101", "");

fn two_contexts(first: (&str, Docs<'_>), second: (&str, Docs<'_>)) -> String {
    let (a, b) = (
        context(800, 1000, first.0, first.1),
        context(800, 2000, second.0, second.1),
    );
    inch_text(&(a + &b))
}

/// Whatever the numbers and the order of the lines, one file has one standard, and names the same
/// documents passed over.
#[test]
fn the_numbers_of_a_file_never_change_its_standard() {
    let new = || Some(edition(NEW.0, NEW.1));
    let asme = || Some(Standard::Asme2009);
    type Case<'a> = (
        (&'a str, Docs<'a>),
        (&'a str, Docs<'a>),
        Option<Standard>,
        &'a [(u64, u64)],
    );
    let cases: [Case<'_>; 13] = [
        (
            (DIMENSIONS, &[ISO]),
            (DESIGN, &[]),
            Some(Standard::Iso1101),
            &[],
        ),
        // An edition without a value of its own goes before a named one elsewhere.
        (
            (DESIGN, &[ASME]),
            (DIMENSIONS, &[NEW]),
            new(),
            &[(1005, 1000)],
        ),
        // The applications are compared without regard to case.
        (
            (DESIGN, &[ASME]),
            (
                "Geometrical Dimensioning and Tolerancing Representation",
                &[NEW],
            ),
            new(),
            &[(1005, 1000)],
        ),
        // A dimensioning context that states no standard of dimensions leaves room for another's.
        (
            (DIMENSIONS, &[SHOWN]),
            (DESIGN, &[ASME]),
            asme(),
            &[(1005, 1000)],
        ),
        // Two spellings of one edition agree, blanks or none, on one context or on two.
        (
            (DIMENSIONS, &[COLON]),
            (DIMENSIONS, &[ASME]),
            asme(),
            &[(1005, 1000)],
        ),
        (
            (DIMENSIONS, &[ASME, COLON]),
            (DESIGN, &[]),
            asme(),
            &[(1015, 1000)],
        ),
        (
            (DESIGN, &[COLON]),
            (DESIGN, &[ASME]),
            asme(),
            &[(1005, 1000)],
        ),
        // So does the standard without its edition: the one that has it says more.
        (
            (DIMENSIONS, &[UNDATED]),
            (DIMENSIONS, &[NEW]),
            new(),
            &[(1005, 1000)],
        ),
        // Documents of other rules are no rivals, as in NIST's stc_07.
        (
            (DIMENSIONS, &[FITS, COLON, SYMBOLS, SHOWN]),
            (DIMENSIONS, &[STEEL]),
            asme(),
            &[(1005, 1000), (1025, 1000), (1035, 1000), (2005, 2000)],
        ),
        (
            (DIMENSIONS, &[STEEL]),
            (DIMENSIONS, &[ISO]),
            Some(Standard::Iso1101),
            &[(1005, 1000)],
        ),
        // Presentation is never the source.
        (
            (PRESENTATION, &[ASME]),
            (PRESENTATION, &[SHOWN]),
            None,
            &[(1005, 1000), (2005, 2000)],
        ),
        (
            (PRESENTATION, &[NEW]),
            (DIMENSIONS, &[ISO]),
            Some(Standard::Iso1101),
            &[(1005, 1000)],
        ),
        // A material's document is neither a standard nor said.
        ((DESIGN, &[STEEL]), (DESIGN, &[]), None, &[]),
    ];
    for (first, second, standard, passed) in cases {
        let want = Said {
            standards: vec![standard],
            passed: passed.to_vec(),
            ..Said::default()
        };
        check(&two_contexts(first, second), &want);
    }
}

/// Two standards that apply equally to a part are a conflict: the part has none, keeps its
/// tolerance, and both are named with their documents and contexts.
#[test]
fn two_standards_that_apply_equally_are_named_and_none_is_taken() {
    let (asme, iso) = (Standard::Asme2009, Standard::Iso1101);
    let old = Standard::Asme1994;
    let new = edition(NEW.0, NEW.1);
    let newer = edition(NEWER.0, NEWER.1);
    let (fits, steel) = (edition(FITS.0, FITS.1), edition(STEEL.0, STEEL.1));
    type Case<'a> = (
        (&'a str, Docs<'a>),
        (&'a str, Docs<'a>),
        Two,
        &'a [(u64, u64)],
    );
    let cases: [Case<'_>; 9] = [
        (
            (DIMENSIONS, &[ISO]),
            (DIMENSIONS, &[ASME]),
            [(asme.clone(), 2005, 2000), (iso.clone(), 1005, 1000)],
            &[],
        ),
        (
            (DIMENSIONS, &[ISO, ASME]),
            (DESIGN, &[]),
            [(asme.clone(), 1015, 1000), (iso.clone(), 1005, 1000)],
            &[],
        ),
        (
            (DIMENSIONS, &[NEWER]),
            (DIMENSIONS, &[NEW]),
            [(new.clone(), 2005, 2000), (newer, 1005, 1000)],
            &[],
        ),
        // That RP 4.1 names one of them does not settle it.
        (
            (DIMENSIONS, &[NEW]),
            (DIMENSIONS, &[OLD]),
            [(new.clone(), 1005, 1000), (old.clone(), 2005, 2000)],
            &[],
        ),
        // Of three the third is passed over.
        (
            (DIMENSIONS, &[NEW, OLD, ASME]),
            (DESIGN, &[STEEL]),
            [(asme.clone(), 1025, 1000), (new, 1005, 1000)],
            &[(1015, 1000)],
        ),
        // A weaker context does not settle it.
        (
            (DIMENSIONS, &[ISO, ASME]),
            (DESIGN, &[ASME]),
            [(asme.clone(), 1015, 1000), (iso, 1005, 1000)],
            &[(2005, 2000)],
        ),
        (
            (DESIGN, &[ASME]),
            (DESIGN, &[OLD]),
            [(asme.clone(), 1005, 1000), (old.clone(), 2005, 2000)],
            &[],
        ),
        // The edition left out in one place does not hide the two stated.
        (
            (DIMENSIONS, &[OLD, UNDATED]),
            (DIMENSIONS, &[ASME]),
            [(asme, 2005, 2000), (old, 1005, 1000)],
            &[(1015, 1000)],
        ),
        // Two of other rules alone.
        (
            (DIMENSIONS, &[STEEL]),
            (DIMENSIONS, &[FITS]),
            [(fits, 2005, 2000), (steel, 1005, 1000)],
            &[],
        ),
    ];
    for (first, second, two, passed) in cases {
        let want = Said {
            standards: vec![None],
            passed: passed.to_vec(),
            conflicts: vec![(1, two)],
            ..Said::default()
        };
        check(&two_contexts(first, second), &want);
    }
}

/// A document that is not known to be of another subject stays in contention with ASME and ISO, on
/// one dimensioning context and on two; one that is known gives way to it as well.
#[test]
fn an_unfamiliar_rule_book_is_not_passed_over() {
    let other = |(product, year): (&str, &str)| Standard::Other {
        product: product.into(),
        edition: (!year.is_empty()).then(|| year.into()),
    };
    for unknown in [
        JIS,
        BLANKS,
        ("Company rules 7", ""),
        // Near a companion's name, or one by only one of its texts.
        ("ASME Y14.24", ""),
        ("ISO 12800", ""),
        ("Y14.36M and Y14.5", ""),
        ("Y14.36M", "ASME Y14.5-2018"),
        // The same for the standards of the presentation, and one named only by its edition.
        ("ISO 1101 and ISO 16792", ""),
        ("ISO 167920", ""),
        ("ISO 1101", "ASME Y14.41-2003"),
        ("", "Company rules 7"),
    ] {
        for (known, of) in [(ASME, Standard::Asme2009), (ISO, Standard::Iso1101)] {
            // ISO without an edition agrees with any edition of it, so there the one is kept.
            if known.0 == unknown.0 {
                continue;
            }
            let two = |a: (u64, u64), b: (u64, u64)| {
                let mut two = [(of.clone(), a.0, a.1), (other(unknown), b.0, b.1)];
                two.sort_by(|a, b| a.0.product().cmp(b.0.product()));
                Said {
                    standards: vec![None],
                    passed: vec![],
                    conflicts: vec![(1, two)],
                    ..Said::default()
                }
            };
            let one = two_contexts((DIMENSIONS, &[known, unknown]), (DESIGN, &[]));
            check(&one, &two((1005, 1000), (1015, 1000)));
            let apart = two_contexts((DIMENSIONS, &[known]), (DIMENSIONS, &[unknown]));
            check(&apart, &two((1005, 1000), (2005, 2000)));
            // A companion beside them is still passed over, and a weaker context settles nothing.
            let more = two_contexts(
                (DIMENSIONS, &[known, unknown, FITS]),
                (DESIGN, &[known, unknown]),
            );
            let mut want = two((1005, 1000), (1015, 1000));
            want.passed = vec![(1025, 1000), (2005, 2000)];
            check(&more, &want);
        }
        let alone = two_contexts((DIMENSIONS, &[SYMBOLS]), (DIMENSIONS, &[unknown]));
        let want = Said {
            standards: vec![Some(other(unknown))],
            passed: vec![(1005, 1000)],
            ..Said::default()
        };
        check(&alone, &want);
    }
}

/// Blanks around a text are not part of it, however many they are.
#[test]
fn padding_hides_no_standard() {
    let blanks = " ".repeat(201);
    let iso = format!("{blanks}ISO 1101{blanks}");
    let text = two_contexts((DIMENSIONS, &[ASME, (&iso, &blanks)]), (DESIGN, &[]));
    let two = [
        (Standard::Asme2009, 1005, 1000),
        (Standard::Iso1101, 1015, 1000),
    ];
    let want = Said {
        standards: vec![None],
        conflicts: vec![(1, two)],
        ..Said::default()
    };
    check(&text, &want);
}

/// What a text too long to keep names is not known. On a dimensioning context it leaves the part
/// without a standard, beside another one, alone, and with one on a weaker context; elsewhere it
/// does not count.
#[test]
fn a_text_too_long_to_keep_is_unresolved() {
    let long = "N".repeat(201);
    let none = || Said {
        standards: vec![None],
        ..Said::default()
    };
    for unknown in [("ISO 1101", &*long), (&*long, ""), (&*long, "ISO 1101")] {
        for (first, second, at) in [
            (&[ASME, unknown][..], &[][..], (1015, 1000)),
            (&[ASME][..], &[unknown][..], (2005, 2000)),
        ] {
            let two = [(Standard::Asme2009, 1005, 1000), (too_long(), at.0, at.1)];
            let want = Said {
                conflicts: vec![(1, two)],
                ..none()
            };
            check(
                &two_contexts((DIMENSIONS, first), (DIMENSIONS, second)),
                &want,
            );
        }
        let want = Said {
            long: vec![(1005, 1000)],
            passed: vec![(2005, 2000)],
            ..none()
        };
        for (application, docs) in [(DESIGN, ASME), (DIMENSIONS, FITS)] {
            let text = two_contexts((DIMENSIONS, &[unknown]), (application, &[docs]));
            check(&text, &want);
        }
        let want = Said {
            standards: vec![Some(Standard::Asme2009)],
            ..Said::default()
        };
        check(
            &two_contexts((DESIGN, &[unknown]), (DIMENSIONS, &[ASME])),
            &want,
        );
    }
}

/// Copies of one standard, equal to the byte, are one: the first by its ids is kept.
#[test]
fn equal_copies_are_no_conflict() {
    for (text, passed) in [
        (
            two_contexts((DIMENSIONS, &[NEW]), (DIMENSIONS, &[NEW])),
            (2005, 2000),
        ),
        (
            two_contexts((DIMENSIONS, &[NEW, NEW]), (DESIGN, &[])),
            (1015, 1000),
        ),
    ] {
        let want = Said {
            standards: vec![Some(edition(NEW.0, NEW.1))],
            passed: vec![passed],
            ..Said::default()
        };
        assert_eq!(said(&text), want);
        assert_eq!(said(&reversed(&text)), want);
    }
}

/// One document that is equivalent to two standards states both. On another context only those
/// RP 4.1 names count.
#[test]
fn a_document_of_two_standards_is_a_conflict() {
    let more = "#3000=PRODUCT('ISO 1101','',$,());
#3001=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#1005,#3000);\n";
    for (application, docs, standard) in [
        (DIMENSIONS, NEW, None),
        (DIMENSIONS, ASME, None),
        (DESIGN, NEW, Some(Standard::Iso1101)),
        (DESIGN, ASME, None),
    ] {
        let text = inch_text(&(context(800, 1000, application, &[docs]) + more));
        let of = Standard::ALL
            .into_iter()
            .find(|s| s.edition() == Some(docs.1));
        let of = of.unwrap_or_else(|| edition(docs.0, docs.1));
        let conflict = (1, [(of, 1005, 1000), (Standard::Iso1101, 1005, 1000)]);
        let conflicts = if standard.is_none() {
            vec![conflict]
        } else {
            vec![]
        };
        let want = Said {
            standards: vec![standard],
            passed: vec![],
            conflicts,
            ..Said::default()
        };
        check(&text, &want);
    }
}

/// Two parts share a context, and one has a second standard: only that one is in conflict.
#[test]
fn a_shared_context_leaves_the_other_part_its_standard() {
    let more = "#900=PRODUCT_DEFINITION('','',$,$);
#901=PRODUCT_DEFINITION_SHAPE('','',#900);
#902=SHAPE_ASPECT('',$,#901,.T.);
#903=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#902,#10,#12);
#904=FLATNESS_TOLERANCE('','',#70,#902);
#905=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#900,#1000,$);\n";
    let text = context(800, 1000, DIMENSIONS, &[ISO]) + more;
    let one = Said {
        standards: vec![Some(Standard::Iso1101); 2],
        ..Said::default()
    };
    check(&inch_text(&text), &one);
    let two = [
        (Standard::Asme2009, 2005, 2000),
        (Standard::Iso1101, 1005, 1000),
    ];
    let want = Said {
        standards: vec![Some(Standard::Iso1101), None],
        conflicts: vec![(901, two)],
        ..Said::default()
    };
    let text = inch_text(&(text + &context(900, 2000, DIMENSIONS, &[ASME])));
    // The parts are given in the order of their shapes' numbers.
    let swapped = renumbered(&text, |n| match n {
        1000..2000 => n + 1000,
        2000..3000 => n - 1000,
        _ => n,
    });
    assert_eq!(said(&text), want);
    assert_eq!(said(&reversed(&text)), want);
    let two = [
        (Standard::Asme2009, 1005, 1000),
        (Standard::Iso1101, 2005, 2000),
    ];
    let conflicts = vec![(901, two)];
    assert_eq!(said(&swapped), Said { conflicts, ..want });
}

/// The documents of a part without records are not said: no standard was chosen for it.
#[test]
fn a_part_without_records_says_no_document() {
    let other = "#900=PRODUCT_DEFINITION('','',$,$);
#901=PRODUCT_DEFINITION_SHAPE('','',#900);\n";
    let more = context(800, 1000, DIMENSIONS, &[ASME])
        + other
        + &context(900, 2000, PRESENTATION, &[ASME])
        + &context(900, 3000, DIMENSIONS, &[ASME, ISO]);
    let want = Said {
        standards: vec![Some(Standard::Asme2009)],
        ..Said::default()
    };
    assert_eq!(said(&inch_text(&more)), want);
}
