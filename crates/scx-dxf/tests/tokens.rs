// Written for solidcorex. Apache-2.0.
//! DX1: the DXF tokenizer and section reader on hand-written snippets in the shape of
//! Autodesk's DXF reference (ASCII and binary), error causes and lines, and random bytes.
//!
//! Truth: a file written as ASCII and as binary (both code widths) reads as the same groups;
//! the group-code type table is the reference's; nothing panics on any bytes and the same
//! bytes give the same answer.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use scx_dxf::{
    DxfCause, DxfError, Format, Group, Item, Malformed, Reader, Tokens, Unsupported, Value,
    ValueKind, value_kind,
};
use scx_num::budget::{Budget, Stop};

/// An owned group, for writing and comparing.
#[derive(Clone, Debug, PartialEq)]
enum V {
    T(&'static str),
    I(i64),
    R(f64),
}

fn g(code: i32, v: V) -> (i32, V) {
    (code, v)
}

/// A small drawing: a header with `$ACADVER` and `$INSUNITS`, a LINE and an LWPOLYLINE-ish
/// group mix covering every value type, in the reference's layout.
fn drawing() -> Vec<(i32, V)> {
    let mut v = vec![
        g(999, V::T("written by hand")),
        g(0, V::T("SECTION")),
        g(2, V::T("HEADER")),
        g(9, V::T("$ACADVER")),
        g(1, V::T("AC1015")),
        g(9, V::T("$INSUNITS")),
        g(70, V::I(4)),
        g(0, V::T("ENDSEC")),
        g(0, V::T("SECTION")),
        g(2, V::T("ENTITIES")),
        g(0, V::T("LINE")),
        g(5, V::T("2A")),
        g(8, V::T("0")),
        g(10, V::R(1.5)),
        g(20, V::R(-2.25)),
        g(30, V::R(0.0)),
        g(11, V::R(1e-5)),
        g(21, V::R(12345.678901234567)),
        g(31, V::R(-0.0)),
        g(0, V::T("LWPOLYLINE")),
        g(90, V::I(70_000)),
        g(160, V::I(-9_000_000_000)),
        g(290, V::I(1)),
        g(1000, V::T("xdata")),
        g(1071, V::I(-3)),
        g(0, V::T("ENDSEC")),
        g(0, V::T("EOF")),
    ];
    v.shrink_to_fit();
    v
}

fn ascii(groups: &[(i32, V)], eol: &str) -> Vec<u8> {
    let mut s = String::new();
    for (c, v) in groups {
        s += &format!("{c:>3}{eol}");
        match v {
            V::T(t) => s += t,
            V::I(i) => s += &i.to_string(),
            V::R(r) => s += &format!("{r:?}"),
        }
        s += eol;
    }
    s.into_bytes()
}

fn binary(groups: &[(i32, V)], wide: bool) -> Vec<u8> {
    let mut b = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
    for (c, v) in groups {
        if wide {
            b.extend((*c as u16).to_le_bytes());
        } else if *c >= 255 {
            b.push(255);
            b.extend((*c as u16).to_le_bytes());
        } else {
            b.push(*c as u8);
        }
        match (value_kind(*c).unwrap(), v) {
            (ValueKind::Text, V::T(t)) => {
                b.extend(t.as_bytes());
                b.push(0);
            }
            (ValueKind::Real, V::R(r)) => b.extend(r.to_le_bytes()),
            (ValueKind::Int16, V::I(i)) => b.extend((*i as i16).to_le_bytes()),
            (ValueKind::Int32, V::I(i)) => b.extend((*i as i32).to_le_bytes()),
            (ValueKind::Int64, V::I(i)) => b.extend(i.to_le_bytes()),
            (ValueKind::Flag, V::I(i)) => b.push(*i as u8),
            other => panic!("{other:?}"),
        }
    }
    b
}

fn groups(bytes: &[u8]) -> Result<Vec<(i32, V)>, DxfError> {
    let mut t = Tokens::new(bytes)?;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut out = Vec::new();
    while let Some(Group { code, value }) = t.next_group(&mut budget, &stop)? {
        out.push((
            code,
            match value {
                Value::Text(t) => V::T(Box::leak(
                    String::from_utf8_lossy(t).into_owned().into_boxed_str(),
                )),
                Value::Int(i) => V::I(i),
                Value::Real(r) => V::R(r),
                _ => panic!(),
            },
        ));
    }
    Ok(out)
}

fn items(bytes: &[u8]) -> Result<Vec<String>, DxfError> {
    let mut r = Reader::new(bytes)?;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut out = Vec::new();
    while let Some(i) = r.next_item(&mut budget, &stop)? {
        out.push(match i {
            Item::Section(n) => format!("section {}", String::from_utf8_lossy(n)),
            Item::EndSection => "end".to_string(),
            Item::Group(g) => format!("{} {:?}", g.code, g.value),
            _ => panic!(),
        });
    }
    Ok(out)
}

fn err(bytes: &[u8]) -> DxfError {
    items(bytes).unwrap_err()
}

#[test]
fn ascii_reads_the_groups_written() {
    let d = drawing();
    for eol in ["\n", "\r\n"] {
        assert_eq!(groups(&ascii(&d, eol)).unwrap(), d, "{eol:?}");
    }
    // The tokenizer gives the file's form.
    assert_eq!(
        Tokens::new(&ascii(&d, "\n")).unwrap().format(),
        Format::Ascii
    );
}

#[test]
fn binary_reads_the_same_groups_in_both_code_widths() {
    let d = drawing();
    for wide in [true, false] {
        let bytes = binary(&d, wide);
        assert_eq!(
            Tokens::new(&bytes).unwrap().format(),
            Format::Binary { wide }
        );
        assert_eq!(groups(&bytes).unwrap(), d, "wide {wide}");
        assert_eq!(items(&bytes).unwrap(), items(&ascii(&d, "\n")).unwrap());
    }
}

#[test]
fn sections_group_the_file() {
    let got = items(&ascii(&drawing(), "\n")).unwrap();
    assert_eq!(got[0], "section HEADER");
    assert_eq!(got[1], "9 Text([36, 65, 67, 65, 68, 86, 69, 82])");
    assert!(got.contains(&"end".to_string()));
    assert_eq!(got.iter().filter(|s| s.starts_with("section")).count(), 2);
    // The comment, SECTION/ENDSEC structure and EOF are not groups: 2 sections, 2 ends.
    assert_eq!(got.iter().filter(|s| *s == "end").count(), 2);
    assert!(!got.iter().any(|s| s.starts_with("999")));
}

#[test]
fn the_value_types_are_the_references() {
    use ValueKind::{Flag, Int16, Int32, Int64, Real, Text};
    for (code, kind) in [
        (0, Text),
        (1, Text),
        (9, Text),
        (10, Real),
        (59, Real),
        (60, Int16),
        (70, Int16),
        (90, Int32),
        (99, Int32),
        (100, Text),
        (102, Text),
        (105, Text),
        (110, Real),
        (140, Real),
        (160, Int64),
        (170, Int16),
        (210, Real),
        (270, Int16),
        (280, Int16),
        (290, Flag),
        (300, Text),
        (370, Int16),
        (390, Text),
        (400, Int16),
        (420, Int32),
        (440, Int32),
        (460, Real),
        (999, Text),
        (1000, Text),
        (1010, Real),
        (1060, Int16),
        (1071, Int32),
    ] {
        assert_eq!(value_kind(code), Some(kind), "{code}");
    }
    for code in [-1, 103, 106, 1072, 5000, i32::MAX] {
        assert_eq!(value_kind(code), None, "{code}");
    }
}

#[test]
fn ascii_forgives_what_files_in_the_wild_do() {
    // No final line end, a byte order mark, padded codes and values with spaces, blank lines
    // and a Ctrl-Z after the last group.
    let bytes = b"\xEF\xBB\xBF  0\r\nSECTION\r\n  2\r\nENTITIES\r\n 10 \r\n 1.5 \r\n 70\r\n 3\r\n  0\r\nENDSEC\r\n  0\r\nEOF\r\n\r\n\x1a";
    let got = items(bytes).unwrap();
    assert_eq!(
        got,
        ["section ENTITIES", "10 Real(1.5)", "70 Int(3)", "end"]
    );
    let bytes = b"0\nSECTION\n2\nX\n0\nENDSEC\n0\nEOF";
    assert_eq!(items(bytes).unwrap(), ["section X", "end"]);
    // Numbers as files write them.
    for (text, want) in [
        ("5", 5.0),
        ("+5", 5.0),
        ("-.5", -0.5),
        ("5.", 5.0),
        ("1E-3", 1e-3),
        ("1.0e+2", 100.0),
    ] {
        let b = format!("10\n{text}\n").into_bytes();
        let g = groups(&b).unwrap();
        assert_eq!(g, [(10, V::R(want))], "{text}");
    }
}

#[test]
fn lines_and_causes_are_typed() {
    let m = |line, why| DxfError {
        line,
        cause: DxfCause::Malformed(why),
    };
    // An ASCII code that is not an integer, on its line.
    assert_eq!(err(b"0\nSECTION\n2\nX\nxx\n1\n"), m(5, Malformed::BadCode));
    assert_eq!(
        err(b"0\nSECTION\n2\nX\n10\nabc\n"),
        m(5, Malformed::BadReal)
    );
    assert_eq!(
        err(b"0\nSECTION\n2\nX\n10\nnan\n"),
        m(5, Malformed::BadReal)
    );
    assert_eq!(
        err(b"0\nSECTION\n2\nX\n70\n1.5\n"),
        m(5, Malformed::BadInteger)
    );
    assert_eq!(
        err(b"0\nSECTION\n2\nX\n70\n99999999999999999999\n"),
        m(5, Malformed::BadInteger)
    );
    assert_eq!(
        err(b"0\nSECTION\n2\nX\n70\n"),
        m(5, Malformed::MissingValue)
    );
    assert_eq!(err(b"99999999999\nX\n"), m(1, Malformed::BadCode));
    // Structure.
    assert_eq!(
        err(b"0\nSECTION\n10\n1.0\n"),
        m(3, Malformed::SectionWithoutName)
    );
    assert_eq!(err(b"0\nSECTION\n"), m(3, Malformed::SectionWithoutName));
    assert_eq!(
        err(b"0\nSECTION\n2\nA\n0\nSECTION\n2\nB\n"),
        m(5, Malformed::NestedSection)
    );
    assert_eq!(err(b"0\nENDSEC\n"), m(1, Malformed::EndWithoutSection));
    assert_eq!(
        err(b"0\nSECTION\n2\nA\n10\n1.0\n"),
        m(7, Malformed::UnclosedSection)
    );
    assert_eq!(
        err(b"70\n1\n"),
        m(1, Malformed::GroupOutsideSection { code: 70 })
    );
    // A DWG is named.
    let dwg = DxfError {
        line: 1,
        cause: DxfCause::Unsupported(Unsupported::Dwg),
    };
    assert_eq!(Reader::new(b"AC1015\0\0\0\0\0\0").unwrap_err(), dwg);
    assert_eq!(dwg.kind(), scx_num::error::ErrorKind::Unsupported);
    assert_eq!(
        m(1, Malformed::BadCode).kind(),
        scx_num::error::ErrorKind::Refused
    );
}

#[test]
fn binary_errors_are_typed_and_placed_by_group() {
    let head = b"AutoCAD Binary DXF\r\n\x1a\0";
    let with = |tail: &[u8]| {
        let mut b = head.to_vec();
        b.extend(tail);
        b
    };
    let m = |line, why| DxfError {
        line,
        cause: DxfCause::Malformed(why),
    };
    // Group 1 is `0 SECTION`; group 2 is cut after its code.
    let mut good = Vec::new();
    good.extend([0, 0]);
    good.extend(b"SECTION\0");
    let mut t = good.clone();
    t.extend([2, 0]);
    let b = with(&t);
    assert_eq!(err(&b), m(2, Malformed::UnterminatedText));
    let mut t = good.clone();
    t.extend([10, 0, 1, 2, 3]);
    assert_eq!(err(&with(&t)), m(2, Malformed::Truncated));
    let mut t = good.clone();
    t.extend([10]);
    assert_eq!(err(&with(&t)), m(2, Malformed::Truncated));
    let mut t = good.clone();
    t.extend([103, 0, 1, 2]);
    assert_eq!(err(&with(&t)), m(2, Malformed::UnknownGroup { code: 103 }));
    let mut t = good;
    t.extend([10, 0]);
    t.extend(f64::NAN.to_le_bytes());
    assert_eq!(err(&with(&t)), m(2, Malformed::BadReal));
}

#[test]
fn the_budget_and_the_stop_end_a_read_typed() {
    let bytes = ascii(&drawing(), "\n");
    let total = {
        let mut t = Tokens::new(&bytes).unwrap();
        let mut b = Budget::unlimited();
        let stop = Stop::new();
        while t.next_group(&mut b, &stop).unwrap().is_some() {}
        b.used()
    };
    assert!(total >= drawing().len() as u64);
    // The work is exact and repeatable; one unit less runs out.
    for limit in [0, 1, total / 2, total - 1] {
        let mut t = Tokens::new(&bytes).unwrap();
        let mut b = Budget::new(limit);
        let stop = Stop::new();
        let e = loop {
            match t.next_group(&mut b, &stop) {
                Ok(Some(_)) => {}
                Ok(None) => panic!("{limit}"),
                Err(e) => break e,
            }
        };
        assert_eq!(e.cause, DxfCause::Exhausted, "{limit}");
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted);
    }
    let mut t = Tokens::new(&bytes).unwrap();
    let stop = Stop::new();
    stop.set();
    let e = t.next_group(&mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e.cause, DxfCause::Cancelled);
}

/// An error leaves the tokenizer at the group it is about: asking again gives the same error,
/// not a group made of what follows, whatever part of the group was read before it.
#[test]
fn an_error_leaves_the_tokenizer_where_it_was() {
    let cut = |wide: bool, tail: &[u8]| {
        let mut b = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
        b.extend(if wide {
            &b"\0\0SECTION\0"[..]
        } else {
            &b"\0SECTION\0"[..]
        });
        b.extend(tail);
        b
    };
    let nan = f64::NAN.to_le_bytes();
    let mut wide_nan = vec![10, 0];
    wide_nan.extend(nan);
    let mut narrow_nan = vec![10];
    narrow_nan.extend(nan);
    // What follows each cut would read as a record start, `0` and an empty text.
    let cases: Vec<(Vec<u8>, Malformed)> = vec![
        (cut(true, &[10, 0, 0, 0, 0]), Malformed::Truncated),
        (cut(true, &[90, 0, 0, 0, 0]), Malformed::Truncated),
        (cut(true, &[160, 0, 0, 0, 0]), Malformed::Truncated),
        (cut(true, &[34, 1]), Malformed::Truncated),
        (cut(true, &[10]), Malformed::Truncated),
        (cut(true, &wide_nan), Malformed::BadReal),
        (cut(true, &[1, 0, 65, 66]), Malformed::UnterminatedText),
        (
            cut(true, &[103, 0, 0, 0, 0]),
            Malformed::UnknownGroup { code: 103 },
        ),
        (cut(false, &[10, 0, 0]), Malformed::Truncated),
        (cut(false, &[70, 0]), Malformed::Truncated),
        (cut(false, &[255, 4]), Malformed::Truncated),
        (cut(false, &[255, 34, 1]), Malformed::Truncated),
        (cut(false, &narrow_nan), Malformed::BadReal),
        (b"0\nSECTION\nx\n0\nEOF\n".to_vec(), Malformed::BadCode),
        (b"0\nSECTION\n10\nx\n0\nEOF\n".to_vec(), Malformed::BadReal),
        (
            b"0\nSECTION\n70\nx\n0\nEOF\n".to_vec(),
            Malformed::BadInteger,
        ),
        (b"0\nSECTION\n0".to_vec(), Malformed::MissingValue),
    ];
    let stop = Stop::new();
    for (bytes, why) in &cases {
        let mut b = Budget::unlimited();
        let mut t = Tokens::new(bytes).unwrap();
        assert!(t.next_group(&mut b, &stop).unwrap().is_some(), "{bytes:?}");
        let at = t.line();
        for turn in 0..3 {
            let e = t.next_group(&mut b, &stop);
            let want = DxfError {
                line: at,
                cause: DxfCause::Malformed(*why),
            };
            assert_eq!(e, Err(want), "{bytes:?} {turn}");
            assert_eq!(t.line(), at, "{bytes:?} {turn}");
        }
    }
    // Out of budget or stopped, the read goes on with the group it stopped at.
    for bytes in [
        ascii(&drawing(), "\n"),
        binary(&drawing(), false),
        binary(&drawing(), true),
    ] {
        let mut t = Tokens::new(&bytes).unwrap();
        let mut got = Vec::new();
        // the stop is looked at every so many groups, the first among them
        let stopped = Stop::new();
        stopped.set();
        let e = t.next_group(&mut Budget::unlimited(), &stopped);
        assert_eq!(e.unwrap_err().cause, DxfCause::Cancelled);
        loop {
            let at = t.line();
            let e = t.next_group(&mut Budget::new(0), &stop);
            if e != Ok(None) {
                assert_eq!(e.unwrap_err().cause, DxfCause::Exhausted);
            }
            assert_eq!(t.line(), at);
            match t.next_group(&mut Budget::unlimited(), &stop).unwrap() {
                Some(g) => got.push(format!("{g:?}")),
                None => break,
            }
        }
        let mut whole = Tokens::new(&bytes).unwrap();
        let mut want = Vec::new();
        while let Some(g) = whole.next_group(&mut Budget::unlimited(), &stop).unwrap() {
            want.push(format!("{g:?}"));
        }
        assert_eq!(got, want);
        assert_eq!(got.len(), drawing().len());
    }
}

/// A small xorshift: the same bytes on every run.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn read_all(bytes: &[u8]) -> Result<Vec<String>, DxfError> {
    // Both layers, each to its end or its error, under a budget that bounds the work.
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let mut r = Reader::new(bytes)?;
    let mut out = Vec::new();
    while let Some(i) = r.next_item(&mut budget, &stop)? {
        out.push(format!("{i:?}"));
    }
    let mut t = Tokens::new(bytes)?;
    while t.next_group(&mut budget, &stop)?.is_some() {}
    Ok(out)
}

#[test]
fn random_bytes_never_panic_and_read_the_same_twice() {
    let seeds = [
        ascii(&drawing(), "\n"),
        ascii(&drawing(), "\r\n"),
        binary(&drawing(), true),
        binary(&drawing(), false),
    ];
    let mut rng = Rng(0x2545_F491_4F6C_DD1D);
    let mut done = 0;
    let mut oks = 0;
    for round in 0..4000 {
        let mut b: Vec<u8> = match round % 4 {
            // Pure noise, then noise in the alphabet of the ASCII form.
            0 => (0..rng.below(300)).map(|_| rng.next() as u8).collect(),
            1 => {
                let alphabet = b"0123456789.-+eE \r\n\tSECTIONENDSECEOF";
                (0..rng.below(400))
                    .map(|_| alphabet[rng.below(alphabet.len())])
                    .collect()
            }
            // A valid file, mutated: bytes flipped, a piece cut or doubled.
            _ => seeds[rng.below(seeds.len())].clone(),
        };
        if round % 4 >= 2 && !b.is_empty() {
            for _ in 0..1 + rng.below(6) {
                let at = rng.below(b.len());
                match rng.below(4) {
                    0 => b[at] = rng.next() as u8,
                    1 => b.truncate(at),
                    2 => {
                        let piece: Vec<u8> = b[at..].iter().take(20).copied().collect();
                        b.splice(at..at, piece);
                    }
                    _ => {
                        b.remove(at);
                    }
                }
                if b.is_empty() {
                    break;
                }
            }
        }
        // Binary noise behind the sentinel too.
        if round % 8 == 4 {
            let mut s = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
            s.extend(&b);
            b = s;
        }
        let one = read_all(&b);
        let two = read_all(&b);
        assert_eq!(one, two, "round {round}");
        done += 1;
        oks += usize::from(one.is_ok());
    }
    assert_eq!(done, 4000);
    // Mutation leaves some files valid and breaks many: both outcomes are exercised.
    assert!(oks > 20 && oks < 3990, "{oks}");
}

/// A generated ASCII file of about `bytes` bytes: `ENTITIES` of LINEs.
fn big_ascii(bytes: usize) -> Vec<u8> {
    let mut s = String::from("  0\nSECTION\n  2\nENTITIES\n");
    let mut k = 0_u64;
    while s.len() < bytes {
        k += 1;
        let x = k as f64 * 0.37;
        s += &format!(
            "  0\nLINE\n  5\n{k:X}\n  8\n0\n 10\n{x:.6}\n 20\n{:.6}\n 30\n0.0\n 11\n{:.6}\n 21\n{:.6}\n 31\n0.0\n",
            x * 0.5,
            x + 1.0,
            x * 0.25
        );
    }
    s += "  0\nENDSEC\n  0\nEOF\n";
    s.into_bytes()
}

fn big_binary(bytes: usize) -> Vec<u8> {
    let mut b = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
    let text = |b: &mut Vec<u8>, c: u16, t: &str| {
        b.extend(c.to_le_bytes());
        b.extend(t.as_bytes());
        b.push(0);
    };
    let real = |b: &mut Vec<u8>, c: u16, r: f64| {
        b.extend(c.to_le_bytes());
        b.extend(r.to_le_bytes());
    };
    text(&mut b, 0, "SECTION");
    text(&mut b, 2, "ENTITIES");
    let mut k = 0_u64;
    while b.len() < bytes {
        k += 1;
        let x = k as f64 * 0.37;
        text(&mut b, 0, "LINE");
        text(&mut b, 5, &format!("{k:X}"));
        text(&mut b, 8, "0");
        for (c, v) in [
            (10, x),
            (20, x * 0.5),
            (30, 0.0),
            (11, x + 1.0),
            (21, x * 0.25),
            (31, 0.0),
        ] {
            real(&mut b, c, v);
        }
    }
    text(&mut b, 0, "ENDSEC");
    text(&mut b, 0, "EOF");
    b
}

/// Bytes per second over a generated 10 MB file (`cargo test --release -- --ignored
/// --nocapture`).
#[test]
#[ignore = "a measurement"]
#[allow(clippy::disallowed_types)] // a wall-clock measurement, never run by the gates
fn throughput_on_ten_megabytes() {
    for (name, bytes) in [
        ("ascii", big_ascii(10_000_000)),
        ("binary", big_binary(10_000_000)),
    ] {
        let mut best = f64::MAX;
        let mut count = 0;
        for _ in 0..5 {
            let t = std::time::Instant::now();
            let mut r = Reader::new(&bytes).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut n = 0_u64;
            let mut sum = 0.0;
            while let Some(i) = r.next_item(&mut budget, &stop).unwrap() {
                n += 1;
                if let Item::Group(Group {
                    value: Value::Real(x),
                    ..
                }) = i
                {
                    sum += x;
                }
            }
            std::hint::black_box(sum);
            best = best.min(t.elapsed().as_secs_f64());
            count = n;
        }
        println!(
            "{name}: {} bytes, {count} items, {:.1} ms, {:.0} MB/s",
            bytes.len(),
            best * 1e3,
            bytes.len() as f64 / best / 1e6
        );
    }
}

// ---------------------------------------------------------------------------------------
// proptest: no panic on any bytes, the same answer twice, and the budget bounds the work.

/// `bytes` read to the end or the first error, as in [`read_all`], with its work.
fn twice(bytes: &[u8]) {
    let one = read_all(bytes);
    assert_eq!(one, read_all(bytes));
    // A small budget ends a read typed, never otherwise.
    let mut budget = Budget::new(3);
    if let Ok(mut r) = Reader::new(bytes) {
        let stop = Stop::new();
        while let Ok(Some(_)) = r.next_item(&mut budget, &stop) {}
    }
    assert!(budget.used() <= 3 + bytes.len() as u64 / 64 + 1);
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]

    #[test]
    fn any_bytes_read_or_fail_typed(bytes in proptest::collection::vec(any::<u8>(), 0..400)) {
        twice(&bytes);
    }

    #[test]
    fn dxf_shaped_text_reads_or_fails_typed(
        bytes in proptest::collection::vec(
            prop::sample::select(b"0123456789.-+eE \r\n\tSECTIONENDSECEOF".to_vec()), 0..500),
    ) {
        twice(&bytes);
    }

    #[test]
    fn binary_after_the_sentinel_reads_or_fails_typed(
        tail in proptest::collection::vec(any::<u8>(), 0..400),
    ) {
        let mut b = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
        b.extend(tail);
        twice(&b);
    }

    #[test]
    fn a_mutated_valid_file_reads_or_fails_typed(
        which in 0usize..4,
        edits in proptest::collection::vec((any::<usize>(), 0u8..4, any::<u8>()), 0..8),
    ) {
        let mut b = [
            ascii(&drawing(), "\n"),
            ascii(&drawing(), "\r\n"),
            binary(&drawing(), true),
            binary(&drawing(), false),
        ][which].clone();
        for (at, op, byte) in edits {
            if b.is_empty() {
                break;
            }
            let at = at % b.len();
            match op {
                0 => b[at] = byte,
                1 => b.truncate(at),
                2 => b.insert(at, byte),
                _ => {
                    b.remove(at);
                }
            }
        }
        twice(&b);
    }

    /// What the groups say is what is read, whatever the form: any recipe of groups
    /// written as ASCII and as binary (both widths) reads back as itself.
    #[test]
    fn any_recipe_round_trips_in_every_form(
        recipe in proptest::collection::vec(
            (0usize..10, any::<i32>(), any::<f64>(), "[ -~]{0,12}"), 0..40),
    ) {
        const CODES: [i32; 10] = [0, 1, 10, 20, 70, 90, 160, 290, 1000, 1071];
        let groups: Vec<(i32, V)> = recipe
            .iter()
            .map(|(k, i, r, t)| {
                let code = CODES[*k];
                let v = match value_kind(code).unwrap() {
                    ValueKind::Text => V::T(Box::leak(t.clone().into_boxed_str())),
                    ValueKind::Real => V::R(if r.is_finite() { *r } else { 0.5 }),
                    ValueKind::Int16 => V::I(i64::from(*i as i16)),
                    ValueKind::Int32 => V::I(i64::from(*i)),
                    ValueKind::Int64 => V::I(i64::from(*i) * 3),
                    _ => V::I(i64::from(*i as u8)),
                };
                (code, v)
            })
            .collect();
        // Text values with leading or trailing blanks are read as written.
        // A binary file starts `0 SECTION`, which fixes the width it is read in.
        let mut groups = groups;
        groups.insert(0, g(0, V::T("SECTION")));
        prop_assert_eq!(groups_of(&ascii(&groups, "\n")), groups.clone());
        prop_assert_eq!(groups_of(&binary(&groups, true)), groups.clone());
        prop_assert_eq!(groups_of(&binary(&groups, false)), groups);
    }
}

fn groups_of(bytes: &[u8]) -> Vec<(i32, V)> {
    groups(bytes).unwrap()
}

#[test]
fn hand_made_malformed_files_are_typed() {
    let m = |why| DxfCause::Malformed(why);
    // A binary sentinel cut short is an ASCII file whose first line is not a code.
    let e = err(b"AutoCAD Binary DXF\r\n");
    assert_eq!(e.cause, m(Malformed::BadCode));
    // Odd code lines: a sign alone, a float, a hex, embedded spaces, an empty line between.
    for line in ["-", "+", "1.5", "0x10", "1 0", "", "\u{2212}1"] {
        let b = format!("{line}\nX\n").into_bytes();
        let e = Tokens::new(&b)
            .unwrap()
            .next_group(&mut Budget::unlimited(), &Stop::new());
        let e = match (line, e) {
            ("", Ok(None)) => continue,
            (_, Err(e)) => e,
            (l, r) => panic!("{l:?}: {r:?}"),
        };
        assert_eq!(e.cause, m(Malformed::BadCode), "{line:?}");
    }
    // CRLF and LF mixed: every line end is read as its own.
    let b = b"0\r\nSECTION\n2\r\nENTITIES\r\n0\nENDSEC\r\n0\nEOF\r\n";
    assert_eq!(items(b).unwrap(), ["section ENTITIES", "end"]);
    // A lone CR is not a line end, so the code line is not a number.
    assert_eq!(err(b"0\rSECTION\r2\rX\r").cause, m(Malformed::BadCode));
    // An overlong value is read whole, text of any bytes (not UTF-8) included.
    let mut b = b"0\nSECTION\n2\nX\n1\n".to_vec();
    b.extend(std::iter::repeat_n(0xE9_u8, 2_000_000));
    b.extend(b"\n0\nENDSEC\n");
    let mut r = Reader::new(&b).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    r.next_item(&mut budget, &stop).unwrap();
    let Some(Item::Group(Group {
        code: 1,
        value: Value::Text(t),
    })) = r.next_item(&mut budget, &stop).unwrap()
    else {
        panic!()
    };
    assert_eq!(t.len(), 2_000_000);
    assert!(std::str::from_utf8(t).is_err());
    // The work covers the bytes: an overlong value costs more than a short one.
    assert!(budget.used() > 2_000_000 / 64);
    // Elevation (38), thickness (39) and any bulge (42) are ordinary reals here, as is a
    // bulge past 1 in magnitude.
    let b = b"0\nSECTION\n2\nENTITIES\n38\n5.5\n39\n-2\n42\n-7.25\n0\nENDSEC\n";
    assert_eq!(
        items(b).unwrap(),
        [
            "section ENTITIES",
            "38 Real(5.5)",
            "39 Real(-2.0)",
            "42 Real(-7.25)",
            "end"
        ]
    );
}
