// Written for solidcorex. Apache-2.0.
//! The body record (research 63 RE3): every testkit body kind round-trips to the bit in
//! binary and in text, ids and deleted slots, recorded accuracies and the radial order
//! kept; binary → text → binary gives the same bytes; a body `finish` refuses is refused
//! with its finish cause; and truncations and single-byte changes never panic, and decode
//! only to a body whose record is the changed input. The full suite is RE5's.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use scx_brep::op::{Removal, Removed};
use scx_brep::{Brep, EdgeId, FinishCause, GeometryCause, StructureCause, VertexId};
use scx_num::error::ErrorKind;
use scx_num::hash::Rng;
use scx_record::{Limits, ReadCause, ReadError, decode, encode, write_text};
use scx_testkit::bodies::Kind;

mod common;

use common::{body, dec, dec_text, doc, gapped, recorded, round_trip};
use scx_num::cert::{Basis, Owed};

#[test]
fn every_kind_round_trips_to_the_bit() {
    for kind in Kind::ALL {
        for seed in 0..3 {
            for size in 1..=2 {
                round_trip(
                    &body(kind, seed, size),
                    &format!("{} {seed} {size}", kind.name()),
                );
            }
        }
    }
}

#[test]
fn deleted_slots_and_recorded_accuracy_round_trip() {
    for seed in 0..3 {
        let b = gapped(seed);
        assert!(b.vertex_slots() > b.vertices().len() + 4);
        round_trip(&b, &format!("gapped {seed}"));
        // A gap in the middle of the vertex table and two at its end, as words, then the
        // empty removed list.
        let text = write_text(&b).unwrap();
        let lone = text.find("\ngap 2\nlive 1000 -0 2.5 ").expect(&text);
        assert!(text[lone..].ends_with("\ngap 3\n0\n"), "{text}");
    }
}

/// A Sampled record of every owed proof on a body's edges, vertices and uses round-trips
/// with its tag (`sampled <owed>`); an unknown owed word is refused naming the record.
#[test]
fn sampled_records_round_trip_with_their_owed_proof() {
    let base = body(Kind::Cylinder, 0, 3);
    let mut d = base.edit();
    let sampled = |i: usize| Basis::Sampled {
        owed: Owed::ALL[i % Owed::ALL.len()],
    };
    let edges: Vec<EdgeId> = d.edges().map(|e| e.id()).collect();
    let vertices: Vec<VertexId> = d.vertices().map(|v| v.id()).collect();
    let faces: Vec<_> = d.faces().map(|f| f.id()).collect();
    for (i, &e) in edges.iter().enumerate() {
        d.edge_mut(e).unwrap().accuracy = recorded(1e-6, sampled(i));
    }
    for (i, &v) in vertices.iter().enumerate() {
        d.vertex_mut(v).unwrap().accuracy = recorded(2e-6, sampled(i + 1));
    }
    let mut k = 2;
    for &f in &faces {
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            u.bound = recorded(3e-6, sampled(k));
            k += 1;
        }
    }
    let b = d
        .finish(&doc())
        .unwrap_or_else(|u| panic!("{:?}", u.cause))
        .0;
    round_trip(&b, "sampled");
    let text = write_text(&b).unwrap();
    for word in [
        "rib_trace",
        "overflow_not_line",
        "setback_not_planar",
        "trace_at_seam",
        "rails_cross",
    ] {
        assert!(text.contains(&format!(" sampled {word}")), "{word}: {text}");
    }
    let bad = text.replacen(" sampled rib_trace", " sampled rib", 1);
    let e = dec_text(&bad).unwrap_err();
    assert_eq!(e.cause, ReadCause::BadToken { expected: "owed" });
}

/// Research 99 §5 (fast mode): a Deferred record round-trips with its skipped proof
/// (`deferred <owed>`), apart from a Sampled one.
#[test]
fn deferred_records_round_trip_with_their_skipped_proof() {
    let base = body(Kind::Cylinder, 0, 3);
    let mut d = base.edit();
    let edges: Vec<EdgeId> = d.edges().map(|e| e.id()).collect();
    let deferred = Basis::Deferred {
        owed: Owed::RibTrace,
    };
    for &e in &edges {
        d.edge_mut(e).unwrap().accuracy = recorded(1e-6, deferred);
    }
    let vertices: Vec<VertexId> = d.vertices().map(|v| v.id()).collect();
    if let Some(&v) = vertices.first() {
        d.vertex_mut(v).unwrap().accuracy = recorded(2e-6, deferred);
    }
    let b = d
        .finish(&doc())
        .unwrap_or_else(|u| panic!("{:?}", u.cause))
        .0;
    round_trip(&b, "deferred");
    let text = write_text(&b).unwrap();
    assert!(text.contains(" deferred rib_trace"), "{text}");
    assert!(!text.contains(" sampled "), "{text}");
    let back = dec(&encode(&b).unwrap()).unwrap();
    for &e in &edges {
        assert_eq!(back.edge(e).unwrap().accuracy().unwrap().basis, deferred);
    }
}

#[test]
fn the_stored_radial_order_is_the_order_read_back() {
    // A rotation of a four-fin edge's fins is the same cyclic order, and valid; the faces
    // alone would give the fins in face order, so only the stored list brings it back.
    for seed in 0..3 {
        let base = body(Kind::Touching, seed, 2);
        let mut d = base.edit();
        let fours: Vec<EdgeId> = d
            .edges()
            .filter(|e| e.fins().len() == 4)
            .map(|e| e.id())
            .collect();
        assert!(!fours.is_empty());
        for (i, &e) in fours.iter().enumerate() {
            d.adjacency_mut(e).unwrap().fins.rotate_left(1 + i % 3);
        }
        let b = d.finish(&doc()).unwrap().0;
        round_trip(&b, &format!("rotated {seed}"));
        let back = dec(&encode(&b).unwrap()).unwrap();
        for &e in &fours {
            let want: Vec<_> = b.edge(e).unwrap().fins().collect();
            let got: Vec<_> = back.edge(e).unwrap().fins().collect();
            assert_eq!(got, want);
        }
    }
}

// ---- refusals ----------------------------------------------------------------------------

/// The text with line `line`'s word `word` replaced.
fn with_word(text: &str, line: usize, word: usize, new: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(String::from).collect();
    let mut words: Vec<&str> = lines[line].split(' ').collect();
    words[word] = new;
    lines[line] = words.join(" ");
    lines.join("\n") + "\n"
}

/// The index of the first line starting with `prefix`.
fn line_of(text: &str, prefix: &str) -> usize {
    text.lines().position(|l| l.starts_with(prefix)).unwrap()
}

fn invalid(r: Result<Brep, ReadError>) -> FinishCause {
    match r {
        Err(ReadError {
            cause: ReadCause::Invalid(c),
            ..
        }) => *c,
        other => panic!("not invalid: {:?}", other.err()),
    }
}

#[test]
fn a_body_finish_refuses_keeps_its_cause() {
    let b = body(Kind::Block, 0, 1);
    let text = write_text(&b).unwrap();
    // An edge: `live curve line` 6 numbers, its interval, then its two ends.
    let edge = line_of(&text, "live curve line");
    let e = EdgeId::from_raw((edge - line_of(&text, "live curve")) as u32);
    let dangling = with_word(&text, edge, 11, "999");
    let err = dec_text(&dangling).unwrap_err();
    assert_eq!(err.at, dangling.len(), "{err:?}");
    assert_eq!((err.kind(), err.name()), (ErrorKind::Refused, "invalid"));
    assert!(std::error::Error::source(&err.cause).is_some());
    assert_eq!(
        invalid(Err(err)),
        FinishCause::Structure(StructureCause::Dangling {
            from: e.into(),
            to: VertexId::from_raw(999).into()
        })
    );

    // A vertex moved off its edges' ends: a geometry cause. The last line is the empty
    // removed list; the one before it the last vertex.
    let last = text.lines().count() - 2;
    let moved = with_word(&text, last, 1, "0.25");
    assert!(matches!(
        invalid(dec_text(&moved)),
        FinishCause::Geometry(GeometryCause::EdgeEndOffVertex { .. })
    ));

    // An inverted interval does not build: refused before `finish`.
    let inverted = with_word(&text, edge, 9, "1000");
    assert_eq!(
        dec_text(&inverted).unwrap_err().cause,
        ReadCause::BadInterval
    );
}

#[test]
fn fins_out_of_radial_order_are_refused_by_the_geometry() {
    let b = body(Kind::Touching, 0, 1);
    let text = write_text(&b).unwrap();
    let first = line_of(&text, "live curve");
    let (at, line) = text
        .lines()
        .enumerate()
        .find(|(_, l)| {
            let w: Vec<&str> = l.split(' ').collect();
            l.starts_with("live curve") && w[w.len() - 9] == "4"
        })
        .unwrap();
    let mut words: Vec<&str> = line.split(' ').collect();
    let n = words.len();
    // Reverse the four (face, sense) pairs.
    let fins: Vec<[&str; 2]> = (0..4)
        .map(|i| [words[n - 8 + 2 * i], words[n - 7 + 2 * i]])
        .collect();
    for (i, f) in fins.iter().rev().enumerate() {
        words[n - 8 + 2 * i] = f[0];
        words[n - 7 + 2 * i] = f[1];
    }
    let mut lines: Vec<&str> = text.lines().collect();
    let joined = words.join(" ");
    lines[at] = &joined;
    let reversed = lines.join("\n") + "\n";
    assert_eq!(
        invalid(dec_text(&reversed)),
        FinishCause::Geometry(GeometryCause::RadialOrder {
            edge: EdgeId::from_raw((at - first) as u32),
            at: 0.5
        })
    );
}

#[test]
fn the_record_frame_refuses_what_is_not_this_record() {
    let b = body(Kind::Cylinder, 1, 2);
    let bytes = encode(&b).unwrap();
    let mut other = bytes.clone();
    other[3] = b'X';
    assert_eq!(dec(&other).unwrap_err().cause, ReadCause::BadMagic);
    let mut newer = bytes.clone();
    newer[4..6].copy_from_slice(&(scx_record::FORMAT_VERSION + 1).to_le_bytes());
    let e = dec(&newer).unwrap_err();
    assert_eq!((e.at, e.kind()), (4, ErrorKind::Unsupported));
    let mut longer = bytes.clone();
    longer.push(0);
    assert_eq!(dec(&longer).unwrap_err().cause, ReadCause::Trailing);
    // Each table capped: the faces' (4) is the first over 3 slots; 6 holds the edges.
    let e = decode(&bytes, &doc(), Limits::new(3)).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    assert!(
        matches!(e.cause, ReadCause::TooMany { limit: 3, .. }),
        "{e:?}"
    );
    assert!(decode(&bytes, &doc(), Limits::new(6)).is_ok());
}

// ---- corruption --------------------------------------------------------------------------

/// Every truncation is refused inside the input; seeded single-byte changes give a body or
/// a `ReadError`, never a panic, and a body only when the changed input is its own record.
#[test]
fn corruption_never_panics_and_never_decodes_to_another_spelling() {
    let mut rng = Rng::new(0x005E_C04D);
    let (mut tried, mut decoded, mut invalid) = (0usize, 0usize, 0usize);
    for (kind, seed) in [
        (Kind::Block, 1),
        (Kind::Cylinder, 2),
        (Kind::Sphere, 3),
        (Kind::Holed, 4),
    ] {
        let b = body(kind, seed, 1);
        let bytes = encode(&b).unwrap();
        for len in 0..bytes.len() {
            let e = dec(&bytes[..len]).unwrap_err();
            assert!(e.at <= len, "{} truncated at {len}: {e:?}", kind.name());
        }
        for _ in 0..3000 {
            let mut x = bytes.clone();
            let at = (rng.next_u64() % x.len() as u64) as usize;
            let flip = 1 + (rng.next_u64() % 255) as u8;
            x[at] ^= flip;
            tried += 1;
            match dec(&x) {
                Ok(back) => {
                    decoded += 1;
                    assert_eq!(
                        encode(&back).unwrap(),
                        common::current(&x),
                        "{} byte {at}",
                        kind.name()
                    );
                }
                Err(e) => {
                    assert!(e.at <= x.len());
                    invalid += usize::from(matches!(e.cause, ReadCause::Invalid(_)));
                }
            }
        }
        let text = write_text(&b).unwrap();
        for _ in 0..1000 {
            let mut x = text.clone().into_bytes();
            let at = (rng.next_u64() % x.len() as u64) as usize;
            x[at] = b" \n0123456789.-abcz"[(rng.next_u64() % 18) as usize];
            let Ok(x) = String::from_utf8(x) else {
                continue;
            };
            tried += 1;
            if let Ok(back) = dec_text(&x) {
                decoded += 1;
                assert_eq!(
                    write_text(&back).unwrap(),
                    common::current_text(&x),
                    "{} text {at}",
                    kind.name()
                );
            }
        }
    }
    // Most changes land in numbers: many still read, and `finish` refuses most of those.
    assert!(invalid > 0 && decoded > 0, "{tried} {decoded} {invalid}");
}

// ---- removed features (PF2820) -------------------------------------------------------------

/// `base` with one removed feature of each way out noted, as an operation notes them.
fn with_removed(base: &Brep) -> Brep {
    let mut d = base.edit();
    for (how, area, bound) in [
        (Removal::Opened, 16.0, 1.6e-4),
        (Removal::Closed, 25.000_000_000_000_004, 2.5e-4),
        (Removal::Collapsed, 0.0, 3.0e-9),
        (Removal::Opened, 0.5, -0.0),
    ] {
        d.note_removed(Removed { how, area, bound });
    }
    d.finish(&doc()).unwrap().0
}

/// A body's removed features (`Brep::removed`) round-trip to the bit in both encodings, in
/// order, and are carried as a list after the vertex table (`removal area bound` per line).
#[test]
fn removed_features_round_trip_in_order() {
    for kind in [Kind::Block, Kind::Cylinder, Kind::Holed] {
        let b = with_removed(&body(kind, 2, 1));
        assert_eq!(b.removed().len(), 4);
        round_trip(&b, kind.name());
        let back = dec(&encode(&b).unwrap()).unwrap();
        assert_eq!(back.removed(), b.removed(), "{}", kind.name());
        assert_eq!(back.removed()[3].bound.to_bits(), (-0.0f64).to_bits());
        let text = write_text(&b).unwrap();
        assert!(
            text.ends_with(
                "\n4\nopened 16 0.00016\nclosed 25.000000000000004 0.00025\n\
                 collapsed 0 0.000000003\nopened 0.5 -0\n"
            ),
            "{text}"
        );
    }
}

/// A body with nothing removed writes an empty list; a record of version 14 or older has no
/// list at all, reads with none, and is written back with the empty list.
#[test]
fn a_record_before_the_removed_list_reads_with_none() {
    let b = body(Kind::Holed, 1, 1);
    assert!(b.removed().is_empty());
    let bytes = encode(&b).unwrap();
    assert!(bytes.ends_with(&0u32.to_le_bytes()));
    for v in [1, 14] {
        let back = dec(&common::as_version(&bytes, v)).unwrap();
        assert!(back.removed().is_empty());
        assert_eq!(encode(&back).unwrap(), bytes, "version {v}");
        let text = write_text(&b).unwrap();
        let back = dec_text(&common::as_version_text(&text, v)).unwrap();
        assert_eq!(write_text(&back).unwrap(), text, "version {v} text");
    }
    // Version 15's list is not optional, and an older record does not take one.
    let mut cut = bytes.clone();
    cut.truncate(cut.len() - 4);
    assert_eq!(dec(&cut).unwrap_err().cause, ReadCause::Truncated);
    let mut old = bytes.clone();
    old[4..6].copy_from_slice(&14u16.to_le_bytes());
    assert_eq!(dec(&old).unwrap_err().cause, ReadCause::Trailing);
}

/// A removed feature whose area or bound is negative is refused (`bad_removed`), as is an
/// unknown way out and a non-finite number; every truncation of the list is refused.
#[test]
fn a_removed_feature_that_bounds_nothing_is_refused() {
    let b = with_removed(&body(Kind::Block, 1, 1));
    let text = write_text(&b).unwrap();
    for (from, to) in [
        ("opened 16 0.00016", "opened -16 0.00016"),
        (
            "closed 25.000000000000004 0.00025",
            "closed 25.000000000000004 -0.00025",
        ),
    ] {
        let bad = text.replacen(from, to, 1);
        assert_ne!(bad, text);
        let e = dec_text(&bad).unwrap_err();
        assert_eq!(e.cause, ReadCause::BadRemoved, "{to}");
        assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, "bad_removed"));
    }
    let e = dec_text(&text.replacen("collapsed 0", "sunk 0", 1)).unwrap_err();
    assert!(
        matches!(
            e.cause,
            ReadCause::BadToken {
                expected: "removal"
            }
        ),
        "{e:?}"
    );
    let bytes = encode(&b).unwrap();
    // The last record: tag, area, bound (1 + 8 + 8 bytes).
    let tag = bytes.len() - 17;
    let mut x = bytes.clone();
    x[tag] = 3;
    assert_eq!(
        dec(&x).unwrap_err().cause,
        ReadCause::BadTag {
            record: "removal",
            found: 3
        }
    );
    let mut x = bytes.clone();
    x[tag + 1..tag + 9].copy_from_slice(&f64::NAN.to_le_bytes());
    assert_eq!(dec(&x).unwrap_err().cause, ReadCause::NonFinite);
    let list = bytes.len() - 4 * 17 - 4;
    assert_eq!(bytes[list..list + 4], 4u32.to_le_bytes());
    for len in list..bytes.len() {
        assert!(dec(&bytes[..len]).is_err(), "truncated at {len}");
    }
}
