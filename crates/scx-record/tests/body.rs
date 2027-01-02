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

use std::fmt::Write as _;

use scx_base::hash::Rng;
use scx_brep::op::{Removal, Removed};
use scx_brep::{
    Brep, CrossingRun, Draft, EdgeId, EdgeShape, FaceId, FinishCause, GeometryCause, LinePiece,
    RegionId, ShellId, StructureCause, UseGeom, VertexId,
};
use scx_num::error::ErrorKind;
use scx_record::{Limits, ReadCause, ReadError, WrittenBy, decode, encode, write_text};
use scx_surface::blend::{Rho, Section, Size};
use scx_surface::{Definition, Surface};
use scx_testkit::bodies::Kind;

mod common;

use common::{
    as_version, as_version_text, body, dec, dec_text, doc, gapped, recorded, round_trip, slots,
};
use scx_num::cert::{Basis, Debts, Owed, SeveralDebts};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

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
        // empty removed list, the empty list of notes the sides, which hold, and
        // the empty lists of contacts and of runs.
        let text = write_text(&b).unwrap();
        let lone = text.find("\ngap 2\nlive 1000 -0 2.5 ").expect(&text);
        assert!(
            text[lone..].ends_with("\ngap 3\n0\n0\ntrue\n0\n0\n"),
            "{text}"
        );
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

/// #652: the runs of crossings noted at vertices read back as they were, in bytes and in words, and
/// are no accuracy of the vertex. A record of version 37 has no list of them and reads with none. A
/// run of no vertex, on a wall that is no cylinder or of no length is refused, and so is a second
/// spelling of the list: another order of the vertices, a vertex with none, one run twice.
#[test]
fn the_runs_of_crossings_at_a_vertex_round_trip() {
    let base = body(Kind::Cylinder, 0, 3);
    let wall = |r: f64| {
        let z = scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0);
        let x = scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0);
        let f = scx_num::frame::Frame::new(Point3::new(r, 0.5, 0.0), z, x).unwrap();
        let c = scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward);
        c.unwrap()
    };
    let mut d = base.edit();
    let ids: Vec<VertexId> = d.vertices().map(|v| v.id()).take(2).collect();
    let run = |at, r, mm| CrossingRun::new(at, [wall(15.0), wall(r)], Length::from_mm(mm)).unwrap();
    // The second vertex has two pairs, the first one that no longer stands at its point.
    let old = Point3::new(1.0, 2.0, 3.0);
    let want = [vec![run(old, 5.0, 1.5e-4)], {
        let at = d.vertex(ids[1]).unwrap().point();
        vec![run(at, 5.0, 2.5e-4), run(at, 4.0, 3e-5)]
    }];
    for (&v, runs) in ids.iter().zip(&want) {
        for &r in runs {
            d.vertex_mut(v).unwrap().note_crossing_run(r);
        }
    }
    let b = d.finish(&doc()).unwrap().0;
    round_trip(&b, "crossing runs");
    let (bytes, text) = (encode(&b).unwrap(), write_text(&b).unwrap());
    for back in [dec(&bytes).unwrap(), dec_text(&text).unwrap()] {
        assert!(back.same_content(&b));
        for (&v, runs) in ids.iter().zip(&want) {
            let v = back.vertex(v).unwrap();
            assert_eq!(v.crossing_runs(), runs);
            assert!(v.accuracy().is_none());
        }
    }
    assert!(!b.same_content(&base));
    // Cut anywhere in the list it is truncated.
    let bare = encode(&base).unwrap();
    for end in bare.len() - 4..bytes.len() {
        let e = dec(&bytes[..end]).unwrap_err();
        assert_eq!(e.cause, ReadCause::Truncated, "{end}");
    }
    let old = as_version(&bare, 37);
    assert_eq!(old.len(), bare.len() - 4);
    let read = dec(&old).unwrap();
    assert!(read.vertices().all(|v| v.crossing_runs().is_empty()));

    let lines: Vec<&str> = text.lines().collect();
    let (head, tail) = lines.split_at(lines.len() - 3);
    let head = head.join("\n");
    let &[count, first, second] = tail else {
        panic!("{tail:?}");
    };
    assert_eq!(count, "2");
    assert!(
        first.starts_with(&format!("{} 1 ", ids[0].raw())),
        "{first}"
    );
    let of = first.splitn(3, ' ').nth(2).unwrap();
    let v = ids[0].raw();
    let twice = ReadCause::NonCanonical {
        record: "crossing_run",
    };
    let bad = ReadCause::BadCrossingRun;
    let (stem, length) = of.rsplit_once(' ').unwrap();
    assert_eq!(length.parse::<f64>().unwrap(), 1.5e-4);
    for (list, cause) in [
        (format!("1\n4000 1 {of}"), bad.clone()),
        (format!("1\n{v} 1 {stem} 0"), bad.clone()),
        (format!("1\n{v} 1 {stem} -1"), bad),
        (format!("1\n{v} 0"), twice.clone()),
        (format!("1\n{v} 2 {of} {of}"), twice.clone()),
        (format!("2\n{second}\n{first}"), twice.clone()),
        (format!("2\n{first}\n{first}"), twice),
    ] {
        let e = dec_text(&format!("{head}\n{list}\n")).unwrap_err();
        assert_eq!(e.cause, cause, "{list}");
    }
    // A wall of another kind: the first cylinder's words made a sphere's, which has the same.
    let ball = of.replacen("cylinder", "sphere", 1);
    let e = dec_text(&format!("{head}\n1\n{v} 1 {ball}\n")).unwrap_err();
    assert_eq!(e.cause, ReadCause::BadCrossingRun);
}

/// #652: two runs at one vertex whose bores differ by a slide of `2^-33` along their axis alone are
/// two, until a move by `2^20` along it rounds the two to one: the image has one, the longer, in the
/// place of the first, and its record reads back. With a slide of `2^-31` there are still two.
#[test]
fn runs_that_a_move_makes_equal_are_one() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let wall = |o: Point3, z, x, r: f64| {
        let f = Frame::new(o, z, x).unwrap();
        scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let at = Point3::new(0.0, 15.0, 0.0);
    let drum = wall(Point3::ORIGIN, Vec3::Z, Vec3::X, 15.0);
    let bore = |slide: f64, r: f64| wall(Point3::new(slide, 15.0 - r, 0.0), Vec3::X, Vec3::Y, r);
    let run = |b, mm| CrossingRun::new(at, [drum, b], Length::from_mm(mm)).unwrap();
    let step = f64::from(1 << 20);
    let by = scx_num::math::Affine::translation(Vec3::new(step, 0.0, 0.0));
    for (slide, one) in [
        (0.125 / f64::from(1 << 30), true),
        (0.5 / f64::from(1 << 30), false),
    ] {
        let base = scx_testkit::bodies::made::block(
            &Frame::new(Point3::new(0.0, 15.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            [Length::from_mm(10.0); 3],
            &doc(),
        );
        let mut d = base.unwrap().body.into_draft();
        let v = d.vertices().find(|v| v.point() == at).unwrap().id();
        let runs = [
            run(bore(0.0, 5.0), 1e-4),
            run(bore(0.0, 4.0), 2e-4),
            run(bore(slide, 5.0), 3e-4),
        ];
        d.vertex_mut(v)
            .unwrap()
            .set_crossing_runs(runs.into_iter().collect());
        assert_eq!(d.vertex(v).unwrap().crossing_runs(), runs);
        d.transform(&by, &doc()).unwrap();
        let b = d.finish(&doc()).unwrap().0;
        round_trip(&b, "moved runs");
        let (bytes, text) = (encode(&b).unwrap(), write_text(&b).unwrap());
        for back in [&b, &dec(&bytes).unwrap(), &dec_text(&text).unwrap()] {
            let got = back.vertex(v).unwrap().crossing_runs();
            let radii: Vec<f64> = got.iter().map(|r| r.walls()[1].radius().mm()).collect();
            assert_eq!(
                radii,
                if one {
                    vec![5.0, 4.0]
                } else {
                    vec![5.0, 4.0, 5.0]
                }
            );
            let longest = if one { 0 } else { 2 };
            for (i, mm) in [(longest, 3e-4), (1, 2e-4)] {
                assert!(
                    (mm..mm + 1e-8).contains(&got[i].length().mm()),
                    "{:?}",
                    got[i]
                );
            }
        }
    }
}

/// #652: ten thousand runs at one vertex read back, and one of them again at the end, its walls the
/// other way round, is refused.
#[test]
fn many_runs_at_a_vertex_read_back() {
    use scx_num::vector3d::Vec3;
    let wall = |x: f64, r: f64| {
        let o = Point3::new(x, 0.0, 0.0);
        let f = scx_num::frame::Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let mut d = body(Kind::Cylinder, 0, 3).edit();
    let (v, at) = d.vertices().map(|v| (v.id(), v.point())).next().unwrap();
    let run = |a, b| CrossingRun::new(at, [a, b], Length::from_mm(1e-4)).unwrap();
    let runs = (0..10_000).map(|i| run(wall(0.0, 5.0), wall(f64::from(i), 4.0)));
    d.vertex_mut(v).unwrap().set_crossing_runs(runs.collect());
    let b = d.finish(&doc()).unwrap().0;
    let text = write_text(&b).unwrap();
    for back in [dec(&encode(&b).unwrap()).unwrap(), dec_text(&text).unwrap()] {
        assert!(back.same_content(&b));
    }
    // The last run's words again as the first run's, its walls the other way round.
    let mut d = b.edit();
    let again = run(wall(-0.0, 4.0), wall(0.0, 5.0));
    let only = [again].into_iter().collect();
    d.vertex_mut(v).unwrap().set_crossing_runs(only);
    let one = write_text(&d.finish(&doc()).unwrap().0).unwrap();
    let head = format!("{} 1 ", v.raw());
    let words = one.lines().last().unwrap().strip_prefix(&head).unwrap();
    let more = text.replacen(
        &format!("\n{} 10000 ", v.raw()),
        &format!("\n{} 10001 ", v.raw()),
        1,
    );
    let e = dec_text(&format!("{} {words}\n", more.trim_end())).unwrap_err();
    let record = "crossing_run";
    assert_eq!(e.cause, ReadCause::NonCanonical { record });
}

/// Row PF7569: a record that owes several proofs round-trips with all of them; a list that is not
/// as the writer spells it (one proof, a proof twice, another order) is refused; and a record
/// whose entities owe one proof each is version 28's to the byte but for its number, and a
/// version 28 record reads the same.
#[test]
fn a_record_that_owes_several_proofs_keeps_them() {
    let sampled = |owed| Basis::Sampled { owed };
    let owing = |basis: Basis| {
        let mut d = body(Kind::Cylinder, 0, 3).edit();
        let e = d.edges().next().unwrap().id();
        let v = d.vertices().next().unwrap().id();
        d.edge_mut(e).unwrap().accuracy = recorded(1e-6, basis);
        d.vertex_mut(v).unwrap().accuracy = recorded(2e-6, basis);
        let done = d.finish(&doc());
        done.unwrap_or_else(|u| panic!("{:?}", u.cause)).0
    };
    let net = Basis::Deferred {
        owed: Owed::BlendNet,
    };
    let march = Basis::Decided {
        owed: Owed::MarchCert,
    };
    let two = sampled(Owed::TraceAtSeam).join(sampled(Owed::RibTrace));
    for basis in [two, two.join(net).join(march)] {
        let b = owing(basis);
        round_trip(&b, "several");
        let back = dec_text(&write_text(&b).unwrap()).unwrap();
        let v = back.vertices().next().unwrap();
        assert_eq!(v.accuracy().unwrap().basis, basis);
        // version 33 wrote the list first, and its records still open with every proof on it
        let (bytes, text) = (encode(&b).unwrap(), write_text(&b).unwrap());
        for old in [
            dec(&as_version(&bytes, 33)).unwrap(),
            dec_text(&as_version_text(&text, 33)).unwrap(),
        ] {
            assert_eq!(slots(&old), slots(&b));
            assert_eq!(encode(&old).unwrap(), bytes);
        }
    }
    // a set of one debt, or of none, set on a draft is that debt's own basis, or none: no record
    // the reader refuses can be written
    let rail = sampled(Owed::RailEnd);
    assert_eq!(Debts::of(rail).basis(), Some(rail));
    assert_eq!(SeveralDebts::new(Debts::of(rail)), None);
    assert_eq!(SeveralDebts::new(Debts::default()), None);
    for basis in [Debts::of(rail).basis(), Debts::default().basis()] {
        let b = owing(basis.unwrap_or(Basis::Measured));
        round_trip(&b, "one or none");
        assert!(!write_text(&b).unwrap().contains("several"));
    }
    // the list in bytes: the basis tag 7, the count, then for each proof the tag 0 (Sampled) and
    // its kind's code in two bytes; one entry and none are refused
    let bytes = encode(&owing(two)).unwrap();
    let count = |n: u32| [&[7][..], &n.to_le_bytes()].concat();
    let [rib, seam] = [Owed::RibTrace, Owed::TraceAtSeam]
        .map(|o| [&[0][..], &o.record_code().to_le_bytes()].concat());
    let good = [&count(2)[..], &rib, &seam].concat();
    let at = (bytes.windows(good.len()).position(|w| w == good)).unwrap();
    for bad in [count(0), [&count(1)[..], &rib].concat()] {
        let bytes = [&bytes[..at], &bad, &bytes[at + good.len()..]].concat();
        assert_eq!(
            dec(&bytes).unwrap_err().cause,
            ReadCause::NonCanonical { record: "debts" },
            "{bad:?}"
        );
    }
    let text = write_text(&owing(two)).unwrap();
    let list = "several 2 sampled rib_trace sampled trace_at_seam";
    assert!(text.contains(list), "{text}");
    for bad in [
        "several 0",
        "several 1 sampled rib_trace",
        "several 2 sampled rib_trace sampled rib_trace",
        "several 2 sampled trace_at_seam sampled rib_trace",
    ] {
        let e = dec_text(&text.replacen(list, bad, 1)).unwrap_err();
        assert_eq!(
            e.cause,
            ReadCause::NonCanonical { record: "debts" },
            "{bad}"
        );
    }
    let one = write_text(&owing(march)).unwrap();
    assert!(!one.contains("several"));
    let old = as_version_text(&one, 28);
    assert_eq!(write_text(&dec_text(&old).unwrap()).unwrap(), one);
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

/// Research 105 §5.1 (row PF3301): a Decided record round-trips, binary and text, with its
/// site's kind (`decided <owed>`, basis byte 6), apart from Sampled and Deferred ones.
#[test]
fn decided_records_round_trip_with_their_site() {
    let base = body(Kind::Cylinder, 0, 3);
    let mut d = base.edit();
    let edges: Vec<EdgeId> = d.edges().map(|e| e.id()).collect();
    let decided = Basis::Decided {
        owed: Owed::FitWithin,
    };
    for &e in &edges {
        d.edge_mut(e).unwrap().accuracy = recorded(1e-6, decided);
    }
    let vertices: Vec<VertexId> = d.vertices().map(|v| v.id()).collect();
    if let Some(&v) = vertices.first() {
        d.vertex_mut(v).unwrap().accuracy = recorded(2e-6, decided);
    }
    let b = d
        .finish(&doc())
        .unwrap_or_else(|u| panic!("{:?}", u.cause))
        .0;
    round_trip(&b, "decided");
    let text = write_text(&b).unwrap();
    assert!(text.contains(" decided fit_within"), "{text}");
    assert!(
        !text.contains(" sampled ") && !text.contains(" deferred "),
        "{text}"
    );
    let back = dec(&encode(&b).unwrap()).unwrap();
    for &e in &edges {
        assert_eq!(back.edge(e).unwrap().accuracy().unwrap().basis, decided);
    }
    let back = dec_text(&text).unwrap();
    if let Some(&v) = vertices.first() {
        assert_eq!(back.vertex(v).unwrap().accuracy().unwrap().basis, decided);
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

    // A vertex moved off its edges' ends: a geometry cause. The last five lines are the empty
    // removed list, the empty list of notes, the sides' flag and the empty lists of contacts and
    // of runs; the one before them the last vertex.
    let last = text.lines().count() - 6;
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
        (Removal::Rounded, 0.75, 0.0),
        (Removal::Opened, 0.5, -0.0),
    ] {
        d.note_removed(Removed {
            how,
            area,
            bound,
            owed: None,
        });
    }
    d.finish(&doc()).unwrap().0
}

/// A body's removed features (`Brep::removed`) round-trip to the bit in both encodings, in
/// order, and are carried as a list after the vertex table (`removal area bound owed` per line).
#[test]
fn removed_features_round_trip_in_order() {
    for kind in [Kind::Block, Kind::Cylinder, Kind::Holed] {
        let b = with_removed(&body(kind, 2, 1));
        assert_eq!(b.removed().len(), 5);
        round_trip(&b, kind.name());
        let back = dec(&encode(&b).unwrap()).unwrap();
        assert_eq!(back.removed(), b.removed(), "{}", kind.name());
        assert_eq!(back.removed()[4].bound.to_bits(), (-0.0f64).to_bits());
        let text = write_text(&b).unwrap();
        assert!(
            text.ends_with(
                "\n5\nopened 16 0.00016 false\nclosed 25.000000000000004 0.00025 false\n\
                 collapsed 0 0.000000003 false\nrounded 0.75 0 false\nopened 0.5 -0 false\n\
                 0\ntrue\n0\n0\n"
            ),
            "{text}"
        );
    }
}

/// `text`'s removed features as a version before 35 wrote them: with no word on their debt.
fn without_owed(text: &str) -> String {
    let lines = text.lines().map(|l| {
        let ways = ["opened ", "closed ", "collapsed ", "rounded "];
        let old = l.strip_suffix(" false");
        match old.or_else(|| l.strip_suffix(" true legacy_removed")) {
            Some(old) if ways.iter().any(|w| l.starts_with(w)) => old,
            _ => l,
        }
    });
    lines.collect::<Vec<_>>().join("\n")
}

/// As [`without_owed`], for the `n` records from `first` on in binary.
fn drop_owed(bytes: &mut Vec<u8>, first: usize, n: usize) {
    for i in 1..=n {
        if bytes.remove(first + 17 * i) == 1 {
            let code: Vec<u8> = bytes.drain(first + 17 * i..first + 17 * i + 2).collect();
            assert_eq!(code, [102, 0]);
        }
    }
}

/// `b`'s removed features as a file that names no debt gives them back: the figures kept, unproved but
/// for the one that is exact.
fn legacy(b: &Brep) -> Vec<Removed> {
    let old = b.removed().iter().map(|&r| Removed {
        owed: (r.how != Removal::Rounded).then_some(Owed::LegacyRemoved),
        ..r
    });
    old.collect()
}

/// PF7597: a film's estimate keeps its debt at the record in both encodings, beside the body's own
/// note of a lens with no figure. A debt this reader does not know is refused where it stands.
#[test]
fn a_removed_feature_keeps_the_debt_of_its_figure() {
    let film = Removed {
        how: Removal::Opened,
        area: 3.0,
        bound: 4e-5,
        owed: Some(Owed::FilmLocal),
    };
    let of = |owed| Basis::Sampled { owed };
    let notes = [of(Owed::FilmLocal), of(Owed::LensBound)];
    for notes in [&notes[..1], &notes[..]] {
        let mut d = body(Kind::Block, 1, 1).edit();
        d.note_removed(film);
        for &n in notes {
            d.note(n);
        }
        let b = d.finish(&doc()).unwrap().0;
        round_trip(&b, "owed");
        // An edit carries both too.
        let edited = b.edit().finish(&doc()).unwrap().0;
        let bytes = encode(&b).unwrap();
        let text = write_text(&b).unwrap();
        for back in [edited, dec(&bytes).unwrap(), dec_text(&text).unwrap()] {
            assert_eq!(back.removed(), [film]);
            assert_eq!(back.noted(), notes);
        }
        assert!(
            text.contains("\nopened 3 0.00004 true film_local\n"),
            "{text}"
        );
        let unknown = text.replacen("true film_local", "true no_such_debt", 1);
        let e = dec_text(&unknown).unwrap_err();
        assert_eq!(e.cause, ReadCause::BadToken { expected: "owed" });
        // Before the sides' flag, the empty list of contacts and the notes, three bytes each.
        let at = bytes.len() - 2 * 4 - 1 - 3 * notes.len() - 4 - 2;
        assert_eq!(bytes[at..at + 2], [49, 0]);
        // No debt was given 112. When one is, take a code here that none has.
        let unknown = 112;
        assert_eq!(Owed::from_record_code(unknown), None);
        let mut other = bytes.clone();
        other[at..at + 2].copy_from_slice(&unknown.to_le_bytes());
        let e = dec(&other).unwrap_err();
        let cause = ReadCause::BadTag {
            record: "owed",
            found: unknown,
        };
        assert_eq!((e.at, e.cause), (at, cause));
    }
}

/// A record of version 33 or 34 names no debt: its features read with their figures, unproved but
/// for the rounded one, and stay so when written again. No note is added, so no warning either.
/// Version 32 is not this reader's.
#[test]
fn a_record_before_version_35_reads_as_unproved() {
    let b = with_removed(&body(Kind::Block, 1, 1));
    let (bytes, text) = (encode(&b).unwrap(), write_text(&b).unwrap());
    let now = format!("SCXB {} ", scx_record::FORMAT_VERSION);
    let spelled = |v: u16| {
        // Without the empty list of crossings' runs (version 38).
        let mut old = bytes[..bytes.len() - 4].to_vec();
        old[4..6].copy_from_slice(&v.to_le_bytes());
        let first = old.len() - 4 - 1 - 4 - 5 * 18;
        drop_owed(&mut old, first, 5);
        let old_text = without_owed(&text).replacen(&now, &format!("SCXB {v} "), 1);
        (old, old_text.strip_suffix('0').unwrap().to_owned())
    };
    for v in [33, 34] {
        let (old, old_text) = spelled(v);
        for back in [dec(&old).unwrap(), dec_text(&old_text).unwrap()] {
            assert_eq!(back.removed(), legacy(&b));
            assert!(back.noted().is_empty());
            round_trip(&back, &format!("version {v}"));
            let again = dec(&encode(&back).unwrap()).unwrap();
            assert_eq!(again.removed(), back.removed());
        }
    }
    let (old, old_text) = spelled(32);
    for e in [dec(&old).unwrap_err(), dec_text(&old_text).unwrap_err()] {
        assert!(matches!(e.cause, ReadCause::BadVersion { .. }), "{e:?}");
    }
}

/// A body version 34 wrote: the leaning wall's held chamfer, its leads with their sides (row `PF1992`),
/// with a feature left out and a flat a round took whole. It reads from its own text and bytes, its
/// leads as they are and its features unproved but for the flat, and written now it reads back the same.
#[test]
fn a_body_version_34_wrote_reads_with_its_leads_and_unproved() {
    let text = include_str!("data/body_v34_held_lead.txt");
    let bytes = include_bytes!("data/body_v34_held_lead.bin");
    assert!(text.starts_with("SCXB 34 ") && text.contains("leads_sided"));
    assert_eq!(bytes[4..6], 34_u16.to_le_bytes());
    let gone = |how, area, bound, owed| Removed {
        how,
        area,
        bound,
        owed,
    };
    let want = [
        gone(Removal::Opened, 0.5, 5e-6, Some(Owed::LegacyRemoved)),
        gone(Removal::Rounded, 0.25, 0.0, None),
    ];
    let strip = Basis::Sampled {
        owed: Owed::RimStripWidth,
    };
    let [a, b] = [dec(bytes).unwrap(), dec_text(text).unwrap()];
    assert_eq!(encode(&a).unwrap(), encode(&b).unwrap());
    for back in [&a, &b] {
        assert_eq!(back.removed(), want);
        assert_eq!(back.noted().last(), Some(&strip));
        round_trip(back, "version 34");
        // Nothing but the header, the debts and the empty list of runs is written otherwise.
        let now = write_text(back).unwrap();
        let old = without_owed(&now).replacen(
            &format!("SCXB {} ", scx_record::FORMAT_VERSION),
            "SCXB 34 ",
            1,
        );
        assert_eq!(old.strip_suffix('0').unwrap(), text);
    }
}

/// A format-18 record (before a net's canal, row PF4452) reads unchanged: every kind, its
/// NURBS faces among them, reads back to the bit and writes the same bytes again.
#[test]
fn a_record_of_version_18_reads_unchanged() {
    for kind in Kind::ALL {
        let b = body(kind, 1, 1);
        let bytes = encode(&b).unwrap();
        let old = as_version(&bytes, 18);
        let back = dec(&old).unwrap();
        assert_eq!(encode(&back).unwrap(), bytes, "{}", kind.name());
        let text = write_text(&b).unwrap();
        let back = dec_text(&as_version_text(&text, 18)).unwrap();
        assert_eq!(write_text(&back).unwrap(), text, "{} text", kind.name());
    }
}

/// A body with nothing removed writes an empty list; a record of version 14 or older has no
/// list at all, reads with none, and is written back with the empty list.
#[test]
fn a_record_before_the_removed_list_reads_with_none() {
    let b = body(Kind::Holed, 1, 1);
    assert!(b.removed().is_empty());
    let bytes = encode(&b).unwrap();
    assert!(bytes.ends_with(&[0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]));
    for v in [1, 14] {
        let back = dec(&as_version(&bytes, v)).unwrap();
        assert!(back.removed().is_empty());
        assert_eq!(encode(&back).unwrap(), bytes, "version {v}");
        let text = write_text(&b).unwrap();
        let back = dec_text(&as_version_text(&text, v)).unwrap();
        assert_eq!(write_text(&back).unwrap(), text, "version {v} text");
    }
    // Version 15's list is not optional, and an older record does not take one.
    let mut cut = bytes.clone();
    cut.truncate(flag(&cut) - 4);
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
    // The last record: tag, area, bound (1 + 8 + 8 bytes) and the debt's flag, before the empty list of notes,
    // the sides' flag and the empty lists of contacts and of runs.
    let tag = bytes.len() - 2 * 4 - 1 - 4 - 18;
    let mut x = bytes.clone();
    x[tag] = 4;
    assert_eq!(
        dec(&x).unwrap_err().cause,
        ReadCause::BadTag {
            record: "removal",
            found: 4
        }
    );
    let mut x = bytes.clone();
    x[tag + 1..tag + 9].copy_from_slice(&f64::NAN.to_le_bytes());
    assert_eq!(dec(&x).unwrap_err().cause, ReadCause::NonFinite);
    let list = bytes.len() - 2 * 4 - 1 - 4 - 5 * 18 - 4;
    assert_eq!(bytes[list..list + 4], 5u32.to_le_bytes());
    for len in list..bytes.len() {
        assert!(dec(&bytes[..len]).is_err(), "truncated at {len}");
    }
}

/// The contact a removed feature was collapsed into ([`Brep::removed_on`], PF6251) and the edges
/// along it round-trip in both encodings, as a list after the notes (the feature, the
/// contact's kind and two ends, the edges: a line each); a record of version 24 has no list and reads
/// with none. A line naming a feature or an edge the body does not have, no edge, or a contact
/// of no length is refused (`bad_removed`), and one out of order is a second spelling
/// (`non_canonical`).
#[test]
fn the_contact_a_removed_feature_names_round_trips() {
    let base = with_removed(&body(Kind::Block, 1, 1));
    let edges: Vec<_> = base
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some((e.id(), LinePiece::of(curve, *interval)?))
            }
            EdgeShape::Collapsed => None,
        })
        .take(2)
        .collect();
    let [(e0, p0), (e1, p1)] = [edges[0], edges[1]];
    let mut d = base.edit();
    let neck = Removed {
        how: Removal::Collapsed,
        area: 2.0,
        bound: 2e-5,
        owed: None,
    };
    d.note_removed_along(neck, p0, [e0]);
    d.note_removed_along(neck, p1, [e1]);
    let b = d.finish(&doc()).unwrap().0;
    round_trip(&b, "along");
    let back = dec(&encode(&b).unwrap()).unwrap();
    for b in [&b, &back] {
        assert_eq!(b.removed_on(5), Some(p0));
        assert_eq!(b.removed_along(5).collect::<Vec<_>>(), [e0]);
        assert_eq!(b.removed_on(6), Some(p1));
        assert_eq!(b.removed_along(6).collect::<Vec<_>>(), [e1]);
        assert_eq!(b.removed_on(0), None);
    }
    let text = write_text(&b).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let (head, tail) = lines.split_at(lines.len() - 4);
    let head = head.join("\n");
    let &[count, first, second, runs] = tail else {
        panic!("{tail:?}");
    };
    assert_eq!((count, runs), ("2", "0"));
    let tokens: Vec<&str> = first.split(' ').collect();
    assert_eq!(tokens.len(), 10, "{first}");
    assert_eq!(tokens[..2], ["5", "line_piece"]);
    assert_eq!(tokens[8..], ["1".to_owned(), e0.raw().to_string()]);
    let at = format!("line_piece {}", tokens[2..5].join(" "));
    let point = tokens[2..5].join(" ");
    let ends = tokens[1..8].join(" ");
    let (e0, e1) = (e0.raw(), e1.raw());
    let (low, high) = (e0.min(e1), e0.max(e1));
    // Version 26 ends with the flag, version 25 before it: neither has the list.
    for (v, end) in [(26, "\ntrue"), (25, "")] {
        let old = without_owed(head.strip_suffix("\ntrue").unwrap()).replacen(
            &format!("SCXB {} ", scx_record::FORMAT_VERSION),
            &format!("SCXB {v} "),
            1,
        );
        let old = dec_text(&format!("{old}{end}\n")).unwrap();
        assert_eq!(old.removed(), legacy(&b), "{v}");
        assert_eq!(old.removed_on(5), None, "{v}");
        assert!(old.sides_hold(), "{v}");
    }
    let twice = ReadCause::NonCanonical {
        record: "removed_along",
    };
    for (list, cause) in [
        (format!("1\n7 {ends} 1 {e0}"), ReadCause::BadRemoved),
        (format!("1\n5 {ends} 1 4000"), ReadCause::BadRemoved),
        (format!("1\n5 {ends} 0"), ReadCause::BadRemoved),
        (format!("1\n5 {at} {point} 1 {e0}"), ReadCause::BadRemoved),
        (format!("2\n{second}\n{first}"), twice.clone()),
        (format!("2\n{first}\n{first}"), twice.clone()),
        (format!("1\n5 {ends} 2 {high} {low}"), twice.clone()),
        (format!("1\n5 {ends} 2 {low} {low}"), twice),
    ] {
        assert_eq!(
            dec_text(&format!("{head}\n{list}\n0\n")).unwrap_err().cause,
            cause,
            "{list}"
        );
    }

    // A kind this reader does not know is refused where it stands, in both encodings.
    let arc = format!("{head}\n1\n5 arc {point} {point} 1 {e0}\n0\n");
    let e = dec_text(&arc).unwrap_err();
    assert!(matches!(e.cause, ReadCause::BadToken { .. }), "{e:?}");
    assert_eq!(e.at, head.len() + "\n1\n5 ".len());
    let bytes = encode(&b).unwrap();
    // The list: a count, then 4 + 1 + 48 + 4 + 4 bytes each, the kind the fifth.
    let list = bytes.len() - 4 - 2 * 61 - 4;
    for at in [list + 8, list + 8 + 61] {
        assert_eq!(bytes[at], 0);
        let mut other = bytes.clone();
        other[at] = 1;
        let e = dec(&other).unwrap_err();
        let cause = ReadCause::BadTag {
            record: "contact",
            found: 1,
        };
        assert_eq!((e.at, e.cause), (at, cause));
    }
    // Cut anywhere in the list, it is truncated, never read as a body of an older layout.
    for end in list..bytes.len() {
        let e = dec(&bytes[..end]).unwrap_err();
        assert_eq!(e.cause, ReadCause::Truncated, "{end}");
    }
    // The old layout, whose version has no list, in binary as in text; with the list left on it
    // is not that version's.
    for (v, end) in [(26_u16, list), (25, list - 1)] {
        // The removed list ends before the flag and the empty list of notes.
        let removed = list - 1 - 4 - 7 * 18;
        let mut old = bytes[..end].to_vec();
        drop_owed(&mut old, removed, 7);
        old[4..6].copy_from_slice(&v.to_le_bytes());
        let old = dec(&old).unwrap();
        assert_eq!(old.removed(), legacy(&b), "{v}");
        assert_eq!(old.removed_on(5), None, "{v}");
        assert!(old.sides_hold(), "{v}");
        let mut left = bytes.clone();
        drop_owed(&mut left, removed, 7);
        left[4..6].copy_from_slice(&v.to_le_bytes());
        assert_eq!(dec(&left).unwrap_err().cause, ReadCause::Trailing, "{v}");
    }
}

// ---- notes (PF3476) ------------------------------------------------------------------------

/// `base` with a retry and two sampled decisions noted at body level ([`Brep::noted`]), as a
/// reader rebuilds them.
fn with_notes(base: &Brep) -> Brep {
    let mut d = base.edit();
    for n in NOTES {
        d.note(n);
    }
    d.finish(&doc()).unwrap().0
}

const NOTES: [Basis; 3] = [
    Basis::Sampled {
        owed: Owed::PinRetry,
    },
    Basis::Decided {
        owed: Owed::MarchCert,
    },
    Basis::Decided {
        owed: Owed::WallsOrder,
    },
];

/// A body's notes round-trip in order in both encodings, carried as a list after the
/// removed list (`note owed` per line); a record of version 17 or older has no list, reads
/// with none and is written back with the empty list.
#[test]
fn notes_round_trip_in_order() {
    for kind in [Kind::Block, Kind::Cylinder] {
        let b = with_notes(&with_removed(&body(kind, 1, 1)));
        assert_eq!(b.noted(), NOTES);
        round_trip(&b, kind.name());
        let back = dec(&encode(&b).unwrap()).unwrap();
        assert_eq!(back.noted(), NOTES, "{}", kind.name());
        assert_eq!(back.removed(), b.removed());
        let text = write_text(&b).unwrap();
        assert!(
            text.ends_with(&format!(
                "opened 0.5 -0 false\n3\nsampled {}\ndecided {}\ndecided {}\ntrue\n0\n0\n",
                Owed::PinRetry.record_word(),
                Owed::MarchCert.record_word(),
                Owed::WallsOrder.record_word()
            )),
            "{text}"
        );
    }
    let b = body(Kind::Holed, 1, 1);
    let bytes = encode(&b).unwrap();
    let back = dec(&as_version(&bytes, 17)).unwrap();
    assert!(back.noted().is_empty());
    assert_eq!(encode(&back).unwrap(), bytes);
    // version 18's list is not optional, and version 17 takes none
    let mut cut = bytes.clone();
    cut.truncate(flag(&cut) - 4);
    assert_eq!(dec(&cut).unwrap_err().cause, ReadCause::Truncated);
    let mut old = bytes.clone();
    old[4..6].copy_from_slice(&17u16.to_le_bytes());
    assert_eq!(dec(&old).unwrap_err().cause, ReadCause::Trailing);
}

/// A note written twice is a second spelling of the body (`non_canonical`); an unknown note
/// kind is refused naming the record, and every truncation of the list is refused.
#[test]
fn a_repeated_or_unknown_note_is_refused() {
    let b = with_notes(&body(Kind::Block, 1, 1));
    let text = write_text(&b).unwrap();
    let decided = format!("decided {}", Owed::MarchCert.record_word());
    let twice = text.replacen("\n3\nsampled", "\n4\nsampled", 1).replacen(
        &decided,
        &format!("{decided}\n{decided}"),
        1,
    );
    assert_eq!(
        dec_text(&twice).unwrap_err().cause,
        ReadCause::NonCanonical { record: "note" }
    );
    let e = dec_text(&text.replacen(
        &decided,
        &format!("deferred {}", Owed::MarchCert.record_word()),
        1,
    ))
    .unwrap_err();
    assert!(
        matches!(e.cause, ReadCause::BadToken { expected: "note" }),
        "{e:?}"
    );
    let bytes = encode(&b).unwrap();
    // three notes of a tag byte and a code of two each after the list's count, then the sides' flag and the
    // empty lists of contacts and of runs
    let list = bytes.len() - 2 * 4 - 1 - 3 * 3 - 4;
    assert_eq!(bytes[list..list + 4], 3u32.to_le_bytes());
    let mut x = bytes.clone();
    x[list + 4] = 2;
    assert_eq!(
        dec(&x).unwrap_err().cause,
        ReadCause::BadTag {
            record: "note",
            found: 2
        }
    );
    for len in list..bytes.len() {
        assert!(dec(&bytes[..len]).is_err(), "truncated at {len}");
    }
}

// ---- sides (PF6359) ------------------------------------------------------------------------

/// `b`'s draft with every face's sides swapped: the same geometry, set inside out.
fn inside_out(b: &Brep) -> Draft {
    let mut d = b.edit();
    let ids: Vec<_> = d.faces().map(|f| f.id()).collect();
    for id in ids {
        d.face_mut(id).unwrap().sides.swap(0, 1);
    }
    d
}

/// Where the sides' flag stands in `bytes`, a record that names no contact and no crossing's run:
/// before the empty lists of both, four bytes each.
fn flag(bytes: &[u8]) -> usize {
    assert_eq!(bytes[bytes.len() - 8..], [0; 8]);
    bytes.len() - 9
}

/// The text record `text` of a body that names no contact and makes no claim on its sides, its
/// flag `word` instead.
fn with_flag(text: &str, word: &str) -> String {
    format!(
        "{}{word}\n0\n0\n",
        text.strip_suffix("false\n0\n0\n").unwrap()
    )
}

fn is_orientation(c: &FinishCause) -> bool {
    matches!(c, FinishCause::Orientation(_))
}

/// Whether a body's closed shells' sides hold (`Brep::sides_hold`) round-trips in both
/// encodings, as the word before the empty lists of contacts and of runs (`true` or `false`): a body `finish` checked holds
/// them and reads back holding them; the same body finished unoriented, and its inside-out
/// twin (every face's sides swapped, which `finish` refuses), read back to the bit and make
/// no claim. Read as written, the twin's next edit is checked whole and refused as inside
/// out, as before it was written.
#[test]
fn whether_the_sides_hold_round_trips() {
    for kind in [Kind::Block, Kind::Cylinder, Kind::Holed] {
        let what = kind.name();
        let held = body(kind, 1, 1);
        assert!(held.sides_hold(), "{what}");
        let (loose, _) = held.edit().finish_unoriented(&doc()).unwrap();
        assert!(!loose.sides_hold(), "{what}");
        let refused = inside_out(&held).finish(&doc()).unwrap_err();
        assert!(is_orientation(&refused.cause), "{what}: {}", refused.cause);
        let (twin, _) = inside_out(&held).finish_unoriented(&doc()).unwrap();
        for (b, hold) in [(&held, true), (&loose, false), (&twin, false)] {
            round_trip(b, what);
            let bytes = encode(b).unwrap();
            assert_eq!(bytes[flag(&bytes)], u8::from(hold), "{what}");
            assert_eq!(dec(&bytes).unwrap().sides_hold(), hold, "{what}");
            let text = write_text(b).unwrap();
            assert!(
                text.ends_with(&format!("\n{hold}\n0\n0\n")),
                "{what}: {text}"
            );
            assert_eq!(dec_text(&text).unwrap().sides_hold(), hold, "{what} text");
        }
        let back = dec(&encode(&twin).unwrap()).unwrap();
        let again = back.edit().finish(&doc()).unwrap_err();
        assert!(is_orientation(&again.cause), "{what}: {}", again.cause);
    }
}

/// A record that claims the sides hold is proved on read, never trusted: the inside-out
/// twin with its flag set to `true` is refused as inside out (`invalid`, at the record's
/// end), in both encodings, and so is its record as version 25 wrote it (no flag: read with
/// the check, as it always was). A flag that is neither `true` nor `false` is refused, and
/// the flag is not optional.
#[test]
fn a_claim_that_the_sides_hold_is_proved_on_read() {
    let held = body(Kind::Block, 1, 1);
    let (twin, _) = inside_out(&held).finish_unoriented(&doc()).unwrap();
    let bytes = encode(&twin).unwrap();
    let at = flag(&bytes);
    assert_eq!(bytes[at], 0);
    let mut claims = bytes.clone();
    claims[at] = 1;
    let e = dec(&claims).unwrap_err();
    assert_eq!(e.at, claims.len(), "{e:?}");
    assert!(is_orientation(&invalid(Err(e))));
    let text = write_text(&twin).unwrap();
    let claims_text = with_flag(&text, "true");
    assert!(is_orientation(&invalid(dec_text(&claims_text))));
    let mut old = bytes[..at].to_vec();
    old[4..6].copy_from_slice(&25u16.to_le_bytes());
    assert!(is_orientation(&invalid(dec(&old))));
    // Version 26 has the flag and no list: the twin's reads, claiming nothing.
    let mut old = bytes[..=at].to_vec();
    old[4..6].copy_from_slice(&26u16.to_le_bytes());
    assert!(!dec(&old).unwrap().sides_hold());
    old[at] = 1;
    assert!(is_orientation(&invalid(dec(&old))));
    let old_text = as_version_text(&claims_text, 25);
    assert!(is_orientation(&invalid(dec_text(&old_text))));
    // The held body as version 25 wrote it reads, checked, holding its sides.
    let back = dec(&as_version(&encode(&held).unwrap(), 25)).unwrap();
    assert!(back.sides_hold());
    let mut bad = bytes.clone();
    bad[at] = 2;
    let e = dec(&bad).unwrap_err();
    let cause = ReadCause::BadTag {
        record: "bool",
        found: 2,
    };
    assert_eq!((e.at, e.cause), (at, cause));
    let e = dec_text(&with_flag(&text, "maybe")).unwrap_err();
    assert!(
        matches!(e.cause, ReadCause::BadToken { expected: "bool" }),
        "{e:?}"
    );
    // Cut before the flag, or anywhere in the list after it, it is truncated.
    for end in at..bytes.len() {
        let e = dec(&bytes[..end]).unwrap_err();
        assert_eq!(e.cause, ReadCause::Truncated, "{end}");
    }
}

/// Records version 26 wrote (its own writer's output, `tests/data/body_v26_*`): a block with five
/// removed features and three notes, its sides held, and the block set inside out, claiming
/// nothing. Each encoding reads with its flag and names no contact. This version writes the
/// same bytes after the version's, but for the removed features' debts, then the empty list of contacts.
#[test]
fn a_record_of_version_26_reads_with_its_flag_and_no_contact() {
    let held: [&[u8]; 2] = [
        include_bytes!("data/body_v26_held.bin"),
        include_bytes!("data/body_v26_held.txt"),
    ];
    let turned: [&[u8]; 2] = [
        include_bytes!("data/body_v26_turned.bin"),
        include_bytes!("data/body_v26_turned.txt"),
    ];
    for (files, hold) in [(held, true), (turned, false)] {
        let [bytes, text] = files;
        let text = std::str::from_utf8(text).unwrap();
        assert_eq!(bytes[4..6], 26u16.to_le_bytes());
        let rest = text.strip_prefix("SCXB 26 ").unwrap();
        for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
            assert_eq!(b.sides_hold(), hold);
            assert_eq!(b.removed().len(), if hold { 5 } else { 0 });
            assert_eq!(b.noted(), if hold { &NOTES[..] } else { &[] });
            assert!((0..b.removed().len()).all(|i| b.removed_on(i).is_none()));
            let mut now = encode(&b).unwrap();
            if hold {
                // Before the runs, the contacts, the flag and the three notes.
                let first = now.len() - 2 * 4 - 1 - (4 + 3 * 3) - (5 * 18 + 4 * 2);
                drop_owed(&mut now, first, 5);
            }
            // But for the header, the two empty lists and the width of the notes' codes, the same.
            assert_eq!(now, common::current(bytes));
            let wider = b.noted().len();
            assert_eq!(now.len(), bytes.len() + 8 + wider);
            let notes = bytes.len() - 1 - 2 * wider;
            assert_eq!(now[6..notes], bytes[6..notes]);
            let version = scx_record::FORMAT_VERSION;
            let now = without_owed(&write_text(&b).unwrap());
            assert_eq!(now, format!("SCXB {version} {rest}0\n0"));
        }
    }
}

/// Rows `PF6359`, `PF6768`: who wrote a record decides nothing of a body's sides. A body whose
/// sides hold and one that claims nothing read the same with the writer stated and not; the
/// inside-out twin that claims them is refused either way, in both encodings, and so is its
/// record as version 25 wrote it.
#[test]
fn the_writer_decides_nothing_of_a_bodys_sides() {
    let read = |bytes: &[u8], text: &str| {
        [WrittenBy::Unstated, WrittenBy::ScxMain].map(|by| {
            [
                scx_record::decode_written_by(bytes, &doc(), Limits::default(), by),
                scx_record::read_text_written_by(text, &doc(), Limits::default(), by),
            ]
        })
    };
    let held = body(Kind::Block, 1, 1);
    let (twin, _) = inside_out(&held).finish_unoriented(&doc()).unwrap();
    for (b, hold) in [(&held, true), (&twin, false)] {
        let (bytes, text) = (encode(b).unwrap(), write_text(b).unwrap());
        for back in read(&bytes, &text).into_iter().flatten() {
            let back = back.unwrap();
            assert_eq!(back.sides_hold(), hold);
            assert_eq!(encode(&back).unwrap(), bytes);
        }
    }
    let mut claims = encode(&twin).unwrap();
    let at = flag(&claims);
    claims[at] = 1;
    let claims_text = with_flag(&write_text(&twin).unwrap(), "true");
    // Version 25 had neither the flag nor what stands behind it.
    let mut old = claims[..at].to_vec();
    old[4..6].copy_from_slice(&25_u16.to_le_bytes());
    let old_text = as_version_text(&claims_text, 25);
    for (bytes, text) in [(claims, claims_text), (old, old_text)] {
        for back in read(&bytes, &text).into_iter().flatten() {
            assert!(is_orientation(&invalid(back)));
        }
    }
}

/// A body as a published version wrote it: a cylinder of radius 1 and height 2, its wall in three
/// parts, with a feature left out, a flat a round took whole and three notes. `runs` are the runs of
/// crossings of its first two vertices.
fn holds_the_published_cylinder(b: &Brep, runs: &[Vec<CrossingRun>; 2]) {
    let s = 0.75_f64.sqrt();
    let at = [(1.0, 0.0), (-0.5, s), (-0.5, -s)]
        .into_iter()
        .flat_map(|(x, y)| [0.0, 2.0].map(|z| Point3::new(x, y, z)));
    assert_eq!(b.vertices().count(), 6);
    for (v, p) in b.vertices().zip(at) {
        assert!(v.point().distance(p) < 1e-15, "{:?} for {p:?}", v.point());
    }
    let mut ends = Vec::new();
    for f in b.faces() {
        match f.surface() {
            Surface::Cylinder(c) => {
                assert_eq!((c.radius().mm(), c.sense()), (1.0, Sense::Forward));
                assert_eq!(c.frame().origin(), Point3::ORIGIN);
            }
            Surface::Plane(p) => {
                ends.push((p.frame().origin().z, p.frame().z().as_vec().z));
            }
            s => panic!("{s:?}"),
        }
    }
    assert_eq!(
        (b.faces().count(), ends),
        (5, vec![(0.0, -1.0), (2.0, 1.0)])
    );
    assert!(b.sides_hold());
    let gone = |how, area, bound, owed| Removed {
        how,
        area,
        bound,
        owed,
    };
    let want = [
        gone(Removal::Opened, 0.5, 5e-6, Some(Owed::LegacyRemoved)),
        gone(Removal::Rounded, 0.25, 0.0, None),
    ];
    assert_eq!(b.removed(), want);
    assert!((0..2).all(|i| b.removed_on(i).is_none()));
    assert_eq!(b.noted(), NOTES);
    for (i, v) in b.vertices().enumerate() {
        assert_eq!(
            v.crossing_runs(),
            runs.get(i).map_or(&[][..], Vec::as_slice)
        );
    }
}

/// The body scx 0.1.0 wrote, the first published version, format 37: both its records read with the
/// values it had, and no run of a crossing, which that format does not know. The files are 0.1.0's
/// own and stay as they are: every later version reads them (`scx_record`'s docs).
#[test]
fn a_published_body_of_version_37_reads_with_its_values() {
    let bytes = include_bytes!("data/body_v37_published.bin");
    let text = include_str!("data/body_v37_published.txt");
    assert_eq!(bytes[4..6], 37_u16.to_le_bytes());
    assert!(text.starts_with("SCXB 37 "));
    for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
        holds_the_published_cylinder(&b, &[vec![], vec![]]);
        round_trip(&b, "version 37");
    }
}

/// The body scx 0.5.0 wrote, the first published version of format 38, with the runs of crossings that
/// format adds: both its records read with the values they had. The files are 0.5.0's own and stay as
/// they are.
#[test]
fn a_published_body_of_version_38_reads_with_its_values() {
    use scx_num::vector3d::Vec3;
    let bytes = include_bytes!("data/body_v38_published.bin");
    let text = include_str!("data/body_v38_published.txt");
    assert_eq!(bytes[4..6], 38_u16.to_le_bytes());
    assert!(text.starts_with("SCXB 38 "));
    let wall = |r: f64| {
        let o = Point3::new(r, 0.5, 0.0);
        let f = scx_num::frame::Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let run = |at, r, mm| CrossingRun::new(at, [wall(15.0), wall(r)], Length::from_mm(mm)).unwrap();
    let top = Point3::new(1.0, 0.0, 2.0);
    let runs = [
        vec![run(Point3::new(1.0, 2.0, 3.0), 5.0, 1.5e-4)],
        vec![run(top, 5.0, 2.5e-4), run(top, 4.0, 3e-5)],
    ];
    for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
        holds_the_published_cylinder(&b, &runs);
        round_trip(&b, "version 38");
    }
}

/// The tables of `b` by id, read off the body and not off a record: how many slots each has, and of
/// each live entry what stands under its id. Each number is spelled so that it reads back to the bit.
fn ids_of(b: &Brep) -> String {
    let mut s = String::new();
    let slots = [
        b.region_slots(),
        b.shell_slots(),
        b.face_slots(),
        b.edge_slots(),
        b.vertex_slots(),
    ];
    writeln!(s, "slots {slots:?}").unwrap();
    for i in 0..b.region_slots() as u32 {
        if let Some(r) = b.region(RegionId::from_raw(i)) {
            writeln!(s, "region {i} solid {}", r.record().solid).unwrap();
        }
    }
    for i in 0..b.shell_slots() as u32 {
        if let Some(x) = b.shell(ShellId::from_raw(i)) {
            writeln!(s, "shell {i} region {}", x.record().region.raw()).unwrap();
        }
    }
    let p3 = |p: Point3| format!("{:?} {:?} {:?}", p.x, p.y, p.z);
    for i in 0..b.face_slots() as u32 {
        let Some(f) = b.face(FaceId::from_raw(i)) else {
            continue;
        };
        let on = match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                format!(
                    "plane {} normal {:?} {:?} {:?}",
                    p3(p.frame().origin()),
                    z.x,
                    z.y,
                    z.z
                )
            }
            Surface::Cylinder(c) => {
                format!(
                    "cylinder {} radius {:?}",
                    p3(c.frame().origin()),
                    c.radius().mm()
                )
            }
            Surface::Procedural(_) => "round".to_owned(),
            other => panic!("{other:?}"),
        };
        let sides = f.record().sides.map(|x| x.raw());
        writeln!(s, "face {i} {on} shells {sides:?}").unwrap();
        for l in &f.record().loops {
            writeln!(s, " loop").unwrap();
            for u in &l.uses {
                let range = match &u.geom {
                    UseGeom::Pcurve { interval, .. } => {
                        format!("{:?} {:?}", interval.min(), interval.max())
                    }
                    UseGeom::Point(p) => format!("point {:?} {:?}", p.x, p.y),
                };
                writeln!(s, "  edge {} {:?} {range}", u.edge.raw(), u.sense).unwrap();
            }
        }
    }
    for i in 0..b.edge_slots() as u32 {
        let Some(e) = b.edge(EdgeId::from_raw(i)) else {
            continue;
        };
        let ends = e.geometry().ends.map(|v| v.raw());
        let fins: Vec<_> = e
            .adjacency()
            .fins
            .iter()
            .map(|f| format!("{} {:?}", f.face.raw(), f.sense))
            .collect();
        writeln!(s, "edge {i} vertices {ends:?} faces {fins:?}").unwrap();
    }
    for i in 0..b.vertex_slots() as u32 {
        if let Some(v) = b.vertex(VertexId::from_raw(i)) {
            writeln!(s, "vertex {i} {}", p3(v.point())).unwrap();
        }
    }
    s
}

/// A block with a hole, a second hole, then a corner cut off with the first hole in it and an edge
/// rounded (a smooth round of equal area), as the published versions wrote it: 0.1.0 (format 37),
/// 0.5.0 (38), 0.7.1 (39) and 0.8.0 (40). The edits left gaps in the tables of faces, edges and
/// vertices. Each `.ids` file is the list that version made of its own body before it saved it. Both
/// records read back with the same slots, the same live ids and the same thing under each id, and so
/// does what is saved again in the newest format. The files stay as they are.
#[test]
fn published_bodies_keep_the_ids_of_their_faces_edges_and_vertices() {
    let kept: [(u16, &[u8], &str, &str); 4] = [
        (
            37,
            include_bytes!("data/body_v37_gaps.bin"),
            include_str!("data/body_v37_gaps.txt"),
            include_str!("data/body_v37_gaps.ids"),
        ),
        (
            38,
            include_bytes!("data/body_v38_gaps.bin"),
            include_str!("data/body_v38_gaps.txt"),
            include_str!("data/body_v38_gaps.ids"),
        ),
        (
            39,
            include_bytes!("data/body_v39_gaps.bin"),
            include_str!("data/body_v39_gaps.txt"),
            include_str!("data/body_v39_gaps.ids"),
        ),
        (
            40,
            include_bytes!("data/body_v40_gaps.bin"),
            include_str!("data/body_v40_gaps.txt"),
            include_str!("data/body_v40_gaps.ids"),
        ),
    ];
    for (v, bytes, text, ids) in kept {
        assert_eq!(bytes[4..6], v.to_le_bytes());
        assert!(text.starts_with(&format!("SCXB {v} ")));
        for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
            // An id that moved would be seen: a live entry stands behind a gap in each table.
            let last = [
                b.faces().map(|f| f.id().raw()).max(),
                b.edges().map(|e| e.id().raw()).max(),
                b.vertices().map(|v| v.id().raw()).max(),
            ];
            let live = [b.faces().count(), b.edges().count(), b.vertices().count()];
            for (last, live) in last.into_iter().zip(live) {
                assert!(last.unwrap() as usize >= live, "version {v}: no gap");
            }
            assert_eq!(ids_of(&b), ids, "version {v}");
            // Saved again, nothing but the header and the lists that format lacked is new.
            let (again, again_text) = (encode(&b).unwrap(), write_text(&b).unwrap());
            assert!(again == common::current(bytes), "version {v}: binary");
            assert!(
                again_text == common::current_text(text),
                "version {v}: text"
            );
            assert_eq!(ids_of(&dec(&again).unwrap()), ids, "version {v} again");
            assert_eq!(
                ids_of(&dec_text(&again_text).unwrap()),
                ids,
                "version {v} again"
            );
        }
    }
}

/// `b` owing proofs in every way a body can, on its first edges, vertex and use, by a feature left
/// out and in its notes: ten codes in all, the lowest, the highest before 256 and ones between.
fn owing_everywhere(b: &Brep) -> Brep {
    let sampled = |owed| Basis::Sampled { owed };
    let decided = |owed| Basis::Decided { owed };
    let skipped = Basis::Deferred {
        owed: Owed::BlendNet,
    };
    let three = sampled(Owed::TraceOnFoundCurve)
        .join(decided(Owed::SideCutTwoPoint))
        .join(skipped);
    let mut d = b.edit();
    let edges: Vec<EdgeId> = d.edges().map(|e| e.id()).take(3).collect();
    let on_edges = [
        sampled(Owed::RibTrace),
        decided(Owed::MeetingsSeeded),
        three,
    ];
    for (e, basis) in edges.into_iter().zip(on_edges) {
        d.edge_mut(e).unwrap().accuracy = recorded(1e-6, basis);
    }
    let v = d.vertices().map(|v| v.id()).next().unwrap();
    d.vertex_mut(v).unwrap().accuracy = recorded(2e-6, sampled(Owed::TraceOnFoundCurve));
    let f = d.faces().map(|f| f.id()).next().unwrap();
    d.face_mut(f).unwrap().loops[0].uses[0].bound = recorded(3e-6, skipped);
    d.note_removed(Removed {
        how: Removal::Opened,
        area: 3.0,
        bound: 4e-5,
        owed: Some(Owed::FilmLocal),
    });
    d.note(sampled(Owed::LensBound));
    d.note(decided(Owed::RimSidesSeeded));
    d.finish(&doc()).unwrap().0
}

/// PF13705: a body that owes proofs in every way, with gaps in its tables, as 0.10.0 wrote it
/// (format 40, each code of an owed proof one byte) and as format 42 writes it (two bytes). Both
/// read as the same body, ids and debts, in bytes and in text. The old one saved again is the new
/// one: nothing but the header and the width of the ten codes changes, in text the header alone.
#[test]
fn owed_proofs_saved_in_one_byte_and_in_two_read_the_same() {
    let old: (&[u8], &str, &str) = (
        include_bytes!("data/body_v40_owed.bin"),
        include_str!("data/body_v40_owed.txt"),
        include_str!("data/body_v40_owed.ids"),
    );
    let new: (&[u8], &str, &str) = (
        include_bytes!("data/body_v42_owed.bin"),
        include_str!("data/body_v42_owed.txt"),
        include_str!("data/body_v42_owed.ids"),
    );
    let want = owing_everywhere(&dec(include_bytes!("data/body_v40_gaps.bin")).unwrap());
    for (v, (bytes, text, ids)) in [(40_u16, old), (42, new)] {
        assert_eq!(bytes[4..6], v.to_le_bytes());
        assert!(text.starts_with(&format!("SCXB {v} ")));
        for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
            assert_eq!(slots(&b), slots(&want), "version {v}");
            assert_eq!(b.noted(), want.noted());
            assert_eq!(b.removed(), want.removed());
            assert_eq!(ids_of(&b), ids, "version {v}");
            assert!(encode(&b).unwrap() == common::current(new.0), "{v}: binary");
            assert!(
                write_text(&b).unwrap() == common::current_text(new.1),
                "{v}: text"
            );
        }
    }
    assert_eq!(new.0.len(), old.0.len() + 10);
    assert_eq!(new.1.strip_prefix("SCXB 42"), old.1.strip_prefix("SCXB 40"));
    // Cut off anywhere in its last tables, either is refused, never read as another body.
    for bytes in [old.0, new.0] {
        for end in bytes.len() - 60..bytes.len() {
            assert!(dec(&bytes[..end]).is_err(), "{end}");
        }
    }
}

/// PF13705: every kind whose code one byte holds reads from a record of format 40 as the kind it is,
/// and every kind from one of this format. A code no kind has is refused where it stands and named,
/// in either width, one past a byte too.
#[test]
fn a_code_of_an_owed_proof_reads_in_the_width_of_its_format() {
    let of = |owed: Owed| {
        let mut d = body(Kind::Block, 1, 1).edit();
        d.note(Basis::Sampled { owed });
        d.finish(&doc()).unwrap().0
    };
    let base = encode(&of(Owed::RibTrace)).unwrap();
    // Behind the note: the sides' flag and the empty lists of contacts and of runs.
    let at = base.len() - 2 * 4 - 1 - 2;
    assert_eq!(base[at..at + 2], [0, 0]);
    let wide = |code: u16| {
        let mut x = base.clone();
        x[at..at + 2].copy_from_slice(&code.to_le_bytes());
        x
    };
    let narrow = |code: u8| {
        let mut x = base.clone();
        x[4..6].copy_from_slice(&40_u16.to_le_bytes());
        x.splice(at..at + 2, [code]);
        x
    };
    for owed in Owed::ALL {
        let code = owed.record_code();
        let b = of(owed);
        assert_eq!(encode(&b).unwrap(), wide(code), "{owed}");
        assert_eq!(dec(&wide(code)).unwrap().noted(), b.noted());
        if let Ok(code) = u8::try_from(code) {
            assert_eq!(dec(&narrow(code)).unwrap().noted(), b.noted(), "{owed}");
        }
    }
    let refused = |bytes: &[u8], found: u16| {
        let e = dec(bytes).unwrap_err();
        let record = "owed";
        assert_eq!((e.at, &e.cause), (at, &ReadCause::BadTag { record, found }));
        assert_eq!(e.cause.to_string(), format!("tag {found} is no owed"));
    };
    for code in (0..=u16::MAX).filter(|&c| c < 1024 || c % 251 == 0 || c == u16::MAX) {
        if Owed::from_record_code(code).is_some() {
            continue;
        }
        refused(&wide(code), code);
        if let Ok(code) = u8::try_from(code) {
            refused(&narrow(code), code.into());
        }
    }
    // Code 112 is kept free for this.
    assert_eq!(Owed::from_record_code(112), None);
}

/// PF13705: a body of format 41, the last with one byte for the code of an owed proof, as the change
/// that brought that format (#4362) wrote it: a sheet whose face is a round held on an edge, owing
/// proofs in the ways [`owing_everywhere`] does. It reads with its face and its debts, and saved
/// again nothing but the header and the width of the ten codes changes.
#[test]
fn a_body_of_version_41_reads_its_held_face_and_its_debts() {
    let bytes: &[u8] = include_bytes!("data/body_v41_held_owed.bin");
    let text = include_str!("data/body_v41_held_owed.txt");
    assert_eq!(bytes[4..6], 41_u16.to_le_bytes());
    assert!(text.starts_with("SCXB 41 ") && text.contains("blend_hold_line"));
    let sampled = |owed| Basis::Sampled { owed };
    let decided = |owed| Basis::Decided { owed };
    let skipped = Basis::Deferred {
        owed: Owed::BlendNet,
    };
    let three = sampled(Owed::TraceOnFoundCurve)
        .join(decided(Owed::SideCutTwoPoint))
        .join(skipped);
    for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
        let on_edges = b.edges().map(|e| e.geometry().accuracy.as_ref());
        let on_edges: Vec<_> = on_edges.take(3).map(|r| r.unwrap().basis).collect();
        let first = sampled(Owed::RibTrace);
        assert_eq!(on_edges, [first, decided(Owed::MeetingsSeeded), three]);
        let v = b.vertices().next().unwrap();
        let at_vertex = v.record().accuracy.as_ref().unwrap().basis;
        assert_eq!(at_vertex, sampled(Owed::TraceOnFoundCurve));
        let face = b.faces().next().unwrap();
        let on_use = face.record().loops[0].uses[0].bound.as_ref().unwrap();
        assert_eq!(on_use.basis, skipped);
        assert_eq!(b.removed()[0].owed, Some(Owed::FilmLocal));
        let notes = [sampled(Owed::LensBound), decided(Owed::RimSidesSeeded)];
        assert_eq!(b.noted(), notes);
        let again = encode(&b).unwrap();
        assert_eq!(again.len(), bytes.len() + 10);
        assert!(again == common::current(bytes), "binary");
        assert!(
            write_text(&b).unwrap() == common::current_text(text),
            "text"
        );
        assert_eq!(slots(&dec(&again).unwrap()), slots(&b));
    }
}

/// Issue 5046: a conic chamfer of 6 on a bar's slanted cut, as 0.13.0 wrote it (format 42, the one
/// offset both faces have for the whole edge, [`Size::Constant`]) and as format 43 does (its distances, held along the edge). Each reads
/// with the size, the section and the ids it was written with and is written back as it was, so the
/// old one keeps its shape. No earlier version wrote the new pair: under its header it is refused. Nor
/// does any version write a conic that narrows to an end: it is refused, its ends not dropped.
#[test]
fn a_conic_chamfer_reads_by_the_size_its_version_wrote() {
    let mm = |x| Length::from_mm(x);
    let old: (&[u8], &str) = (
        include_bytes!("data/body_v42_conic_offsets.bin"),
        include_str!("data/body_v42_conic_offsets.txt"),
    );
    let new: (&[u8], &str) = (
        include_bytes!("data/body_v43_held_conic.bin"),
        include_str!("data/body_v43_held_conic.txt"),
    );
    for (v, (bytes, text), size) in [
        (42_u16, old, Size::Constant(mm(4.263_774_022_342_945))),
        (43, new, Size::Chords([mm(6.0); 2])),
    ] {
        assert_eq!(bytes[4..6], v.to_le_bytes());
        assert!(text.starts_with(&format!("SCXB {v} ")));
        for b in [dec(bytes).unwrap(), dec_text(text).unwrap()] {
            let blends: Vec<_> = (b.faces())
                .filter_map(|f| match f.surface() {
                    Surface::Procedural(p) => match p.definition() {
                        Definition::Blend(x) => Some((f, x.base().blend().clone())),
                        _ => None,
                    },
                    _ => None,
                })
                .collect();
            let [(face, blend)] = &blends[..] else {
                panic!("{v}: {} blends", blends.len());
            };
            assert_eq!(*blend.size(), size, "{v}");
            assert_eq!(blend.section(), Section::Conic(Rho::new(0.5).unwrap()));
            let edges: Vec<u32> = (face.record().loops.iter().flat_map(|l| &l.uses))
                .map(|u| u.edge.raw())
                .collect();
            let counts = [b.face_slots(), b.edge_slots(), b.vertex_slots()];
            assert_eq!((face.id().raw(), counts), (14, [15, 27, 18]), "{v}");
            assert_eq!(edges, [23, 26, 24, 25], "{v}");
            assert!(encode(&b).unwrap() == common::current(bytes), "{v}: binary");
            let now = write_text(&b).unwrap();
            assert!(now == common::current_text(text), "{v}: text");
        }
    }
    let mut before = new.0.to_vec();
    before[4..6].copy_from_slice(&42_u16.to_le_bytes());
    let text = new.1.replacen("SCXB 43 ", "SCXB 42 ", 1);
    for e in [dec(&before).unwrap_err(), dec_text(&text).unwrap_err()] {
        assert!(matches!(e.cause, ReadCause::BadTag { .. }), "{e:?}");
    }
    let plain: Vec<u8> = [6.0_f64, 6.0]
        .iter()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    let at: Vec<usize> = (1..new.0.len() - 16)
        .filter(|&i| new.0[i - 1] == 7 && new.0[i..i + 16] == plain)
        .collect();
    let [at] = at[..] else {
        panic!("the size stands once: {at:?}");
    };
    assert_eq!(new.1.matches("chords_led 6 6 conic").count(), 1);
    for (code, ends) in [(0, "lower"), (1, "upper"), (2, "both")] {
        let mut bytes = new.0.to_vec();
        bytes[at - 1] = 8;
        bytes.insert(at + 16, code);
        let size = format!("chords_narrowing 6 6 {ends} conic");
        let text = new.1.replacen("chords_led 6 6 conic", &size, 1);
        for e in [dec(&bytes).unwrap_err(), dec_text(&text).unwrap_err()] {
            let cause = ReadCause::NonCanonical {
                record: "blend_size",
            };
            assert_eq!(e.cause, cause, "{ends}");
        }
    }
}
