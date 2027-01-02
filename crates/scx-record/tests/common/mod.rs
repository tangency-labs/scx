// Written for solidcorex. Apache-2.0.
//! What the record test files share: the bodies, the two decoders, a body's slots as text,
//! and the round trip every encoding must keep.

#![allow(
    dead_code,
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_brep::{
    Brep, Document, EdgeId, EntityKind, FaceId, RegionId, ShellId, VertexId, VertexRecord,
};
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Owed, Reads, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_record::{FORMAT_VERSION, Limits, ReadError, decode, encode, read_text, write_text};
use scx_testkit::bodies::{Kind, generate};

pub fn doc() -> Document {
    Document::default()
}

pub fn body(kind: Kind, seed: u64, size: usize) -> Brep {
    let g = generate(kind, seed, size).unwrap();
    g.draft.finish(&doc()).unwrap().0
}

pub fn dec(bytes: &[u8]) -> Result<Brep, ReadError> {
    decode(bytes, &doc(), Limits::default())
}

pub fn dec_text(text: &str) -> Result<Brep, ReadError> {
    read_text(text, &doc(), Limits::default())
}

/// The first format version whose body record ends with the removed list (PF2820).
pub const REMOVED_SINCE: u16 = 15;

/// The first format version whose body record ends with the list of notes (PF3476), after
/// the removed list.
pub const NOTED_SINCE: u16 = 18;

/// The first format version whose body record ends with whether its sides hold (PF6359),
/// after the notes.
pub const ORIENTED_SINCE: u16 = 26;

/// The first format version whose body record ends with the contacts the removed features were
/// collapsed into (PF6251), after the flag.
pub const ALONG_SINCE: u16 = 27;

/// The first format version whose body record ends with the runs of crossings noted at its
/// vertices (#652), after the contacts.
pub const RUNS_SINCE: u16 = 38;

/// The first format version whose binary form holds the code of an owed proof in two bytes
/// (PF13705).
pub const OWED_WIDE_SINCE: u16 = 42;

/// What a record of version `v` lacks at its end, in the order this version writes it, each as
/// it reads (binary, text): the empty removed list, the empty list of notes, sides that hold,
/// the empty list of contacts and the empty list of runs.
fn missing(v: u16) -> impl DoubleEndedIterator<Item = (&'static [u8], &'static str)> {
    let list: (&[u8], &str) = (&[0; 4], "0\n");
    [
        (REMOVED_SINCE, list),
        (NOTED_SINCE, list),
        (ORIENTED_SINCE, (&[1], "true\n")),
        (ALONG_SINCE, list),
        (RUNS_SINCE, list),
    ]
    .into_iter()
    .filter(move |&(since, _)| v < since)
    .map(|(_, tail)| tail)
}

/// The marks of the proofs `b` owes as a record spells them with codes of `width` bytes, each with
/// the field before it: the accuracies, the features left out, and last the whole list of notes.
fn owed_marks(b: &Brep, width: usize) -> Vec<Vec<u8>> {
    let code = |o: Owed| o.record_code().to_le_bytes()[..width].to_vec();
    let tagged = |d: Basis, tags: [u8; 3]| match d {
        Basis::Sampled { owed } => [vec![tags[0]], code(owed)].concat(),
        Basis::Decided { owed } => [vec![tags[1]], code(owed)].concat(),
        Basis::Deferred { owed } => [vec![tags[2]], code(owed)].concat(),
        _ => unreachable!("no debt"),
    };
    let list = |of: &[Basis]| {
        let count = u32::try_from(of.len()).unwrap().to_le_bytes().to_vec();
        let each = of.iter().flat_map(|&d| tagged(d, [0, 1, 2]));
        count.into_iter().chain(each).collect::<Vec<u8>>()
    };
    let edges = b.edges().map(|e| e.geometry().accuracy.as_deref().copied());
    let vertices = b
        .vertices()
        .map(|v| v.record().accuracy.as_deref().copied());
    let uses = b.faces().flat_map(|f| {
        let loops = f.record().loops.iter();
        loops.flat_map(|l| l.uses.iter().map(|u| u.bound.as_deref().copied()))
    });
    let mut out: Vec<Vec<u8>> = Vec::new();
    for r in edges.chain(vertices).chain(uses).flatten() {
        let mark = match r.basis {
            Basis::Several(s) => {
                let debts: Vec<Basis> = s.debts().iter().collect();
                [vec![7], list(&debts)].concat()
            }
            d if d.owes().is_some() => tagged(d, [4, 6, 5]),
            _ => continue,
        };
        out.push([&[1][..], &r.acc.length().mm().to_le_bytes(), &mark].concat());
    }
    for r in b.removed() {
        if let Some(owed) = r.owed {
            let figures = [r.area.to_le_bytes(), r.bound.to_le_bytes()].concat();
            out.push([figures, vec![1], code(owed)].concat());
        }
    }
    out.push(list(b.noted()));
    out
}

/// `bytes`, a body record whose codes of owed proofs are `from` bytes wide, with codes of `to`.
fn with_codes(bytes: &[u8], from: usize, to: usize) -> Vec<u8> {
    let b = dec(bytes).unwrap();
    let mut out = bytes.to_vec();
    let mut pairs: Vec<_> = owed_marks(&b, from)
        .into_iter()
        .zip(owed_marks(&b, to))
        .collect();
    let (old, new) = pairs.pop().unwrap();
    if !b.noted().is_empty() {
        // The notes stand after everything that could look like them.
        let at = out.windows(old.len()).rposition(|w| w == old).unwrap();
        out.splice(at..at + old.len(), new);
    }
    pairs.sort();
    pairs.dedup();
    for (old, new) in pairs {
        let mut at = 0;
        while let Some(i) = out[at..].windows(old.len()).position(|w| w == old) {
            out.splice(at + i..at + i + old.len(), new.iter().copied());
            at += i + new.len();
        }
    }
    out
}

/// `bytes` as this version writes them: an earlier version's header is the one spelling a
/// body record may change on a read and write, and a record of an earlier layout gains what it
/// read as: empty lists, and the flag `true` (it was read with the orientation check).
pub fn current(bytes: &[u8]) -> Vec<u8> {
    let mut out = bytes.to_vec();
    if let Some(&[lo, hi]) = bytes.get(4..6) {
        let found = u16::from_le_bytes([lo, hi]);
        if (1..FORMAT_VERSION).contains(&found) {
            if found < OWED_WIDE_SINCE {
                out = with_codes(bytes, 1, 2);
            }
            out[4..6].copy_from_slice(&FORMAT_VERSION.to_le_bytes());
            for (tail, _) in missing(found) {
                out.extend_from_slice(tail);
            }
        }
    }
    out
}

/// As [`current`], for text.
pub fn current_text(text: &str) -> String {
    for v in 1..FORMAT_VERSION {
        if let Some(rest) = text.strip_prefix(&format!("SCXB {v} ")) {
            let tail: String = missing(v).map(|x| x.1).collect();
            return format!("SCXB {FORMAT_VERSION} {rest}{tail}");
        }
    }
    text.to_owned()
}

/// `bytes`, a body record of this version with nothing at its end that version `v` could not
/// write (a list that is not empty, sides that do not hold), as version `v` wrote it.
pub fn as_version(bytes: &[u8], v: u16) -> Vec<u8> {
    let mut out = bytes.to_vec();
    if v < OWED_WIDE_SINCE {
        out = with_codes(bytes, 2, 1);
    }
    out[4..6].copy_from_slice(&v.to_le_bytes());
    for (tail, _) in missing(v).rev() {
        assert!(out.ends_with(tail), "version {v} could not write this");
        out.truncate(out.len() - tail.len());
    }
    out
}

/// As [`as_version`], for text.
pub fn as_version_text(text: &str, v: u16) -> String {
    let mut rest = text
        .strip_prefix(&format!("SCXB {FORMAT_VERSION} "))
        .unwrap();
    for (_, tail) in missing(v).rev() {
        rest = rest.strip_suffix(tail).unwrap();
    }
    format!("SCXB {v} {rest}")
}

/// Every table slot for slot, each record field by its `Debug` text, which prints each
/// `f64` as its shortest round-trip spelling: equal text is equal bits, `-0` and `0` apart.
/// Cells are left out: they are caches, rebuilt on demand.
pub fn slots(b: &Brep) -> Vec<String> {
    let mut out = vec![format!(
        "{} {} {} {} {} {:?}",
        b.region_slots(),
        b.shell_slots(),
        b.face_slots(),
        b.edge_slots(),
        b.vertex_slots(),
        b.resolution()
    )];
    for i in 0..b.region_slots() as u32 {
        out.push(format!(
            "{:?}",
            b.region(RegionId::from_raw(i)).map(|r| r.record())
        ));
    }
    for i in 0..b.shell_slots() as u32 {
        out.push(format!(
            "{:?}",
            b.shell(ShellId::from_raw(i)).map(|s| s.record())
        ));
    }
    for i in 0..b.face_slots() as u32 {
        out.push(format!(
            "{:?}",
            b.face(FaceId::from_raw(i)).map(|f| (
                &f.record().surface,
                f.record().sides,
                &f.record().loops
            ))
        ));
    }
    for i in 0..b.edge_slots() as u32 {
        out.push(format!(
            "{:?}",
            b.edge(EdgeId::from_raw(i)).map(|e| {
                let g = e.geometry();
                (&g.shape, g.ends, &g.accuracy, &e.adjacency().fins)
            })
        ));
    }
    for i in 0..b.vertex_slots() as u32 {
        out.push(format!(
            "{:?}",
            b.vertex(VertexId::from_raw(i)).map(|v| v.record())
        ));
    }
    out.push(format!("{:?}", b.removed()));
    out
}

/// The body back to the bit in both encodings, each record its own fixed point, and
/// binary → text → binary the same bytes.
pub fn round_trip(b: &Brep, what: &str) {
    let bytes = encode(b).unwrap();
    let back = dec(&bytes).unwrap_or_else(|e| panic!("{what}: binary {e:?}"));
    assert_eq!(slots(&back), slots(b), "{what}: binary");
    assert_eq!(encode(&back).unwrap(), bytes, "{what}: binary re-encode");
    let text = write_text(b).unwrap();
    let back = dec_text(&text).unwrap_or_else(|e| panic!("{what}: text {e:?}"));
    assert_eq!(slots(&back), slots(b), "{what}: text");
    assert_eq!(write_text(&back).unwrap(), text, "{what}: text re-encode");
    let via = dec_text(&write_text(&dec(&bytes).unwrap()).unwrap()).unwrap();
    assert_eq!(
        encode(&via).unwrap(),
        bytes,
        "{what}: binary -> text -> binary"
    );
}

pub fn recorded(acc: f64, basis: Basis) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
        basis,
    }))
}

pub fn cert(claim: Claim, method: Method, keys: &[u64]) -> Cert {
    Cert {
        claim,
        bound: Length::from_mm(3.5e-8),
        method,
        reads: Reads::new(keys).unwrap(),
    }
}

/// A cylinder edited to hold deleted slots in every table (inside and at the end), a lone
/// vertex past a gap, and a recorded accuracy of every basis, claim and method on its
/// vertices, edges and uses.
pub fn gapped(seed: u64) -> Brep {
    let base = body(Kind::Cylinder, seed, 3);
    let mut d = base.edit();
    let r = d.add_region(true).unwrap();
    d.remove_region(r).unwrap();
    for kind in [
        EntityKind::Region,
        EntityKind::Shell,
        EntityKind::Face,
        EntityKind::Edge,
        EntityKind::Vertex,
    ] {
        d.skip(kind, 2).unwrap();
    }
    let lone = d
        .add_vertex(VertexRecord::new(Point3::new(1e3, -0.0, 2.5)))
        .unwrap();
    let mut alone = scx_brep::ShellRecord::new(RegionId::OUTSIDE);
    alone.lone_vertices.push(lone);
    d.add_shell(alone).unwrap();
    d.skip(EntityKind::Vertex, 3).unwrap();
    let s = d.add_shell(scx_brep::ShellRecord::new(RegionId::OUTSIDE));
    d.remove_shell(s.unwrap()).unwrap();

    let bases = [
        Basis::Measured,
        Basis::Stated,
        Basis::Certified(cert(Claim::PcurveOnSurface, Method::Interval, &[])),
        Basis::Certified(cert(Claim::CurveToIntersection, Method::Bernstein, &[1])),
        Basis::Unproven(cert(Claim::NetToDefinition, Method::Taylor, &[1, 2])),
        Basis::Unproven(cert(
            Claim::EndsAtVertex(EdgeEnd::Start),
            Method::Krawczyk,
            &[7, 8, 9],
        )),
        Basis::Certified(cert(
            Claim::EndsAtVertex(EdgeEnd::End),
            Method::Interval,
            &[u64::MAX, 0, 3, 4],
        )),
        Basis::Certified(cert(Claim::Outward, Method::Taylor, &[5])),
        Basis::Certified(cert(Claim::CurveOnSurfaces, Method::Bernstein, &[6])),
    ];
    let edges: Vec<EdgeId> = d.edges().map(|e| e.id()).collect();
    let vertices: Vec<VertexId> = d.vertices().map(|v| v.id()).collect();
    let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
    for (i, &e) in edges.iter().enumerate() {
        d.edge_mut(e).unwrap().accuracy = recorded(1e-7 * (i + 1) as f64, bases[i % bases.len()]);
    }
    for (i, &v) in vertices.iter().enumerate() {
        d.vertex_mut(v).unwrap().accuracy = recorded(2e-7, bases[(i + 3) % bases.len()]);
    }
    let mut k = 0;
    for &f in &faces {
        let face = d.face_mut(f).unwrap();
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.bound = recorded(5e-8, bases[k % bases.len()]);
            k += 1;
        }
    }
    d.finish(&doc())
        .unwrap_or_else(|u| panic!("{:?}", u.cause))
        .0
}
