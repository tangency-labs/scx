// Written for solidcorex. Apache-2.0.
//! The history record: a chain of real edits of one block (a split, a merge, a merge survivor
//! split) and a maker's step with roles, written as bytes and as text and read back. The
//! truths: every history reads back equal, binary and text agree and each re-encodes to the
//! same bytes, the start's ids are the ids (not positions), a record that is not canonical or
//! does not fit is refused with its typed cause, and no flipped byte reads as anything that
//! does not re-encode to itself. No number is taken from the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::needless_range_loop // bodies and steps are numbered alike
)]

use scx_brep::op::PlainCx;
use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Changes, Document, EdgeId, Entity, FaceId, Merge, Operand, Origin, Origins, Touch,
    VertexId,
};
use scx_fates::{Conflict, End, FateError, History, LoadError, Part, Role, Roles, Source, Step};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::{Limits, ReadCause};

fn frame(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn blk(o: [f64; 3], s: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &f,
        s.map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> (Brep, Changes) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let d = boolean(a, b, o, &mut cx).unwrap();
    (d.body, d.changes)
}

/// The bodies `0..=4` and the four edits between them.
fn chain() -> (Vec<Brep>, Vec<Changes>) {
    let a = blk([0.0; 3], [10.0; 3]);
    let (b1, c1) = op(
        &a,
        &blk([3.0, -1.0, 8.0], [2.0, 12.0, 3.0]),
        BooleanOp::Subtract,
    );
    let (b2, c2) = op(
        &b1,
        &blk([3.0, 0.0, 8.0], [2.0, 10.0, 2.0]),
        BooleanOp::Union,
    );
    let mut d = b2.edit();
    d.merge_faces(&BTreeSet::new(), &Document::default())
        .unwrap();
    let (b3, c3) = d.finish(&Document::default()).unwrap();
    let (b4, c4) = op(
        &b3,
        &blk([-1.0, 4.0, 8.0], [12.0, 2.0, 3.0]),
        BooleanOp::Subtract,
    );
    (vec![a, b1, b2, b3, b4], vec![c1, c2, c3, c4])
}

fn history_from(start: &Brep, changes: &[Changes]) -> History {
    let mut h = History::new(start);
    for c in changes {
        h.push(Step::new(c.clone())).unwrap();
    }
    h
}

fn limits() -> Limits {
    Limits::DEFAULT
}

fn read_cause(e: LoadError) -> ReadCause {
    match e {
        LoadError::Read(r) => r.cause,
        other => panic!("not a read error: {other:?}"),
    }
}

/// Binary and text both read back to `h`, re-encode to the same bytes and text, and agree.
fn round_trips(h: &History) -> Vec<u8> {
    let bytes = h.to_bytes().unwrap();
    let back = History::from_bytes(&bytes, limits()).unwrap();
    assert_eq!(&back, h);
    assert_eq!(back.to_bytes().unwrap(), bytes);
    let text = h.to_text().unwrap();
    let back_t = History::from_text(&text, limits()).unwrap();
    assert_eq!(&back_t, h);
    assert_eq!(back_t.to_text().unwrap(), text);
    bytes
}

#[test]
fn a_chain_of_real_edits_round_trips_in_both_encodings() {
    let (bodies, changes) = chain();
    let h = history_from(&bodies[0], &changes);
    let bytes = round_trips(&h);
    assert_eq!(&bytes[..4], b"SCXH");
    assert_eq!(&bytes[4..6], &scx_record::FORMAT_VERSION.to_le_bytes());
    // Every prefix of every history of the chain too (the start alone, then each step).
    for n in 0..=changes.len() {
        round_trips(&history_from(&bodies[0], &changes[..n]));
    }
}

#[test]
fn intersection_coincidences_on_new_edges_round_trip_in_both_orders() {
    let a = blk([0.0; 3], [2.0; 3]);
    let b = blk([1.0, 0.0, 0.0], [2.0; 3]);
    for (body, tool) in [(&a, &b), (&b, &a)] {
        let (result, changes) = op(body, tool, BooleanOp::Intersect);
        let edges = &changes.edges;
        let new: Vec<_> = edges
            .coincident
            .iter()
            .filter(|c| body.edge(c.onto).is_none())
            .collect();
        assert_eq!(new.len(), 2);
        for c in new {
            assert_eq!(c.operand, Operand::from_raw(1));
            assert!(tool.edge(c.entity).is_some());
            assert!(edges.origins(c.onto).is_some());
            assert!(result.edge(c.onto).is_some());
        }
        let mut h = History::new(body);
        h.push(Step::new(changes.clone())).unwrap();
        h.check_head(&result).unwrap();
        assert_eq!(h.steps()[0].changes(), &changes);
        round_trips(&h);

        // Redirect one target to an edge this very intersection removes.
        let gone = edges.removed[0];
        let mut bad = changes;
        bad.edges.coincident[0].onto = gone;
        let mut before = History::new(body);
        assert_eq!(
            before.push(Step::new(bad)),
            Err(FateError::Conflict {
                step: 0,
                entity: gone.into(),
                cause: Conflict::NotAlive,
            })
        );
        assert_eq!(before, History::new(body));
    }
}

/// A bar with a notch across its top, cut down to its front half: the cutter's long top edge
/// lies on both parts of the bar's. The record was written and then refused.
#[test]
fn an_operand_edge_on_two_of_the_body_s_round_trips() {
    let (bar, _) = op(
        &blk([0.0; 3], [6.0, 2.0, 2.0]),
        &blk([2.0, -1.0, 1.0], [2.0, 4.0, 2.0]),
        BooleanOp::Subtract,
    );
    let front = blk([0.0; 3], [6.0, 1.0, 2.0]);
    let (result, changes) = op(&bar, &front, BooleanOp::Intersect);
    let twice = changes
        .edges
        .coincident
        .windows(2)
        .filter(|w| (w[0].operand, w[0].entity) == (w[1].operand, w[1].entity))
        .count();
    assert!(twice > 0, "{:?}", changes.edges.coincident);
    let mut h = History::new(&bar);
    h.push(Step::new(changes)).unwrap();
    h.check_head(&result).unwrap();
    round_trips(&h);
}

#[test]
fn a_fold_drops_a_deleted_coincidence_and_follows_a_merge() {
    let (bodies, changes) = chain();
    let slot = &bodies[1];
    let fill = &changes[1];
    let gone = fill.faces.removed[0];
    let merge = fill
        .faces
        .merged
        .iter()
        .find(|m| !m.absorbed.is_empty())
        .unwrap();
    let absorbed = merge.absorbed[0];

    // Record a second copy's faces on the slotted block before filling the slot.
    let mut draft = slot.edit();
    for face in [gone, absorbed] {
        draft.coincident(Operand::from_raw(1), face, face).unwrap();
    }
    let (same, marked) = draft.finish(&Document::default()).unwrap();
    assert_eq!(marked.faces.coincident.len(), 2);
    let h = history_from(slot, &[marked, fill.clone()]);
    let folded = h.fold(0, &[&same, &bodies[2]], |_, k| k).unwrap();
    folded.check_head(&bodies[2]).unwrap();
    assert_eq!(
        folded.steps()[0].changes().faces.coincident,
        [scx_brep::Coincidence {
            operand: Operand::from_raw(1),
            entity: absorbed,
            onto: merge.survivor,
        }]
    );
    round_trips(&folded);
}

#[test]
fn what_is_read_answers_every_query_as_what_was_written() {
    let (bodies, changes) = chain();
    let h = history_from(&bodies[0], &changes);
    let back = History::from_bytes(&h.to_bytes().unwrap(), limits()).unwrap();
    for i in 0..back.len() {
        for f in bodies[i].faces() {
            assert_eq!(
                back.fate(f.id(), i).unwrap(),
                h.fate(f.id(), i).unwrap(),
                "{:?} at {i}",
                f.id()
            );
        }
    }
    for f in bodies[4].faces() {
        assert_eq!(
            back.origins(f.id(), 4, 0).unwrap(),
            h.origins(f.id(), 4, 0).unwrap()
        );
    }
    back.check_head(&bodies[4]).unwrap();
    let results: Vec<&Brep> = bodies[1..].iter().collect();
    let (a, b) = (
        back.fold(0, &results, |_, k| k).unwrap(),
        h.fold(0, &results, |_, k| k).unwrap(),
    );
    assert_eq!(a, b);
    // A fold is itself a history, so it is a record.
    round_trips(&a);
}

#[test]
fn the_start_keeps_ids_not_positions() {
    // The last body of the chain has gaps in every table (ids made and gone).
    let (bodies, _) = chain();
    let b = &bodies[4];
    let ids: Vec<u32> = b.faces().map(|f| f.id().raw()).collect();
    assert!(
        ids.windows(2).any(|w| w[1] > w[0] + 1) || ids[0] > 0,
        "the body has no gap in its face ids: {ids:?}"
    );
    let h = History::new(b);
    let back = History::from_bytes(&h.to_bytes().unwrap(), limits()).unwrap();
    assert_eq!(back, h);
    back.check_head(b).unwrap();
    // A name is known by its id: a gap id is unknown, a live id is held.
    let gap = (0..1000u32)
        .map(FaceId::from_raw)
        .find(|f| b.face(*f).is_none())
        .unwrap();
    assert!(!matches!(back.holds(gap, 0), Ok(true)));
    assert!(back.holds(b.faces().next().unwrap().id(), 0).unwrap());
}

#[test]
fn the_empty_history_is_the_header_and_empty_tables() {
    let h = History::default();
    let bytes = round_trips(&h);
    // SCXH, this version, three empty tables, no steps.
    let mut want = b"SCXH".to_vec();
    want.extend_from_slice(&scx_record::FORMAT_VERSION.to_le_bytes());
    want.extend_from_slice(&[0; 16]);
    assert_eq!(bytes, want);
}

#[test]
fn a_step_with_roles_round_trips_every_kind_of_role() {
    let r = Region::new(
        (0..4)
            .map(|i| {
                let p = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
                let (a, b) = (p[i], p[(i + 1) % 4]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect(),
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let m = scx_make::extrude(
        &r,
        &frame(0.0),
        scx_make::Span::new(Length::from_mm(1.0), Length::from_mm(8.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let f = &m.faces;
    // A maker's own roles.
    let real = Roles::walls(&f.walls, &[f.start], &[f.end]).unwrap();
    let mut h = History::default();
    h.push(Step::new(Changes::made(&m.body)).with_roles(real.clone()))
        .unwrap();
    round_trips(&h);
    let back = History::from_bytes(&h.to_bytes().unwrap(), limits()).unwrap();
    assert_eq!(back.roles(0).unwrap(), Some(&real));

    // One of each variant of Role, on the body's faces.
    let ids: Vec<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
    let all = [
        Role::Wall {
            piece: 7,
            lp: 2,
            segment: 9,
            part: Part::Whole,
        },
        Role::Wall {
            piece: 0,
            lp: 0,
            segment: 1,
            part: Part::Before,
        },
        Role::Wall {
            piece: u32::MAX,
            lp: u32::MAX,
            segment: u32::MAX,
            part: Part::After,
        },
        Role::Side(3),
        Role::Cap(End::Start),
        Role::Cap(End::Finish),
    ];
    let mut roles = Roles::new();
    for (face, role) in ids.iter().zip(all) {
        roles.insert(*face, role).unwrap();
    }
    let mut h = History::default();
    h.push(Step::new(Changes::made(&m.body)).with_roles(roles.clone()))
        .unwrap();
    round_trips(&h);
    // A piece of a segment cut into more than two keeps its place in the list.
    let mut pieces = Roles::new();
    for (k, face) in ids.iter().take(3).enumerate() {
        let part = Part::Piece(u32::try_from(k).unwrap() * 1000);
        let role = Role::Wall {
            piece: 1,
            lp: 0,
            segment: 4,
            part,
        };
        pieces.insert(*face, role).unwrap();
    }
    let mut h = History::default();
    h.push(Step::new(Changes::made(&m.body)).with_roles(pieces.clone()))
        .unwrap();
    round_trips(&h);
    let back = History::from_bytes(&h.to_bytes().unwrap(), limits()).unwrap();
    assert_eq!(back.roles(0).unwrap(), Some(&pieces));
    // No roles, and an empty roles table, are different records.
    let mut none = History::default();
    none.push(Step::new(Changes::made(&m.body))).unwrap();
    let mut empty = History::default();
    empty
        .push(Step::new(Changes::made(&m.body)).with_roles(Roles::new()))
        .unwrap();
    round_trips(&none);
    round_trips(&empty);
    assert_ne!(none.to_bytes().unwrap(), empty.to_bytes().unwrap());
}

#[test]
fn every_origin_and_change_list_kind_round_trips() {
    // A hand-built step that uses every list and every Origin kind, over a start of faces
    // 0..8, edges 0..8, vertices 0..8.
    let f = FaceId::from_raw;
    let e = EdgeId::from_raw;
    let v = VertexId::from_raw;
    let body = blk([0.0; 3], [1.0; 3]);
    let mut c = Changes::default();
    c.faces.replaced = vec![(f(0), Touch::Boundary), (f(1), Touch::Geometry)];
    c.faces.created = vec![
        (f(20), Origins::new(vec![Origin::Free])),
        (
            f(21),
            Origins::new(vec![
                Origin::Face(f(2)),
                Origin::Edge(e(2)),
                Origin::Vertex(v(2)),
                Origin::Offset(Entity::Face(f(3))),
                Origin::Operand(Operand::from_raw(1), Entity::Edge(e(5))),
            ]),
        ),
    ];
    c.faces.merged = vec![Merge {
        survivor: f(4),
        absorbed: vec![f(5)],
        taken: vec![Origin::Face(f(6))],
    }];
    c.faces.removed = vec![f(7)];
    c.faces.split = vec![scx_brep::Split {
        from: f(3),
        pieces: vec![f(22), f(3)],
    }];
    c.faces.created.sort_by_key(|(id, _)| *id);
    // Keep the start's faces as the body has them; this step is checked against 0..=7.
    let mut start = History::default();
    let mut grown = Changes::default();
    grown.faces.created = (0..8)
        .map(|i| (f(i), Origins::new(vec![Origin::Free])))
        .collect();
    grown.edges.created = (0..8)
        .map(|i| (e(i), Origins::new(vec![Origin::Free])))
        .collect();
    grown.vertices.created = (0..8)
        .map(|i| (v(i), Origins::new(vec![Origin::Free])))
        .collect();
    start.push(Step::new(grown)).unwrap();
    // The split's piece f(22) is new too: add it to created, in order.
    c.faces
        .created
        .push((f(22), Origins::new(vec![Origin::Face(f(3))])));
    c.faces.created.sort_by_key(|(id, _)| *id);
    c.edges.replaced = vec![(e(0), Touch::Geometry)];
    c.edges.coincident = vec![scx_brep::Coincidence {
        operand: Operand::from_raw(1),
        entity: e(1),
        onto: e(2),
    }];
    c.vertices.removed = vec![v(3)];
    start.push(Step::new(c)).unwrap();
    let _ = body;
    round_trips(&start);
}

fn bytes_of_chain() -> (Vec<Brep>, Vec<Changes>, Vec<u8>) {
    let (bodies, changes) = chain();
    let bytes = history_from(&bodies[0], &changes).to_bytes().unwrap();
    (bodies, changes, bytes)
}

#[test]
fn a_wrong_magic_a_newer_version_and_version_zero_are_refused() {
    let (_, _, bytes) = bytes_of_chain();
    let mut bad = bytes.clone();
    bad[3] = b'B';
    assert_eq!(
        read_cause(History::from_bytes(&bad, limits()).unwrap_err()),
        ReadCause::BadMagic
    );
    // The body record's magic is not this record's.
    let body = scx_record::encode(&blk([0.0; 3], [1.0; 3])).unwrap();
    assert_eq!(
        read_cause(History::from_bytes(&body, limits()).unwrap_err()),
        ReadCause::BadMagic
    );
    let mut newer = bytes.clone();
    newer[4..6].copy_from_slice(&(scx_record::FORMAT_VERSION + 1).to_le_bytes());
    let err = History::from_bytes(&newer, limits()).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Unsupported);
    assert_eq!(
        read_cause(err),
        ReadCause::BadVersion {
            found: scx_record::FORMAT_VERSION + 1
        }
    );
    // A history written before the sweep kind (version 1), the stored blend nets
    // (version 2), a net's period (version 3) or the offset sheet (version 4) still
    // loads, as the same history.
    for version in [1, 2, 3, 4] {
        let mut old = bytes.clone();
        old[4] = version;
        let h = History::from_bytes(&old, limits()).unwrap();
        assert_eq!(h.to_bytes().unwrap(), bytes);
    }
    let mut zero = bytes;
    zero[4] = 0;
    let err = History::from_bytes(&zero, limits()).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused);
}

#[test]
fn every_truncation_and_any_trailing_byte_is_refused() {
    let (_, _, bytes) = bytes_of_chain();
    for n in 0..bytes.len() {
        assert!(
            History::from_bytes(&bytes[..n], limits()).is_err(),
            "a prefix of {n} bytes read"
        );
    }
    let mut more = bytes;
    more.push(0);
    assert_eq!(
        read_cause(History::from_bytes(&more, limits()).unwrap_err()),
        ReadCause::Trailing
    );
}

#[test]
fn no_flipped_byte_reads_as_anything_but_itself() {
    // Canonical: whatever still reads re-encodes to the very bytes it was read from, an older
    // version's as this one's.
    let (_, _, bytes) = bytes_of_chain();
    let (mut read, mut refused) = (0, 0);
    for at in 0..bytes.len() {
        for flip in [0x01u8, 0x80] {
            let mut b = bytes.clone();
            b[at] ^= flip;
            match History::from_bytes(&b, limits()) {
                Ok(h) => {
                    if at == 4 {
                        b[4] = bytes[4];
                    }
                    assert_eq!(h.to_bytes().unwrap(), b, "byte {at}");
                    read += 1;
                }
                Err(_) => refused += 1,
            }
        }
    }
    assert!(refused > read, "{refused} refused, {read} read");
}

#[test]
fn text_and_binary_are_the_same_record() {
    let (_, _, bytes) = bytes_of_chain();
    let h = History::from_bytes(&bytes, limits()).unwrap();
    let text = h.to_text().unwrap();
    assert!(
        text.starts_with(&format!("SCXH {}", scx_record::FORMAT_VERSION)),
        "{}",
        &text[..20]
    );
    assert_eq!(
        History::from_text(&text, limits())
            .unwrap()
            .to_bytes()
            .unwrap(),
        bytes
    );
    // Text that is not the record's spelling is refused.
    assert!(History::from_text(&text.replace("SCXH", "SCXB"), limits()).is_err());
    assert!(History::from_text(&format!("{text} "), limits()).is_err());
}

#[test]
fn a_start_table_ending_in_a_gap_reserves_the_deleted_id() {
    // Faces: two slots, a live one then a deleted one.
    let mut b = b"SCXH".to_vec();
    b.extend_from_slice(&scx_record::FORMAT_VERSION.to_le_bytes());
    b.extend_from_slice(&2u32.to_le_bytes());
    b.extend_from_slice(&[0, 1]);
    let run = b.len();
    b.extend_from_slice(&1u32.to_le_bytes());
    b.extend_from_slice(&[0; 12]);
    let mut h = History::from_bytes(&b, limits()).unwrap();
    assert_eq!(round_trips(&h), b);
    let f = FaceId::from_raw;
    assert!(h.holds(f(0), 0).unwrap());
    assert!(!h.holds(f(1), 0).unwrap());
    assert_reuse_refused(&mut h, Entity::Face(f(1)));
    h.push(create(Entity::Face(f(2)))).unwrap();

    // A run must still be nonempty and fit in the table.
    for bad in [0u32, 2] {
        b[run..run + 4].copy_from_slice(&bad.to_le_bytes());
        assert_eq!(
            read_cause(History::from_bytes(&b, limits()).unwrap_err()),
            ReadCause::BadRun
        );
    }
}

fn create(id: Entity) -> Step {
    let mut c = Changes::default();
    let free = Origins::new(vec![Origin::Free]);
    match id {
        Entity::Face(f) => c.faces.created.push((f, free)),
        Entity::Edge(e) => c.edges.created.push((e, free)),
        Entity::Vertex(v) => c.vertices.created.push((v, free)),
        _ => panic!("untracked entity"),
    }
    Step::new(c)
}

fn assert_reuse_refused(h: &mut History, entity: Entity) {
    let step = h.len();
    assert_eq!(
        h.push(create(entity)),
        Err(FateError::Conflict {
            step,
            entity,
            cause: Conflict::Reused
        })
    );
}

#[test]
fn a_fold_keeps_the_next_id_even_when_a_kind_has_no_live_entities() {
    let f = FaceId::from_raw;
    let e = EdgeId::from_raw;
    let v = VertexId::from_raw;
    for (removed, kept) in [(1, 0), (0, 1)] {
        let mut h = History::default();
        let mut made = Changes::default();
        let free = Origins::new(vec![Origin::Free]);
        made.faces.created = vec![(f(0), free.clone()), (f(1), free.clone())];
        made.edges.created = vec![(e(2), free.clone())];
        made.vertices.created = vec![(v(4), free)];
        h.push(Step::new(made)).unwrap();
        let mut gone = Changes::default();
        gone.faces.removed = vec![f(removed)];
        gone.edges.removed = vec![e(2)];
        gone.vertices.removed = vec![v(4)];
        h.push(Step::new(gone)).unwrap();
        let fold = h.fold(2, &[], |_, k| k).unwrap();
        let bytes = round_trips(&fold);
        let text = fold.to_text().unwrap();
        for mut back in [
            fold,
            History::from_bytes(&bytes, limits()).unwrap(),
            History::from_text(&text, limits()).unwrap(),
        ] {
            assert_eq!(back.follow(f(kept), 0, 1).unwrap(), [f(kept)]);
            assert_eq!(
                back.origins(f(kept), 1, 0).unwrap(),
                [Source::Face(f(kept))]
            );
            for id in [
                Entity::Face(f(removed)),
                Entity::Edge(e(2)),
                Entity::Vertex(v(4)),
            ] {
                assert_reuse_refused(&mut back, id);
            }
            for id in [Entity::Face(f(2)), Entity::Edge(e(3)), Entity::Vertex(v(5))] {
                back.push(create(id)).unwrap();
            }
            round_trips(&back);
        }
    }
}

#[test]
fn a_fold_with_a_step_after_the_gap_keeps_the_start_table() {
    let block = blk([0.0; 3], [10.0; 3]);
    let mut h = History::new(&block);
    let extra = FaceId::from_raw(64);
    h.push(create(Entity::Face(extra))).unwrap();
    let mut gone = Changes::default();
    gone.faces.removed.push(extra);
    h.push(Step::new(gone)).unwrap();
    let mut d = block.edit();
    let doc = Document::default();
    d.transform(
        &scx_num::math::Affine::translation(Vec3::new(1.0, 0.0, 0.0)),
        &doc,
    )
    .unwrap();
    let (moved, changes) = d.finish(&doc).unwrap();
    h.push(Step::new(changes)).unwrap();
    let fold = h.fold(2, &[&moved], |_, k| k).unwrap();
    let mut back = History::from_bytes(&round_trips(&fold), limits()).unwrap();
    back.check_head(&moved).unwrap();
    assert_reuse_refused(&mut back, Entity::Face(extra));
}

#[test]
fn a_huge_table_is_refused_before_it_is_allocated() {
    let (bodies, _) = chain();
    let h = History::new(&bodies[4]);
    let bytes = h.to_bytes().unwrap();
    let err = History::from_bytes(&bytes, Limits::new(2)).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Exhausted);
    assert!(matches!(
        read_cause(err),
        ReadCause::TooMany { limit: 2, .. }
    ));
}

/// An id a step makes is a place in a table as the start's are, so the same cap holds for it: a
/// few bytes would otherwise ask for a table of any length, which every later step would copy.
#[test]
fn an_id_made_past_the_cap_is_refused_before_a_table_is_made_for_it() {
    let (bodies, _) = chain();
    let cap = 1000;
    for start in [History::default(), History::new(&bodies[0])] {
        for make in [
            |i| Entity::Face(FaceId::from_raw(i)),
            |i| Entity::Edge(EdgeId::from_raw(i)),
            |i| Entity::Vertex(VertexId::from_raw(i)),
        ] {
            // the last id under the cap
            let mut h = start.clone();
            h.push(create(make(cap - 1))).unwrap();
            let (bytes, text) = (h.to_bytes().unwrap(), h.to_text().unwrap());
            assert_eq!(History::from_bytes(&bytes, Limits::new(cap)).unwrap(), h);
            assert_eq!(History::from_text(&text, Limits::new(cap)).unwrap(), h);
            // the first over it, in a step after another
            h.push(Step::new(Changes::default())).unwrap();
            h.push(create(make(cap))).unwrap();
            let (bytes, text) = (h.to_bytes().unwrap(), h.to_text().unwrap());
            for err in [
                History::from_bytes(&bytes, Limits::new(cap)).unwrap_err(),
                History::from_text(&text, Limits::new(cap)).unwrap_err(),
            ] {
                assert_eq!(err.kind(), ErrorKind::Exhausted);
                let want = ReadCause::TooMany {
                    count: cap + 1,
                    limit: cap,
                };
                assert_eq!(read_cause(err), want);
            }
            assert_eq!(
                History::from_bytes(&bytes, Limits::new(cap + 1)).unwrap(),
                h
            );

            // the largest id there is, written over a small one: the record stays as short
            let mut h = start.clone();
            let mark = 0x00AB_CDEF_u32;
            h.push(create(make(mark))).unwrap();
            let mut bytes = h.to_bytes().unwrap();
            let at: Vec<usize> = (0..bytes.len() - 3)
                .filter(|&i| bytes[i..i + 4] == mark.to_le_bytes())
                .collect();
            assert_eq!(at.len(), 1);
            bytes[at[0]..at[0] + 4].copy_from_slice(&u32::MAX.to_le_bytes());
            let err = History::from_bytes(&bytes, Limits::DEFAULT).unwrap_err();
            let want = ReadCause::TooMany {
                count: u32::MAX,
                limit: Limits::DEFAULT.slots,
            };
            assert_eq!(read_cause(err), want);
        }
    }
}

/// A step that does not fit is refused by its number, and what it did to the ids is not kept: a
/// history that refuses a step is the one it was.
#[test]
fn a_step_that_does_not_fit_leaves_the_history_as_it_was() {
    let (bodies, _) = chain();
    let mut h = History::new(&bodies[0]);
    let new = FaceId::from_raw(500);
    let mut bad = Changes::default();
    bad.faces.created = vec![(new, Origins::new(vec![Origin::Free]))];
    // the edge is not there: found after the face was let in
    bad.edges.removed = vec![EdgeId::from_raw(900)];
    let before = h.clone();
    h.push(Step::new(bad)).unwrap_err();
    assert_eq!(h, before);
    // roles are read last, against the body the step made
    let mut roles = Roles::new();
    roles
        .insert(FaceId::from_raw(501), Role::Cap(End::Start))
        .unwrap();
    let mut good = Changes::default();
    good.faces.created = vec![(new, Origins::new(vec![Origin::Free]))];
    h.push(Step::new(good.clone()).with_roles(roles))
        .unwrap_err();
    assert_eq!(h, before);
    h.push(Step::new(good)).unwrap();
    assert!(h.holds(new, 1).unwrap());
}

#[test]
fn unsorted_changes_are_written_and_refused_on_reading() {
    let f = FaceId::from_raw;
    let mut start = Changes::default();
    start.faces.created = (0..4)
        .map(|i| (f(i), Origins::new(vec![Origin::Free])))
        .collect();
    let mut bad = Changes::default();
    bad.faces.removed = vec![f(2), f(1)];
    let mut h = History::default();
    h.push(Step::new(start)).unwrap();
    h.push(Step::new(bad)).unwrap();
    let err = History::from_bytes(&h.to_bytes().unwrap(), limits()).unwrap_err();
    assert_eq!(
        read_cause(err),
        ReadCause::NonCanonical { record: "removed" }
    );
}

#[test]
fn origins_not_in_normal_form_are_refused() {
    // `Free` beside another origin is not what an operation returns.
    let f = FaceId::from_raw;
    let mut start = Changes::default();
    start.faces.created = vec![(f(0), Origins::new(vec![Origin::Free]))];
    let h = {
        let mut h = History::default();
        h.push(Step::new(start)).unwrap();
        h
    };
    let bytes = h.to_bytes().unwrap();
    // The single origin tag (Free = 5) follows the created entry's id; rewrite it as the
    // two origins [Free, Face(0)] by hand: list length 2, tag 5, tag 0 + id.
    let pos = bytes
        .windows(9)
        .position(|w| w == [1, 0, 0, 0, 0, 0, 0, 0, 1])
        .expect("created entry");
    let mut b = bytes[..pos + 8].to_vec();
    b.extend_from_slice(&[2, 0, 0, 0, 5, 0, 0, 0, 0, 0]);
    b.extend_from_slice(&bytes[pos + 9 + 1..]);
    assert_eq!(
        read_cause(History::from_bytes(&b, limits()).unwrap_err()),
        ReadCause::NonCanonical { record: "origins" }
    );
}

#[test]
fn a_step_that_does_not_fit_the_one_before_is_refused_with_the_push_cause() {
    // The start of body 0 followed by the steps of an edit of body 1: they name entities
    // body 0 does not hold.
    let (bodies, changes) = chain();
    let start_only = History::new(&bodies[0]).to_bytes().unwrap();
    let other = history_from(&bodies[1], &changes[1..]).to_bytes().unwrap();
    let other_start = History::new(&bodies[1]).to_bytes().unwrap();
    let mut b = start_only[..start_only.len() - 4].to_vec();
    b.extend_from_slice(&other[other_start.len() - 4..]);
    match History::from_bytes(&b, limits()).unwrap_err() {
        LoadError::Fit(FateError::Conflict { step: 0, .. }) => {}
        other => panic!("{other:?}"),
    }
    // The same record spliced onto the right start fits.
    let mut ok = other_start[..other_start.len() - 4].to_vec();
    ok.extend_from_slice(&other[other_start.len() - 4..]);
    History::from_bytes(&ok, limits()).unwrap();
}

#[test]
fn the_same_edits_write_the_same_bytes() {
    let (bodies, changes) = chain();
    let a = history_from(&bodies[0], &changes).to_bytes().unwrap();
    let (bodies, changes) = chain();
    let b = history_from(&bodies[0], &changes).to_bytes().unwrap();
    assert_eq!(a, b);
}
