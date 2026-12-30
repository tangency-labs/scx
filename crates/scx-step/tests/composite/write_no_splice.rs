// Written for solidcorex. Apache-2.0.
//! Edition 4 no-splice areas (issue 936). Neither the layup order nor the order of the
//! definitions identifies the owner. The two plies even use the same sheet.

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_p21::part42::geom::{Curve, Placement};
use scx_p21::protocol::Ap242Edition;
use scx_step::ReadOptions;
use scx_step::composite::{Composites, InstructionKind, Outline, Ply, Segment, UnreadKind, read};
use scx_step::write::composite::{Composite, Instruction, PlyShapeId, Record};
use scx_step::write::{
    Child, CompositeCause, Element, Omitted, Part, WriteError, WriteOptions, Written,
    plan_composite, write_composite,
};

use super::write::{UP, four, parts, sheet, strict};

pub(super) const Q: PlyShapeId = PlyShapeId(57);
pub(super) const FRAME: Placement = Placement {
    origin: [80., 0., 0.],
    ..UP
};
pub(super) const RECTANGLE: [[f64; 3]; 5] = [
    [2., 1., 0.],
    [6., 1., 0.],
    [6., 4., 0.],
    [2., 4., 0.],
    [2., 1., 0.],
];
const SECOND_FRAME: Placement = Placement {
    origin: [0., 10., 0.],
    ..UP
};
const SECOND_RECTANGLE: [[f64; 3]; 5] = [
    [8., 1., 0.],
    [9., 1., 0.],
    [9., 3., 0.],
    [8., 3., 0.],
    [8., 1., 0.],
];

fn outline(points: [[f64; 3]; 5]) -> Outline {
    Outline {
        entity: 0,
        segments: vec![Segment {
            curve: Arc::new(Curve::Polyline(points.to_vec())),
            same_sense: true,
        }],
    }
}

pub(super) fn plate(b: &[Brep]) -> Composite<'_> {
    let mut c = four(b);
    let mut q = c.plies[1].clone();
    q.name = "Q";
    let mut p = q.clone();
    p.name = "P";
    q.shapes[0].key = Some(Q);
    c.plies = vec![p, q];
    c.tables[0].sequences.truncate(2);
    c.instructions.push(Instruction {
        target: Some(Q),
        outline: Some(outline(RECTANGLE)),
        frame: Some(FRAME),
        ..Instruction::new(InstructionKind::NoSpliceArea, "keep whole")
    });
    c
}

/// Planning sees the same causes, including the first one in strict mode.
fn checked(b: &Brep, c: &Composite<'_>, opts: &WriteOptions) -> Result<Written, WriteError> {
    checked_parts(&parts(b), c, opts)
}

fn checked_parts(
    parts: &[Part<'_>],
    c: &Composite<'_>,
    opts: &WriteOptions,
) -> Result<Written, WriteError> {
    let doc = Document::default();
    let plan = plan_composite(parts, 0, c, opts, &mut PlainCx::new().cx(&doc));
    let out = write_composite(parts, 0, c, opts, &mut PlainCx::new().cx(&doc));
    match (plan, &out) {
        (Ok(plan), Ok(w)) => {
            assert_eq!(plan.edition, w.edition);
            assert_eq!(plan.needing, w.needing);
            assert_eq!(plan.omitted, w.omitted);
        }
        (Err(reason), Err(e)) => assert_eq!(&reason, e),
        _ => panic!("plan and write disagree"),
    }
    out
}

fn assert_q(text: &str, names: [&str; 2], areas: usize) {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let back = read(&ex, &ReadOptions::default());
    let table = &back.tables[0];
    assert_eq!(table.thickness, Some(0.25));
    let plies: Vec<_> = back.entries(table).collect();
    assert_eq!([&*plies[0].name, &*plies[1].name], names);
    let q = plies.iter().find(|p| p.name == "Q").unwrap();
    let p = plies.iter().find(|p| p.name == "P").unwrap();
    assert_ne!(p.shapes[0].representation, q.shapes[0].representation);
    assert_areas(&ex, &back, q, areas);
}

fn assert_areas(ex: &scx_p21::Exchange, back: &Composites, q: &Ply, areas: usize) {
    let table = &back.tables[0];
    let t = ex
        .get(table.entity)
        .unwrap()
        .record("PLY_LAMINATE_TABLE")
        .unwrap();
    assert_eq!(back.instructions.len(), areas);
    let mut ids = Vec::new();
    for a in &back.instructions {
        let d = ex.get(a.entity).unwrap().record("NO_SPLICE_AREA").unwrap();
        assert_eq!(d.len(), 4);
        let id = d[0].as_str().unwrap();
        ids.push(id);
        let (rectangle, frame) = match id {
            "keep whole" => (RECTANGLE, FRAME),
            "second" => (SECOND_RECTANGLE, SECOND_FRAME),
            _ => panic!("unexpected area {id}"),
        };
        assert_eq!(&d[2..], &t[2..]);
        assert_eq!(a.targets, [q.shapes[0].representation]);
        assert_eq!(a.definitions, [q.definition]);
        assert_eq!(back.plies[a.ply.unwrap()].definition, q.definition);
        assert_eq!(a.frame.unwrap().1, frame);
        let outline = a.outline.as_ref().unwrap();
        assert_eq!(outline.segments.len(), 1);
        assert_eq!(
            *outline.segments[0].curve,
            Curve::Polyline(rectangle.to_vec())
        );
        assert!(outline.segments[0].same_sense);
        assert!(!back.unread.iter().any(|u| u.entity == a.entity));
    }
    ids.sort_unstable();
    assert_eq!(ids, &["keep whole", "second"][..areas]);
}

#[test]
fn the_same_rectangle_stays_on_q_in_both_orders() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    for names in [["P", "Q"], ["Q", "P"]] {
        let w = checked(&b[0], &c, &strict()).unwrap();
        assert!(w.omitted.is_empty());
        assert_eq!(w.edition, Ap242Edition::Fourth);
        assert!(
            w.needing
                .iter()
                .any(|n| n.element == Element::Instruction { instruction: 0 })
        );
        assert_q(&w.into_parts().0.text, names, 1);
        c.tables[0].sequences.reverse();
    }
    // Move the definitions as well. The original slot of Q now contains P.
    c.plies.swap(0, 1);
    let w = checked(&b[0], &c, &strict()).unwrap();
    assert_q(&w.into_parts().0.text, ["Q", "P"], 1);
}

fn pieced(b: &[Brep]) -> Composite<'_> {
    let mut c = plate(b);
    c.tables[0].sequences.truncate(1);
    let mut sibling = c.plies[0].clone();
    sibling.name = "R";
    c.plies.push(sibling);
    c.plies[0].pieces = vec![2, 1];
    c
}

#[test]
fn an_area_stays_on_the_keyed_piece_of_a_ply() {
    let b = [sheet(0.), sheet(0.125)];
    let c = pieced(&b);
    for opts in [WriteOptions::default(), strict()] {
        let w = checked(&b[0], &c, &opts).unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        assert_eq!(w.edition, Ap242Edition::Fourth);
        let ex = scx_p21::parse(&w.into_parts().0.text).unwrap().exchange;
        let back = read(&ex, &ReadOptions::default());
        let table = &back.tables[0];
        let parent = back.entries(table).next().unwrap();
        assert_eq!(parent.name, "P");
        assert_eq!(parent.pieces.len(), 2);
        let piece = parent.pieces[1];
        let q = &back.plies[piece];
        assert_eq!(q.name, "Q");
        assert_areas(&ex, &back, q, 1);
        assert_eq!(back.instructions[0].ply, Some(piece));
    }
}

#[test]
fn a_duplicate_or_deleted_piece_target_never_selects_its_sibling() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = pieced(&b);
    c.plies[2].shapes[0].key = Some(Q);
    check_missing(&b[0], &c, &[UnreadKind::InstructionPly]);
    c.plies[2].shapes[0].key = None;
    c.plies.remove(1);
    c.plies[0].pieces = vec![1];
    check_missing(&b[0], &c, &[UnreadKind::InstructionPly]);
}

#[test]
fn a_piece_shared_by_two_parts_has_no_unique_area_formation() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = pieced(&b);
    c.tables.push(c.tables[0].clone());
    c.tables[1].part = 1;
    let mut assembly = parts(&b[0]);
    assembly.extend(parts(&b[1]));
    assembly[0].children.push(Child::new(1, Frame::WORLD));
    let write = |opts: &WriteOptions| checked_parts(&assembly, &c, opts);
    let cause = CompositeCause::InstructionPly { instruction: 0 };
    let w = write(&WriteOptions::default()).unwrap();
    assert_eq!(
        w.omitted,
        [(
            0,
            Omitted::Composite {
                record: Record::Instruction(0),
                cause: cause.clone(),
            }
        )]
    );
    assert_eq!(
        write(&strict()).unwrap_err(),
        WriteError::Composite { cause }
    );
}

fn two_areas() -> String {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    c.tables[0].sequences.reverse();
    c.instructions.push(Instruction {
        target: Some(Q),
        outline: Some(outline(SECOND_RECTANGLE)),
        frame: Some(SECOND_FRAME),
        ..Instruction::new(InstructionKind::NoSpliceArea, "second")
    });
    checked(&b[0], &c, &strict()).unwrap().into_parts().0.text
}

#[test]
fn two_areas_can_target_the_same_ply_shape() {
    assert_q(&two_areas(), ["Q", "P"], 2);
}

// The second kind is supplied by the fixture only, keeping every link as written.
fn with_overlap() -> String {
    let text = two_areas();
    let mixed = text.replace("NO_SPLICE_AREA('second'", "OVERLAP_SPLICE_AREA('second'");
    assert_ne!(mixed, text);
    mixed
}

#[test]
fn both_instructions_link_directly_to_the_same_representation() {
    let ex = scx_p21::parse(&with_overlap()).unwrap().exchange;
    let back = read(&ex, &ReadOptions::default());
    let q = back.plies.iter().find(|p| p.name == "Q").unwrap();
    // Independently of the reader's owner lookup, follow each instruction's direct
    // product definition shape link. The aspect of that shape locates the area.
    for (kind, name) in [
        ("NO_SPLICE_AREA", "keep whole"),
        ("OVERLAP_SPLICE_AREA", "second"),
    ] {
        let (id, d) = ex.instances().find(|(_, e)| e.has(kind)).unwrap();
        assert_eq!(d.params()[0].as_str(), Some(name));
        let shape = ex
            .instances()
            .find_map(|(i, e)| {
                let p = e.record("PRODUCT_DEFINITION_SHAPE")?;
                (p[2].as_ref_id() == Some(id)).then_some(i)
            })
            .unwrap();
        let targets: Vec<_> = ex
            .instances()
            .filter_map(|(_, e)| {
                let p = e.record("SHAPE_DEFINITION_REPRESENTATION")?;
                (p[0].as_ref_id() == Some(shape)).then(|| p[1].as_ref_id().unwrap())
            })
            .collect();
        assert_eq!(targets, [q.shapes[0].representation]);
    }
}

#[test]
fn an_overlap_area_on_q_is_not_a_second_owner() {
    assert_q(&with_overlap(), ["Q", "P"], 1);
}

#[test]
fn a_missing_target_keeps_the_other_area_and_its_original_input_index() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    c.instructions.insert(
        0,
        Instruction {
            id: "missing",
            target: None,
            ..c.instructions[0].clone()
        },
    );
    let w = checked(&b[0], &c, &WriteOptions::default()).unwrap();
    assert_eq!(
        w.omitted,
        [(
            0,
            Omitted::Composite {
                record: Record::Instruction(0),
                cause: CompositeCause::InstructionPly { instruction: 0 },
            }
        )]
    );
    assert!(
        w.needing
            .iter()
            .any(|n| n.element == Element::Instruction { instruction: 1 })
    );
    assert_q(&w.into_parts().0.text, ["P", "Q"], 1);
}

fn check_missing(b: &Brep, c: &Composite<'_>, reasons: &[UnreadKind]) {
    let w = checked(b, c, &WriteOptions::default()).unwrap();
    let missing: Vec<_> = w
        .omitted
        .iter()
        .map(|(part, record)| {
            assert_eq!(*part, 0);
            let Omitted::Composite {
                record: Record::Instruction(0),
                cause,
            } = record
            else {
                panic!("{record:?}")
            };
            cause.name()
        })
        .collect();
    assert_eq!(
        missing,
        reasons.iter().map(UnreadKind::name).collect::<Vec<_>>()
    );
    let text = w.into_parts().0.text;
    assert!(!text.contains("NO_SPLICE_AREA"));
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let back = read(&ex, &ReadOptions::default());
    assert_eq!(back.tables.len(), 1);
    assert_eq!(back.plies.len(), c.plies.len());
    assert_eq!(
        checked(b, c, &strict()).unwrap_err().name(),
        reasons[0].name()
    );
}

#[test]
fn every_missing_link_is_named_before_writing() {
    let b = [sheet(0.), sheet(0.125)];
    for mask in 1..8 {
        let mut c = plate(&b);
        let mut reasons = Vec::new();
        if mask & 1 != 0 {
            c.plies.pop();
            c.tables[0].sequences.pop();
            reasons.push(UnreadKind::InstructionPly);
        }
        if mask & 2 != 0 {
            c.instructions[0].outline = None;
            reasons.push(UnreadKind::InstructionOutline);
        }
        if mask & 4 != 0 {
            c.instructions[0].frame = None;
            reasons.push(UnreadKind::InstructionFrame);
        }
        check_missing(&b[0], &c, &reasons);
    }
}

#[test]
fn ambiguous_target_and_unwritable_location_leave_the_laminate_alone() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    c.plies[0].shapes[0].key = Some(Q);
    check_missing(&b[0], &c, &[UnreadKind::InstructionPly]);
    c.plies[0].shapes[0].key = None;
    let a = &mut c.instructions[0];
    a.outline.as_mut().unwrap().segments.clear();
    a.frame.as_mut().unwrap().ref_direction = FRAME.axis;
    check_missing(
        &b[0],
        &c,
        &[UnreadKind::InstructionOutline, UnreadKind::InstructionFrame],
    );
}

#[test]
fn edition_three_lists_the_area_separately_or_refuses() {
    let b = [sheet(0.), sheet(0.125)];
    let c = plate(&b);
    let opts = WriteOptions::default().in_edition(Ap242Edition::Third);
    let w = checked(&b[0], &c, &opts).unwrap();
    let cause = CompositeCause::Edition {
        first: Ap242Edition::Fourth,
    };
    let omitted = |record| {
        (
            0,
            Omitted::Composite {
                record,
                cause: cause.clone(),
            },
        )
    };
    assert_eq!(
        w.omitted,
        [omitted(Record::Table(0)), omitted(Record::Instruction(0))]
    );
    assert_eq!(w.edition, Ap242Edition::Third);
    assert!(!w.into_parts().0.text.contains("NO_SPLICE_AREA"));
    let err = checked(&b[0], &c, &opts.refusing_unwritable()).unwrap_err();
    assert_eq!(err, WriteError::Composite { cause });
}
