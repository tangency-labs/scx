// Written for solidcorex. Apache-2.0.
//! The other edition 4 instructions for a region of a ply, written and read back (issue 936).
//! P and Q are alike, down to the sheet, so only the shape's key says whose an instruction is.

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document as Doc};
use scx_num::frame::Frame;
use scx_num::math::Point3;
use scx_num::vector3d::Vec3;
use scx_p21::part42::geom::{Curve, P3, Placement};
use scx_p21::protocol::Ap242Edition;
use scx_step::ReadOptions;
use scx_step::composite::{
    Composites, InstructionKind, Located, Outline, Region, Segment, UnreadKind, read,
};
use scx_step::write::composite::{Composite, Document, Instruction, PlyShapeId, Record};
use scx_step::write::{
    Child, CompositeCause, Element, Omitted, Part, WriteError, WriteOptions, Written,
    plan_composite, write_composite,
};

use super::write::{UP, four, parts, sheet, strict};

const Q: PlyShapeId = PlyShapeId(3);
const RECTANGLE: [P3; 5] = [
    [2., 1., 0.],
    [6., 1., 0.],
    [6., 4., 0.],
    [2., 4., 0.],
    [2., 1., 0.],
];
const GUIDE: [P3; 3] = [[1., 1., 0.], [5., 2., 0.], [9., 4., 0.]];
const DOCUMENT: Document<'_> = Document {
    id: "PS-17",
    name: "Layup rules",
    version: "C",
};

fn polyline(points: &[P3]) -> Outline {
    Outline {
        entity: 0,
        segments: vec![Segment {
            curve: Arc::new(Curve::Polyline(points.to_vec())),
            same_sense: true,
        }],
    }
}

/// An instruction on Q with what its kind is located by, and nothing more.
fn on_q(kind: InstructionKind) -> Instruction<'static> {
    let mut i = Instruction {
        target: Some(Q),
        ..Instruction::new(kind, kind.entity())
    };
    match kind.region() {
        Region::Area => {
            i.outline = Some(polyline(&RECTANGLE));
            i.frame = Some(UP);
        }
        Region::Line => i.outline = Some(polyline(&GUIDE)),
        Region::Point => i.point = Some([4., 2., 0.]),
    }
    i
}

/// P and Q, each 0.125 thick.
fn plate<'a>(b: &'a [Brep], instructions: Vec<Instruction<'static>>) -> Composite<'a> {
    let mut c = four(b);
    let mut q = c.plies[1].clone();
    q.name = "Q";
    let mut p = q.clone();
    p.name = "P";
    q.shapes[0].key = Some(Q);
    c.plies = vec![p, q];
    c.tables[0].sequences.truncate(2);
    c.instructions = instructions;
    c
}

pub(super) fn three() -> Vec<Instruction<'static>> {
    let kinds = [
        InstructionKind::NoSpliceArea,
        InstructionKind::GuideCurve,
        InstructionKind::StrategyPoint,
    ];
    kinds.map(on_q).to_vec()
}

fn sheets() -> [Brep; 2] {
    [sheet(0.), sheet(0.125)]
}

/// Planning sees the same, the first cause in strict mode included.
fn checked(
    parts: &[Part<'_>],
    root: usize,
    c: &Composite<'_>,
    opts: &WriteOptions,
) -> Result<Written, WriteError> {
    let doc = Doc::default();
    let plan = plan_composite(parts, root, c, opts, &mut PlainCx::new().cx(&doc));
    let out = write_composite(parts, root, c, opts, &mut PlainCx::new().cx(&doc));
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

fn back(text: &str) -> (scx_p21::Exchange, Composites) {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let c = read(&ex, &ReadOptions::default());
    (ex, c)
}

/// Every instruction is on the ply named Q, located, and nothing is left unread.
fn all_on_q(c: &Composites, count: usize) {
    assert_eq!(c.instructions.len(), count);
    for i in &c.instructions {
        assert_eq!(c.plies[i.ply.unwrap()].name, "Q", "{:?}", i.kind);
        assert_eq!(i.located, Located::Read);
    }
    assert_eq!((&c.unread[..], &c.faults[..]), (&[][..], &[][..]));
    assert_eq!(c.tables[0].thickness, Some(0.25));
}

fn point(c: &Composites) -> P3 {
    let of = c.instructions.iter().find_map(|i| i.point);
    of.unwrap().1
}

/// The plate at 0 and at 80 mm in an assembly: where its strategy point lies in each place.
fn placed(c: &Composite<'_>, b: &Brep) -> (Composites, Vec<P3>) {
    let mut assembly = parts(b);
    let at = |x| Frame::new(Point3::new(x, 0., 0.), Vec3::Z, Vec3::X).unwrap();
    assembly.push(Part {
        name: "assembly",
        children: vec![Child::new(0, at(0.)), Child::new(0, at(80.))],
        ..Part::default()
    });
    let w = checked(&assembly, 1, c, &strict()).unwrap();
    assert!(w.omitted.is_empty());
    assert_eq!(w.edition, Ap242Edition::Fourth);
    let (ex, c) = back(&w.into_parts().0.text);
    let tree = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .products;
    let part = c.tables[0].part.unwrap();
    let [x, y, z] = point(&c);
    let mut found: Vec<P3> = tree
        .instances
        .iter()
        .filter(|i| tree.parts[i.part].definition == part)
        .map(|i| {
            let p = i.world.placed().unwrap().apply(Point3::new(x, y, z));
            [p.x, p.y, p.z]
        })
        .collect();
    found.sort_by(|a, b| a[0].total_cmp(&b[0]));
    (c, found)
}

#[test]
fn the_three_stay_on_q_wherever_the_plate_and_its_plies_are() {
    let b = sheets();
    let mut c = plate(&b, three());
    let (read, places) = placed(&c, &b[0]);
    all_on_q(&read, 3);
    assert_eq!(places, [[4., 2., 0.], [84., 2., 0.]]);

    // Move the point, and swap P and Q in the layup and in the list.
    c.instructions[2].point = Some([5., 2., 0.]);
    c.tables[0].sequences.reverse();
    for _ in 0..2 {
        let (read, places) = placed(&c, &b[0]);
        all_on_q(&read, 3);
        assert_eq!(point(&read), [5., 2., 0.]);
        assert_eq!(places, [[5., 2., 0.], [85., 2., 0.]]);
        c.plies.swap(0, 1);
    }
}

#[test]
fn without_q_each_of_the_three_is_left_out_and_none_goes_to_p() {
    let b = sheets();
    let mut c = plate(&b, three());
    c.plies.pop();
    c.tables[0].sequences.pop();
    let w = checked(&parts(&b[0]), 0, &c, &WriteOptions::default()).unwrap();
    let expected: Vec<_> = (0..3)
        .map(|instruction| {
            let record = Record::Instruction(instruction);
            let cause = CompositeCause::InstructionPly { instruction };
            (0, Omitted::Composite { record, cause })
        })
        .collect();
    assert_eq!(w.omitted, expected);
    let (_, read) = back(&w.into_parts().0.text);
    assert_eq!(read.plies.len(), 1);
    assert_eq!(read.plies[0].name, "P");
    assert!(read.instructions.is_empty());
    assert_eq!(
        checked(&parts(&b[0]), 0, &c, &strict()).unwrap_err(),
        CompositeCause::InstructionPly { instruction: 0 }.into()
    );
}

#[test]
fn edition_three_lists_each_and_strict_refuses() {
    let b = sheets();
    let c = plate(&b, three());
    let opts = WriteOptions::default().in_edition(Ap242Edition::Third);
    let w = checked(&parts(&b[0]), 0, &c, &opts).unwrap();
    let cause = CompositeCause::Edition {
        first: Ap242Edition::Fourth,
    };
    let records = [
        Record::Table(0),
        Record::Instruction(0),
        Record::Instruction(1),
        Record::Instruction(2),
    ];
    let expected = records.map(|record| {
        let cause = cause.clone();
        (0, Omitted::Composite { record, cause })
    });
    assert_eq!(w.omitted, expected);
    let text = w.into_parts().0.text;
    for i in &c.instructions {
        assert!(!text.contains(i.kind.entity()));
    }
    let err = checked(&parts(&b[0]), 0, &c, &opts.refusing_unwritable()).unwrap_err();
    assert_eq!(err, WriteError::Composite { cause });
}

#[test]
fn every_kind_comes_back_as_itself() {
    let b = sheets();
    let c = plate(&b, InstructionKind::ALL.map(on_q).to_vec());
    let w = checked(&parts(&b[0]), 0, &c, &strict()).unwrap();
    for instruction in 0..c.instructions.len() {
        let element = Element::Instruction { instruction };
        assert!(w.needing.iter().any(|n| n.element == element));
    }
    let (ex, read) = back(&w.into_parts().0.text);
    all_on_q(&read, InstructionKind::ALL.len());
    for (i, given) in read.instructions.iter().zip(&c.instructions) {
        assert_eq!(i.kind, given.kind);
        let own = ex.get(i.entity).unwrap().record(given.id).unwrap();
        assert_eq!(own[0].as_str(), Some(given.id));
        assert_eq!(i.frame.map(|f| f.1), given.frame);
        assert_eq!(i.point.map(|p| p.1), given.point);
        let curve = |o: &Outline| Arc::clone(&o.segments[0].curve);
        assert_eq!(
            i.outline.as_deref().map(curve),
            given.outline.as_ref().map(curve)
        );
        assert!(i.documents.is_empty());
    }
}

/// A frame beside the point is written too: nothing given is lost without a word.
#[test]
fn a_frame_beside_the_curve_or_the_point_comes_back() {
    let b = sheets();
    let frame = Placement {
        origin: [80., 0., 0.],
        ..UP
    };
    for kind in [InstructionKind::GuideCurve, InstructionKind::CoreSample] {
        let mut i = on_q(kind);
        i.frame = Some(frame);
        let c = plate(&b, vec![i]);
        let w = checked(&parts(&b[0]), 0, &c, &strict()).unwrap();
        let (_, read) = back(&w.into_parts().0.text);
        all_on_q(&read, 1);
        assert_eq!(read.instructions[0].frame.unwrap().1, frame);
    }
}

#[test]
fn what_its_kind_needs_is_missing_or_does_not_write() {
    let b = sheets();
    let nowhere = Some([f64::NAN, 0., 0.]);
    let flat = Placement {
        ref_direction: UP.axis,
        ..UP
    };
    for kind in InstructionKind::ALL {
        let mut bare = on_q(kind);
        (bare.outline, bare.frame, bare.point) = (None, None, None);
        let mut broken = on_q(kind);
        broken.outline = Some(polyline(&[]));
        broken.outline.as_mut().unwrap().segments.clear();
        (broken.frame, broken.point) = (Some(flat), nowhere);
        let needed: &[UnreadKind] = match kind.region() {
            Region::Area => &[UnreadKind::InstructionOutline, UnreadKind::InstructionFrame],
            Region::Line => &[UnreadKind::InstructionOutline],
            Region::Point => &[UnreadKind::InstructionPoint],
        };
        let all = [
            UnreadKind::InstructionOutline,
            UnreadKind::InstructionFrame,
            UnreadKind::InstructionPoint,
        ];
        for (i, reasons) in [(bare, needed), (broken, &all[..])] {
            // The point beside it is written all the same, under its own index.
            let c = plate(&b, vec![i, on_q(InstructionKind::StrategyPoint)]);
            let w = checked(&parts(&b[0]), 0, &c, &WriteOptions::default()).unwrap();
            let names: Vec<_> = w
                .omitted
                .iter()
                .map(|(_, o)| match o {
                    Omitted::Composite {
                        record: Record::Instruction(0),
                        cause,
                    } => cause.name(),
                    other => panic!("{other:?}"),
                })
                .collect();
            let expected: Vec<_> = reasons.iter().map(UnreadKind::name).collect();
            assert_eq!(names, expected, "{kind:?}");
            let (_, read) = back(&w.into_parts().0.text);
            all_on_q(&read, 1);
            assert_eq!(point(&read), [4., 2., 0.]);
            assert_eq!(
                checked(&parts(&b[0]), 0, &c, &strict()).unwrap_err().name(),
                expected[0]
            );
        }
    }
}

/// The document's id goes out and comes back. Two instructions with one document share its
/// product, one without has none, and the assembly has no part more for it.
#[test]
fn a_document_comes_back_with_its_instructions_alone() {
    let b = sheets();
    let mut given = three();
    let bare = plate(&b, given.clone());
    given[1].document = Some(DOCUMENT);
    given[2].document = Some(DOCUMENT);
    given.push(Instruction {
        document: Some(DOCUMENT),
        ..on_q(InstructionKind::StrategyPoint)
    });
    let with = plate(&b, given);
    let write = |c| {
        let w = checked(&parts(&b[0]), 0, c, &strict()).unwrap();
        w.into_parts().0.text
    };
    let (ex, read) = back(&write(&with));
    all_on_q(&read, 4);
    assert!(read.instructions[0].documents.is_empty());
    let mut products = Vec::new();
    for i in &read.instructions[1..] {
        let [link] = &i.documents[..] else {
            panic!("{:?}", i.documents)
        };
        let d = link.document.as_ref().unwrap();
        assert_eq!(
            (&*d.id, &*d.name, &*d.version),
            ("PS-17", "Layup rules", "C")
        );
        let own = format!("{}_LLAI_SPECIFICATION", i.kind.entity());
        assert!(ex.get(d.definition).unwrap().has(&own));
        products.push(d.product);
    }
    products.dedup();
    assert_eq!(products.len(), 1);

    let tree = |ex| {
        let read = scx_step::read(ex, &ReadOptions::default()).unwrap();
        let parts = read.products.parts;
        parts.into_iter().map(|p| p.name).collect::<Vec<_>>()
    };
    assert_eq!(tree(&ex), tree(&back(&write(&bare)).0));
}
