// Written for solidcorex. Apache-2.0.
//! Instructions for a region of a ply written, read and written again (issue 936), the no-splice
//! areas first: they are the same, and so is the file from then on, from millimetres and from inches, for a plate and for two plates in an assembly. Then the plies an
//! area can be on, and the outlines it can have.

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::Exchange;
use scx_p21::part42::geom::{Curve, Placement, Trim, TrimPreference};
use scx_step::composite::{
    Composites, InstructionKind, Outline, PlyKind, Region, Segment, Shape, TableKind, read,
};
use scx_step::write::composite::{
    Angle, Composite, Instruction, Ply, PlyShape, PlyShapeId, Record, Rosette, Sequence, Stock,
    Table,
};
use scx_step::write::{Body, Child, CompositeCause, Omitted, Part, WriteOptions, write_composite};
use scx_step::{ReadOptions, build_body, import, write};

use super::write::{UP, parts, sheet, strict};
use super::write_no_splice::{FRAME, Q, RECTANGLE, plate};

fn file(parts: &[Part<'_>], root: usize, c: &Composite<'_>) -> String {
    let doc = Document::default();
    let w = write_composite(parts, root, c, &strict(), &mut PlainCx::new().cx(&doc)).unwrap();
    w.into_parts().0.text
}

fn parsed(text: &str) -> (Exchange, Composites) {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let c = read(&ex, &ReadOptions::default());
    (ex, c)
}

/// All that `text` says of the layers, read, and written again beside the same parts.
fn again(parts: &[Part<'_>], root: usize, text: &str) -> String {
    let (ex, c) = parsed(text);
    assert!(c.unread.is_empty(), "{:?}", c.unread);
    let doc = Document::default();
    let bodies: Vec<Vec<Vec<Brep>>> = c
        .plies
        .iter()
        .map(|p| {
            let of = |s: &Shape| {
                let build = |b: &Arc<_>| {
                    let mut plain = PlainCx::new();
                    let made = build_body(&ex, b, &ReadOptions::default(), &mut plain.cx(&doc));
                    made.unwrap().body
                };
                s.bodies.iter().map(build).collect()
            };
            p.shapes.iter().map(of).collect()
        })
        .collect();
    // The parts with a table, in the order they were given.
    let mut owners: Vec<Option<u64>> = c.tables.iter().map(|t| t.part).collect();
    owners.sort_unstable();
    owners.dedup();
    let made = Composite {
        materials: c
            .materials
            .iter()
            .map(|m| Stock {
                id: &m.id,
                name: &m.name,
                category: &m.category,
                density: m.density,
            })
            .collect(),
        rosettes: c
            .rosettes
            .iter()
            .map(|r| Rosette {
                name: &r.name,
                basis: r.basis.clone(),
            })
            .collect(),
        plies: c
            .plies
            .iter()
            .zip(&bodies)
            .map(|(p, bodies)| Ply {
                material: p.material,
                thickness: p.thickness,
                angle: p.orientations.first().map(|o| Angle {
                    kind: o.kind,
                    radians: o.angle,
                    name: &o.name,
                    rosette: o.rosette.unwrap(),
                }),
                shapes: p
                    .shapes
                    .iter()
                    .zip(bodies)
                    .map(|(s, bodies)| PlyShape {
                        key: Some(PlyShapeId(s.representation)),
                        kind: s.kind,
                        manufacturing: s.manufacturing,
                        bodies: bodies.iter().collect(),
                        curves: s.curves.iter().map(|o| (**o).clone()).collect(),
                    })
                    .collect(),
                pieces: p.pieces.clone(),
                ..Ply::new(p.kind, &p.name)
            })
            .collect(),
        tables: c
            .tables
            .iter()
            .map(|t| Table {
                part: owners.iter().position(|o| *o == t.part).unwrap(),
                kind: t.kind,
                name: &t.name,
                description: &t.description,
                sequences: t
                    .sequences
                    .iter()
                    .map(|q| Sequence {
                        name: &q.name,
                        entries: q.entries.clone(),
                    })
                    .collect(),
                thickness: None,
                base: t
                    .base_surface
                    .as_ref()
                    .map(|b| ((*b.surface).clone(), b.side.unwrap())),
                rosettes: t.rosettes.clone(),
            })
            .collect(),
        instructions: c
            .instructions
            .iter()
            .map(|a| Instruction {
                target: Some(PlyShapeId(a.targets[0])),
                outline: a.outline.as_deref().cloned(),
                frame: a.frame.map(|f| f.1),
                point: a.point.map(|p| p.1),
                document: a.documents.first().map(|l| {
                    let d = l.document.as_ref().unwrap();
                    let (id, name, version) = (&*d.id, &*d.name, &*d.version);
                    write::composite::Document { id, name, version }
                }),
                ..Instruction::new(a.kind, &a.id)
            })
            .collect(),
    };
    file(parts, root, &made)
}

/// `text` written again has the same instructions on the same plies, to the bit, and written once more it
/// is the same file. The first two files differ in the bodies alone: the edges of the test's sheets
/// are lines with a vector of their own length, and read back they have one of length 1.
fn comes_back(parts: &[Part<'_>], root: usize, text: &str) {
    let second = again(parts, root, text);
    let areas = |text: &str| -> Vec<_> {
        let (_, c) = parsed(text);
        c.instructions
            .iter()
            .map(|a| {
                let ply = c.plies[a.ply.unwrap()].name.clone();
                let documents = a.documents.iter().map(|l| {
                    let d = l.document.as_ref().unwrap();
                    [d.id.clone(), d.name.clone(), d.version.clone()]
                });
                (
                    (a.id.clone(), a.kind, ply),
                    a.outline.as_ref().map(|o| o.segments.clone()),
                    a.frame.map(|f| f.1),
                    a.point.map(|p| p.1),
                    documents.collect::<Vec<_>>(),
                )
            })
            .collect()
    };
    assert!(!areas(text).is_empty());
    assert_eq!(areas(&second), areas(text));
    assert_eq!(again(parts, root, &second), second);
}

/// The area of `outline`, a polygon in a plane z = constant.
fn size(outline: &Outline) -> f64 {
    let Curve::Polyline(p) = &*outline.segments[0].curve else {
        panic!("{outline:?}")
    };
    let twice = |w: &[[f64; 3]]| w[0][0] * w[1][1] - w[1][0] * w[0][1];
    p.windows(2).map(twice).sum::<f64>() / 2.
}

fn polyline(points: &[[f64; 3]]) -> Outline {
    Outline {
        entity: 0,
        segments: vec![Segment {
            curve: Arc::new(Curve::Polyline(points.to_vec())),
            same_sense: true,
        }],
    }
}

/// `text`, a file in millimetres, with its lengths in inches.
fn in_inches(text: &str) -> String {
    let unit = text
        .lines()
        .find(|l| l.contains("LENGTH_UNIT()") && l.contains(".MILLI.,.METRE."))
        .unwrap();
    let (id, si) = unit.split_once('=').unwrap();
    let inch = format!(
        "#900001={si}\n\
         #900002=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
         #900003=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#900001);\n\
         {id}=(CONVERSION_BASED_UNIT('INCH',#900003)LENGTH_UNIT()NAMED_UNIT(#900002));"
    );
    let over = |line: &str, open: &str| {
        let (head, tail) = line.split_once(open).unwrap();
        let (numbers, rest) = tail.split_once(')').unwrap();
        let numbers: Vec<String> = numbers
            .split(',')
            .map(|n| format!("{:?}", n.parse::<f64>().unwrap() / 25.4))
            .collect();
        format!("{head}{open}{}){rest}", numbers.join(","))
    };
    let mut points = 0;
    let lines: Vec<String> = text
        .lines()
        .map(|l| {
            if l == unit {
                inch.clone()
            } else if l.contains("=CARTESIAN_POINT(") {
                points += 1;
                over(l, ",(")
            } else if l.contains("LENGTH_MEASURE(") {
                over(l, "LENGTH_MEASURE(")
            } else {
                l.to_owned()
            }
        })
        .collect();
    assert!(points > 0);
    lines.join("\n")
}

/// The same area on Q, 4 × 3 = 12 mm² with its frame at x = 80, within an ulp or two.
fn assert_area(c: &Composites, a: usize, ply: &str) {
    let a = &c.instructions[a];
    assert_eq!(c.plies[a.ply.unwrap()].name, ply);
    assert_eq!(a.id, "keep whole");
    assert!((size(a.outline.as_ref().unwrap()) - 12.).abs() < 1e-12);
    assert!((a.frame.unwrap().1.origin[0] - 80.).abs() < 1e-12);
}

#[test]
fn an_area_read_and_written_again_is_the_same() {
    let b = [sheet(0.), sheet(0.125)];
    let first = file(&parts(&b[0]), 0, &plate(&b));
    let (_, c) = parsed(&first);
    assert_area(&c, 0, "Q");
    comes_back(&parts(&b[0]), 0, &first);
}

#[test]
fn a_file_in_inches_is_read_and_written_with_the_same_area() {
    let b = [sheet(0.), sheet(0.125)];
    let parts = parts(&b[0]);
    let inches = in_inches(&file(&parts, 0, &plate(&b)));
    let (_, c) = parsed(&inches);
    assert_area(&c, 0, "Q");
    assert!((c.tables[0].thickness.unwrap() - 0.25).abs() < 1e-15);
    // Written in millimetres now, and from then on the same.
    let second = again(&parts, 0, &inches);
    let (_, c) = parsed(&second);
    assert_area(&c, 0, "Q");
    assert_eq!(again(&parts, 0, &second), second);
}

/// Every kind on Q, each with what its region needs, and two versions of one document on most.
fn all_kinds(b: &[Brep]) -> Composite<'_> {
    let mut c = plate(b);
    let of = |(i, &kind): (usize, &InstructionKind)| {
        let version = ["", "C", "D"][i % 3];
        let (id, name) = ("PS-17", "Layup rules");
        let document = write::composite::Document { id, name, version };
        let of = Instruction {
            target: Some(Q),
            document: (i % 3 > 0).then_some(document),
            ..Instruction::new(kind, kind.entity())
        };
        match kind.region() {
            Region::Area => Instruction {
                outline: Some(polyline(&RECTANGLE)),
                frame: Some(FRAME),
                ..of
            },
            Region::Line => Instruction {
                outline: Some(polyline(&[[1., 1., 0.], [5., 2., 0.3], [9., 4., 0.]])),
                ..of
            },
            Region::Point => Instruction {
                point: Some([4., 2., 0.1]),
                ..of
            },
        }
    };
    c.instructions = InstructionKind::ALL.iter().enumerate().map(of).collect();
    c
}

/// All kinds from millimetres and from inches, and where the part goes that is turned and far out in
/// an assembly: the numbers of an instruction are the part's.
#[test]
fn every_kind_read_and_written_again_is_the_same() {
    let b = [sheet(0.), sheet(0.125)];
    let c = all_kinds(&b);
    let place = Frame::new(
        Point3::new(2e5, -3e4, 7e3),
        Vec3::new(1., 2., 2.),
        Vec3::new(2., 1., -2.),
    )
    .unwrap();
    let mut parts = parts(&b[0]);
    parts.push(Part {
        name: "both",
        children: vec![Child::new(0, Frame::WORLD), Child::new(0, place)],
        ..Part::default()
    });
    let first = file(&parts, 1, &c);
    comes_back(&parts, 1, &first);
    let inches = in_inches(&first);
    let second = again(&parts, 1, &inches);
    assert_eq!(again(&parts, 1, &second), second);
    for text in [&first, &inches, &second] {
        let (ex, back) = parsed(text);
        assert_eq!((&back.unread[..], &back.faults[..]), (&[][..], &[][..]));
        assert_eq!(back.instructions.len(), InstructionKind::ALL.len());
        let tree = scx_step::read(&ex, &ReadOptions::default())
            .unwrap()
            .products;
        for (i, given) in back.instructions.iter().zip(&c.instructions) {
            assert_eq!((i.kind, &*i.id), (given.kind, given.id));
            assert_eq!(back.plies[i.ply.unwrap()].name, "Q");
            let Some((_, [x, y, z])) = i.point else {
                continue;
            };
            // Up 0.1 along (1, 2, 2) / 3, 4 along (2, 1, -2) / 3 and 2 along (-2, 2, -1) / 3.
            let far = [2e5 + 4.1 / 3., -3e4 + 8.2 / 3., 7e3 - 9.8 / 3.];
            for want in [[4., 2., 0.1], far] {
                let at =
                    |i: &scx_step::Instance| i.world.placed().unwrap().apply(Point3::new(x, y, z));
                let want = Point3::from_array(want);
                assert!(tree.instances.iter().any(|i| at(i).distance(want) < 1e-9));
            }
        }
    }
}

/// A frame with its axis the other way comes back so. It moves no outline, curve or point, and gives
/// the instruction no other ply.
#[test]
fn a_reversed_frame_moves_nothing() {
    let b = [sheet(0.), sheet(0.125)];
    let plain = all_kinds(&b);
    let mut c = plain.clone();
    let reversed = Placement {
        axis: Some([0., 0., -1.]),
        ..FRAME
    };
    for i in &mut c.instructions {
        i.frame = Some(reversed);
    }
    let [(_, plain), (_, back)] = [plain, c].map(|c| parsed(&file(&parts(&b[0]), 0, &c)));
    assert_eq!(back.instructions.len(), InstructionKind::ALL.len());
    for (i, was) in back.instructions.iter().zip(&plain.instructions) {
        assert_eq!(i.frame.unwrap().1, reversed);
        assert_eq!(back.plies[i.ply.unwrap()].name, "Q");
        assert_eq!(i.point.map(|p| p.1), was.point.map(|p| p.1));
        let segments = |o: &Option<Arc<Outline>>| o.as_ref().map(|o| o.segments.clone());
        assert_eq!(segments(&i.outline), segments(&was.outline));
    }
}

/// Two versions of a document are versions of one product, each with its instructions.
#[test]
fn two_versions_of_a_document_are_of_one_product() {
    let b = [sheet(0.), sheet(0.125)];
    let text = file(&parts(&b[0]), 0, &all_kinds(&b));
    assert_eq!(text.matches("PRODUCT('PS-17'").count(), 1);
    assert_eq!(text.matches("PRODUCT_DEFINITION_FORMATION('C'").count(), 1);
    assert_eq!(text.matches("PRODUCT_DEFINITION_FORMATION('D'").count(), 1);
    let (_, c) = parsed(&text);
    for (i, of) in c.instructions.iter().enumerate() {
        let versions = of
            .documents
            .iter()
            .map(|l| &*l.document.as_ref().unwrap().version);
        let want: &[&str] = [&[][..], &["C"], &["D"]][i % 3];
        assert_eq!(versions.collect::<Vec<_>>(), want);
    }
}

/// Two plates with a laminate each, one of them placed twice. Each area belongs to its own plate.
#[test]
fn two_plates_in_an_assembly_keep_their_own_areas() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    let more = plate(&b);
    for mut p in more.plies {
        p.name = if p.name == "Q" { "other Q" } else { "other P" };
        for s in &mut p.shapes {
            s.key = s.key.map(|_| PlyShapeId(58));
        }
        c.plies.push(p);
    }
    for mut t in more.tables {
        t.part = 1;
        t.name = "table 2";
        for e in t.sequences.iter_mut().flat_map(|q| &mut q.entries) {
            *e += 2;
        }
        c.tables.push(t);
    }
    // The areas in the other order than the parts.
    c.instructions.insert(
        0,
        Instruction {
            target: Some(PlyShapeId(58)),
            ..c.instructions[0].clone()
        },
    );
    let at = |x: f64, y: f64| Frame::new(Point3::new(x, y, 0.), Vec3::Z, Vec3::X).unwrap();
    let part = |name, body| Part {
        name,
        bodies: vec![Body::new(name, body)],
        ..Part::default()
    };
    let parts = [
        part("plate", &b[0]),
        part("other plate", &b[1]),
        Part {
            name: "both",
            children: vec![
                Child::new(0, at(0., 0.)),
                Child::new(0, at(80., 0.)),
                Child::new(1, at(0., 200.)),
            ],
            ..Part::default()
        },
    ];
    let first = file(&parts, 2, &c);
    for text in [&first, &in_inches(&first)] {
        let (ex, back) = parsed(text);
        assert_eq!(back.instructions.len(), 2);
        for (i, (ply, table)) in [("other Q", "table 2"), ("Q", "table 1")]
            .into_iter()
            .enumerate()
        {
            assert_area(&back, i, ply);
            // The area is a definition of the same version of the plate as its table.
            let area = ex.get(back.instructions[i].entity).unwrap();
            let of = back.tables.iter().find(|t| t.name == table).unwrap();
            let of = ex.get(of.entity).unwrap();
            assert_eq!(
                area.record("NO_SPLICE_AREA").unwrap()[2..],
                of.record("PLY_LAMINATE_TABLE").unwrap()[2..]
            );
        }
    }
    comes_back(&parts, 2, &first);
    // An import gives the assembly as it is without the areas: one is no part and no body.
    let imported = |text: &str| {
        let doc = Document::default();
        let ex = scx_p21::parse(text).unwrap().exchange;
        let i = import(&ex, &ReadOptions::default(), &mut PlainCx::new().cx(&doc)).unwrap();
        let tree = &i.read.products;
        [
            i.built.len(),
            i.layers.len(),
            i.unbuilt.len() + i.layers_unbuilt.len(),
            tree.parts.len(),
            tree.instances.len(),
            tree.placed.len(),
        ]
    };
    c.instructions.clear();
    let without = imported(&file(&parts, 2, &c));
    assert_eq!(imported(&first), without);
    assert_eq!(without[5], 3);
}

/// Figure 34 lists the shape of a ply and that of a piece of one.
#[test]
fn a_ply_of_pieces_and_a_piece_can_each_have_an_area() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    for (name, key) in [("Q1", 58), ("Q2", 59)] {
        let mut piece = c.plies[1].clone();
        piece.name = name;
        piece.shapes[0].key = Some(PlyShapeId(key));
        c.plies.push(piece);
    }
    c.plies[1].pieces = vec![2, 3];
    for key in [59, 58] {
        c.instructions.push(Instruction {
            target: Some(PlyShapeId(key)),
            ..c.instructions[0].clone()
        });
    }
    let first = file(&parts(&b[0]), 0, &c);
    let (_, back) = parsed(&first);
    assert_eq!(back.instructions.len(), 3);
    for (i, ply) in ["Q", "Q2", "Q1"].into_iter().enumerate() {
        assert_area(&back, i, ply);
    }
    comes_back(&parts(&b[0]), 0, &first);
}

/// What is left out of `c`, with its part.
fn left_out(b: &Brep, c: &Composite<'_>) -> Vec<(usize, Record, CompositeCause)> {
    let doc = Document::default();
    let parts = [
        Part {
            children: vec![Child::new(1, Frame::WORLD)],
            ..parts(b).remove(0)
        },
        Part {
            name: "second",
            ..parts(b).remove(0)
        },
    ];
    let w = write_composite(
        &parts,
        0,
        c,
        &WriteOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    w.omitted
        .iter()
        .map(|(part, o)| match o {
            Omitted::Composite { record, cause } => (*part, *record, cause.clone()),
            o => panic!("{o:?}"),
        })
        .collect()
}

/// A table left out takes its ply along: the area is listed with a cause of its own, and is not
/// given to the ply with the same key that is still written.
#[test]
fn an_area_whose_table_is_left_out_is_listed_after_it() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    c.tables[0].thickness = Some(1.);
    let of = |left: &[(usize, Record, CompositeCause)]| -> Vec<Record> {
        left.iter().map(|l| l.1).collect()
    };
    let left = left_out(&b[0], &c);
    assert_eq!(of(&left), [Record::Table(0), Record::Instruction(0)]);
    assert_eq!(left[0].2, CompositeCause::Mismatch { table: 0 });
    assert_eq!(left[1].2, CompositeCause::InstructionPly { instruction: 0 });
    // A second table, on P alone, which has the key of Q too.
    c.plies[0].shapes[0].key = Some(Q);
    let mut other = c.tables[0].clone();
    other.thickness = None;
    other.sequences.truncate(1);
    c.tables.push(other);
    let left = left_out(&b[0], &c);
    assert_eq!(of(&left), [Record::Table(0), Record::Instruction(0)]);
}

/// A ply, or a piece of one, in the tables of two parts: the area would be a definition of one of
/// them, and nothing says of which. It is left out in either order of the tables, and also where one
/// of them is left out: that says no more of the area's part.
#[test]
fn an_area_on_a_ply_of_two_parts_is_left_out() {
    let b = [sheet(0.), sheet(0.125)];
    let area = (
        0,
        Record::Instruction(0),
        CompositeCause::InstructionPly { instruction: 0 },
    );
    for piece in [false, true] {
        for owners in [[0, 1], [1, 0]] {
            for lost in [None, Some(0), Some(1)] {
                let mut c = plate(&b);
                if piece {
                    c.plies[0].pieces = vec![1];
                    c.tables[0].sequences.truncate(1);
                }
                c.tables.push(c.tables[0].clone());
                for (t, part) in c.tables.iter_mut().zip(owners) {
                    t.part = part;
                }
                let mut want = Vec::new();
                if let Some(table) = lost {
                    // A ply table states no thickness.
                    c.tables[table].thickness = Some(1.);
                    let cause = CompositeCause::Mismatch { table };
                    want.push((owners[table], Record::Table(table), cause));
                }
                want.push(area.clone());
                assert_eq!(left_out(&b[0], &c), want, "{piece} {owners:?} {lost:?}");
            }
        }
    }
}

/// Several tables of one part name one part: the area is written as long as one of them is.
#[test]
fn an_area_on_a_ply_in_two_tables_of_one_part_is_written() {
    let b = [sheet(0.), sheet(0.125)];
    for piece in [false, true] {
        for lost in [None, Some(0), Some(1)] {
            let mut c = plate(&b);
            if piece {
                c.plies[0].pieces = vec![1];
                c.tables[0].sequences.truncate(1);
            }
            c.tables.push(c.tables[0].clone());
            let mut want = Vec::new();
            if let Some(table) = lost {
                c.tables[table].thickness = Some(1.);
                let cause = CompositeCause::Mismatch { table };
                want.push((0, Record::Table(table), cause));
            }
            assert_eq!(left_out(&b[0], &c), want, "{piece} {lost:?}");
        }
    }
}

/// The practice does not say that the outline is closed or flat, or how many curves it is of: each
/// comes back as it is given.
#[test]
fn an_outline_comes_back_as_it_is_given() {
    let line = |a: [f64; 3], b: [f64; 3]| Arc::new(Curve::Polyline(vec![a, b]));
    let circle = Curve::Circle {
        position: UP,
        radius: 2.,
    };
    let half = Arc::new(Curve::Trimmed {
        basis: Arc::new(circle.clone()),
        trim_1: vec![Trim::Parameter(0.)],
        trim_2: vec![Trim::Parameter(std::f64::consts::PI)],
        sense: true,
        preference: TrimPreference::Parameter,
    });
    let of = |segments: Vec<(Arc<Curve>, bool)>| Outline {
        entity: 0,
        segments: segments
            .into_iter()
            .map(|(curve, same_sense)| Segment { curve, same_sense })
            .collect(),
    };
    let mut bent = RECTANGLE;
    bent[2][2] = 1.;
    let outlines = [
        of(vec![(Arc::new(circle), true)]),
        // A half circle, and the line back drawn the other way.
        of(vec![
            (half.clone(), true),
            (line([2., 0., 0.], [-2., 0., 0.]), false),
        ]),
        of(vec![(half, false)]),
        polyline(&bent),
        polyline(&RECTANGLE[..4]),
    ];
    let b = [sheet(0.), sheet(0.125)];
    let turned = Placement {
        axis: Some([0., -1., 0.]),
        ..FRAME
    };
    for outline in outlines {
        let mut c = plate(&b);
        c.instructions[0].outline = Some(outline.clone());
        c.instructions[0].frame = Some(turned);
        let first = file(&parts(&b[0]), 0, &c);
        let (_, back) = parsed(&first);
        let a = &back.instructions[0];
        assert_eq!(a.outline.as_ref().unwrap().segments, outline.segments);
        assert_eq!(a.frame.unwrap().1, turned);
        comes_back(&parts(&b[0]), 0, &first);
    }
}

/// The reader takes an area on a ply alone, so the writer leaves one on a core out.
#[test]
fn an_area_on_a_core_is_left_out() {
    let b = [sheet(0.), sheet(0.125)];
    let mut c = plate(&b);
    c.plies[1].kind = PlyKind::Core;
    c.tables[0].kind = TableKind::CompositeAssembly;
    let cause = CompositeCause::InstructionPly { instruction: 0 };
    assert_eq!(left_out(&b[0], &c), [(0, Record::Instruction(0), cause)]);
}
