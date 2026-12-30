// Written for solidcorex. Apache-2.0.
//! Writing: what is read back is what was written, and what cannot be is refused.

use std::fmt::Write as _;
use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::frame::Frame;
use scx_p21::Exchange;
use scx_p21::part42::geom::{Curve, Placement, Surface, Vector};
use scx_p21::protocol::Ap242Edition;
use scx_step::composite::validation::{Outcome, Quantity, areas, compare};
use scx_step::composite::{
    Basis, Composites, OrientationKind, Outline, PlyKind, Segment, ShapeKind, TableKind, read,
};
use scx_step::write::composite::{
    Angle, Composite, Ply, PlyShape, Record, Rosette, Sequence, Stock, Table,
};
use scx_step::write::{
    Body, Child, CompositeCause, Element, Need, Omitted, Part, WriteError, WriteOptions,
    plan_composite, write, write_composite,
};
use scx_step::{ReadOptions, build_body, import};

use super::file::{FOUR, File, Layer, plate};

/// A sheet of 200 × 100 mm at height `z`.
pub(super) fn sheet(z: f64) -> Brep {
    let mut f = File::new();
    let model = f.sheet([200.0, 100.0], z);
    let (_, d) = f.product("sheet", "part");
    let rep = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#4)"
    ));
    f.shape(d, rep);
    let doc = Document::default();
    let ex = f.exchange();
    let mut built = import(&ex, &ReadOptions::default(), &mut PlainCx::new().cx(&doc)).unwrap();
    built.built.remove(0).body
}

/// A block of 200 × 100 × 10 mm.
fn block() -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let made = scx_make::block(
        &Frame::WORLD,
        [200.0, 100.0, 10.0].map(scx_num::units::Length::from_mm),
        &mut plain.cx(&doc),
    );
    made.unwrap().body
}

pub(super) const UP: Placement = Placement {
    origin: [0.0; 3],
    axis: Some([0.0, 0.0, 1.0]),
    ref_direction: Some([1.0, 0.0, 0.0]),
};

pub(super) fn laid(b: &Brep) -> PlyShape<'_> {
    PlyShape {
        key: None,
        kind: ShapeKind::Laid,
        manufacturing: false,
        bodies: vec![b],
        curves: Vec::new(),
    }
}

/// The four plies of the issue, each on its own sheet, for part 0.
pub(super) fn four(sheets: &[Brep]) -> Composite<'_> {
    let angles = [(0.0_f64, "0"), (45.0, "45"), (-45.0, "-45"), (90.0, "90")];
    let names = ["P1", "P2", "P3", "P4"];
    let plies = sheets
        .iter()
        .zip(angles)
        .zip(names)
        .map(|((b, (degrees, name)), ply)| Ply {
            material: Some(0),
            thickness: Some(0.125),
            angle: Some(Angle {
                kind: OrientationKind::default(),
                radians: degrees.to_radians(),
                name,
                rosette: 0,
            }),
            shapes: vec![laid(b)],
            ..Ply::new(PlyKind::Ply, ply)
        })
        .collect();
    Composite {
        no_splice_areas: Vec::new(),
        materials: vec![Stock {
            id: "M1",
            name: "carbon tape",
            category: "filament_assembly",
            density: Some(1.6),
        }],
        rosettes: vec![Rosette {
            name: "main",
            basis: Basis::Placement(UP),
        }],
        plies,
        tables: vec![Table {
            part: 0,
            kind: TableKind::Ply,
            name: "table 1",
            description: "",
            sequences: (0..4)
                .map(|i| Sequence {
                    name: ["S1", "S2", "S3", "S4"][i],
                    entries: vec![i],
                })
                .collect(),
            thickness: None,
            base: Some((Surface::Plane { position: UP }, [0.0, 0.0, 1.0])),
            rosettes: vec![0],
        }],
    }
}

pub(super) fn sheets() -> Vec<Brep> {
    (0..4).map(|i| sheet(0.125 * f64::from(i))).collect()
}

/// Whatever does not write refuses the file: these tests are to see all of it written.
pub(super) fn strict() -> WriteOptions {
    WriteOptions::default().refusing_unwritable()
}

/// One part, `plate`, with the body `b`.
pub(super) fn parts(b: &Brep) -> Vec<Part<'_>> {
    vec![Part {
        name: "plate",
        bodies: vec![Body::new("plate", b)],
        ..Part::default()
    }]
}

pub(super) fn written(
    parts: &[Part<'_>],
    c: &Composite<'_>,
    opts: &WriteOptions,
) -> Result<Exchange, WriteError> {
    let doc = Document::default();
    let w = write_composite(parts, 0, c, opts, &mut PlainCx::new().cx(&doc))?;
    let text = w.into_parts().0.text;
    Ok(scx_p21::parse(&text).unwrap().exchange)
}

fn cause(c: &Composite<'_>) -> CompositeCause {
    let b = sheet(0.0);
    match written(&parts(&b), c, &strict()) {
        Err(WriteError::Composite { cause }) => cause,
        other => panic!("{other:?}"),
    }
}

pub(super) fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// Every value the file states of its layers is what is read of them.
pub(super) fn all_match(ex: &Exchange, c: &Composites) -> usize {
    let doc = Document::default();
    let measured = areas(
        ex,
        c,
        &ReadOptions::default(),
        RelAccuracy::new(1e-6).unwrap(),
        &mut PlainCx::new().cx(&doc),
    );
    let answers = compare(ex, c, &measured);
    for a in &answers {
        assert_eq!(a.outcome, Outcome::Matches, "{a}");
    }
    answers.len()
}

#[test]
fn four_plies_come_back() {
    let sheets = sheets();
    let b = sheet(0.0);
    let ex = written(&parts(&b), &four(&sheets), &strict()).unwrap();
    let c = read(&ex, &ReadOptions::default());
    assert_eq!((&c.unread[..], &c.faults[..]), (&[][..], &[][..]));
    let t = &c.tables[0];
    assert_eq!((t.kind, t.name.as_str()), (TableKind::Ply, "table 1"));
    assert_eq!(t.sequences.len(), 4);
    assert!(near(t.thickness.unwrap(), 0.5));
    let base = t.base_surface.as_ref().unwrap();
    assert_eq!(base.side, Some([0.0, 0.0, 1.0]));
    let of: Vec<_> = c
        .entries(t)
        .map(|p| {
            let o = c.orientation(t, p).unwrap();
            (p.name.as_str(), o.name.as_str(), o.angle, p.thickness)
        })
        .collect();
    let degrees = |d: f64| d.to_radians();
    assert_eq!(
        of,
        [
            ("P1", "0", 0.0, Some(0.125)),
            ("P2", "45", degrees(45.0), Some(0.125)),
            ("P3", "-45", degrees(-45.0), Some(0.125)),
            ("P4", "90", degrees(90.0), Some(0.125)),
        ]
    );
    let m = &c.materials[0];
    assert_eq!(
        (m.id.as_str(), m.name.as_str(), m.category.as_str()),
        ("M1", "carbon tape", "filament_assembly")
    );
    assert!(near(m.density.unwrap(), 1.6));
    assert_eq!(c.rosettes[0].name, "main");
    // Eight values of the part, six of the table, one of each sequence.
    assert_eq!(all_match(&ex, &c), 8 + 6 + 4);
    let area = compare(&ex, &c, &std::collections::BTreeMap::new());
    assert!(area.iter().any(|a| a.quantity == Quantity::PlyArea));
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!((read.products.parts.len(), read.bodies.len()), (1, 1));
    // The practice's identification, and the edition it is for.
    let said = ex.header.file_description().unwrap().description;
    assert_eq!(
        said,
        ["CAx-IF Rec.Pracs.---Composite Materials---4.4---2025-12-03"]
    );
    assert!(ex.header.schemas()[0].contains("10303 442 7 1 4"));
}

/// The three relationships have the same endpoints and measure in the source files.
/// A change to another ply must not turn a laid or draped angle into the general one.
#[test]
fn ply_angle_kinds_come_back_with_their_basis() {
    assert_eq!(OrientationKind::default(), OrientationKind::Unspecified);
    let sheets = sheets();
    let b = sheet(0.0);
    let mut parts = parts(&b);
    parts.push(Part {
        name: "wing",
        children: vec![Child::new(0, Frame::WORLD.turned(0.5).unwrap())],
        ..Part::default()
    });
    let source = plate("PLY_LAMINATE", &FOUR, 30.0).file.whole();
    for (record, kind) in [
        ("PLY_ORIENTATION_ANGLE", OrientationKind::Unspecified),
        ("LAID_ORIENTATION_ANGLE", OrientationKind::Laid),
        ("DRAPED_ORIENTATION_ANGLE", OrientationKind::Draped),
    ] {
        let text = source.replace("PLY_ORIENTATION_ANGLE", record);
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let before = read(&ex, &ReadOptions::default());
        let mut c = four(&sheets);
        c.rosettes[0].basis = before.rosettes[0].basis.clone();
        for (ply, from) in c.plies.iter_mut().zip(before.entries(&before.tables[0])) {
            let o = before.orientation(&before.tables[0], from).unwrap();
            assert_eq!(o.kind, kind);
            ply.angle = Some(Angle {
                kind: o.kind,
                radians: o.angle,
                name: &o.name,
                rosette: o.rosette.unwrap(),
            });
        }
        c.plies[3].name = "edited";
        let doc = Document::default();
        let opts = strict().in_edition(Ap242Edition::Fourth);
        let w = write_composite(&parts, 1, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        let text = w.into_parts().0.text;
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let back = read(&ex, &ReadOptions::default());
        assert_eq!(back.unread, []);
        let t = &back.tables[0];
        assert_eq!(back.entries(t).last().unwrap().name, "edited");
        let ply = back.entries(t).nth(1).unwrap();
        let o = back.orientation(t, ply).unwrap();
        assert_eq!(o.kind, kind);
        assert!(near(o.angle, 45_f64.to_radians()));
        let basis = &back.rosettes[o.rosette.unwrap()];
        assert_eq!(basis.basis, before.rosettes[0].basis);
        // Check the relationship itself, independently of how the reader names its kind.
        assert!(
            ex.instances()
                .any(|(_, e)| e.record(record).is_some_and(|p| {
                    p[2].as_ref_id() == Some(basis.entity) && p[3].as_ref_id() == Some(o.entity)
                }))
        );
    }
}

/// One angle stated on one basis as two kinds, or as a kind on no basis beside it, is still one
/// angle: the fibres run where they did, and the values the file states of its layers hold.
#[test]
fn a_second_kind_of_one_angle_changes_neither_fibres_nor_counts() {
    let sheets = sheets();
    let b = sheet(0.0);
    let ex = written(&parts(&b), &four(&sheets), &strict()).unwrap();
    let plain = read(&ex, &ReadOptions::default());
    let fibres = |c: &Composites| -> Vec<_> {
        let t = &c.tables[0];
        c.entries(t).map(|p| c.fibre(t, p)).collect()
    };
    assert!(fibres(&plain).iter().all(Option::is_some));
    let links: Vec<_> = plain
        .entries(&plain.tables[0])
        .map(|p| {
            let o = &p.orientations[0];
            (plain.rosettes[o.rosette.unwrap()].entity, o.entity)
        })
        .collect();
    let base = scx_p21::write(&ex).unwrap();
    for (record, kinds, one) in [
        (
            "LAID_ORIENTATION_ANGLE('','',#B,#A)",
            &[OrientationKind::Laid][..],
            false,
        ),
        (
            "DRAPED_ORIENTATION_ANGLE('','',$,#A)",
            &[OrientationKind::Draped],
            true,
        ),
        (
            "(DRAPED_ORIENTATION_ANGLE()LAID_ORIENTATION_ANGLE()PLY_ORIENTATION_ANGLE()\
             REPRESENTATION_RELATIONSHIP('','',#B,#A))",
            &[OrientationKind::Laid, OrientationKind::Draped],
            false,
        ),
    ] {
        let mut more = String::new();
        for (k, (basis, angle)) in links.iter().enumerate() {
            let record = record
                .replace("#B", &format!("#{basis}"))
                .replace("#A", &format!("#{angle}"));
            writeln!(more, "#{}={record};", 900_000 + k).unwrap();
        }
        let end = base.rfind("ENDSEC;").unwrap();
        let text = format!("{}{more}{}", &base[..end], &base[end..]);
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let c = read(&ex, &ReadOptions::default());
        assert_eq!(fibres(&c), fibres(&plain), "{record}");
        assert_eq!(all_match(&ex, &c), 8 + 6 + 4);
        let t = &c.tables[0];
        for p in c.entries(t) {
            let read: Vec<_> = p.orientations.iter().map(|o| o.kind).collect();
            assert_eq!(read[0], OrientationKind::Unspecified);
            assert_eq!(&read[1..], kinds);
            let o = c.orientation(t, p);
            assert_eq!(o.is_some(), one, "{record}");
            assert!(o.is_none_or(|o| o.rosette.is_some()));
        }
    }
}

/// An earlier edition does not hold layers: asked for by name it is written without them, each
/// table listed, or refused where nothing may be left out.
#[test]
fn an_earlier_edition_has_no_layers() {
    let sheets = sheets();
    let b = sheet(0.0);
    let mut c = four(&sheets);
    c.plies[1].angle.as_mut().unwrap().kind = OrientationKind::Laid;
    c.plies[2].angle.as_mut().unwrap().kind = OrientationKind::Draped;
    let doc = Document::default();
    for asked in [
        Ap242Edition::First,
        Ap242Edition::Second,
        Ap242Edition::Third,
    ] {
        let cause = CompositeCause::Edition {
            first: Ap242Edition::Fourth,
        };
        let opts = WriteOptions::default().in_edition(asked);
        let plan = plan_composite(&parts(&b), 0, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        let w = write_composite(&parts(&b), 0, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_eq!((w.edition, &w.needing[..]), (asked, &[][..]));
        assert_eq!(plan.omitted, w.omitted);
        let omitted = Omitted::Composite {
            record: Record::Table(0),
            cause: cause.clone(),
        };
        assert_eq!(w.omitted, [(0, omitted)]);
        // Byte for byte the file of the part alone.
        let plain = write(&parts(&b), 0, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_eq!(w.into_parts().0.text, plain.into_parts().0.text);

        let strict = opts.refusing_unwritable();
        let e = written(&parts(&b), &c, &strict).unwrap_err();
        let planned = plan_composite(&parts(&b), 0, &c, &strict, &mut PlainCx::new().cx(&doc));
        assert_eq!(planned.unwrap_err(), e);
        assert_eq!(e, WriteError::Composite { cause });
        assert_eq!(e.name(), "step_composite_edition");
        let line = e.one_line().to_string();
        assert!(line.contains("needs edition 4 of AP242"), "{line}");
    }
}

/// With no edition named the file is in the fourth, for the tables alone.
#[test]
fn layers_take_the_file_to_edition_4() {
    let sheets = sheets();
    let b = sheet(0.0);
    let c = four(&sheets);
    let doc = Document::default();
    let opts = WriteOptions::default();
    let w = write_composite(&parts(&b), 0, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let need = Need {
        element: Element::Table { table: 0 },
        first: Ap242Edition::Fourth,
    };
    assert_eq!(
        (w.edition, &w.needing[..]),
        (Ap242Edition::Fourth, &[need][..])
    );
    assert_eq!(w.omitted, []);
    let plan = plan_composite(&parts(&b), 0, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(
        (plan.edition, plan.needing, plan.omitted),
        (w.edition, w.needing.clone(), vec![])
    );
}

/// With no layers the file is the one [`write`] gives, in any edition.
#[test]
fn no_layers_change_nothing() {
    let b = sheet(0.0);
    let doc = Document::default();
    let opts = WriteOptions::default();
    let text = |w: scx_step::write::Written| w.into_parts().0.text;
    let plain = write(&parts(&b), 0, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let none = Composite::default();
    let with = write_composite(&parts(&b), 0, &none, &opts, &mut PlainCx::new().cx(&doc));
    assert_eq!(text(plain), text(with.unwrap()));
}

/// Four bases, a core drawn as a solid, a laminate as a layer, two zones that share plies, and
/// a ply of pieces.
#[test]
fn a_composite_assembly_with_everything() {
    let (skin, ply_sheet, core) = (sheet(0.0), sheet(0.0), block());
    let line = |to: [f64; 3]| Curve::Polyline(vec![[0.0; 3], to]);
    let along = |curve: Curve, same_sense| Segment {
        curve: Arc::new(curve),
        same_sense,
    };
    let outline = |segments| Outline {
        entity: 0,
        segments,
    };
    let guide = outline(vec![
        along(line([10.0, 0.0, 0.0]), false),
        along(line([0.0, 10.0, 0.0]), true),
    ]);
    let axis = Curve::Line {
        origin: [5.0, 0.0, 0.0],
        vector: Vector {
            orientation: [0.0, 0.0, 1.0],
            magnitude: 1.0,
            scale: [1.0; 3],
        },
    };
    let bases = [
        Basis::Placement(UP),
        Basis::Curve {
            curve: Arc::new(guide.clone()),
            offset: 0.25,
            reverse: true,
        },
        Basis::Cylinder(Arc::new(outline(vec![along(axis, true)]))),
        Basis::Radial(UP),
    ];
    let at = |rosette, radians| {
        Some(Angle {
            kind: OrientationKind::default(),
            radians,
            name: "",
            rosette,
        })
    };
    let ply = |name, rosette, radians| Ply {
        material: Some(0),
        thickness: Some(0.125),
        angle: at(rosette, radians),
        shapes: vec![
            laid(&ply_sheet),
            PlyShape {
                key: None,
                kind: ShapeKind::OuterEdge,
                manufacturing: false,
                bodies: Vec::new(),
                curves: vec![guide.clone()],
            },
        ],
        ..Ply::new(PlyKind::Ply, name)
    };
    let seq = |name, entries| Sequence { name, entries };
    let table = |part, kind, description, sequences| Table {
        part,
        kind,
        name: "t",
        description,
        sequences,
        thickness: None,
        base: None,
        rosettes: Vec::new(),
    };
    let zone = |name, plies: &[usize]| {
        let q = plies.iter().map(|&p| seq("", vec![p])).collect();
        table(0, TableKind::Thickness, name, q)
    };
    let mut c = Composite {
        no_splice_areas: Vec::new(),
        materials: vec![
            Stock {
                name: "tape",
                category: "filament_assembly",
                ..Stock::default()
            },
            Stock {
                name: "foam",
                category: "stock_core",
                ..Stock::default()
            },
        ],
        rosettes: bases
            .iter()
            .map(|b| Rosette {
                name: "",
                basis: b.clone(),
            })
            .collect(),
        plies: vec![
            ply("A", 1, 0.5),
            Ply {
                material: Some(1),
                thickness: Some(10.0),
                shapes: vec![laid(&core)],
                ..Ply::new(PlyKind::Core, "core")
            },
            Ply {
                pieces: vec![4, 5],
                ..ply("B", 2, 0.5)
            },
            Ply {
                part: Some(1),
                ..Ply::new(PlyKind::Laminate, "")
            },
            Ply::new(PlyKind::Ply, "B1"),
            Ply::new(PlyKind::Ply, "B2"),
            ply("S", 3, 0.0),
        ],
        tables: vec![
            table(
                0,
                TableKind::CompositeAssembly,
                "",
                vec![
                    seq("1", vec![0]),
                    seq("2", vec![1]),
                    seq("3", vec![2]),
                    seq("4", vec![3]),
                ],
            ),
            table(1, TableKind::Ply, "", vec![seq("1", vec![6])]),
            zone("Zone 1", &[0, 1, 2]),
            zone("Zone 2", &[0, 2]),
        ],
    };
    // No ply's angle names the first basis: the table does.
    c.tables[0].rosettes = vec![0];
    let parts = vec![
        Part {
            name: "panel",
            bodies: vec![Body::new("panel", &skin)],
            ..Part::default()
        },
        Part {
            name: "skin",
            ..Part::default()
        },
    ];
    let ex = written(&parts, &c, &strict()).unwrap();
    let back = read(&ex, &ReadOptions::default());
    assert_eq!((&back.unread[..], &back.faults[..]), (&[][..], &[][..]));
    let names = |t: usize| -> Vec<&str> {
        let t = &back.tables[t];
        back.entries(t).map(|p| p.name.as_str()).collect()
    };
    assert_eq!(names(0), ["A", "core", "B", "skin"]);
    assert_eq!(names(1), ["S"]);
    assert_eq!(names(2), ["A", "core", "B"]);
    assert_eq!(names(3), ["A", "B"]);
    let thick: Vec<f64> = back.tables.iter().filter_map(|t| t.thickness).collect();
    for (got, want) in thick.iter().zip([10.375, 0.125, 10.25, 0.25]) {
        assert!(near(*got, want), "{thick:?}");
    }
    assert_eq!(thick.len(), 4);
    for (r, b) in back.rosettes.iter().zip(&bases) {
        let (Basis::Curve { curve: a, .. }, Basis::Curve { curve: b, .. }) = (&r.basis, b) else {
            continue;
        };
        assert_eq!(a.segments, b.segments);
    }
    let shape = |b: &Basis| match b {
        Basis::Placement(p) => format!("placement {p:?}"),
        Basis::Radial(p) => format!("radial {p:?}"),
        Basis::Curve {
            curve,
            offset,
            reverse,
        } => format!("curve {:?} {offset} {reverse}", curve.segments),
        Basis::Cylinder(c) => format!("cylinder {:?}", c.segments),
        other => format!("{other:?}"),
    };
    let got: Vec<_> = back.rosettes.iter().map(|r| shape(&r.basis)).collect();
    let mut want: Vec<_> = bases.iter().map(shape).collect();
    let mut sorted = got.clone();
    want.sort();
    sorted.sort();
    assert_eq!(sorted, want);
    let b = back.plies.iter().find(|p| p.name == "B").unwrap();
    let pieces: Vec<_> = b
        .pieces
        .iter()
        .map(|&p| back.plies[p].name.as_str())
        .collect();
    assert_eq!(pieces, ["B1", "B2"]);
    assert_eq!(b.shapes[1].kind, ShapeKind::OuterEdge);
    assert_eq!(b.shapes[1].curves[0].segments, guide.segments);
    // The core is a solid of its own volume.
    let core = back.plies.iter().find(|p| p.kind == PlyKind::Core).unwrap();
    let doc = Document::default();
    let solid = build_body(
        &ex,
        &core.shapes[0].bodies[0],
        &ReadOptions::default(),
        &mut PlainCx::new().cx(&doc),
    );
    assert!(solid.unwrap().body.faces().len() == 6);
    all_match(&ex, &back);
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!((read.products.parts.len(), read.bodies.len()), (1, 1));
}

#[test]
fn a_percentage_table_comes_back() {
    let share = |name, percentage| Ply {
        percentage: Some(percentage),
        ..Ply::new(PlyKind::Percentage, name)
    };
    let c = Composite {
        plies: vec![share("0", 60.0), share("90", 40.0)],
        tables: vec![Table {
            part: 0,
            kind: TableKind::Percentage,
            name: "shares",
            description: "",
            sequences: vec![Sequence {
                name: "",
                entries: vec![0, 1],
            }],
            thickness: Some(2.0),
            base: None,
            rosettes: Vec::new(),
        }],
        ..Composite::default()
    };
    let b = sheet(0.0);
    let ex = written(&parts(&b), &c, &strict()).unwrap();
    let back = read(&ex, &ReadOptions::default());
    assert_eq!(back.unread, []);
    let t = &back.tables[0];
    assert_eq!((t.kind, t.thickness), (TableKind::Percentage, Some(2.0)));
    let shares: Vec<_> = back
        .entries(t)
        .map(|p| (p.name.as_str(), p.percentage))
        .collect();
    assert_eq!(shares, [("0", Some(60.0)), ("90", Some(40.0))]);
    all_match(&ex, &back);
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(read.products.parts.len(), 1);
}

#[test]
fn an_assembly_keeps_its_parts() {
    let sheets = sheets();
    let b = sheet(0.0);
    let mut parts = parts(&b);
    parts.push(Part {
        name: "wing",
        children: vec![Child::new(0, Frame::WORLD)],
        ..Part::default()
    });
    let doc = Document::default();
    let c = four(&sheets);
    let w = write_composite(&parts, 1, &c, &strict(), &mut PlainCx::new().cx(&doc)).unwrap();
    let ex = w.into_parts().0.exchange;
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let names: Vec<_> = read
        .products
        .parts
        .iter()
        .map(|p| p.name.as_str())
        .collect();
    assert_eq!(names, ["plate", "wing"]);
    assert_eq!(read.products.instances.len(), 2);
}

/// Why `base` with `change` made to it is refused.
fn refused<'a>(base: &Composite<'a>, change: impl FnOnce(&mut Composite<'a>)) -> CompositeCause {
    let mut c = base.clone();
    change(&mut c);
    cause(&c)
}

/// Each way a composite would not come back as it was given.
#[test]
fn what_would_not_come_back_is_refused() {
    let sheets = sheets();
    let base = four(&sheets);
    let first = base.tables[0].clone();
    let zone = move |entries: &[usize]| Table {
        kind: TableKind::Thickness,
        description: "zone",
        sequences: entries
            .iter()
            .map(|&p| Sequence {
                name: "",
                entries: vec![p],
            })
            .collect(),
        ..first.clone()
    };
    type C = CompositeCause;
    assert_eq!(
        refused(&base, |c| c.plies[1].material = Some(9)),
        C::BadReference { ply: 1 }
    );
    assert_eq!(
        refused(&base, |c| c.tables[0].part = 7),
        C::BadTable { table: 0 }
    );
    assert_eq!(
        refused(&base, |c| c.plies[1].kind = PlyKind::Core),
        C::Mismatch { table: 0 }
    );
    assert_eq!(
        refused(&base, |c| c.tables.extend([zone(&[0]), zone(&[1])])),
        C::Zone { table: 2 }
    );
    assert_eq!(
        refused(&base, |c| c.tables.push(zone(&[0, 1, 0]))),
        C::Repeated { ply: 0 }
    );
    assert_eq!(
        refused(&base, |c| c.plies[0].pieces = vec![1]),
        C::Repeated { ply: 1 }
    );
    assert_eq!(
        refused(&base, |c| {
            c.tables[0].sequences.pop();
        }),
        C::Unused
    );
    assert!(matches!(
        refused(&base, |c| c.plies[0].thickness = Some(f64::NAN)),
        C::NotANumber { .. }
    ));
    assert_eq!(
        refused(&base, |c| c.rosettes[0].basis = Basis::Unread),
        C::Basis { rosette: 0 }
    );
    assert_eq!(
        refused(&base, |c| c.plies[2].shapes[0].bodies.clear()),
        C::Shape { ply: 2 }
    );
    // A laminate that is a layer of itself.
    let mut c = base.clone();
    c.plies[0] = Ply {
        part: Some(0),
        ..Ply::new(PlyKind::Laminate, "")
    };
    c.tables[0].kind = TableKind::CompositeAssembly;
    let b = sheet(0.0);
    let e = written(&parts(&b), &c, &strict()).unwrap_err();
    assert_eq!(e, WriteError::Recursive);
}

/// What the test file of the reader says is what the writer says.
#[test]
fn the_figures_file_and_the_writers_agree() {
    let sheets = sheets();
    let b = sheet(0.0);
    let ex = written(&parts(&b), &four(&sheets), &strict()).unwrap();
    let ours = read(&ex, &ReadOptions::default());
    let theirs = plate("PLY_LAMINATE", &FOUR, 0.0).file.composites();
    let of = |c: &Composites| {
        let t = &c.tables[0];
        c.entries(t)
            .map(|p| {
                let angle = c.orientation(t, p).unwrap().angle;
                let degrees = (angle.to_degrees() * 1e6).round() / 1e6;
                let shape = (p.shapes[0].kind, p.shapes[0].bodies.len());
                (p.name.clone(), p.kind, p.thickness, degrees, shape)
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(of(&ours), of(&theirs));
}

/// A table that does not write goes whole, with the tables its part is a layer of, and with the
/// plies, materials and bases that only they have. The others are the file they are alone.
#[test]
fn a_table_left_out_takes_only_what_rests_on_it() {
    let sheets = sheets();
    let b = sheet(0.0);
    let mut c = four(&sheets);
    let ply = |name, thickness| Ply {
        thickness: Some(thickness),
        ..Ply::new(PlyKind::Ply, name)
    };
    c.materials.push(Stock {
        name: "of the lost ply",
        ..Stock::default()
    });
    c.plies.extend([
        Ply {
            material: Some(1),
            ..ply("bad", f64::INFINITY)
        },
        Ply {
            part: Some(1),
            ..Ply::new(PlyKind::Laminate, "")
        },
        ply("loose", 1.0),
    ]);
    let table = |part, kind, plies: &[usize]| Table {
        part,
        kind,
        name: "",
        description: "",
        sequences: plies
            .iter()
            .map(|&p| Sequence {
                name: "",
                entries: vec![p],
            })
            .collect(),
        thickness: None,
        base: None,
        rosettes: Vec::new(),
    };
    c.tables
        .push(table(0, TableKind::CompositeAssembly, &[0, 5]));
    c.tables.push(table(1, TableKind::Ply, &[4]));
    let mut parts = parts(&b);
    parts.push(Part {
        name: "skin",
        ..Part::default()
    });
    let doc = Document::default();
    let opts = WriteOptions::default();
    let w = write_composite(&parts, 0, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let left = |part, record, cause| (part, Omitted::Composite { record, cause });
    let value = f64::INFINITY;
    assert_eq!(
        w.omitted,
        [
            left(1, Record::Table(2), CompositeCause::NotANumber { value }),
            left(
                0,
                Record::Table(1),
                CompositeCause::LaminateLeftOut { table: 2 }
            ),
            left(0, Record::Ply(6), CompositeCause::Unused),
        ]
    );
    let plan = plan_composite(&parts, 0, &c, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(plan.omitted, w.omitted);
    let text = w.into_parts().0.text;
    let alone = four(&sheets);
    let alone = write_composite(&parts, 0, &alone, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(text, alone.into_parts().0.text);
}

/// A zone of no description among others, or over a ply of pieces, would not be told apart.
#[test]
fn a_zone_needs_a_description_of_its_own() {
    let sheets = sheets();
    let base = four(&sheets);
    let zone = |description, plies: &[usize]| Table {
        kind: TableKind::Thickness,
        description,
        sequences: plies
            .iter()
            .map(|&p| Sequence {
                name: "",
                entries: vec![p],
            })
            .collect(),
        ..four(&[]).tables.remove(0)
    };
    let mut c = base.clone();
    c.tables.extend([zone("", &[0, 1]), zone("b", &[0, 2])]);
    assert_eq!(cause(&c), CompositeCause::Zone { table: 2 });
    let mut c = base.clone();
    c.plies.push(Ply::new(PlyKind::Ply, "piece"));
    c.plies[0].pieces = vec![4];
    c.tables.push(zone("", &[0, 1]));
    assert_eq!(cause(&c), CompositeCause::Zone { table: 1 });
    // Alone, or each with one, they come back.
    let b = sheet(0.0);
    let mut c = base.clone();
    c.tables.push(zone("", &[0, 1]));
    let ex = written(&parts(&b), &c, &strict()).unwrap();
    assert_eq!(read(&ex, &ReadOptions::default()).tables.len(), 2);
}

/// What a laminate says, without the ids of the file it is in and in a form that compares
/// within the rounding of an inch.
#[derive(Debug, PartialEq)]
struct Said {
    kind: TableKind,
    names: Vec<(String, Vec<String>)>,
    /// Thicknesses, angles in degrees and areas, each to a millionth.
    numbers: Vec<i64>,
    materials: Vec<Option<String>>,
}

fn millionths(x: f64) -> i64 {
    #[allow(clippy::cast_possible_truncation)]
    let n = (x * 1e6).round() as i64;
    n
}

/// Every table of `ex`, that of the laminate in it too.
fn said(ex: &Exchange) -> Vec<Said> {
    let c = read(ex, &ReadOptions::default());
    assert_eq!((&c.unread[..], &c.faults[..]), (&[][..], &[][..]));
    let doc = Document::default();
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let mut plain = PlainCx::new();
    let area = areas(
        ex,
        &c,
        &ReadOptions::default(),
        accuracy,
        &mut plain.cx(&doc),
    );
    let mut all: Vec<Said> = c
        .tables
        .iter()
        .map(|t| {
            let mut numbers = vec![millionths(t.thickness.unwrap())];
            for p in c.entries(t) {
                numbers.push(millionths(p.thickness.unwrap()));
                let o = c.orientation(t, p);
                numbers.push(o.map_or(-1, |o| millionths(o.angle.to_degrees())));
                numbers.push(area.get(&p.definition).map_or(-1, |a| millionths(*a)));
                if let Some(d) = c.fibre(t, p) {
                    numbers.extend([d.x, d.y, d.z].map(millionths));
                }
            }
            let name = |p: usize| c.plies[p].name.clone();
            Said {
                kind: t.kind,
                names: t
                    .sequences
                    .iter()
                    .map(|q| {
                        let entries = q.entries.iter().map(|&p| name(p)).collect();
                        (q.name.clone(), entries)
                    })
                    .collect(),
                numbers,
                materials: c
                    .entries(t)
                    .map(|p| p.material.map(|m| c.materials[m].name.clone()))
                    .collect(),
            }
        })
        .collect();
    all.sort_by_key(|t| t.kind);
    all
}

/// A panel of plies, a core and a laminate with a table of its own, as a file in millimetres or
/// in inches states it.
fn panel(inches: bool) -> Exchange {
    let mut p = plate(
        "COMPOSITE_ASSEMBLY",
        &[
            super::file::ply(0.0, 0),
            Layer {
                category: "processed_core",
                thickness: 10.0,
                ..super::file::ply(90.0, 1)
            },
            super::file::ply(45.0, 2),
        ],
        30.0,
    );
    let f = &mut p.file;
    let (formation, skin) = f.product("skin", "ply_laminate");
    let table = f.definition("PLY_LAMINATE_TABLE", "skin table", "", formation);
    f.made_from(skin, table);
    let basis = f.cartesian(table, 15.0);
    let (_, glass) = f.product("glass tape", "filament_assembly");
    let mut before = table;
    for (i, angle) in [-45.0, 12.5].into_iter().enumerate() {
        let name = format!("S{i}");
        let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", &name, "", formation);
        f.uses(before, s);
        before = s;
        let (_, d) = f.product(&format!("skin ply {i}"), "ply");
        f.uses(s, d);
        f.made_from(d, glass);
        f.thickness(d, 0.25, 1);
        f.angle(d, angle, basis);
        let model = f.sheet([50.0, 20.0], 11.0);
        let rep = f.laid(model);
        f.aspect(d, "laid ply shape", rep);
    }
    let s = f.definition(
        "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION",
        "sequence 4",
        "",
        p.formation,
    );
    f.uses(p.sequences[2], s);
    f.uses(s, skin);
    let whole = f.whole();
    if !inches {
        return scx_p21::parse(&whole).unwrap().exchange;
    }
    // The same panel in inches: every coordinate and thickness over 25.4, every context and
    // thickness in the inch, whose factor is a complex instance in the file.
    let mut text = String::new();
    for l in whole.lines() {
        let l = l
            .replace("CONTEXT((#1,", "CONTEXT((#9,")
            .replace("),#1)", "),#9)");
        let l = if l.contains("=CARTESIAN_POINT(") || l.contains("'thickness',LENGTH_MEASURE(") {
            over(&l, 25.4)
        } else if l.contains("=(LENGTH_MEASURE_WITH_UNIT()") {
            l.replace("),#9)", "),#1)")
        } else {
            l
        };
        text.push_str(&l);
        text.push('\n');
    }
    scx_p21::parse(&text).unwrap().exchange
}

/// `line` with every real in its last brackets over `by`.
fn over(line: &str, by: f64) -> String {
    let (head, tail) = line.rsplit_once('(').unwrap();
    let (numbers, rest) = tail.split_once(')').unwrap();
    let numbers: Vec<String> = numbers
        .split(',')
        .map(|n| format!("{:?}", n.parse::<f64>().unwrap() / by))
        .collect();
    format!("{head}({}){rest}", numbers.join(","))
}

/// `ex` read, its sheets built, and all of it written again.
fn again(ex: &Exchange) -> Exchange {
    let c = read(ex, &ReadOptions::default());
    let doc = Document::default();
    let build = |b| {
        let made = build_body(ex, b, &ReadOptions::default(), &mut PlainCx::new().cx(&doc));
        made.unwrap().body
    };
    let bodies: Vec<Vec<Brep>> = c
        .plies
        .iter()
        .map(|p| {
            let shape = p.shapes.iter().find(|s| s.kind == ShapeKind::Laid);
            shape.map_or_else(Vec::new, |s| s.bodies.iter().map(|b| build(b)).collect())
        })
        .collect();
    // The assembly's part, and the skin.
    let part_of = |table: u64| usize::from(c.table(table).unwrap().kind == TableKind::Ply);
    let made = Composite {
        no_splice_areas: Vec::new(),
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
                kind: p.kind,
                name: &p.name,
                material: p.material,
                thickness: p.thickness,
                percentage: p.percentage,
                angle: p.orientations.first().map(|o| Angle {
                    kind: o.kind,
                    radians: o.angle,
                    name: &o.name,
                    rosette: o.rosette.unwrap(),
                }),
                shapes: if bodies.is_empty() {
                    Vec::new()
                } else {
                    vec![PlyShape {
                        key: None,
                        kind: ShapeKind::Laid,
                        manufacturing: false,
                        bodies: bodies.iter().collect(),
                        curves: Vec::new(),
                    }]
                },
                part: p.table.map(part_of),
                pieces: p.pieces.clone(),
            })
            .collect(),
        tables: c
            .tables
            .iter()
            .map(|t| Table {
                part: part_of(t.entity),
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
                base: None,
                rosettes: t.rosettes.clone(),
            })
            .collect(),
    };
    let b = sheet(0.0);
    let mut parts = parts(&b);
    parts.push(Part {
        name: "skin",
        ..Part::default()
    });
    written(&parts, &made, &strict()).unwrap()
}

/// A laminate with plies, angles, thicknesses and a table in a table says the same read in inches
/// or in millimetres, and the same again once written and read back.
#[test]
fn a_nested_laminate_comes_back_from_inches_and_millimetres() {
    let (mm, inches) = (panel(false), panel(true));
    let want = said(&mm);
    let first = |ex| read(ex, &ReadOptions::default()).plies.remove(0);
    let unit = |ex| first(ex).shapes[0].bodies[0].context.units.len;
    assert_eq!((unit(&mm), unit(&inches)), (1.0, 25.4));
    // By hand: two plies of 0.125, a core of 10 and the skin of two plies of 0.25.
    assert_eq!(want.len(), 2);
    let of = |k| want.iter().find(|t| t.kind == k).unwrap();
    let (outer, skin) = (of(TableKind::CompositeAssembly), of(TableKind::Ply));
    assert_eq!(outer.numbers[0], millionths(10.75));
    assert_eq!(skin.numbers[0], millionths(0.5));
    // The skin's first ply: 0.25 mm, -45°, 50 × 20 mm, its fibres at 15° - 45°.
    assert_eq!(skin.numbers[1..4], [250_000, -45_000_000, 1_000_000_000]);
    let (x, y) = (0.75_f64.sqrt(), -0.5);
    assert_eq!(skin.numbers[4..7], [millionths(x), millionths(y), 0]);
    assert_eq!(outer.names[3], ("sequence 4".into(), vec!["skin".into()]));
    assert_eq!(said(&inches), want);
    assert_eq!(said(&again(&mm)), want);
    assert_eq!(said(&again(&inches)), want);
    let (ex, c) = (
        again(&inches),
        read(&again(&inches), &ReadOptions::default()),
    );
    all_match(&ex, &c);
}

const TABLES: [TableKind; 4] = [
    TableKind::Ply,
    TableKind::CompositeAssembly,
    TableKind::Thickness,
    TableKind::Percentage,
];
const PLIES: [PlyKind; 5] = [
    PlyKind::Ply,
    PlyKind::Core,
    PlyKind::FilamentLaminate,
    PlyKind::Laminate,
    PlyKind::Percentage,
];

fn table<'a>(part: usize, kind: TableKind, entries: &[usize]) -> Table<'a> {
    Table {
        part,
        kind,
        name: "t",
        description: "zone",
        sequences: match kind {
            TableKind::Percentage => vec![Sequence {
                name: "",
                entries: entries.to_vec(),
            }],
            _ => entries
                .iter()
                .map(|&p| Sequence {
                    name: "",
                    entries: vec![p],
                })
                .collect(),
        },
        thickness: None,
        base: None,
        rosettes: Vec::new(),
    }
}

/// Writes `c` for the parts `plate` and `skin` with nothing refused, and compares what is read
/// back with every table kept: how many there are, and why the first other one was left out.
fn kept_come_back(c: &Composite<'_>) -> (usize, Option<CompositeCause>) {
    let b = sheet(0.0);
    let mut parts = parts(&b);
    parts.push(Part {
        name: "skin",
        ..Part::default()
    });
    let doc = Document::default();
    let opts = WriteOptions::default();
    let w = write_composite(&parts, 0, c, &opts, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{e}: {c:?}"));
    let mut left: Vec<usize> = Vec::new();
    let mut why = None;
    for (_, o) in &w.omitted {
        if let Omitted::Composite {
            record: Record::Table(t),
            cause,
        } = o
        {
            left.push(*t);
            why = why.or_else(|| Some(cause.clone()));
        }
    }
    let text = w.into_parts().0.text;
    let ex = scx_p21::parse(&text).unwrap().exchange;
    // No record names one that is not there.
    let data = &text[text.find("DATA;").unwrap()..];
    for id in data.split('#').skip(1) {
        let id: String = id.chars().take_while(char::is_ascii_digit).collect();
        assert!(ex.get(id.parse().unwrap()).is_some(), "#{id}: {c:?}");
    }
    let back = read(&ex, &ReadOptions::default());
    assert_eq!(
        (&back.unread[..], &back.faults[..]),
        (&[][..], &[][..]),
        "{c:?}"
    );
    let given: Vec<_> = (0..c.tables.len()).filter(|t| !left.contains(t)).collect();
    assert_eq!(back.tables.len(), given.len(), "{c:?}");
    // The tables of a part come in the order they are given in, each part's after its own.
    for (t, r) in given.iter().map(|&t| &c.tables[t]).zip(&back.tables) {
        assert_eq!(t.kind, r.kind);
        let entries: Vec<&Ply<'_>> = t
            .sequences
            .iter()
            .flat_map(|q| &q.entries)
            .map(|&p| &c.plies[p])
            .collect();
        let read: Vec<_> = back.entries(r).collect();
        assert_eq!(entries.len(), read.len(), "{c:?}");
        for (p, r) in entries.iter().zip(read) {
            assert_eq!(p.kind, r.kind, "{c:?}");
            let o = back.orientation(&back.tables[0], r);
            let o = o.or_else(|| r.orientations.first());
            assert_eq!(p.angle.map(|a| a.radians), o.map(|o| o.angle), "{c:?}");
            assert_eq!(p.angle.is_some(), !r.orientations.is_empty());
            assert!(r.orientations.len() <= 1, "{c:?}");
            if p.kind == PlyKind::Laminate {
                assert!(r.table.is_some(), "{c:?}");
                continue;
            }
            assert_eq!(p.name, r.name);
            assert_eq!(
                (p.thickness, p.percentage),
                (r.thickness, r.percentage),
                "{c:?}"
            );
            assert_eq!(p.material.is_some(), r.material.is_some(), "{c:?}");
            let pieces = p.pieces.iter().map(|&q| (c.plies[q].kind, c.plies[q].name));
            let pieces: Vec<_> = pieces.collect();
            let read: Vec<_> = r.pieces.iter().map(|&q| &back.plies[q]).collect();
            let read: Vec<_> = read.iter().map(|q| (q.kind, q.name.as_str())).collect();
            assert_eq!(pieces, read, "{c:?}");
        }
    }
    all_match(&ex, &back);
    let import = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let laminates = c.tables.iter().any(|t| t.part == 1);
    assert!(
        import.products.parts.len() <= 1 + usize::from(laminates),
        "{c:?}"
    );
    (given.len(), why)
}

/// Every kind of ply as a layer of every kind of table, alone, with a piece of every kind, and
/// with each field a ply can have: the table comes back as it was given, or it is left out with
/// its cause. The write itself never fails.
#[test]
fn every_ply_in_every_table_comes_back_or_is_left_out() {
    let ply = |kind, name| Ply {
        part: (kind == PlyKind::Laminate).then_some(1),
        ..Ply::new(kind, name)
    };
    let mut kept = std::collections::BTreeSet::new();
    let mut count = [0; 2];
    for t in TABLES {
        for entry in PLIES {
            for piece in PLIES.map(Some).into_iter().chain([None]) {
                for field in 0..5 {
                    let mut p = ply(entry, "layer");
                    match field {
                        0 => {}
                        1 => p.material = Some(0),
                        2 => p.thickness = Some(0.25),
                        3 => p.percentage = Some(40.0),
                        _ => {
                            p.angle = Some(Angle {
                                kind: OrientationKind::default(),
                                radians: 0.5,
                                name: "a",
                                rosette: 0,
                            });
                        }
                    }
                    let mut plies = vec![p, ply(PlyKind::Ply, "of the skin")];
                    if let Some(piece) = piece {
                        plies[0].pieces = vec![2];
                        plies.push(ply(piece, "piece"));
                    }
                    let c = Composite {
                        no_splice_areas: Vec::new(),
                        materials: vec![Stock {
                            id: "M",
                            name: "tape",
                            category: "filament_assembly",
                            density: None,
                        }],
                        rosettes: vec![Rosette {
                            name: "main",
                            basis: Basis::Placement(UP),
                        }],
                        plies,
                        tables: vec![table(0, t, &[0]), table(1, TableKind::Ply, &[1])],
                    };
                    let (n, _) = kept_come_back(&c);
                    // The skin's is written where it is a layer.
                    let whole = n == 2 || (n == 1 && entry != PlyKind::Laminate);
                    count[usize::from(whole)] += 1;
                    if whole && piece.is_none() && field == 0 {
                        kept.insert((t, entry));
                    }
                }
            }
        }
    }
    let expected = [
        (TableKind::Ply, PlyKind::Ply),
        (TableKind::CompositeAssembly, PlyKind::Ply),
        (TableKind::CompositeAssembly, PlyKind::Core),
        (TableKind::CompositeAssembly, PlyKind::FilamentLaminate),
        (TableKind::CompositeAssembly, PlyKind::Laminate),
        (TableKind::Thickness, PlyKind::Ply),
        (TableKind::Thickness, PlyKind::Core),
        (TableKind::Thickness, PlyKind::FilamentLaminate),
        (TableKind::Percentage, PlyKind::Percentage),
    ];
    assert_eq!(kept, expected.into_iter().collect());
    assert!(count[0] > 0 && count[1] > 0, "{count:?}");
}

/// A percentage ply as a piece has no part whose definition it could be.
#[test]
fn a_percentage_ply_is_no_piece() {
    let sheets = sheets();
    let mut c = four(&sheets);
    c.plies.push(Ply::new(PlyKind::Percentage, "share"));
    c.plies[0].pieces = vec![4];
    let (kept, why) = kept_come_back(&c);
    assert_eq!(
        (kept, why),
        (0, Some(CompositeCause::BadReference { ply: 0 }))
    );
}

/// A laminate whose part has two tables does not say which it is made from.
#[test]
fn a_laminate_of_two_tables_is_no_layer() {
    let layers = |tables| Composite {
        plies: vec![
            Ply {
                part: Some(1),
                ..Ply::new(PlyKind::Laminate, "")
            },
            Ply::new(PlyKind::Ply, "a"),
            Ply::new(PlyKind::Ply, "b"),
        ],
        tables,
        ..Composite::default()
    };
    let nested = table(0, TableKind::CompositeAssembly, &[0]);
    let own = table(1, TableKind::Ply, &[1, 2]);
    let zone = table(1, TableKind::Thickness, &[1, 2]);
    let c = layers(vec![nested.clone(), own.clone()]);
    assert_eq!(kept_come_back(&c), (2, None));
    let c = layers(vec![nested, own.clone(), zone.clone()]);
    let why = kept_come_back(&c).1;
    assert_eq!(why, Some(CompositeCause::Tables { ply: 0 }));
    // Of a part that is no layer, both are written.
    let c = Composite {
        tables: vec![Table { part: 0, ..own }, Table { part: 0, ..zone }],
        ..layers(Vec::new())
    };
    assert_eq!(kept_come_back(&c), (2, None));
}

/// A shape of a solid beside a sheet has no representation: its table goes, not the file.
#[test]
fn solids_beside_sheets_leave_the_table_out() {
    let (sheets, solid) = (sheets(), block());
    let mut c = four(&sheets);
    c.plies[2].shapes[0].bodies.push(&solid);
    let cause = CompositeCause::Shape { ply: 2 };
    assert_eq!(kept_come_back(&c), (0, Some(cause)));
}

/// Geometry the geometry writer or reader refuses leaves the table out, wherever it is.
#[test]
fn geometry_with_no_form_leaves_the_table_out() {
    let sheets = sheets();
    let line = |scale, x| Curve::Line {
        origin: [x, 0.0, 0.0],
        vector: Vector {
            orientation: [1.0, 1.0, 0.0],
            magnitude: 1.0,
            scale,
        },
    };
    let curves = [
        line([1.0, 2.0, 1.0], 0.0),
        line([1.0; 3], f64::NAN),
        Curve::Circle {
            position: UP,
            radius: 0.0,
        },
    ];
    let outline = |c: &Curve| Outline {
        entity: 0,
        segments: vec![Segment {
            curve: Arc::new(c.clone()),
            same_sense: true,
        }],
    };
    for curve in &curves {
        let mut c = four(&sheets);
        c.rosettes[0].basis = Basis::Cylinder(Arc::new(outline(curve)));
        let cause = CompositeCause::Basis { rosette: 0 };
        assert_eq!(kept_come_back(&c), (0, Some(cause)), "{curve:?}");
        let mut c = four(&sheets);
        c.plies[1].shapes.push(PlyShape {
            key: None,
            kind: ShapeKind::OuterEdge,
            manufacturing: false,
            bodies: Vec::new(),
            curves: vec![outline(curve)],
        });
        let cause = CompositeCause::Shape { ply: 1 };
        assert_eq!(kept_come_back(&c), (0, Some(cause)), "{curve:?}");
    }
    let mut c = four(&sheets);
    let radius = -1.0;
    let base = Surface::Sphere {
        position: UP,
        radius,
    };
    c.tables[0].base = Some((base, [0.0, 0.0, 1.0]));
    let cause = CompositeCause::Base { table: 0 };
    assert_eq!(kept_come_back(&c), (0, Some(cause)));
}

/// Two layers that are one part share its definition: they need one angle, and one place in a
/// sequence.
#[test]
fn layers_of_one_part_need_one_angle() {
    let angle = |radians, rosette| {
        Some(Angle {
            kind: OrientationKind::default(),
            radians,
            name: "a",
            rosette,
        })
    };
    let layers = |angles: [Option<Angle<'static>>; 2]| Composite {
        rosettes: vec![
            Rosette {
                name: "r",
                basis: Basis::Placement(UP),
            };
            2
        ],
        plies: angles
            .into_iter()
            .map(|angle| Ply {
                part: Some(1),
                angle,
                ..Ply::new(PlyKind::Laminate, "")
            })
            .chain([Ply::new(PlyKind::Ply, "a")])
            .collect(),
        tables: vec![
            table(0, TableKind::CompositeAssembly, &[0, 1]),
            table(1, TableKind::Ply, &[2]),
        ],
        ..Composite::default()
    };
    assert_eq!(kept_come_back(&layers([angle(0.5, 0); 2])), (2, None));
    assert_eq!(kept_come_back(&layers([None; 2])), (2, None));
    let differ = Some(CompositeCause::Angles { ply: 1 });
    let mut laid = angle(0.5, 0);
    laid.as_mut().unwrap().kind = OrientationKind::Laid;
    for other in [angle(0.75, 0), angle(0.5, 1), laid, None] {
        assert_eq!(kept_come_back(&layers([angle(0.5, 0), other])).1, differ);
    }
    let mut c = layers([None; 2]);
    c.tables[0].sequences = vec![Sequence {
        name: "",
        entries: vec![0, 1],
    }];
    let why = kept_come_back(&c).1;
    assert_eq!(why, Some(CompositeCause::Repeated { ply: 1 }));
}

/// A body that has neither a solid nor a sheet does not write, and refuses the file with either
/// setting, as a part's does.
#[test]
fn a_body_of_a_ply_that_does_not_write_refuses_the_file() {
    let doc = Document::default();
    let mut draft = scx_brep::Draft::new();
    let at = scx_num::vector3d::Point3::ORIGIN;
    let v = draft.add_vertex(scx_brep::VertexRecord::new(at)).unwrap();
    let mut shell = scx_brep::ShellRecord::new(scx_brep::RegionId::OUTSIDE);
    shell.lone_vertices.push(v);
    draft.add_shell(shell).unwrap();
    let (lone, _) = draft.finish(&doc).unwrap();
    let (sheets, b) = (sheets(), sheet(0.0));
    for beside in [false, true] {
        let mut c = four(&sheets);
        let bodies = &mut c.plies[1].shapes[0].bodies;
        if beside {
            bodies.push(&lone);
        } else {
            *bodies = vec![&lone];
        }
        for opts in [WriteOptions::default(), strict()] {
            let e = written(&parts(&b), &c, &opts).unwrap_err();
            assert!(
                matches!(
                    &e,
                    WriteError::Composite {
                        cause: CompositeCause::Body { ply: 1, .. }
                    }
                ),
                "{e:?}"
            );
        }
    }
}

/// A part that is a layer of itself refuses the file also where it has several tables, or where
/// the loop goes through another part that has.
#[test]
fn a_part_in_itself_is_told_before_its_tables() {
    let b = sheet(0.0);
    let mut parts = parts(&b);
    parts.push(Part {
        name: "skin",
        ..Part::default()
    });
    let laminate = |part| Ply {
        part: Some(part),
        ..Ply::new(PlyKind::Laminate, "")
    };
    let assembly = TableKind::CompositeAssembly;
    let own = Composite {
        plies: vec![laminate(0), Ply::new(PlyKind::Ply, "a")],
        tables: vec![table(0, assembly, &[0]), table(0, TableKind::Ply, &[1])],
        ..Composite::default()
    };
    let other = Composite {
        plies: vec![laminate(1), laminate(0), Ply::new(PlyKind::Ply, "a")],
        tables: vec![
            table(0, assembly, &[0]),
            table(1, assembly, &[1]),
            table(1, TableKind::Ply, &[2]),
        ],
        ..Composite::default()
    };
    let mut thick = own.clone();
    thick.tables.pop();
    thick.plies[0].thickness = Some(1.0);
    for c in [own, other, thick] {
        for opts in [WriteOptions::default(), strict()] {
            let e = written(&parts, &c, &opts).unwrap_err();
            assert_eq!(e, WriteError::Recursive);
        }
    }
}

/// Of a laminate the file has the part and the angle alone, and its thickness is its table's.
/// What else is given of it would be lost: a thickness may be given where it is that one.
#[test]
fn a_laminate_loses_nothing_it_is_given() {
    let b = sheet(0.0);
    let layers = |change: &dyn Fn(&mut Ply<'_>), thin: Option<f64>| {
        let mut c = Composite {
            materials: vec![Stock {
                name: "tape",
                ..Stock::default()
            }],
            plies: vec![
                Ply {
                    part: Some(1),
                    ..Ply::new(PlyKind::Laminate, "")
                },
                Ply {
                    thickness: Some(0.1),
                    material: Some(0),
                    ..Ply::new(PlyKind::Ply, "a")
                },
                Ply {
                    thickness: thin,
                    ..Ply::new(PlyKind::Ply, "b")
                },
            ],
            tables: vec![
                table(0, TableKind::CompositeAssembly, &[0]),
                table(1, TableKind::Ply, &[1, 2]),
            ],
            ..Composite::default()
        };
        change(&mut c.plies[0]);
        c
    };
    let sum = 0.1 + 0.2;
    let kept = kept_come_back(&layers(&|p| p.thickness = Some(sum), Some(0.2)));
    assert_eq!(kept, (2, None));
    let misplaced = Some(CompositeCause::Misplaced { ply: 0 });
    let changes: [&dyn Fn(&mut Ply<'_>); 4] = [
        &|p| p.thickness = Some(1.0),
        &|p| p.percentage = Some(40.0),
        &|p| p.material = Some(0),
        &|p| {
            p.shapes = vec![PlyShape {
                key: None,
                kind: ShapeKind::Laid,
                manufacturing: false,
                bodies: Vec::new(),
                curves: Vec::new(),
            }];
        },
    ];
    for change in changes {
        assert_eq!(kept_come_back(&layers(change, Some(0.2))).1, misplaced);
    }
    // One of a layer that states none has no sum it could be.
    let c = layers(&|p| p.thickness = Some(sum), None);
    assert_eq!(kept_come_back(&c).1, misplaced);
    let mut parts = parts(&b);
    parts.push(Part {
        name: "skin",
        ..Part::default()
    });
    let cause = CompositeCause::Misplaced { ply: 0 };
    let e = written(&parts, &c, &strict()).unwrap_err();
    assert_eq!(e, WriteError::Composite { cause });
    // Nor has one whose layers add up to no finite number.
    let huge = |p: &mut Ply<'_>| p.thickness = Some(1.0);
    let mut c = layers(&huge, Some(f64::MAX));
    c.plies[1].thickness = Some(f64::MAX);
    assert_eq!(kept_come_back(&c).1, misplaced);
}

/// A part that is none, named by a table that is left out anyway, does not refuse the file.
#[test]
fn a_bad_part_in_a_table_left_out_refuses_nothing() {
    let laminate = |part| Ply {
        part: Some(part),
        ..Ply::new(PlyKind::Laminate, "")
    };
    let c = Composite {
        plies: vec![
            laminate(1),
            laminate(99),
            Ply::new(PlyKind::Ply, "a"),
            Ply::new(PlyKind::Ply, "b"),
        ],
        tables: vec![
            table(0, TableKind::CompositeAssembly, &[0, 1]),
            table(1, TableKind::Ply, &[2]),
            table(1, TableKind::Ply, &[3]),
        ],
        ..Composite::default()
    };
    let why = kept_come_back(&c);
    assert_eq!(why, (0, Some(CompositeCause::Tables { ply: 0 })));
}
