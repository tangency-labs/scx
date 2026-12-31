// Written for solidcorex. Apache-2.0.
//! The other instructions for a region of a ply, beside the no-splice area: which are read, what
//! each is located by, the document each names, and what is only named (issue 936).

use scx_step::composite::{Composites, Instruction, InstructionKind, Located, Region, UnreadKind};

use super::file::File;

/// Two plies that are alike, P and Q, each with a shape of its own.
struct Two {
    file: File,
    formation: u64,
    p: u64,
    q: u64,
    uses_q: u64,
    of_p: u64,
    of_q: u64,
}

fn two() -> Two {
    let mut f = File::new();
    let (formation, part) = f.product("plate", "ply_laminate");
    let table = f.definition("PLY_LAMINATE_TABLE", "table", "", formation);
    f.made_from(part, table);
    let basis = f.cartesian(table, 0.0);
    let (_, tape) = f.product("tape", "filament_assembly");
    let mut previous = table;
    let mut layer = || {
        let (_, d) = f.product("same", "ply");
        let seq = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
        f.uses(previous, seq);
        previous = seq;
        let usage = f.uses(seq, d);
        f.made_from(d, tape);
        f.thickness(d, 0.125, 1);
        f.angle(d, 45.0, basis);
        let sheet = f.sheet([10.0, 5.0], 0.0);
        let rep = f.laid(sheet);
        f.aspect(d, "laid ply shape", rep);
        (d, usage, rep)
    };
    let (p, _, of_p) = layer();
    let (q, uses_q, of_q) = layer();
    Two {
        file: f,
        formation,
        p,
        q,
        uses_q,
        of_p,
        of_q,
    }
}

const GROUP: [(Region, &str); 3] = [
    (Region::Area, "AREA_BASED_LLAI"),
    (Region::Line, "LINE_BASED_LLAI"),
    (Region::Point, "POINT_BASED_LLAI"),
];

impl Two {
    /// The definition `name`, simple or as the complex instance with the names above it.
    fn definition(&mut self, name: &str, above: Option<&str>) -> u64 {
        let of = self.formation;
        let Some(above) = above else {
            return self.file.definition(name, "i", "", of);
        };
        let own = format!("PRODUCT_DEFINITION('i',$,#{of},#7)");
        let mut records = vec![
            format!("{name}()"),
            "LIMITED_LENGTH_AREA_INDICATOR()".into(),
        ];
        if !above.is_empty() {
            records.push(format!("{above}()"));
        }
        records.push(own);
        records.sort_unstable();
        self.file.add(format!("({})", records.concat()))
    }

    /// Instruction `kind` on Q with what locates it: its id, its shape and its representation.
    fn on_q(&mut self, kind: InstructionKind, complex: bool) -> [u64; 3] {
        let above = GROUP.iter().find(|g| g.0 == kind.region()).unwrap().1;
        let id = self.definition(kind.entity(), complex.then_some(above));
        let f = &mut self.file;
        let shape = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{id})"));
        f.add(format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{shape},#{})",
            self.of_q
        ));
        let items = match kind.region() {
            Region::Area => {
                let points = [[2., 1.], [6., 1.], [6., 4.], [2., 4.]];
                let [a, b, c, d] = points.map(|[x, y]| f.point([x, y, 0.]));
                let line = f.add(format!("POLYLINE('',(#{a},#{b},#{c},#{d},#{a}))"));
                let origin = f.point([80., 0., 0.]);
                let frame = f.add(format!("AXIS2_PLACEMENT_3D('',#{origin},$,$)"));
                format!("#{frame},#{line}")
            }
            Region::Line => {
                let [a, b] = [[1., 1., 0.], [9., 4., 0.]].map(|p| f.point(p));
                format!("#{}", f.add(format!("POLYLINE('',(#{a},#{b}))")))
            }
            Region::Point => format!("#{}", f.point([4., 2., 0.])),
        };
        let rep = f.add(format!("SHAPE_REPRESENTATION('',({items}),#4)"));
        let aspect = f.add(format!("SHAPE_ASPECT('','',#{shape},.T.)"));
        let property = f.add(format!("PROPERTY_DEFINITION('','',#{aspect})"));
        f.add(format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{property},#{rep})"
        ));
        [id, shape, rep]
    }

    fn read(&self) -> Composites {
        self.file.composites()
    }
}

fn remove(f: &mut File, id: u64) {
    let prefix = format!("#{id}=");
    f.text = f
        .text
        .split_inclusive('\n')
        .filter(|l| !l.starts_with(&prefix))
        .collect();
}

fn only(c: &Composites) -> &Instruction {
    assert_eq!(c.instructions.len(), 1);
    &c.instructions[0]
}

/// What the list of what is not read has of `id`, in order.
fn said(c: &Composites, id: u64) -> Vec<&'static str> {
    let of = c.unread.iter().filter(|u| u.entity == id);
    of.map(|u| u.what.name()).collect()
}

#[test]
fn every_kind_is_read_on_its_ply_with_what_locates_it() {
    for kind in InstructionKind::ALL {
        for complex in [false, true] {
            let mut f = two();
            let [id, _, rep] = f.on_q(kind, complex);
            let c = f.read();
            let i = only(&c);
            assert_eq!((i.entity, i.kind, &*i.id), (id, kind, "i"));
            assert_eq!(i.targets, [f.of_q]);
            assert_eq!(i.definitions, [f.q]);
            assert_eq!(c.plies[i.ply.unwrap()].definition, f.q);
            assert_eq!(i.located, Located::Read);
            assert_eq!(i.locations[0].representation, rep);
            let has = (i.outline.is_some(), i.frame.is_some(), i.point.is_some());
            let expected = match kind.region() {
                Region::Area => (true, true, false),
                Region::Line => (true, false, false),
                Region::Point => (false, false, true),
            };
            assert_eq!(has, expected, "{kind:?}");
            if let Some((_, at)) = i.point {
                assert_eq!(at, [4., 2., 0.]);
            }
            assert!(i.documents.is_empty());
            assert_eq!(c.unread, [], "{kind:?}");
            assert_eq!(c.tables[0].thickness, Some(0.25));
        }
    }
}

/// The groups are the schema's: the two manufacturing edges are areas.
#[test]
fn the_groups_are_those_of_the_schema() {
    let of = |region| {
        let all = InstructionKind::ALL.iter();
        all.filter(|k| k.region() == region)
            .map(|k| k.entity())
            .collect::<Vec<_>>()
    };
    assert_eq!(of(Region::Line), ["GUIDE_CURVE", "EDGE_SEALING"]);
    assert_eq!(of(Region::Point), ["STRATEGY_POINT", "CORE_SAMPLE"]);
    let areas = of(Region::Area);
    assert_eq!(areas.len(), 11);
    assert!(areas.contains(&"MANUFACTURING_EDGE_OF_PART"));
    assert!(areas.contains(&"MANUFACTURING_EDGE_OF_PLY"));
}

#[test]
fn a_kind_that_is_not_read_is_named_with_its_number() {
    let kinds = [
        ("BUTT_SPLICE_AREA", "AREA_BASED_LLAI"),
        ("OVERLAP_SPLICE_AREA", "AREA_BASED_LLAI"),
        ("USER_DEFINED_LLAI", ""),
    ];
    for (name, above) in kinds {
        for above in [None, Some(above)] {
            let mut f = two();
            let id = f.definition(name, above);
            f.file.shape(id, f.of_q);
            // The laminate and an instruction that is read stand beside it as before.
            let [point, ..] = f.on_q(InstructionKind::StrategyPoint, false);
            let c = f.read();
            assert_eq!(only(&c).entity, point);
            assert_eq!(c.plies[only(&c).ply.unwrap()].definition, f.q);
            assert_eq!(c.unread.len(), 1);
            assert_eq!(c.unread[0].entity, id);
            assert_eq!(c.unread[0].what, UnreadKind::Instruction(name));
        }
    }
}

/// Nor is one written only as a general kind, or as two kinds at once.
#[test]
fn a_general_kind_and_two_kinds_at_once_are_named() {
    for (name, text) in [
        ("LIMITED_LENGTH_AREA_INDICATOR", ""),
        ("AREA_BASED_LLAI", "AREA_BASED_LLAI()"),
        ("LINE_BASED_LLAI", "LINE_BASED_LLAI()"),
        ("GUIDE_CURVE", "GUIDE_CURVE()STRATEGY_POINT()"),
        // Of one kind and the group of another.
        ("GUIDE_CURVE", "AREA_BASED_LLAI()GUIDE_CURVE()"),
        (
            "STRATEGY_POINT",
            "LINE_BASED_LLAI()POINT_BASED_LLAI()STRATEGY_POINT()",
        ),
    ] {
        let mut f = File::new();
        let (formation, _) = f.product("rules", "");
        let id = f.add(format!(
            "({text}LIMITED_LENGTH_AREA_INDICATOR()PRODUCT_DEFINITION('i',$,#{formation},#7))"
        ));
        let c = f.composites();
        assert!(c.instructions.is_empty(), "{name}");
        assert_eq!(c.unread.len(), 1);
        assert_eq!(c.unread[0].entity, id);
        assert_eq!(c.unread[0].what, UnreadKind::Instruction(name));
    }
}

/// The practice leaves the location to the file. One that is not given is another thing than one
/// that leads nowhere.
#[test]
fn a_location_not_given_is_told_from_one_that_does_not_resolve() {
    for (kind, missing) in [
        (
            InstructionKind::NoSpliceArea,
            &[UnreadKind::InstructionOutline, UnreadKind::InstructionFrame][..],
        ),
        (
            InstructionKind::GuideCurve,
            &[UnreadKind::InstructionOutline][..],
        ),
        (
            InstructionKind::StrategyPoint,
            &[UnreadKind::InstructionPoint][..],
        ),
    ] {
        let missing: Vec<_> = missing.iter().map(UnreadKind::name).collect();
        let mut f = two();
        let id = f.definition(kind.entity(), None);
        f.file.shape(id, f.of_q);
        let c = f.read();
        assert_eq!(only(&c).located, Located::NotGiven);
        assert_eq!(c.plies[only(&c).ply.unwrap()].definition, f.q);
        assert_eq!(said(&c, id), missing);

        // An aspect that has no representation is one that is given and leads nowhere.
        let shape = f.file.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{id})"));
        f.file.add(format!("SHAPE_ASPECT('','',#{shape},.T.)"));
        let c = f.read();
        assert_eq!(only(&c).located, Located::Unresolved);
        assert_eq!(said(&c, id), missing);

        // So is a representation that is missing.
        let mut f = two();
        let [id, _, rep] = f.on_q(kind, false);
        remove(&mut f.file, rep);
        let c = f.read();
        assert_eq!(only(&c).located, Located::Unresolved);
        assert_eq!(only(&c).locations[0].representation, rep);
        assert_eq!(said(&c, id), missing);
        assert_eq!(said(&c, rep), ["composite_malformed"]);
    }
}

#[test]
fn a_point_that_is_missing_or_one_of_two_is_no_point() {
    let mut f = two();
    let [id, _, rep] = f.on_q(InstructionKind::StrategyPoint, false);
    let point = only(&f.read()).point.unwrap().0;
    let other = f.file.point([5., 2., 0.]);
    let own = format!("#{rep}=SHAPE_REPRESENTATION('',(#{point})");
    let both = own.replace(&format!("#{point}"), &format!("#{point},#{other}"));
    let text = f.file.text.replace(&own, &both);
    assert_ne!(text, f.file.text);
    let single = core::mem::replace(&mut f.file.text, text);
    let c = f.read();
    assert_eq!(only(&c).locations[0].items, [point, other]);
    assert_eq!(
        (only(&c).point, only(&c).located),
        (None, Located::Unresolved)
    );
    assert_eq!(said(&c, id), ["composite_instruction_point"]);

    f.file.text = single;
    remove(&mut f.file, point);
    let c = f.read();
    assert_eq!(only(&c).locations[0].items, [point]);
    assert_eq!(
        (only(&c).point, only(&c).located),
        (None, Located::Unresolved)
    );
    assert_eq!(said(&c, id), ["composite_instruction_point"]);
    assert_eq!(said(&c, point), ["composite_malformed"]);
    assert_eq!(c.plies[only(&c).ply.unwrap()].definition, f.q);
}

/// A curve locates no point, and a point no line.
#[test]
fn what_another_group_is_located_by_does_not_stand_in() {
    for (as_written, read_as, missing) in [
        (
            InstructionKind::GuideCurve,
            InstructionKind::StrategyPoint,
            UnreadKind::InstructionPoint,
        ),
        (
            InstructionKind::StrategyPoint,
            InstructionKind::GuideCurve,
            UnreadKind::InstructionOutline,
        ),
    ] {
        let mut f = two();
        let [id, ..] = f.on_q(as_written, false);
        let text = f.file.text.replace(as_written.entity(), read_as.entity());
        assert_ne!(text, f.file.text);
        f.file.text = text;
        let c = f.read();
        assert_eq!(only(&c).kind, read_as);
        assert_eq!(only(&c).located, Located::Unresolved);
        assert_eq!(said(&c, id), [missing.name()]);
    }
}

#[test]
fn the_point_is_in_millimetres_whatever_its_representation_is_in() {
    let mut f = two();
    let [_, _, rep] = f.on_q(InstructionKind::CoreSample, false);
    let inch = f.file.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#9,#10,#3))\
         REPRESENTATION_CONTEXT('',''))",
    );
    let line = f
        .file
        .text
        .lines()
        .find(|l| l.starts_with(&format!("#{rep}=")));
    let line = line.unwrap().to_owned();
    f.file.text = f
        .file
        .text
        .replace(&line, &line.replace("#4)", &format!("#{inch})")));
    let c = f.read();
    let [x, y, z] = only(&c).point.unwrap().1;
    assert!((x - 101.6).abs() < 1e-12 && (y - 50.8).abs() < 1e-12 && z == 0.);
}

/// Three instructions on Q. With Q gone each says so for itself, and none goes to P.
#[test]
fn without_its_ply_each_instruction_says_so_and_none_moves_to_the_other() {
    let mut f = two();
    let kinds = [
        InstructionKind::NoSpliceArea,
        InstructionKind::GuideCurve,
        InstructionKind::StrategyPoint,
    ];
    let ids = kinds.map(|k| f.on_q(k, false)[0]);
    let c = f.read();
    let q = c.plies.iter().position(|p| p.definition == f.q);
    assert!(c.instructions.iter().all(|i| i.ply == q && q.is_some()));
    assert_eq!(c.unread, []);

    let (uses, q) = (f.uses_q, f.q);
    remove(&mut f.file, uses);
    remove(&mut f.file, q);
    let c = f.read();
    assert!(c.plies.iter().any(|p| p.definition == f.p));
    assert_eq!(c.instructions.len(), 3);
    for (i, id) in c.instructions.iter().zip(ids) {
        assert_eq!(i.entity, id);
        assert_eq!((i.ply, i.located), (None, Located::Read));
        assert_eq!(i.targets, [f.of_q]);
        assert_ne!(f.of_p, f.of_q);
        assert_eq!(said(&c, id), ["composite_instruction_ply"]);
    }
}

/// The document's chain, up to its definition of kind `kind`: (product, formation, definition).
fn document(f: &mut File, kind: &str, category: &str) -> [u64; 3] {
    let product = f.add("PRODUCT('PS-17','Layup rules','',(#6))");
    if !category.is_empty() {
        f.add(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('{category}','',(#{product}))"
        ));
    }
    let formation = f.add(format!("PRODUCT_DEFINITION_FORMATION('C','',#{product})"));
    let d = f.definition(kind, "", "", formation);
    [product, formation, d]
}

#[test]
fn a_document_is_there_or_not_given_or_leads_nowhere() {
    let kind = InstructionKind::GuideCurve;
    // Not given.
    let mut f = two();
    let [id, ..] = f.on_q(kind, false);
    let c = f.read();
    assert!(only(&c).documents.is_empty());
    assert_eq!(c.unread, []);

    // There: by its category, or by the definition made for it, from either end.
    for (of, category) in [
        ("PRODUCT_DEFINITION", "document"),
        ("GUIDE_CURVE_LLAI_SPECIFICATION", ""),
        ("GUIDE_CURVE_LLAI_SPECIFICATION", "document"),
    ] {
        for turned in [false, true] {
            let mut f = two();
            let [id, ..] = f.on_q(kind, turned);
            let [product, _, d] = document(&mut f.file, of, category);
            let ends = if turned { [d, id] } else { [id, d] };
            let link = f.file.add(format!(
                "PRODUCT_DEFINITION_RELATIONSHIP('','',$,#{},#{})",
                ends[0], ends[1]
            ));
            let c = f.read();
            let [given] = &only(&c).documents[..] else {
                panic!("{:?}", only(&c).documents)
            };
            assert_eq!(given.entity, link);
            let own = given.document.as_ref().unwrap();
            assert_eq!((own.definition, own.product), (d, product));
            assert_eq!(own.id, "PS-17");
            assert_eq!((&*own.name, &*own.version), ("Layup rules", "C"));
            assert_eq!(c.unread, []);
        }
    }

    // Nowhere: each record of its chain missing, and an end that names nothing.
    for lost in 0..4 {
        let mut f = two();
        let [id, ..] = f.on_q(kind, false);
        let chain = document(&mut f.file, "PRODUCT_DEFINITION", "document");
        let end = if lost == 3 {
            "$".to_owned()
        } else {
            format!("#{}", chain[2])
        };
        let link = f.file.add(format!(
            "PRODUCT_DEFINITION_RELATIONSHIP('','',$,#{id},{end})"
        ));
        if let Some(&record) = chain.get(lost) {
            remove(&mut f.file, record);
        }
        let c = f.read();
        let [given] = &only(&c).documents[..] else {
            panic!("{lost}: {:?}", only(&c).documents)
        };
        assert_eq!((given.entity, &given.document), (link, &None));
        assert_eq!(said(&c, link), ["composite_instruction_document"]);
        // The rest of the instruction is as it was.
        assert_eq!(only(&c).located, Located::Read);
        assert_eq!(c.plies[only(&c).ply.unwrap()].definition, f.q);
        assert_eq!(said(&c, id), [""; 0]);
    }

    // A document with a blank id is still a document.
    let [_, _, d] = document(&mut f.file, "PRODUCT_DEFINITION", "document");
    f.file.text = f.file.text.replace("PRODUCT('PS-17'", "PRODUCT(' '");
    f.file.add(format!(
        "PRODUCT_DEFINITION_RELATIONSHIP('','',$,#{id},#{d})"
    ));
    let c = f.read();
    assert_eq!(only(&c).documents[0].document.as_ref().unwrap().id, "");
}

/// A relationship to anything else is no document, and gives the instruction no ply.
#[test]
fn a_relationship_to_a_ply_is_no_document() {
    let mut f = two();
    let id = f.definition("STRATEGY_POINT", None);
    f.file.add(format!(
        "PRODUCT_DEFINITION_RELATIONSHIP('','',$,#{id},#{})",
        f.p
    ));
    let c = f.read();
    assert!(only(&c).documents.is_empty());
    assert_eq!((only(&c).ply, only(&c).located), (None, Located::NotGiven));
}

/// A specification is read with the instruction that names it. Alone it is named itself.
#[test]
fn a_specification_nobody_names_is_named_itself() {
    let mut f = two();
    let name = "STRATEGY_POINT_LLAI_SPECIFICATION";
    let [_, _, d] = document(&mut f.file, name, "document");
    let c = f.read();
    assert!(c.instructions.is_empty());
    assert_eq!(c.unread.len(), 1);
    assert_eq!(c.unread[0].entity, d);
    assert_eq!(c.unread[0].what, UnreadKind::Instruction(name));
}

/// Two instructions that name one document have the one, each by its own relationship.
#[test]
fn two_instructions_share_one_document() {
    let mut f = two();
    let [_, _, d] = document(&mut f.file, "PRODUCT_DEFINITION", "document");
    for kind in [InstructionKind::GuideCurve, InstructionKind::CoreSample] {
        let [id, ..] = f.on_q(kind, false);
        f.file.add(format!(
            "PRODUCT_DEFINITION_RELATIONSHIP('','',$,#{id},#{d})"
        ));
    }
    let c = f.read();
    let [a, b] = &c.instructions[..] else {
        panic!("{:?}", c.instructions)
    };
    assert_eq!(a.documents[0].document, b.documents[0].document);
    assert_eq!(a.documents[0].document.as_ref().unwrap().definition, d);
    assert_ne!(a.documents[0].entity, b.documents[0].entity);
}

/// A table is of the one plain definition of its formation. An instruction is another definition
/// of that formation, and no other part, also as a complex instance.
#[test]
fn an_instruction_is_no_second_part_of_the_formation() {
    for kind in InstructionKind::ALL {
        for complex in [false, true] {
            let mut f = two();
            f.on_q(kind, complex);
            let made = "MAKE_FROM_USAGE_OPTION(";
            let first = f.file.text.lines().find(|l| l.contains(made)).unwrap();
            let id = first[1..first.find('=').unwrap()].parse().unwrap();
            let part = f.read().tables[0].part;
            assert!(part.is_some());
            remove(&mut f.file, id);
            assert_eq!(f.read().tables[0].part, part, "{kind:?} {complex}");
        }
    }
}
