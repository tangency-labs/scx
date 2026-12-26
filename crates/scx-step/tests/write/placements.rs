// Written for solidcorex. Apache-2.0.
//! Dimensions between components of an assembly (RP 4.1 §9.3.4): each end is a shape aspect of the
//! component's own part and the way to its placement (issue #424).

use std::fmt::Write as _;

use super::*;
use scx_step::callouts::{instances_along, instances_of};
use scx_step::pmi::Placements;
use scx_step::write::OnUnwritable;

/// A plate (#1) placed twice in a pair (#3), and the pair twice in a machine (#5). The plate has two
/// faces 5 mm apart with a dimension (#50), and the pair one (#62) of 5 mm between the same face
/// of its first and its second plate.
const TEXT: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION('plate','',$,$);
#2=PRODUCT_DEFINITION_SHAPE('','',#1);
#3=PRODUCT_DEFINITION('pair','',$,$);
#4=PRODUCT_DEFINITION_SHAPE('','',#3);
#5=PRODUCT_DEFINITION('machine','',$,$);
#6=PRODUCT_DEFINITION_SHAPE('','',#5);
#11=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#3,#1,$);
#12=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#3,#1,$);
#13=NEXT_ASSEMBLY_USAGE_OCCURRENCE('3','','',#5,#3,$);
#14=NEXT_ASSEMBLY_USAGE_OCCURRENCE('4','','',#5,#3,$);
#20=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#21,#22),$);
#21=ADVANCED_FACE('',(),$,.T.);
#22=ADVANCED_FACE('',(),$,.T.);
#31=SHAPE_ASPECT('near',$,#2,.T.);
#32=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#31,#20,#21);
#33=SHAPE_ASPECT('far',$,#2,.T.);
#34=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#33,#20,#22);
#41=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#42=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#41)REPRESENTATION_ITEM('nominal value'));
#43=SHAPE_DIMENSION_REPRESENTATION('',(#42),$);
#50=DIMENSIONAL_LOCATION('linear distance','',#31,#33);
#51=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#50,#43);
#60=COMPONENT_PATH_SHAPE_ASPECT('one',$,#4,.T.,#11,#31);
#61=COMPONENT_PATH_SHAPE_ASPECT('two',$,#4,.T.,#12,#31);
#62=DIMENSIONAL_LOCATION('linear distance','',#60,#61);
#63=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#62,#43);
ENDSEC;
END-ISO-10303-21;
";

/// [`TEXT`] with the entities `more`.
fn with(more: &str) -> String {
    let (data, end) = TEXT.rsplit_once("ENDSEC;").unwrap();
    format!("{data}{more}\nENDSEC;{end}")
}

fn read_with(more: &str) -> Read {
    read_pmi(&parse(&with(more)).unwrap().exchange)
}

fn faces(ids: &[u64]) -> Vec<FileItem> {
    ids.iter().copied().map(FileItem::Face).collect()
}

fn ways(from: &[u64], to: &[u64]) -> Placements {
    Placements {
        from: from.to_vec(),
        to: to.to_vec(),
    }
}

fn distance(from: &[u64], to: &[u64], placements: Option<Placements>) -> Dimension<FileItem> {
    let measured = Measured::Distance {
        location: Location::Linear,
        from: faces(from),
        to: faces(to),
    };
    Dimension {
        placements,
        ..Dimension::new(measured, 5.0)
    }
}

/// [`TEXT`]'s own two dimensions, which nothing beside them changes.
fn own_two() -> [(u64, u64, Dimension<FileItem>); 2] {
    [
        (2, 50, distance(&[21], &[22], None)),
        (4, 62, distance(&[21], &[21], Some(ways(&[11], &[12])))),
    ]
}

/// Each dimension with the shape it is of and its entity.
fn dimensions(read: &Read) -> Vec<(u64, u64, Dimension<FileItem>)> {
    let of = |p: &scx_step::pmi::PartPmi| {
        let all = p.ids.dimension_entities.clone().into_iter();
        let all = all.zip(p.pmi.dimensions.clone());
        all.map(|(id, d)| (p.shape, id, d)).collect::<Vec<_>>()
    };
    read.parts.iter().flat_map(of).collect()
}

/// What becomes of a dimension #92 whose ends are `from` and `to` (#90 and #91 where they are given
/// as entities), beside [`TEXT`]'s own two, which are read as ever: the shape it is of and where its
/// ends are, or why it is skipped.
fn between(from: &str, to: &str, more: &str) -> Result<(u64, Placements), Skip> {
    let mut text = more.to_owned();
    let mut end = |id: u32, given: &str| {
        if given.starts_with('#') {
            return given.to_owned();
        }
        write!(text, "\n#{id}={given};").unwrap();
        format!("#{id}")
    };
    let (from, to) = (end(90, from), end(91, to));
    let text = format!(
        "{text}\n#92=DIMENSIONAL_LOCATION('linear distance','',{from},{to});\n\
         #93=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#92,#43);"
    );
    let got = read_with(&text);
    let (this, others): (Vec<_>, Vec<_>) = dimensions(&got).into_iter().partition(|d| d.1 == 92);
    assert_eq!(others, own_two());
    match (&this[..], &got.skipped[..]) {
        ([(shape, _, d)], []) => {
            assert_eq!(d.value, Some(5.0));
            Ok((*shape, d.placements.clone().unwrap()))
        }
        ([], [one]) => {
            assert_eq!(one.entity, 92);
            Err(one.why.clone())
        }
        other => panic!("{other:?}"),
    }
}

/// The file of issue #424: a distance of 5 mm in the plate, on its two faces, and one in the pair
/// between its first and second plate, on one face at both ends. The second was skipped as
/// `NoItems`.
#[test]
fn a_dimension_between_two_placements_of_one_part_names_both() {
    let got = read_with("");
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(dimensions(&got), own_two());
    // A callout's link to it finds the record, in the assembly.
    assert_eq!(got.records()[&62], (1, Record::Dimension(0)));
}

/// Two levels: from the machine through a pair to a plate, the pair first, also where the entities
/// are complex. An angle has its ways too, and an end on the assembly itself has none.
#[test]
fn a_way_of_two_levels_is_read_from_the_outermost_in() {
    let level = |id: u32, list: &str| {
        format!("#{id}=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',({list}));")
    };
    let deep = level(80, "#13,#12") + &level(81, "#14,#11");
    let on = |way: u32, aspect: u32| {
        format!("COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#{way},#{aspect})")
    };
    let want = Ok((6, ways(&[13, 12], &[14, 11])));
    assert_eq!(between(&on(80, 31), &on(81, 33), &deep), want);

    let complex = "#80=(ASSEMBLY_COMPONENT_USAGE('')MULTI_LEVEL_REFERENCE_DESIGNATOR((#13,#12))\
        PRODUCT_DEFINITION_RELATIONSHIP('','','',#5,#1)PRODUCT_DEFINITION_USAGE());"
        .to_owned()
        + &level(81, "#14,#11");
    let one = "(COMPONENT_PATH_SHAPE_ASPECT(#80,#31)SHAPE_ASPECT('',$,#6,.T.))";
    assert_eq!(between(one, &on(81, 33), &complex), want);

    // An end on a face of the machine itself.
    let own =
        "#82=SHAPE_ASPECT('',$,#6,.T.);\n#83=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#82,#20,#22);"
            .to_owned()
            + &deep;
    let want = Ok((6, ways(&[13, 12], &[])));
    assert_eq!(between(&on(80, 31), "#82", &own), want);
    let want = Ok((6, ways(&[], &[14, 11])));
    assert_eq!(between("#82", &on(81, 31), &own), want);

    let angle = read_with(
        "#44=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#45=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(1.5),#44)PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM('nominal value'));
#46=SHAPE_DIMENSION_REPRESENTATION('',(#45),$);
#92=(ANGULAR_LOCATION(.SMALL.)DIMENSIONAL_LOCATION()SHAPE_ASPECT_RELATIONSHIP('','',#60,#61));
#93=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#92,#46);",
    );
    assert_eq!(angle.skipped, vec![]);
    let measured = Measured::Angle {
        from: faces(&[21]),
        to: faces(&[21]),
    };
    let want = Dimension {
        placements: Some(ways(&[11], &[12])),
        ..Dimension::new(measured, 1.5)
    };
    assert_eq!(dimensions(&angle)[2], (4, 92, want));
}

/// A chain that does not hold together is skipped by that name, whichever end it is at, and the
/// other dimensions are read.
#[test]
fn a_chain_that_does_not_hold_together_is_skipped_by_name() {
    let list = |all: &str| format!("#80=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',{all});");
    let deep = "COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#80,#31)";
    // A second end that holds, of the machine.
    let good = "COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#81,#31)";
    let way = "#81=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',(#14,#11));";
    let want = Ok((6, ways(&[13, 11], &[14, 11])));
    assert_eq!(between(deep, good, &(list("(#13,#11)") + way)), want);

    let chains = [
        ("the inner one first", "(#11,#13)"),
        ("two uses in one assembly", "(#13,#14)"),
        ("the plate's use missing", "(#13)"),
        ("the pair's use missing", "(#11)"),
        ("no use at all", "()"),
        ("no list", "$"),
        ("an entity the file does not have", "(#13,#999)"),
        ("something that is no use", "(#13,#31)"),
        ("a value", "(#13,1.)"),
    ];
    for (what, all) in chains {
        let more = list(all) + way;
        for (from, to) in [(deep, good), (good, deep)] {
            assert_eq!(
                between(from, to, &more),
                Err(Skip::PlacementChain),
                "{what}"
            );
        }
    }

    let ends = [
        ("no way", "COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,$,#31)"),
        (
            "a way to nothing",
            "COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#999,#31)",
        ),
        (
            "no aspect",
            "COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#11,$)",
        ),
        (
            "an aspect of another part",
            "COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#11,#84)",
        ),
        (
            "of another assembly",
            "COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#11,#31)",
        ),
        (
            "of the part placed",
            "COMPONENT_PATH_SHAPE_ASPECT('',$,#2,.T.,#11,#31)",
        ),
        ("on the part, no placement said", "#31"),
        ("on the assembly above", "#84"),
    ];
    let above =
        "#84=SHAPE_ASPECT('',$,#6,.T.);\n#85=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#84,#20,#21);";
    for (what, end) in ends {
        assert_eq!(
            between(end, "#61", above),
            Err(Skip::PlacementChain),
            "{what}"
        );
        assert_eq!(
            between("#61", end, above),
            Err(Skip::PlacementChain),
            "{what}"
        );
    }
    // An end on the pair that leads on to the plate by a chain of its own.
    let nested = "COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#13,#60)";
    assert_eq!(between(nested, good, way), Err(Skip::PlacementChain));
    // Two ends that hold, of two assemblies.
    let two = between(good, "#61", way);
    assert_eq!(two, Err(Skip::PlacementChain));
    // An end the file does not have is a broken reference, as in a part.
    assert_eq!(between("#61", "#999", ""), Err(Skip::Broken));
}

/// A chain that comes back to an assembly it went through is refused, as is one deeper than the
/// product tree; the deepest one is read.
#[test]
fn a_chain_in_a_circle_or_too_deep_is_skipped() {
    // The pair in the plate: the plate is in itself.
    let circle = "#70=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#1,#3,$);
#80=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',(#11,#70,#12));";
    let end = "COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#80,#31)";
    assert_eq!(between(end, "#61", circle), Err(Skip::PlacementChain));
    // A plate in the plate.
    let own = "#70=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#1,#1,$);
#86=COMPONENT_PATH_SHAPE_ASPECT('',$,#2,.T.,#70,#31);";
    assert_eq!(between("#86", "#86", own), Err(Skip::PlacementChain));

    // `levels` assemblies, each in the one before it, and the plate in the last.
    let deep = |levels: u64| {
        let mut more = String::new();
        let mut uses = Vec::new();
        for k in 0..levels {
            let (part, used) = (1000 + 2 * k, 1001 + 2 * k);
            let within = if k + 1 == levels { 1 } else { part + 2 };
            writeln!(
                more,
                "#{part}=PRODUCT_DEFINITION('','',$,$);\n\
                 #{used}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{part},#{within},$);"
            )
            .unwrap();
            uses.push(used);
        }
        let list: Vec<String> = uses.iter().map(|u| format!("#{u}")).collect();
        writeln!(
            more,
            "#80=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',({}));\n\
             #81=PRODUCT_DEFINITION_SHAPE('','',#1000);\n\
             #86=COMPONENT_PATH_SHAPE_ASPECT('',$,#81,.T.,#80,#31);",
            list.join(",")
        )
        .unwrap();
        (between("#86", "#86", &more), uses)
    };
    let most = u64::try_from(scx_p21::product::MAX_ASSEMBLY_DEPTH).unwrap();
    let (got, uses) = deep(most);
    assert_eq!(got, Ok((81, ways(&uses, &uses))));
    assert_eq!(deep(most + 1).0, Err(Skip::PlacementChain));
    assert_eq!(deep(20_000).0, Err(Skip::PlacementChain));
}

/// Many dimensions on one long list share the room of the read: it is counted for each before it is
/// gone through, and what is past the room is skipped as too much.
#[test]
fn a_long_chain_many_dimensions_share_is_bounded() {
    let (long, many) = (20_000, 4_000);
    let uses = vec!["#70"; long].join(",");
    let mut more = format!(
        "#70=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#3,#3,$);\n\
         #80=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',({uses}));\n\
         #86=COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#80,#31);\n"
    );
    for id in 1000..1000 + many {
        writeln!(
            more,
            "#{id}=DIMENSIONAL_LOCATION('linear distance','',#86,#86);"
        )
        .unwrap();
    }
    let got = read_with(&more);
    assert_eq!(dimensions(&got), own_two());
    let of = |why: &Skip| got.skipped.iter().filter(|s| s.why == *why).count();
    let (chain, much) = (of(&Skip::PlacementChain), of(&Skip::TooManyItems));
    assert_eq!(chain + much, many);
    // 64 for each entity and for 1024 more, the list each time.
    let entities = TEXT.lines().filter(|l| l.starts_with('#')).count() + 3 + many;
    assert_eq!(chain, 64 * (entities + 1024) / long);
}

/// The ends of a dimension that is read are used, and those of one that is not are named as unused,
/// also where it is skipped only for what the dimensions of a part before it took of the room that
/// all records of the read share.
#[test]
fn the_ends_of_a_dimension_there_is_no_room_for_are_unused() {
    // 1000 items a feature, and 64 for each entity and for 1024 more: enough for 60 sizes and the
    // dimension after them, and not for 80.
    let list = vec!["#21"; 1000].join(",");
    let file = |sizes: u64| {
        let mut more = format!(
            "#35=SHAPE_ASPECT('',$,#2,.T.);\n\
             #36=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#35,#20,SET_REPRESENTATION_ITEM(({list})));\n\
             #2000=COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#11,#35);\n\
             #2001=COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#12,#35);\n\
             #2002=DIMENSIONAL_LOCATION('linear distance','',#2000,#2001);\n"
        );
        for id in 1000..1000 + sizes {
            writeln!(more, "#{id}=DIMENSIONAL_SIZE(#35,'thickness');").unwrap();
        }
        parse(&with(&more)).unwrap().exchange
    };
    for (sizes, fits) in [(60, true), (80, false)] {
        let ex = file(sizes);
        let got = read_pmi(&ex);
        let skipped = got.skipped.iter().any(|s| s.entity == 2002);
        assert_eq!(skipped, !fits, "{sizes}");
        let much = |s: &Skipped| s.why == Skip::TooManyItems;
        assert!(got.skipped.iter().all(much), "{sizes}");
        let report = read(&ex, &ReadOptions::default()).unwrap().report;
        let unused = report.warnings.iter().filter_map(|w| match w {
            ImportWarning::Unused { count, first, .. } => Some((*count, *first)),
            _ => None,
        });
        // The file's two faces are in no body, so they are named in any case.
        let want = [(2, 21), (2, 2000)];
        let want = if fits { &want[..1] } else { &want[..] };
        assert_eq!(unused.collect::<Vec<_>>(), want, "{sizes}");
    }
}

/// What else is on a component is as it was: a size or a tolerance there names no item.
#[test]
fn a_size_or_a_tolerance_on_a_component_is_skipped_as_before() {
    let got = read_with(
        "#90=DIMENSIONAL_SIZE(#60,'thickness');
#91=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#41);
#92=FLATNESS_TOLERANCE('','',#91,#60);
#93=DATUM_FEATURE('',$,#4,.T.);
#94=DATUM('',$,#4,.F.,'A');
#95=SHAPE_ASPECT_RELATIONSHIP('','',#93,#94);
#96=SHAPE_ASPECT_RELATIONSHIP('','',#93,#60);",
    );
    assert_eq!(dimensions(&got), own_two());
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [90, 92, 93].map(|id| (id, &Skip::NoItems)));
}

/// An assembly this crate writes, a plate 5 mm thick placed twice in a pair and the pair twice in
/// all, given a dimension between two plates of one pair and one between two pairs. The ways lead to
/// the instances of the product tree, the faces are the plate's one body's, and there the faces are
/// as far apart as each dimension says. The import does not name what gives the ways as unused, but
/// does where the dimension is not read.
#[test]
fn the_ways_lead_to_the_placements_the_dimension_measures_between() {
    let b = block([0.0; 3], [40.0, 30.0, 5.0]);
    let child = |part, z: f64| Child::new(part, at([0.0, 0.0, z]));
    let assembly = |name, a, b| Part {
        name,
        children: vec![a, b],
        ..Part::default()
    };
    let parts = [
        assembly("all", child(1, 0.0), child(1, 100.0)),
        assembly("pair", child(2, 0.0), child(2, 12.0)),
        Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            ..Part::default()
        },
    ];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let top = w.faces[2][0]
        .iter()
        .find(|f| f.0 == plane(&b, 2, 5.0))
        .unwrap()
        .1;
    let text = w.into_parts().0.text;
    let (ex, imp) = read_back(&text);
    let tree = &imp.read.products;
    let part = |name: &str| {
        let found = tree.parts.iter().find(|p| p.name == name);
        let definition = found.unwrap().definition;
        let shapes = named(&ex, "PRODUCT_DEFINITION_SHAPE");
        let of = |e: &Instance| e.params()[2].as_ref_id() == Some(definition);
        let shape = shapes.iter().find(|s| of(s.1)).unwrap().0;
        let uses = named(&ex, "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        let within = |e: &Instance| e.params()[3].as_ref_id() == Some(definition);
        let uses: Vec<u64> = uses.iter().filter(|u| within(u.1)).map(|u| u.0).collect();
        (shape, uses)
    };
    let ((all, pairs), (pair, plates), (plate, _)) = (part("all"), part("pair"), part("plate"));
    let rep = named(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0].0;
    let more = |second: u64| {
        format!(
            "#9000=SHAPE_ASPECT('',$,#{plate},.T.);
#9001=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9000,#{rep},#{top});
#9002=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#9010=COMPONENT_PATH_SHAPE_ASPECT('',$,#{pair},.T.,#{},#9000);
#9011=COMPONENT_PATH_SHAPE_ASPECT('',$,#{pair},.T.,#{},#9000);
#9012=DIMENSIONAL_LOCATION('linear distance','',#9010,#9011);
#9013=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#9012,#9014);
#9014=SHAPE_DIMENSION_REPRESENTATION('',(#9015),$);
#9015=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#9002)REPRESENTATION_ITEM('nominal value'));
#9020=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',(#{},#{}));
#9021=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',(#{second},#{}));
#9022=COMPONENT_PATH_SHAPE_ASPECT('',$,#{all},.T.,#9020,#9000);
#9023=COMPONENT_PATH_SHAPE_ASPECT('',$,#{all},.T.,#9021,#9000);
#9024=DIMENSIONAL_LOCATION('linear distance','',#9022,#9023);
#9025=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#9024,#9026);
#9026=SHAPE_DIMENSION_REPRESENTATION('',(#9027),$);
#9027=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(88.),#9002)REPRESENTATION_ITEM('nominal value'));",
            plates[0], plates[1], pairs[0], plates[1], plates[0],
        )
    };
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    let file = |second: u64| format!("{data}{}\nENDSEC;{end}", more(second));

    // Nothing is reported unused, the ends and their ways among it ([`read_back`]).
    let (ex, imp) = read_back(&file(pairs[1]));
    let tree = &imp.read.products;
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    let shapes: Vec<u64> = got.parts.iter().map(|p| p.shape).collect();
    let mut want = [all, pair];
    want.sort_unstable();
    assert_eq!(shapes, want);
    let back = on_bodies(&got, &imp.built);
    let height = |k: usize| {
        let world = tree.instances[k].world.placed().unwrap();
        world.apply(Point3::new(0.0, 0.0, 5.0)).z
    };
    let mut measured = Vec::new();
    for part in &back.parts {
        assert_eq!(part.left, vec![]);
        let [d] = &part.pmi.dimensions[..] else {
            panic!("{:?}", part.pmi.dimensions)
        };
        let Measured::Distance { from, to, .. } = &d.measured else {
            panic!("{d:?}")
        };
        let [Item::Face(f)] = [&from[0].item] else {
            panic!("{from:?}")
        };
        assert_eq!((from, from.len()), (to, 1));
        assert!(imp.built[from[0].body].faces.contains(&(top, *f)));
        let Placements { from, to } = d.placements.as_ref().unwrap();
        let ends = [from, to].map(|way| instances_along(way, tree));
        // One for each use of the assembly the dimension is of.
        let uses = instances_of(&ex, part.shape, tree);
        assert_eq!(ends.each_ref().map(Vec::len), [uses.len(); 2]);
        for (&a, &b) in ends[0].iter().zip(&ends[1]) {
            assert!((height(b) - height(a) - d.value.unwrap()).abs() < 1e-9);
        }
        measured.push((d.value.unwrap(), uses.len()));
    }
    measured.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(measured, [(12.0, 2), (88.0, 1)]);
    assert!(instances_along(&[], tree).is_empty());

    // The last way leads to no use: that dimension is skipped, and its ends are unused.
    let ex = parse(&file(9000)).unwrap().exchange;
    let skipped = read_pmi(&ex).skipped;
    assert_eq!(skipped.len(), 1);
    let one = (skipped[0].entity, &skipped[0].why);
    assert_eq!(one, (9024, &Skip::PlacementChain));
    let report = read(&ex, &ReadOptions::default()).unwrap().report;
    let unused = report.warnings.iter().filter_map(|w| match w {
        ImportWarning::Unused { count, first, .. } => Some((*count, *first)),
        _ => None,
    });
    assert_eq!(unused.collect::<Vec<_>>(), [(2, 9022), (2, 9020)]);
}

/// A dimension between placements is not written as one of the part's own: it is left out and named,
/// or the file is refused, and the one beside it is written.
#[test]
fn a_dimension_between_placements_is_named_and_not_written() {
    let b = block([0.0; 3], [40.0, 30.0, 5.0]);
    let (low, high) = (plane(&b, 2, 0.0), plane(&b, 2, 5.0));
    let across = |placements| Dimension {
        placements,
        ..dim(
            Measured::Distance {
                location: Location::Linear,
                from: vec![on(0, Item::Face(low))],
                to: vec![on(0, Item::Face(high))],
            },
            5.0,
            None,
            None,
            None,
        )
    };
    let pmi = Pmi {
        dimensions: vec![across(Some(ways(&[11], &[12]))), across(None)],
        ..Pmi::default()
    };
    let part = [Part {
        name: "Part",
        bodies: vec![Body::new("Body", &b)],
        pmi,
        ..Part::default()
    }];
    let opts = WriteOptions::default();
    assert_eq!(opts.unwritable, OnUnwritable::LeaveOut);
    let w = run(|cx| write(&part, 0, &opts, cx)).unwrap();
    let cause = PmiCause::Placements;
    assert_eq!(cause.name(), "step_pmi_placements");
    let left = Omitted::Pmi {
        record: Record::Dimension(0),
        cause: cause.clone(),
    };
    assert_eq!(w.omitted, [(0, left)]);
    let got = read_pmi(&w.into_parts().0.exchange);
    assert_eq!(got.parts[0].pmi.dimensions.len(), 1);
    assert_eq!(got.parts[0].pmi.dimensions[0].placements, None);
    let refused = run(|cx| write(&part, 0, &opts.refusing_unwritable(), cx));
    let want = WriteError::Pmi {
        part: 0,
        record: Record::Dimension(0),
        cause,
    };
    assert_eq!(refused.unwrap_err(), want);
}

/// A face of a placed part is on no placement until a way says which: a dimension with such an end,
/// or between two parts with no way at all, is skipped by name. The file says whose the face is by
/// the representation it names it in.
#[test]
fn a_face_of_a_placed_part_without_its_way_is_skipped() {
    let named = |id: u32, shape: u32, rep: u32| {
        format!(
            "#{id}=SHAPE_ASPECT('',$,#{shape},.T.);\n\
             #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{id},#{rep},#22);\n",
            id + 1
        )
    };
    // The plate's shape is #20, itself or by a relationship; the pair's own is #27, which places it.
    let itself = "#23=SHAPE_DEFINITION_REPRESENTATION(#2,#20);\n";
    let beside = "#23=SHAPE_DEFINITION_REPRESENTATION(#2,#24);\n\
        #24=SHAPE_REPRESENTATION('',(),$);\n\
        #25=SHAPE_REPRESENTATION_RELATIONSHIP('','',#24,#20);\n";
    let pair = "#26=SHAPE_DEFINITION_REPRESENTATION(#4,#27);\n\
        #27=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#22),$);\n\
        #28=(REPRESENTATION_RELATIONSHIP('','',#20,#27)\
        REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#29)SHAPE_REPRESENTATION_RELATIONSHIP());\n";
    for plate in [itself, beside] {
        let on_plate = format!("{plate}{pair}{}", named(82, 4, 20));
        assert_eq!(between("#82", "#61", &on_plate), Err(Skip::PlacementChain));
        assert_eq!(between("#61", "#82", &on_plate), Err(Skip::PlacementChain));
        // A face of the pair's own is where the pair is.
        let own = format!("{plate}{pair}{}", named(82, 4, 27));
        assert_eq!(between("#82", "#61", &own), Ok((4, ways(&[], &[12]))));
        // A way to the pair alone does not say which of its plates.
        let short = "COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#13,#82)";
        let whole = "COMPONENT_PATH_SHAPE_ASPECT('',$,#6,.T.,#14,#82)";
        assert_eq!(between(short, whole, &on_plate), Err(Skip::PlacementChain));
        assert_eq!(between(short, whole, &own), Ok((6, ways(&[13], &[14]))));
        // Two parts and no way.
        assert_eq!(between("#31", "#82", &own), Err(Skip::PlacementChain));
        assert_eq!(between("#82", "#31", &own), Err(Skip::PlacementChain));
    }

    // Thousands of dimensions that ask whose a representation with thousands beside it is.
    let (long, many) = (20_000, 4_000);
    let mut more = format!("{itself}{}", named(82, 4, 20));
    for id in 10_000..10_000 + long {
        writeln!(
            more,
            "#{id}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#24);"
        )
        .unwrap();
    }
    for id in 1000..1000 + many {
        writeln!(
            more,
            "#{id}=DIMENSIONAL_LOCATION('linear distance','',#82,#61);"
        )
        .unwrap();
    }
    let got = read_with(&more);
    let of = |why: &Skip| got.skipped.iter().filter(|s| s.why == *why).count();
    let (chain, much) = (of(&Skip::PlacementChain), of(&Skip::TooManyItems));
    assert!(chain > 0 && much > 0, "{chain} {much}");
    assert_eq!(chain + much, many);
}

/// The path of a dimension between placements is on the assembly itself: the record has no place
/// for the way to one on a component, so a dimension with such a path is skipped by name, as is
/// one of a part whose path is another part's.
#[test]
fn a_path_on_a_component_is_skipped_with_its_dimension() {
    let along = |from: u32, to: u32, path: &str, more: &str| {
        let got = read_with(&format!(
            "#26=SHAPE_DEFINITION_REPRESENTATION(#4,#27);
#27=SHAPE_REPRESENTATION('',(#28),$);
#28=EDGE_CURVE('',$,$,$,.T.);
#29=SHAPE_DEFINITION_REPRESENTATION(#2,#20);{more}
#92=DIMENSIONAL_LOCATION_WITH_PATH('linear distance','',#{from},#{to},{path});
#93=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#92,#43);"
        ));
        let read = dimensions(&got).into_iter().find(|d| d.1 == 92);
        let read = read.map(|(shape, _, d)| (shape, d.path, d.placements));
        read.ok_or_else(|| {
            got.skipped
                .iter()
                .map(|s| s.why.clone())
                .collect::<Vec<_>>()
        })
    };
    let edge = |shape: u32, rep: u32| {
        format!(
            "#82=SHAPE_ASPECT('',$,#{shape},.T.);
#83=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#82,#{rep},#28);"
        )
    };
    let path = vec![FileItem::Edge(28)];
    let chain = Err(vec![Skip::PlacementChain]);
    let want = Ok((4, path.clone(), Some(ways(&[11], &[12]))));
    assert_eq!(along(60, 61, "#82", &edge(4, 27)), want);
    // The plate's, by the aspect or by the representation: which plate is not said.
    assert_eq!(along(60, 61, "#82", &edge(2, 20)), chain);
    assert_eq!(along(60, 61, "#82", &edge(4, 20)), chain);
    // A dimension of the plate, along its own edge and along one of the pair.
    assert_eq!(along(31, 33, "#82", &edge(2, 20)), Ok((2, path, None)));
    assert_eq!(along(31, 33, "#82", &edge(4, 27)), chain);
}

/// The value is in the unit it is given in, whatever those of the assembly and its parts are.
#[test]
fn a_distance_between_placements_is_read_in_its_own_unit() {
    let got = read_with(
        "#44=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));
#45=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.25),#44)REPRESENTATION_ITEM('nominal value'));
#46=SHAPE_DIMENSION_REPRESENTATION('',(#45),$);
#92=DIMENSIONAL_LOCATION('linear distance','',#61,#60);
#93=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#92,#46);",
    );
    assert_eq!(got.skipped, []);
    let all = dimensions(&got);
    let (shape, _, d) = all.iter().find(|d| d.1 == 92).unwrap();
    assert_eq!((*shape, d.value), (4, Some(250.0)));
    assert_eq!(d.placements, Some(ways(&[12], &[11])));
}

/// Whose the faces are is asked of every usage an end's items come from, whichever stands first in
/// the file: one of a placed part's makes the end one without its way.
#[test]
fn every_usage_of_an_end_has_to_be_of_the_part_it_is_on() {
    const SHAPES: &str = "#23=SHAPE_DEFINITION_REPRESENTATION(#2,#20);
#26=SHAPE_DEFINITION_REPRESENTATION(#4,#27);
#27=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#28),$);
#28=ADVANCED_FACE('',(),$,.T.);
";
    let usage = |id: u32, aspect: u32, plate: bool| {
        let (rep, face) = if plate { (20, 22) } else { (27, 28) };
        format!("#{id}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{aspect},#{rep},#{face});\n")
    };
    let aspect = |id: u32, kind: &str| format!("#{id}={kind}('',$,#4,.T.);\n");
    // The faces the end on #82 is read with, from either side.
    let faces_of = |more: &str| {
        let ends = [("#82", "#61"), ("#61", "#82")].map(|(from, to)| {
            let got = read_with(&format!(
                "{SHAPES}{more}#92=DIMENSIONAL_LOCATION('linear distance','',{from},{to});
#93=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#92,#43);"
            ));
            let Some((_, _, d)) = dimensions(&got).into_iter().find(|d| d.1 == 92) else {
                let skipped = got.skipped.iter().find(|s| s.entity == 92);
                return Err(skipped.expect("the dimension").why.clone());
            };
            let Measured::Distance { from: a, to: b, .. } = d.measured else {
                panic!("{more}")
            };
            let ways = d.placements.unwrap();
            let (own, way) = if from == "#82" {
                (a, ways.from)
            } else {
                (b, ways.to)
            };
            assert_eq!(way, Vec::<u64>::new());
            Ok(own)
        });
        assert_eq!(ends[0], ends[1], "{more}");
        ends[0].clone()
    };
    let chain = Err(Skip::PlacementChain);
    let own = Ok(faces(&[28]));

    // Two usages of one aspect, the pair's own and the plate's.
    let plain = aspect(82, "SHAPE_ASPECT");
    for (a, b) in [(83, 84), (84, 83)] {
        let both = plain.clone() + &usage(a, 82, false) + &usage(b, 82, true);
        assert_eq!(faces_of(&both), chain);
        let local = plain.clone() + &usage(a, 82, false) + &usage(b, 82, false);
        assert_eq!(faces_of(&local), own);
    }

    // A second representation of the plate, or of the pair, before or after the first.
    for id in [19, 86] {
        for (shape, plate, want) in [(2, true, &chain), (4, false, &own)] {
            let more = format!(
                "#85=SHAPE_REPRESENTATION('',(),$);\n\
                 #{id}=SHAPE_DEFINITION_REPRESENTATION(#{shape},#85);\n"
            );
            assert_eq!(&faces_of(&(more + &plain + &usage(84, 82, plate))), want);
        }
    }

    // A feature of two components, a centre of two sides and a datum feature whose datum has the
    // usages.
    let two = |kind: &str, relationship: &str, part: &str| {
        let leads = |id: u32, to: u32| format!("#{id}={relationship}('','',#82,#{to});\n");
        aspect(82, kind) + &aspect(80, part) + &aspect(81, part) + &leads(87, 80) + &leads(88, 81)
    };
    let composite = two(
        "COMPOSITE_SHAPE_ASPECT",
        "SHAPE_ASPECT_RELATIONSHIP",
        "SHAPE_ASPECT",
    );
    let centre = two(
        "CENTRE_OF_SYMMETRY",
        "SHAPE_ASPECT_DERIVING_RELATIONSHIP",
        "SHAPE_ASPECT",
    );
    let datum = |id: u32| format!("#{id}=DATUM('',$,#4,.F.,'A');\n");
    let datum = aspect(82, "DATUM_FEATURE")
        + &datum(80)
        + &datum(81)
        + "#87=SHAPE_ASPECT_RELATIONSHIP('','',#82,#80);\n\
           #88=SHAPE_ASPECT_RELATIONSHIP('','',#82,#81);\n";
    let axis = Ok(vec![FileItem::Centre(28)]);
    for (feature, local) in [(&composite, &own), (&centre, &axis)] {
        for (a, b) in [(80, 81), (81, 80)] {
            let mixed = feature.clone() + &usage(83, a, false) + &usage(84, b, true);
            assert_eq!(faces_of(&mixed), chain);
            let all = feature.clone() + &usage(83, a, false) + &usage(84, b, false);
            assert_eq!(&faces_of(&all), local);
        }
        // The plate's alone, on one that says it is the pair's.
        let plates = feature.clone() + &usage(83, 80, true) + &usage(84, 81, true);
        assert_eq!(faces_of(&plates), chain);
        // One that is said to be the plate's, and one with a way of its own.
        let usages = usage(83, 80, false) + &usage(84, 81, false);
        let of_plate = feature.replace("#81=SHAPE_ASPECT('',$,#4,", "#81=SHAPE_ASPECT('',$,#2,");
        assert_ne!(&of_plate, feature);
        assert_eq!(faces_of(&(of_plate + &usages)), chain);
        let on = "#81=COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#11,#31)";
        let on_way = feature.replace("#81=SHAPE_ASPECT('',$,#4,.T.)", on);
        assert_ne!(&on_way, feature);
        assert_eq!(faces_of(&(on_way + &usages)), chain);
    }
    for (a, b) in [(80, 81), (81, 80)] {
        for (plate, want) in [(true, &chain), (false, &own)] {
            let more = datum.clone() + &usage(83, a, false) + &usage(84, b, plate);
            assert_eq!(&faces_of(&more), want);
        }
    }

    // The shape of a feature of the pair is the pair's.
    let feature = "#85=PRODUCT_DEFINITION_SHAPE('','',#82);\n\
        #86=SHAPE_DEFINITION_REPRESENTATION(#85,#89);\n\
        #89=SHAPE_REPRESENTATION('',(#28),$);\n\
        #84=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#82,#89,#28);\n";
    assert_eq!(faces_of(&(plain + feature)), own);
}

/// A path that gives a way of its own is skipped by name, whatever else it names: the record has
/// no place for that way, between placements or in a part.
#[test]
fn a_path_with_a_way_of_its_own_is_skipped() {
    let along = |from: u32, to: u32, of: u32, usage: u32| {
        let got = read_with(&format!(
            "#26=SHAPE_DEFINITION_REPRESENTATION(#4,#27);
#27=SHAPE_REPRESENTATION('',(#29),$);
#29=EDGE_CURVE('',$,$,$,.T.);
#82=COMPONENT_PATH_SHAPE_ASPECT('',$,#{of},.T.,#11,#31);
#{usage}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#82,#27,#29);
#92=DIMENSIONAL_LOCATION_WITH_PATH('linear distance','',#{from},#{to},#82);
#93=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#92,#43);"
        ));
        assert_eq!(dimensions(&got), own_two());
        got.skipped
            .into_iter()
            .map(|s| (s.entity, s.why))
            .collect::<Vec<_>>()
    };
    let chain = [(92, Skip::PlacementChain)];
    for usage in [25, 83] {
        assert_eq!(along(60, 61, 4, usage), chain);
        assert_eq!(along(31, 33, 2, usage), chain);
    }
}
