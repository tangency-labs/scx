// Written for solidcorex. Apache-2.0.
//! The numbers of user attributes and of PMI records a file states, against those read (issue
//! 428): a number that is right, one that is not, one that cannot be told, one not stated. The
//! files are written here, by the writer or by hand; the NIST files are read where they were
//! fetched. Expected values follow from what is in the files.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_p21::Exchange;
use scx_step::attributes::{self, Limits, Measure, Quantity, Unit, Value as Said};
use scx_step::pmi::counts::Count;
use scx_step::pmi::{self, Datum, Item, Note, NoteOn, On as PmiOn, Pmi};
use scx_step::validation::AttributeCount as Of;
use scx_step::validation::{Found, Kind, On, Outcome, Report, Value, Why, compare};
use scx_step::write::{Attribute, Body, Child, Part, WriteOptions};

mod validation_files;

use validation_files::{at, block, described, file};

/// The file `ex` against the attributes read within `limits` and the PMI read, with no body.
fn within(ex: &Exchange, limits: &Limits) -> Report {
    let none = BTreeMap::new();
    let (read, records) = (attributes::read(ex, limits), pmi::read(ex));
    let found = Found::new(&[], &none).attributes(&read).pmi(&records);
    compare(ex, &found)
}

fn report(ex: &Exchange) -> Report {
    within(ex, &Limits::default())
}

/// The answers for numbers of attributes.
fn said(report: &Report) -> Vec<(On, Of, Outcome)> {
    let answers = report.answers.iter();
    answers
        .filter_map(|a| match a.kind {
            Kind::Attributes(of) => Some((a.on, of, a.outcome)),
            _ => None,
        })
        .collect()
}

const fn off(stated: u64, found: u64) -> Outcome {
    Outcome::Differs {
        stated: Value::Count(stated),
        found: Value::Count(found),
    }
}

const fn not(why: Why) -> Outcome {
    Outcome::NotChecked { why }
}

/// A file of one part ([`PART`], its shape #13) with two faces (#30, #31) and an edge (#32), used
/// twice in an assembly (#42) by #44 and #45, and `entities` after them.
fn exchange(entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','3D') );\n\
         #10=PRODUCT('bracket','bracket','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #30=ADVANCED_FACE('',(),$,.T.);\n#31=ADVANCED_FACE('',(),$,.T.);\n\
         #32=EDGE_CURVE('',#33,#33,$,.T.);\n#33=VERTEX_POINT('',$);\n\
         #40=PRODUCT('pair','pair','',());\n#41=PRODUCT_DEFINITION_FORMATION('','',#40);\n\
         #42=PRODUCT_DEFINITION('design','',#41,$);\n\
         #44=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#42,#12,$);\n\
         #45=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#42,#12,$);\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// The part of [`exchange`], and the assembly.
const PART: u64 = 12;
const PAIR: u64 = 42;

/// The attribute `name` on `#target` with the value item `item`: the general property `#id`, the
/// property `#id+1`, its representation, the item, their link and the association `#id+5`.
fn attribute(id: u64, name: &str, target: u64, item: &str) -> String {
    let (p, r, i, l, a) = (id + 1, id + 2, id + 3, id + 4, id + 5);
    format!(
        "#{id}=GENERAL_PROPERTY('','{name}',$);\n#{p}=PROPERTY_DEFINITION('{name}','',#{target});\n\
         #{r}=REPRESENTATION('',(#{i}),#5);\n#{i}={item};\n\
         #{l}=PROPERTY_DEFINITION_REPRESENTATION(#{p},#{r});\n\
         #{a}=GENERAL_PROPERTY_ASSOCIATION('','',#{id},#{p});\n"
    )
}

/// A text attribute.
fn text(id: u64, target: u64) -> String {
    let item = "DESCRIPTIVE_REPRESENTATION_ITEM('','x')";
    attribute(id, &format!("t{id}"), target, item)
}

/// The property `#id` named `name` of `#target` with the numbers `counts`, each an item's name and
/// what is after it; the items from `#id+10`.
fn property(id: u64, name: &str, target: u64, counts: &[(&str, &str)]) -> String {
    let (r, l) = (id + 1, id + 2);
    let ids: Vec<u64> = (id + 10..).take(counts.len()).collect();
    let mut items = String::new();
    for (i, (name, n)) in ids.iter().zip(counts) {
        writeln!(items, "#{i}=INTEGER_REPRESENTATION_ITEM('{name}',{n});").unwrap();
    }
    let list: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    format!(
        "{items}#{id}=PROPERTY_DEFINITION('{name}','',#{target});\n\
         #{r}=REPRESENTATION('',({}),#5);\n#{l}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{r});\n",
        list.join(",")
    )
}

/// The numbers `counts` of the attributes of `#target`.
fn stated(target: u64, counts: &[(&str, &str)]) -> String {
    property(900, "attribute validation property", target, counts)
}

/// Section 8's numbers as the writer states them: a part with four attributes, one a measure, two
/// of them in a group, and one on a face, in an assembly with an attribute on one occurrence. Every
/// one is right, and with one number changed that one alone is not.
#[test]
fn what_the_writer_states_matches() {
    let b = block([10.0; 3]);
    let face = [(
        b.faces().next().unwrap().id(),
        Attribute::new("ground", Said::Boolean(true)),
    )];
    let mass = Said::Measure(Measure {
        value: 12.5,
        quantity: Quantity::Mass,
        unit: Unit::Gram,
    });
    let of = |name, value, group| Attribute { name, value, group };
    let parts = [
        Part {
            name: "part",
            bodies: vec![Body {
                face_attributes: &face,
                ..Body::new("b", &b)
            }],
            attributes: vec![
                of("coating", Said::Text("ZnNi".into()), "finish"),
                of("layers", Said::Integer(3), "finish"),
                of("factor", Said::Real(1.5), ""),
                of("mass", mass, ""),
            ],
            ..Part::default()
        },
        Part {
            name: "assembly",
            children: vec![
                Child {
                    attributes: vec![of("torque", Said::Real(2.0), "")],
                    ..Child::new(0, at([0.0; 3]))
                },
                Child::new(0, at([20.0, 0.0, 0.0])),
            ],
            ..Part::default()
        },
    ];
    let text = file(&parts, &WriteOptions::default());
    let compared = |text: &str| report(&scx_p21::parse(text).unwrap().exchange);
    let answers = said(&compared(&text));
    // Nine numbers of each part, and the group's own.
    assert_eq!(answers.len(), 19);
    assert!(
        answers.iter().all(|a| a.2 == Outcome::Matches),
        "{answers:?}"
    );
    let groups: Vec<_> = answers.iter().filter(|a| a.1 == Of::InGroup).collect();
    assert!(matches!(groups[..], [(On::Group(_), ..)]));

    for (name, right, wrong, of) in [
        ("part user attributes", 4, 5, Of::Part),
        ("real user attributes", 2, 1, Of::Real),
        ("group user attributes", 2, 3, Of::InGroup),
        ("face user attributes", 1, 0, Of::Face),
    ] {
        let was = format!("('{name}',{right}.)");
        assert_eq!(text.matches(&was).count(), 1, "{was}");
        let answers = said(&compared(
            &text.replace(&was, &format!("('{name}',{wrong}.)")),
        ));
        let differ: Vec<_> = answers
            .iter()
            .filter(|a| a.2 != Outcome::Matches)
            .map(|a| (a.1, a.2))
            .collect();
        assert_eq!(differ, [(of, off(wrong, right))]);
    }
}

/// An attribute the reader leaves out, here all but the first of a part, is not found.
#[test]
fn an_attribute_left_out_is_missing() {
    let counts = [
        ("part user attributes", "3."),
        ("text user attributes", "3."),
    ];
    let texts = text(100, PART) + &text(110, PART) + &text(120, PART);
    let ex = exchange(&(texts + &stated(PART, &counts)));
    let on = On::Part(PART);
    assert_eq!(
        said(&report(&ex)),
        [
            (on, Of::Part, Outcome::Matches),
            (on, Of::Text, Outcome::Matches)
        ]
    );
    let one = Limits {
        attributes: 1,
        ..Limits::default()
    };
    let read = within(&ex, &one);
    assert_eq!(
        said(&read),
        [(on, Of::Part, off(3, 1)), (on, Of::Text, off(3, 1))]
    );
    assert_eq!(
        read.answers[0].to_string(),
        "a part: the file states its number of attributes of its own as 3; it imported as 1"
    );
}

/// The numbers are the caller's to have compared: without its attributes, or its PMI, none is.
#[test]
fn without_what_was_read_no_number_is_checked() {
    let ex = exchange(
        &(text(100, PART)
            + &stated(PART, &[("part user attributes", "1.")])
            + &property(
                950,
                "pmi validation property",
                13,
                &[("number of datums", "0.")],
            )),
    );
    let none = BTreeMap::new();
    let report = compare(&ex, &Found::new(&[], &none));
    let of: Vec<_> = report.answers.iter().map(|a| (a.kind, a.outcome)).collect();
    assert_eq!(
        of,
        [
            (Kind::Attributes(Of::Part), not(Why::NoAttributes)),
            (Kind::Pmi(Count::Datums), not(Why::NoPmi)),
        ]
    );
}

/// An attribute on geometry is counted by what it is on, at the part whose geometry it is, and
/// one on two faces once. One on a face and an edge together is of neither kind: a number it
/// could be missing from is not checked, one that is wrong with it too differs.
#[test]
fn attributes_on_geometry_are_counted_by_what_they_are_on() {
    let aspect = |id: u64, items: &str| {
        format!(
            "#{id}=SHAPE_ASPECT('','',#13,.F.);\n\
             #{}=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#{id},$,SET_REPRESENTATION_ITEM({items}));\n",
            id + 1
        )
    };
    let entities = aspect(50, "(#30,#31)")
        + &aspect(52, "(#32)")
        + &aspect(54, "(#30,#32)")
        + &text(100, 50)
        + &text(110, 52)
        + &text(120, 54);
    let compared = |face: &str, edge: &str, texts: &str| {
        let counts = [
            ("face user attributes", face),
            ("edge user attributes", edge),
            ("text user attributes", texts),
            ("part user attributes", "0."),
        ];
        let ex = exchange(&(entities.clone() + &stated(PART, &counts)));
        let answers = said(&report(&ex));
        assert!(answers.iter().all(|a| a.0 == On::Part(PART)));
        [answers[0].2, answers[1].2, answers[2].2, answers[3].2]
    };
    let right = Outcome::Matches;
    let loose = not(Why::Attribute { entity: 125 });
    assert_eq!(compared("1.", "1.", "3."), [right; 4]);
    assert_eq!(compared("2.", "1.", "3."), [loose, right, right, right]);
    assert_eq!(
        compared("3.", "0.", "4."),
        [off(3, 1), off(0, 1), off(4, 3), right]
    );
}

/// Points, curves and surfaces that no body has count with the vertices, the edges and the faces,
/// alone and in a set of one kind, which is not read as a curve for its name. A set of points and
/// curves is of neither.
#[test]
fn attributes_on_geometry_of_no_body_are_counted_too() {
    let geometry = "#70=CARTESIAN_POINT('',(0.,0.,0.));\n#71=LINE('',#70,$);\n\
                    #72=( BOUNDED_CURVE() B_SPLINE_CURVE(1,(#70,#70),.UNSPECIFIED.,.F.,.F.) CURVE() \
                    GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') );\n\
                    #73=PLANE('',$);\n#74=CURVE_BOUNDED_SURFACE('',#73,(),.F.);\n\
                    #75=GEOMETRIC_CURVE_SET('',(#71,#72));\n#76=GEOMETRIC_CURVE_SET('',(#70));\n\
                    #77=GEOMETRIC_SET('',(#70,#71));\n#78=AXIS2_PLACEMENT_3D('',#70,$,$);\n\
                    #79=( GEOMETRIC_CURVE_SET() GEOMETRIC_REPRESENTATION_ITEM() \
                    GEOMETRIC_SET((#70)) REPRESENTATION_ITEM('') );\n\
                    #80=GEOMETRIC_CURVE_SET('',$);\n";
    for (item, of) in [
        (70, Some(Of::Vertex)),
        (71, Some(Of::Edge)),
        (72, Some(Of::Edge)),
        (73, Some(Of::Face)),
        (74, Some(Of::Face)),
        (75, Some(Of::Edge)),
        (76, Some(Of::Vertex)),
        (77, None),
        (78, None),
        (79, Some(Of::Vertex)),
        (80, None),
    ] {
        let entities = format!(
            "{geometry}#50=SHAPE_ASPECT('','',#13,.F.);\n\
             #51=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#50,$,#{item});\n{}",
            text(100, 50)
        );
        let counts = [Of::Vertex, Of::Edge, Of::Face].map(|c| (c.name(), "1."));
        let ex = exchange(&(entities + &stated(PART, &counts)));
        for (_, count, outcome) in said(&report(&ex)).into_iter().take(3) {
            let want = match of {
                Some(of) if of == count => Outcome::Matches,
                Some(_) => off(1, 0),
                // It names points and curves, and no surface.
                None if item == 77 && count == Of::Face => off(1, 0),
                None => not(Why::Attribute { entity: 105 }),
            };
            assert_eq!(outcome, want, "#{item}: {count:?}");
        }
    }
}

/// An attribute on an occurrence is counted at the assembly in which it is one, also one of a use
/// further down, and not at the part placed.
#[test]
fn attributes_on_occurrences_are_counted_at_the_assembly() {
    let entities = "#60=PRODUCT('all','all','',());\n#61=PRODUCT_DEFINITION_FORMATION('','',#60);\n\
                    #62=PRODUCT_DEFINITION('design','',#61,$);\n\
                    #64=NEXT_ASSEMBLY_USAGE_OCCURRENCE('3','','',#62,#42,$);\n\
                    #65=SPECIFIED_HIGHER_USAGE_OCCURRENCE('4','','',#62,#12,$,#64,#44);\n"
        .to_owned()
        + &text(100, 44)
        + &text(110, 45) + &text(120, 65);
    let counts = [("instance user attributes", "2.")];
    let ex = exchange(&(entities.clone() + &stated(PAIR, &counts)));
    let answers = said(&report(&ex));
    assert_eq!(answers[0], (On::Part(PAIR), Of::Instance, Outcome::Matches));
    let ex = exchange(&(entities + &stated(62, &counts)));
    assert_eq!(
        said(&report(&ex))[0],
        (On::Part(62), Of::Instance, off(2, 1))
    );
}

/// A geometric set a program keeps for itself is not looked at: neither is the number of its
/// attributes, and a number of values that is short by no more than it has is not checked.
#[test]
fn the_attributes_of_a_geometric_set_may_be_the_ones_missing() {
    let entities = "#50=SHAPE_ASPECT('','CATIA Geometric Set',#13,.F.);\n".to_owned()
        + &text(100, 50)
        + &text(110, PART);
    let compared = |texts: &str| {
        let counts = [
            ("geometric set user attributes", "1."),
            ("text user attributes", texts),
            ("part user attributes", "2."),
        ];
        let ex = exchange(&(entities.clone() + &stated(PART, &counts)));
        let report = report(&ex);
        let of = report.answers.iter().map(|a| (a.kind, a.outcome));
        of.collect::<Vec<_>>()
    };
    let missing = not(Why::Attribute { entity: 105 });
    let (texts, part) = (Kind::Attributes(Of::Text), Kind::Attributes(Of::Part));
    let set = (Kind::Other, not(Why::Unsupported));
    assert_eq!(compared("2."), [set, (texts, missing), (part, off(2, 1))]);
    assert_eq!(compared("3."), [set, (texts, off(3, 1)), (part, off(2, 1))]);
}

/// A group in a group is a group of the part too, and no attribute of the group it is in. How
/// many attributes a group has is stated of its own definition, or by a property of that; a value
/// of the group is none of its numbers.
#[test]
fn groups_and_their_attributes_are_counted() {
    let decomposes = |id: u64, group: u64, member: u64| {
        format!("#{id}=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#{group},#{member});\n")
    };
    let entities = text(100, PART)
        + &text(110, PART)
        + &text(120, PART)
        + &property(
            200,
            "inner",
            PART,
            &[("group user attributes", "2."), ("rank", "7.")],
        )
        + &property(220, "outer", PART, &[("group user attributes", "3.")])
        + &decomposes(240, 200, 101)
        + &decomposes(241, 200, 111)
        + &decomposes(242, 220, 121)
        + &decomposes(243, 220, 200)
        + &stated(PART, &[("user attribute groups", "2.")]);
    let ex = exchange(&entities);
    let report = report(&ex);
    let right = Outcome::Matches;
    let rest = |of| (On::Part(PART), of, Outcome::NotStated);
    assert_eq!(
        said(&report),
        [
            (On::Part(PART), Of::Groups, right),
            (On::Group(200), Of::InGroup, right),
            (On::Group(220), Of::InGroup, off(3, 1)),
            rest(Of::Part),
            rest(Of::Text),
        ]
    );
    assert_eq!(
        report.answers[2].to_string(),
        "attribute group 'outer': the file states its number of attributes as 3; it imported as 1"
    );

    let of_group = property(
        300,
        "attribute validation property",
        200,
        &[
            ("group user attributes", "2."),
            ("part user attributes", "2."),
        ],
    );
    let ex = exchange(&(entities.replace("('group user attributes',2.)", "('',2.)") + &of_group));
    assert_eq!(
        said(&self::report(&ex))[..2],
        [
            (On::Group(200), Of::InGroup, right),
            (On::Group(200), Of::Part, not(Why::NotOfAPart)),
        ]
    );
}

/// The answers for the groups of [`PART`] and of the assembly, and for the attributes in each.
fn of_groups(entities: &str) -> Vec<(On, Of, Outcome)> {
    let mut said = said(&report(&exchange(entities)));
    said.retain(|a| matches!(a.1, Of::Groups | Of::InGroup));
    said
}

/// A group among the general properties (section 5.2.1) counts as one among the properties (5.2.2):
/// a file that has both forms of it has one group, known by the property that defines it. A general
/// property that is a group of two parts is one of each.
#[test]
fn a_group_of_general_properties_is_counted_too() {
    let general = |id: u64, group: u64, member: u64| {
        format!("#{id}=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#{group},#{member});\n")
    };
    let own = |id: u64, group: u64, member: u64| {
        format!("#{id}=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#{group},#{member});\n")
    };
    // The general property #300, which `property` #id defines on #target with its members' number.
    let defined = |id: u64, target: u64, members: &str| {
        property(id, "finish", target, &[("group user attributes", members)])
            + &format!(
                "#{}=GENERAL_PROPERTY_ASSOCIATION('','',#300,#{id});\n",
                id + 3
            )
    };
    let two =
        "#300=GENERAL_PROPERTY('','finish',$);\n".to_owned() + &text(100, PART) + &text(110, PART);
    let one = || stated(PART, &[("user attribute groups", "1.")]);
    let right = Outcome::Matches;
    let members = |id| (On::Group(id), Of::InGroup, right);
    let groups = |id| (On::Part(id), Of::Groups, right);

    let among_general = general(240, 300, 100) + &general(241, 300, 110);
    let on_part = defined(200, PART, "2.");
    let mut entities = two.clone() + &among_general + &on_part + &one();
    assert_eq!(of_groups(&entities), [groups(PART), members(200)]);
    // Both forms of the one, and one form for each member.
    entities += &(own(250, 200, 101) + &own(251, 200, 111));
    assert_eq!(of_groups(&entities), [groups(PART), members(200)]);
    let mixed = two.clone() + &general(240, 300, 100) + &own(251, 200, 111) + &on_part + &one();
    assert_eq!(of_groups(&mixed), [groups(PART), members(200)]);
    // By the shape of the part, and with no definition.
    let on_shape = two.clone() + &among_general + &defined(200, 13, "2.") + &one();
    assert_eq!(of_groups(&on_shape), [groups(PART), members(200)]);
    let bare = two.clone() + &among_general + &one();
    assert_eq!(of_groups(&bare), [groups(PART)]);

    // One attribute of each part, in a group of the same general property.
    let shared = two.replace("'','x'", "'','y'").replace(
        "#111=PROPERTY_DEFINITION('t110','',#12)",
        "#111=PROPERTY_DEFINITION('t110','',#42)",
    ) + &among_general;
    let counts = [("user attribute groups", "1.")];
    let both = one() + &property(950, "attribute validation property", PAIR, &counts);
    assert_eq!(
        of_groups(&(shared.clone() + &both)),
        [groups(PART), groups(PAIR)]
    );
    // Defined at the first part alone, it has that part's attribute there and not the other's.
    let first = defined(200, PART, "1.");
    assert_eq!(
        of_groups(&(shared.clone() + &first + &both)),
        [groups(PART), groups(PAIR), members(200)]
    );
    let each = defined(200, PART, "1.") + &defined(220, PAIR, "1.");
    assert_eq!(
        of_groups(&(shared + &each + &both)),
        [groups(PART), groups(PAIR), members(200), members(220)]
    );
}

/// General properties in each other, a group of many parts each, are counted no further than the
/// file has entities. The numbers of groups are not compared then, and those of attributes are.
#[test]
fn groups_that_many_parts_share_end() {
    let long = 2000;
    let mut entities = String::new();
    for k in 0..long {
        let (group, link) = (10_000 + 2 * k, 10_001 + 2 * k);
        writeln!(
            entities,
            "#{group}=GENERAL_PROPERTY('','g',$);\n\
             #{link}=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#{},#{group});",
            group + 2
        )
        .unwrap();
    }
    writeln!(
        entities,
        "#{}=GENERAL_PROPERTY('','g',$);",
        10_000 + 2 * long
    )
    .unwrap();
    let mut last = 0;
    for k in 0..long {
        let part = 20_000 + 10 * k;
        writeln!(
            entities,
            "#{part}=PRODUCT_DEFINITION('design','',#11,$);\n\
             #{}=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#10000,#{});\n{}",
            part + 7,
            part + 1,
            text(part + 1, part)
        )
        .unwrap();
        last = part;
    }
    let counts = [
        ("user attribute groups", "2001."),
        ("text user attributes", "1."),
    ];
    let ex = exchange(&(entities + &stated(last, &counts)));
    let of_last: Vec<_> = said(&report(&ex))
        .into_iter()
        .filter(|a| a.0 == On::Part(last) && a.2 != Outcome::NotStated)
        .collect();
    assert_eq!(
        of_last,
        [
            (On::Part(last), Of::Groups, not(Why::TooMany)),
            (On::Part(last), Of::Text, Outcome::Matches),
        ]
    );
}

/// The numbers of a part may be on its shape, also where that is a complex instance: a property by
/// its supertype, and no group of attributes, whatever it is the shape of.
#[test]
fn a_complex_shape_is_no_group() {
    let shape = "#14=( PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#12) );\n";
    let counts = [
        ("part user attributes", "2."),
        ("user attribute groups", "1."),
    ];
    let entities = shape.to_owned()
        + &text(100, 14)
        + &text(110, PART)
        + &property(200, "finish", 14, &[("group user attributes", "1.")])
        + "#240=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#200,#101);\n"
        + &stated(14, &counts);
    let on = On::Part(PART);
    assert_eq!(
        said(&report(&exchange(&entities))),
        [
            (on, Of::Part, Outcome::Matches),
            (on, Of::Groups, Outcome::Matches),
            (On::Group(200), Of::InGroup, Outcome::Matches),
            (on, Of::Text, Outcome::NotStated),
        ]
    );

    // The shape of a product, which this crate has nothing of: of no part, and no group either.
    let counts = [("group user attributes", "1.")];
    for shape in [
        "#14=PRODUCT_DEFINITION_SHAPE('','',#10);\n",
        "#14=( PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#10) );\n",
    ] {
        assert_eq!(
            said(&report(&exchange(
                &(shape.to_owned() + &stated(14, &counts))
            ))),
            [(On::Other(Some(14)), Of::InGroup, not(Why::NotOfAPart))]
        );
    }
}

/// The older form of a count, a `VALUE_REPRESENTATION_ITEM` of a `NUMERIC_MEASURE`, reads as the
/// newer one. A number that is no whole one reads as none, and an attribute that a property alone
/// states, which is not in the practice's form, is not counted.
#[test]
fn a_count_reads_in_both_forms() {
    let alone = "#200=PROPERTY_DEFINITION('grade','',#12);\n#201=REPRESENTATION('',(#202),#5);\n\
                 #202=DESCRIPTIVE_REPRESENTATION_ITEM('','8.8');\n\
                 #203=PROPERTY_DEFINITION_REPRESENTATION(#200,#201);\n";
    let ex = exchange(
        &(text(100, PART)
            + alone
            + &stated(
                PART,
                &[
                    ("text user attributes", "1."),
                    ("real user attributes", "0.5"),
                    ("integer user attributes", "-1."),
                ],
            )),
    );
    // Both are attributes to the reader.
    assert_eq!(
        attributes::read(&ex, &Limits::default()).attributes.len(),
        2
    );
    let on = On::Part(PART);
    let bad = |entity| not(Why::Unreadable { entity });
    assert_eq!(
        said(&report(&ex))[..3],
        [
            (on, Of::Text, Outcome::Matches),
            (on, Of::Real, bad(911)),
            (on, Of::Integer, bad(912)),
        ]
    );
    let old = "#910=VALUE_REPRESENTATION_ITEM(' Part user attributes',NUMERIC_MEASURE(1.));\n\
               #900=PROPERTY_DEFINITION('attribute validation property',$,#13);\n\
               #901=REPRESENTATION('',(#910),#5);\n#902=PROPERTY_DEFINITION_REPRESENTATION(#900,#901);\n";
    let ex = exchange(&(text(100, PART) + old));
    assert_eq!(
        said(&report(&ex)),
        [
            (on, Of::Part, Outcome::Matches),
            (on, Of::Text, Outcome::NotStated)
        ]
    );
}

/// Files of a schema with no items for whole and for real numbers have one form for both: a number
/// in it is a real one, and where the file counts it as a whole one its numbers are not checked.
/// One with a fraction is a real one for certain.
#[test]
fn a_whole_number_in_the_form_of_a_real_one_may_be_either() {
    let number = |id, x| {
        let item = format!("VALUE_REPRESENTATION_ITEM('',NUMERIC_MEASURE({x}))");
        attribute(id, "n", PART, &item)
    };
    let entities = number(100, "7.") + &number(110, "7.5") + &number(120, "8.");
    let compared = |integers: &str, reals: &str| {
        let counts = [
            ("integer user attributes", integers),
            ("real user attributes", reals),
        ];
        let ex = exchange(&(entities.clone() + &stated(PART, &counts)));
        let answers = said(&report(&ex));
        [answers[0].2, answers[1].2]
    };
    let either = not(Why::Attribute { entity: 105 });
    assert_eq!(compared("0.", "3."), [Outcome::Matches; 2]);
    assert_eq!(compared("2.", "1."), [either; 2]);
    assert_eq!(compared("3.", "0."), [off(3, 0), off(0, 3)]);
}

/// A material written as an attribute has a place of its own, so it is not among the attributes
/// read; the file may count it as one, or not.
#[test]
fn a_material_written_as_an_attribute_may_be_counted() {
    let item = "DESCRIPTIVE_REPRESENTATION_ITEM('material name','steel')";
    let entities = attribute(100, "material property", PART, item) + &text(110, PART);
    let read = attributes::read(&exchange(&entities), &Limits::default());
    assert_eq!(read.left_out[0].reason, attributes::Reason::Material);
    let compared = |n: &str| {
        let counts = [("part user attributes", n), ("text user attributes", n)];
        let ex = exchange(&(entities.clone() + &stated(PART, &counts)));
        let answers = said(&report(&ex));
        [answers[0].2, answers[1].2]
    };
    assert_eq!(compared("1."), [Outcome::Matches; 2]);
    assert_eq!(compared("2."), [not(Why::Attribute { entity: 105 }); 2]);
    assert_eq!(compared("3."), [off(3, 1); 2]);
}

/// Groups that are in each other, and a chain of many, end.
#[test]
fn groups_in_a_circle_are_counted_once() {
    let mut entities = text(100, PART);
    for (id, name) in [(200, "a"), (220, "b")] {
        entities += &property(id, name, PART, &[]);
    }
    for (id, group, member) in [(240, 200, 101), (241, 220, 200), (242, 200, 220)] {
        writeln!(
            entities,
            "#{id}=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#{group},#{member});"
        )
        .unwrap();
    }
    let ex = exchange(&(entities + &stated(PART, &[("user attribute groups", "2.")])));
    assert_eq!(
        said(&report(&ex))[0],
        (On::Part(PART), Of::Groups, Outcome::Matches)
    );
}

/// The numbers of a part's PMI: those the writer states match, a changed one differs, one of a
/// name nothing here reads is said not to be checked, and one on the part's definition, where the
/// PMI reader does not look, too.
#[test]
fn the_numbers_of_pmi_records_are_compared() {
    let b = block([10.0; 3]);
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let datum = |letters: &str, face| Datum {
        letters: letters.into(),
        items: vec![PmiOn {
            body: 0,
            item: Item::Face(face),
        }],
    };
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("b", &b)],
        pmi: Pmi {
            datums: vec![datum("A", faces[0]), datum("B", faces[1])],
            notes: vec![Note::new("Deburr", NoteOn::Part)],
            ..Pmi::default()
        },
        ..Part::default()
    }];
    let text = file(&parts, &WriteOptions::default());
    let compared = |text: &str| {
        let report = report(&scx_p21::parse(text).unwrap().exchange);
        let answers = report.answers.into_iter().filter_map(|a| match a.kind {
            Kind::Pmi(count) => Some((count, a.outcome)),
            _ => None,
        });
        answers.collect::<Vec<_>>()
    };
    let answers = compared(&text);
    let written = Count::WRITTEN.len() + Count::OF_NOTES.len();
    assert_eq!(answers.len(), written);
    assert!(
        answers.iter().all(|a| a.1 == Outcome::Matches),
        "{answers:?}"
    );
    for (count, read) in [(Count::Datums, 2), (Count::NotesOnPart, 1)] {
        let item = |n| format!("'{}',{n}.", count.name());
        let changed = text.replace(&item(read), &item(3));
        assert_ne!(changed, text);
        let differ: Vec<_> = compared(&changed)
            .into_iter()
            .filter(|a| a.1 != Outcome::Matches)
            .collect();
        assert_eq!(differ, [(count, off(3, read))]);
    }

    let name = "pmi validation property";
    let counts = [("number of datums", "0."), ("number of views", "4.")];
    let ex =
        exchange(&(property(900, name, 13, &counts) + &property(950, name, PART, &counts[..1])));
    let answers: Vec<_> = report(&ex)
        .answers
        .into_iter()
        .map(|a| (a.on, a.kind, a.property.unwrap(), a.outcome))
        .collect();
    let on = On::Part(PART);
    let datums = Kind::Pmi(Count::Datums);
    assert_eq!(
        answers,
        [
            (on, datums, 900, Outcome::Matches),
            (on, Kind::Other, 900, not(Why::Unsupported)),
            (on, datums, 950, not(Why::Unsupported)),
        ]
    );
}

/// The NIST files (US Government works, fetched by `cargo xtask corpus fetch nist-pmi`, never
/// committed): nine of them state 42 numbers of attributes, of which 40 are as they are read.
/// The one of geometric sets is not checked, nor is the number of integers of `ctc_05`: it writes
/// its two, a file's size and a standard's number, in the form for real numbers. The numbers of PMI records differ where, and as,
/// [`pmi::counts::check`] says. Without `SCX_CORPUS_CACHE` the test says so and passes.
#[test]
fn the_numbers_of_the_nist_files_match() {
    let Some(cache) = std::env::var_os("SCX_CORPUS_CACHE") else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST files are not read");
        return;
    };
    let dir = std::path::Path::new(&cache).join("nist-pmi/NIST-PMI-STEP-Files");
    let Ok(list) = std::fs::read_dir(dir) else {
        eprintln!("no NIST files under SCX_CORPUS_CACHE: not read");
        return;
    };
    let limits = Limits {
        attributes: 1000,
        ..Limits::default()
    };
    let (mut files, mut all, mut sets, mut others) = (0, 0, 0, Vec::new());
    for path in list.map(|f| f.unwrap().path()) {
        if path.extension().is_none_or(|e| e != "stp") {
            continue;
        }
        let text = String::from_utf8_lossy(&std::fs::read(&path).unwrap()).into_owned();
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let report = within(&ex, &limits);
        let (mut numbers, mut differ) = (0, Vec::new());
        for a in &report.answers {
            match (a.kind, a.outcome) {
                (_, Outcome::NotStated) => {}
                (Kind::Attributes(of), outcome) => {
                    numbers += 1;
                    if outcome != Outcome::Matches {
                        others.push((of, outcome));
                    }
                }
                (Kind::Pmi(count), Outcome::Differs { stated, found }) => {
                    differ.push((count, stated, found));
                }
                (Kind::Other, Outcome::NotChecked { .. }) => {
                    let item = ex.get(a.item.unwrap_or(0));
                    let name = item.and_then(|e| e.params()[0].as_str());
                    sets += usize::from(name == Some("geometric set user attributes"));
                }
                _ => {}
            }
        }
        files += usize::from(numbers > 0);
        all += numbers;
        let expected: Vec<_> = pmi::counts::check(&ex, &pmi::read(&ex))
            .mismatches
            .into_iter()
            .map(|m| (m.count, Value::Count(m.stated), Value::Count(m.read)))
            .collect();
        assert_eq!(differ, expected, "{}", path.display());
    }
    assert_eq!((files, all, sets), (9, 41, 1));
    assert_eq!(others, [(Of::Integer, not(Why::Attribute { entity: 17 }))]);
}

/// The numbers of a part's PMI are read in every form those of its attributes are, by the check of
/// the PMI too: a value item of a count or of a plain number, and complex instances.
#[test]
fn a_number_of_pmi_records_reads_in_every_form() {
    let simple = |item: &str| format!("#910={item};\n");
    let complex =
        |item: &str| format!("#910=( {item} REPRESENTATION_ITEM('number of datums') );\n");
    let property = "#900=PROPERTY_DEFINITION('pmi validation property','',#13);\n\
                    #901=REPRESENTATION('',(#910),#5);\n\
                    #902=PROPERTY_DEFINITION_REPRESENTATION(#900,#901);\n";
    let name = "'number of datums'";
    for (n, outcome) in [(0, Outcome::Matches), (3, off(3, 0))] {
        for item in [
            simple(&format!("INTEGER_REPRESENTATION_ITEM({name},{n}.)")),
            simple(&format!(
                "VALUE_REPRESENTATION_ITEM({name},COUNT_MEASURE({n}.))"
            )),
            simple(&format!(
                "VALUE_REPRESENTATION_ITEM({name},NUMERIC_MEASURE({n}.))"
            )),
            complex(&format!("INTEGER_REPRESENTATION_ITEM({n}.)")),
            complex(&format!(
                "INTEGER_REPRESENTATION_ITEM() LITERAL_NUMBER({n})"
            )),
            complex(&format!("VALUE_REPRESENTATION_ITEM(COUNT_MEASURE({n}.))")),
        ] {
            let ex = exchange(&(item.clone() + property));
            let answers: Vec<_> = report(&ex)
                .answers
                .into_iter()
                .map(|a| (a.on, a.kind, a.outcome))
                .collect();
            let datums = Kind::Pmi(Count::Datums);
            assert_eq!(answers, [(On::Part(PART), datums, outcome)], "{item}");
            let stated = pmi::counts::stated(&ex).stated;
            let [figure] = &stated[..] else {
                panic!("{item}: {stated:?}")
            };
            assert_eq!(
                (figure.shape, figure.count, figure.value),
                (13, Count::Datums, n)
            );
        }
    }
}

/// The attributes a file may count another way make up only for numbers they may be in: a
/// material on one part hides nothing at another, and one on a face and an edge nothing of the
/// vertices. Where the reader lost one itself, a short number is a difference, whatever else there is.
#[test]
fn what_may_be_counted_another_way_hides_no_other_loss() {
    let steel = "DESCRIPTIVE_REPRESENTATION_ITEM('material name','steel')";
    let material = |target| attribute(100, "material property", target, steel);
    let numbers = [
        ("part user attributes", "2."),
        ("text user attributes", "2."),
        ("boolean user attributes", "1."),
    ];
    let compared = |entities: &str, limit: usize| {
        let ex = exchange(&(entities.to_owned() + &stated(PART, &numbers)));
        let limits = Limits {
            attributes: limit,
            ..Limits::default()
        };
        let answers = said(&within(&ex, &limits));
        [answers[0].2, answers[1].2, answers[2].2]
    };
    let may = not(Why::Attribute { entity: 105 });
    // On the part itself it may be the missing one, and it is no yes or no.
    let here = compared(&(material(PART) + &text(110, PART)), 9);
    assert_eq!(here, [may, may, off(1, 0)]);
    let there = compared(&(material(PAIR) + &text(110, PART)), 9);
    assert_eq!(there, [off(2, 1), off(2, 1), off(1, 0)]);
    // The second text is over the limit. Of which type it was the reader does not say.
    let lost = material(PART) + &text(110, PART) + &text(120, PART);
    assert_eq!(compared(&lost, 9)[..2], [Outcome::Matches; 2]);
    assert_eq!(compared(&lost, 1), [off(2, 1), may, off(1, 0)]);

    let both = "#50=SHAPE_ASPECT('','',#13,.F.);\n#51=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',\
                #50,$,SET_REPRESENTATION_ITEM((#30,#32)));\n";
    let counts = [Of::Face, Of::Edge, Of::Vertex, Of::Solid, Of::Part].map(|c| (c.name(), "1."));
    let ex = exchange(&(both.to_owned() + &text(100, 50) + &stated(PART, &counts)));
    let answers: Vec<_> = said(&report(&ex)).into_iter().map(|a| a.2).collect();
    assert_eq!(answers[..5], [may, may, off(1, 0), off(1, 0), off(1, 0)]);
}

/// A property with two associations is read twice. It is counted once, and may be counted twice:
/// it does not stand in for an attribute that was lost, which would make the number match.
#[test]
fn an_attribute_given_twice_does_not_stand_for_a_lost_one() {
    let again = "#130=GENERAL_PROPERTY('','other',$);\n\
                 #131=GENERAL_PROPERTY_ASSOCIATION('','',#130,#101);\n";
    let entities = text(100, PART)
        + again
        + &property(200, "g", PART, &[("group user attributes", "2.")])
        + "#240=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#200,#101);\n";
    let read = attributes::read(&exchange(&entities), &Limits::default());
    assert_eq!(read.attributes.len(), 2);
    let compared = |n: &str| {
        let counts = [("part user attributes", n), ("text user attributes", n)];
        let ex = exchange(&(entities.clone() + &stated(PART, &counts)));
        said(&report(&ex))
            .into_iter()
            .map(|a| a.2)
            .collect::<Vec<_>>()
    };
    let right = Outcome::Matches;
    let may = not(Why::Attribute { entity: 131 });
    assert_eq!(compared("1."), [right, right, may]);
    assert_eq!(compared("2."), [may; 3]);
    assert_eq!(compared("3."), [off(3, 1), off(3, 1), may]);
}

/// An attribute that the file has in two groups is in one of them or in both: neither number is a
/// difference, nor that of the part's groups. A group beside them has its own number checked, and
/// the order in which the file has its entities changes nothing.
#[test]
fn an_attribute_in_two_groups_is_no_difference() {
    let member = |id: u64, group: u64, member: u64| {
        format!("#{id}=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#{group},#{member});\n")
    };
    let group = |id, n| property(id, "g", PART, &[("group user attributes", n)]);
    let entities = text(100, PART)
        + &text(110, PART)
        + &group(200, "1.")
        + &group(220, "1.")
        + &group(240, "2.")
        + &member(260, 200, 101)
        + &member(261, 220, 101)
        + &member(262, 240, 111)
        + &stated(PART, &[("user attribute groups", "3.")]);
    let backwards: String = entities.lines().rev().flat_map(|l| [l, "\n"]).collect();
    let right = Outcome::Matches;
    let may = not(Why::Attribute { entity: 105 });
    for entities in [entities, backwards] {
        let mut groups = of_groups(&entities);
        groups.sort_by_key(|a| (a.0, a.1));
        assert_eq!(
            groups,
            [
                (On::Part(PART), Of::Groups, may),
                (On::Group(200), Of::InGroup, right),
                (On::Group(220), Of::InGroup, may),
                (On::Group(240), Of::InGroup, off(2, 1)),
            ]
        );
    }
}

/// What the writer makes of attributes and of PMI together reads back with every number right, and
/// so it does where the file has its group among the general properties too. Without PMI those
/// numbers are gone and the others stay; without validation there is none.
#[test]
fn attributes_and_pmi_are_written_and_read_back_together() {
    let b = block([10.0; 3]);
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let of = |name, value, group| Attribute { name, value, group };
    let of_faces = [
        (faces[0], of("ground", Said::Boolean(true), "finish")),
        (faces[2], of("roughness", Said::Real(0.8), "")),
    ];
    let datum = Datum {
        letters: "A".into(),
        items: vec![PmiOn {
            body: 0,
            item: Item::Face(faces[0]),
        }],
    };
    let written = |datums: Vec<_>, opts: &WriteOptions| {
        let part = Part {
            name: "part",
            bodies: vec![Body {
                face_attributes: &of_faces,
                ..Body::new("b", &b)
            }],
            attributes: vec![
                of("coating", Said::Text("ZnNi".into()), "finish"),
                of("layers", Said::Integer(3), ""),
            ],
            pmi: Pmi {
                datums,
                ..Pmi::default()
            },
            ..Part::default()
        };
        file(&[part], opts)
    };
    let numbers = |text: &str| {
        let report = report(&scx_p21::parse(text).unwrap().exchange);
        let (mut attributes, mut records) = (0, 0);
        for a in &report.answers {
            match a.kind {
                Kind::Attributes(_) => attributes += 1,
                Kind::Pmi(_) => records += 1,
                _ => continue,
            }
            assert_eq!(a.outcome, Outcome::Matches, "{a}");
        }
        (attributes, records)
    };
    let opts = WriteOptions::default();
    let both = written(vec![datum.clone()], &opts);
    let (attributes, records) = numbers(&both);
    assert_eq!(records, Count::WRITTEN.len());
    assert_eq!(numbers(&written(Vec::new(), &opts)), (attributes, 0));

    // The same groups by the general properties of what the file has.
    let ex = scx_p21::parse(&both).unwrap().exchange;
    let at = |p: &[scx_p21::exchange::Param], k: usize| p[k].as_ref_id().unwrap();
    let general: BTreeMap<u64, u64> = ex
        .instances()
        .filter_map(|(_, e)| e.record("GENERAL_PROPERTY_ASSOCIATION"))
        .map(|p| (at(p, 3), at(p, 2)))
        .collect();
    let mut more = String::new();
    for (k, p) in ex
        .instances()
        .filter_map(|(_, e)| e.record("PROPERTY_DEFINITION_RELATIONSHIP"))
        .enumerate()
    {
        let (group, member) = (at(p, 2), general[&at(p, 3)]);
        // The writer gives a group no general property of its own.
        assert!(!general.contains_key(&group));
        let id = 900_000 + 10 * k;
        writeln!(
            more,
            "#{id}=GENERAL_PROPERTY('','finish',$);\n\
             #{}=GENERAL_PROPERTY_ASSOCIATION('','',#{id},#{group});\n\
             #{}=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#{id},#{member});",
            id + 1,
            id + 2
        )
        .unwrap();
    }
    // One attribute of the part and one of a face, each in a group of its own.
    assert_eq!(more.lines().count(), 6);
    let end = both.rfind("ENDSEC;").unwrap();
    let forms = format!("{}{more}{}", &both[..end], &both[end..]);
    // A group's own number is no attribute, also where the group has a general property.
    let read = |text: &str| {
        let ex = scx_p21::parse(text).unwrap().exchange;
        let read = attributes::read(&ex, &Limits::default());
        let groups = read.left_out.iter();
        let groups = groups.filter(|l| l.reason == attributes::Reason::Group);
        (read.attributes.len(), groups.count())
    };
    assert_eq!((read(&both), read(&forms)), ((4, 0), (4, 2)));
    assert_eq!(numbers(&forms), (attributes, records));

    let bare = written(vec![datum], &opts.without_validation());
    let report = report(&scx_p21::parse(&bare).unwrap().exchange);
    let answers = said(&report);
    assert!(!answers.is_empty());
    assert!(answers.iter().all(|a| a.2 == Outcome::NotStated));
}

/// Many properties that share one long list of numbers of PMI are read to the limit and no further.
#[test]
fn shared_numbers_of_pmi_records_end() {
    let long = 20_000_u64;
    let mut entities = String::new();
    let list: Vec<String> = (0..long).map(|k| format!("#{}", 100_000 + k)).collect();
    for item in &list {
        writeln!(
            entities,
            "{item}=INTEGER_REPRESENTATION_ITEM('number of datums',0.);"
        )
        .unwrap();
    }
    writeln!(
        entities,
        "#99999=REPRESENTATION('',({}),#5);",
        list.join(",")
    )
    .unwrap();
    for k in 0..long {
        let (p, l) = (200_000 + 2 * k, 200_001 + 2 * k);
        writeln!(
            entities,
            "#{p}=PROPERTY_DEFINITION('pmi validation property','',#13);\n\
             #{l}=PROPERTY_DEFINITION_REPRESENTATION(#{p},#99999);"
        )
        .unwrap();
    }
    let answers = report(&exchange(&entities)).answers;
    assert_eq!(answers.last().unwrap().outcome, not(Why::TooMany));
}

/// Numbers of PMI go by the shape they are on: what the part's definition or a second shape of it
/// states of the same representation is answered for itself, whichever comes first. The same shape
/// with the same representation again is one statement.
#[test]
fn pmi_numbers_that_share_a_representation_are_each_answered() {
    let first = property(
        900,
        "pmi validation property",
        13,
        &[("number of datums", "1.")],
    );
    let datums = Kind::Pmi(Count::Datums);
    let part = On::Part(PART);
    // The property #950 on `target`, whose representation is #901's, by the link `link`.
    let answers = |link: u64, target: u64| {
        let ex = exchange(&format!(
            "{first}#14=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
             #46=PRODUCT_DEFINITION_SHAPE('','',#44);\n\
             #950=PROPERTY_DEFINITION('pmi validation property','',#{target});\n\
             #{link}=PROPERTY_DEFINITION_REPRESENTATION(#950,#901);\n"
        ));
        let mut answers: Vec<_> = report(&ex)
            .answers
            .into_iter()
            .map(|a| (a.property, a.on, a.kind, a.outcome))
            .collect();
        answers.sort_by_key(|a| a.0);
        answers
    };
    let own = (Some(900), part, datums, off(1, 0));
    for link in [952, 899] {
        for (target, on, outcome) in [
            (12, part, not(Why::Unsupported)),
            (14, part, off(1, 0)),
            (44, On::Occurrence(44), not(Why::NotOfAPart)),
            (46, On::Occurrence(44), not(Why::NotOfAPart)),
        ] {
            let other = (Some(950), on, datums, outcome);
            assert_eq!(answers(link, target), [own, other], "#{target} by #{link}");
        }
        assert_eq!(answers(link, 13).len(), 1);
    }
}

fn decomposes(id: u64, group: u64, member: u64) -> String {
    format!("#{id}=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#{group},#{member});\n")
}

fn group(id: u64, n: u64) -> String {
    let n = format!("{n}.");
    property(id, "g", PART, &[("group user attributes", &n)])
}

fn groups_of_part(n: u64) -> String {
    stated(PART, &[("user attribute groups", &format!("{n}."))])
}

/// One attribute in two groups gives each at most one attribute, and the part one group or two. A
/// number past that is a difference, on either side.
#[test]
fn an_attribute_in_two_groups_explains_no_more_than_itself() {
    let may = not(Why::Attribute { entity: 105 });
    let answers = |[a, b, of_part]: [u64; 3]| {
        let entities = text(100, PART)
            + &group(200, a)
            + &group(220, b)
            + &decomposes(260, 200, 101)
            + &decomposes(261, 220, 101)
            + &groups_of_part(of_part);
        let backwards: String = entities.lines().rev().flat_map(|l| [l, "\n"]).collect();
        let of = |entities: &str| {
            let mut groups = of_groups(entities);
            groups.sort_by_key(|a| (a.0, a.1));
            [groups[1].2, groups[2].2, groups[0].2]
        };
        assert_eq!(of(&entities), of(&backwards));
        of(&entities)
    };
    let right = Outcome::Matches;
    assert_eq!(answers([90, 90, 99]), [off(90, 1), off(90, 0), off(99, 1)]);
    assert_eq!(answers([2, 2, 3]), [off(2, 1), off(2, 0), off(3, 1)]);
    assert_eq!(answers([0, 1, 2]), [may; 3]);
    assert_eq!(answers([1, 0, 1]), [right; 3]);
    assert_eq!(answers([1, 1, 0]), [right, may, off(0, 1)]);
}

/// The reader takes one attribute of three, so two are lost. #110 is in the group of #100 alone and
/// #120 in one of two others: the first group is short for certain, the others may be. The first
/// may not have fewer either, and a group of a lost attribute alone is missing from the part.
#[test]
fn a_lost_attribute_is_a_difference_beside_one_in_two_groups() {
    let limits = Limits {
        attributes: 1,
        ..Limits::default()
    };
    let answers = |entities: &str| {
        let mut said = said(&within(&exchange(entities), &limits));
        said.retain(|a| matches!(a.1, Of::Groups | Of::InGroup));
        said.sort_by_key(|a| (a.0, a.1));
        said.into_iter().map(|a| a.2).collect::<Vec<_>>()
    };
    let three = text(100, PART) + &text(110, PART) + &text(120, PART);
    let shared = decomposes(262, 220, 121) + &decomposes(263, 240, 121);
    let may = not(Why::Attribute { entity: 125 });
    let numbers = group(200, 2) + &group(220, 1) + &group(240, 1) + &groups_of_part(3);
    let both = decomposes(260, 200, 101) + &decomposes(261, 200, 111);
    let entities = three.clone() + &numbers + &both + &shared;
    assert_eq!(answers(&entities), [may, off(2, 1), may, may]);

    // #110 in a group of its own: that one is lost for certain.
    let apart = decomposes(260, 200, 101) + &decomposes(261, 280, 111);
    let numbers = group(200, 1) + &group(280, 1) + &group(220, 0) + &groups_of_part(3);
    let entities = three + &numbers + &group(240, 0) + &apart + &shared;
    let right = Outcome::Matches;
    assert_eq!(
        answers(&entities),
        [off(3, 1), right, right, right, off(1, 0)]
    );
}

/// Whichever of some groups each attribute is in, or if it is in several, the part's number of
/// groups is one that comes out: every such number passes, and one past the most differs. Checked
/// against all ways there are, for some hundred small webs of groups, circles among them.
#[test]
fn every_number_of_groups_that_can_be_passes_and_none_past_them() {
    let mut state = 7_u64;
    let mut random = move |n: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % n
    };
    let (mut open, mut low, mut slack) = (0, 0, 0);
    for _ in 0..150 {
        // Nodes 0 to 2 are attributes, 3 to 7 groups; each has up to two groups it may be in.
        let above: Vec<BTreeSet<usize>> = (0..8)
            .map(|k: usize| {
                let most = if k < 3 { 1 + random(2) } else { random(3) };
                let ids = (0..most).map(|_| 3 + usize::try_from(random(5)).unwrap());
                ids.filter(|&g| g != k).collect()
            })
            .collect();
        // Every node picks one of its groups or all of them.
        let ways: Vec<Vec<BTreeSet<usize>>> = above
            .iter()
            .map(|of| {
                let mut ways: Vec<BTreeSet<usize>> = of.iter().map(|&g| [g].into()).collect();
                if ways.len() != 1 {
                    ways.push(of.clone());
                }
                ways
            })
            .collect();
        let mut can = BTreeSet::new();
        for mut way in 0..ways.iter().map(Vec::len).product::<usize>() {
            let picked: Vec<&BTreeSet<usize>> = ways
                .iter()
                .map(|w| {
                    let k = way % w.len();
                    way /= w.len();
                    &w[k]
                })
                .collect();
            let mut groups = BTreeSet::new();
            let mut next: Vec<usize> = picked[..3].iter().copied().flatten().copied().collect();
            while let Some(g) = next.pop() {
                if groups.insert(g) {
                    next.extend(picked[g]);
                }
            }
            can.insert(groups.len());
        }
        let id = |k: usize| 100 + 20 * u64::try_from(k).unwrap();
        let mut entities = String::new();
        for k in 0..3 {
            entities += &text(id(k), PART);
        }
        for k in 3..8 {
            entities += &property(id(k), "g", PART, &[]);
        }
        for (k, of) in above.iter().enumerate() {
            let own = if k < 3 { id(k) + 1 } else { id(k) };
            for (n, &g) in of.iter().enumerate() {
                entities += &decomposes(500 + 10 * id(k) + u64::try_from(n).unwrap(), id(g), own);
            }
        }
        let (least, most) = (*can.first().unwrap(), *can.last().unwrap());
        for n in 0..8 {
            let n_stated = u64::try_from(n).unwrap();
            let ex = exchange(&(entities.clone() + &groups_of_part(n_stated)));
            let answer = said(&report(&ex))[0].2;
            let differs = matches!(answer, Outcome::Differs { .. });
            if can.contains(&n) {
                assert!(!differs, "{n} of {can:?}: {above:?}");
            } else if n > most {
                assert!(differs, "{n} of {can:?}: {above:?}");
            } else if n < least {
                low += 1;
                slack += usize::from(!differs);
            }
            open += usize::from(matches!(answer, Outcome::NotChecked { .. }));
        }
    }
    // The least is a bound and not always reached.
    assert!(open > 100 && slack * 20 <= low, "{open} {slack} of {low}");
}

/// A group whose attributes the file does not name in a way that is read has a number that
/// differs, and one that says it has none matches.
#[test]
fn a_group_without_an_attribute_that_is_read_is_answered() {
    assert_eq!(
        of_groups(&(group(200, 2) + &group(220, 0))),
        [
            (On::Group(200), Of::InGroup, off(2, 0)),
            (On::Group(220), Of::InGroup, Outcome::Matches),
        ]
    );
}

/// The general property `#id` named `name`, and the association `#id+1` that gives it `#property`.
fn associated(id: u64, name: &str, property: u64) -> String {
    let a = id + 1;
    format!(
        "#{id}=GENERAL_PROPERTY('','{name}',$);\n\
         #{a}=GENERAL_PROPERTY_ASSOCIATION('','',#{id},#{property});\n"
    )
}

/// The numbers of attributes on the part itself and of whole ones, both `n`.
fn both(n: u64) -> String {
    let n = format!("{n}.");
    stated(
        PART,
        &[
            ("part user attributes", &n),
            ("integer user attributes", &n),
        ],
    )
}

/// The answers for the numbers of [`both`], and for that of a group.
fn three(entities: &str) -> [Outcome; 3] {
    let said = said(&report(&exchange(entities)));
    let of = |kind| {
        let mut of = said.iter().filter(|a| a.1 == kind);
        let one = of.next().unwrap().2;
        assert!(of.next().is_none(), "{said:?}");
        one
    };
    [Of::Part, Of::Integer, Of::InGroup].map(of)
}

/// The item and the value of each attribute read.
fn values(entities: &str) -> Vec<(u64, Said)> {
    let read = attributes::read(&exchange(entities), &Limits::default());
    let all = read.attributes.into_iter();
    all.map(|a| (a.item, a.value)).collect()
}

fn whole(id: u64, name: &str, item: &str) -> String {
    let item = format!("INTEGER_REPRESENTATION_ITEM('{item}',7)");
    attribute(id, name, PART, &item)
}

/// The number a file states of a group is no attribute, and an attribute is no such number: one
/// item never answers for both. With no `decomposition` a property that has the item and is an
/// attribute by its association can be either, so nothing that depends on it matches or differs.
#[test]
fn the_number_of_a_group_is_no_attribute_too() {
    let compared = |n, found| {
        if n == found {
            Outcome::Matches
        } else {
            off(n, found)
        }
    };
    let may = not(Why::Attribute { entity: 401 });
    let linked = associated(400, "g", 200);
    for n in 0..=2 {
        let alone = group(200, n);
        let either = alone.clone() + &linked;
        // With a member: #101, by the group's property and by its general one.
        let member = either.clone() + &text(100, PART);
        let by_own = member.clone() + &decomposes(240, 200, 101);
        let by_general =
            member + "#240=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#400,#100);\n";
        // A second association, of the group's general property, tells for both.
        let twice = by_general.clone() + &associated(410, "h", 200);
        let twice_back =
            by_general.replace("#400", "#420").replace("#401", "#421") + &associated(410, "h", 200);
        assert_eq!(values(&alone), []);
        let n_read = i64::try_from(n).unwrap();
        assert_eq!(values(&either), [(210, Said::Integer(n_read))]);
        for k in 0..=2 {
            let k_of = |found| compared(k, found);
            assert_eq!(
                three(&(alone.clone() + &both(k))),
                [k_of(0), k_of(0), compared(n, 0)]
            );
            let open = if k < 2 { may } else { off(2, 0) };
            assert_eq!(three(&(either.clone() + &both(k))), [open, open, may]);
            for entities in [&by_own, &by_general, &twice, &twice_back] {
                assert_eq!(values(entities), [(103, Said::Text("x".into()))]);
                assert_eq!(
                    three(&(entities.clone() + &both(k))),
                    [k_of(1), k_of(0), compared(n, 1)]
                );
            }
        }
    }
}

/// The other values of a group's property are attributes as before, and count for certain also
/// where its number may be one; so does an attribute that has nothing to do with it.
#[test]
fn the_other_values_beside_the_number_of_a_group_count() {
    let may = not(Why::Attribute { entity: 401 });
    let counts = [("group user attributes", "1."), ("rank", "7.")];
    let either = property(200, "g", PART, &counts) + &associated(400, "g", 200);
    let rank = (211, Said::Integer(7));
    assert_eq!(values(&either), [(210, Said::Integer(1)), rank.clone()]);
    // Its member is on an occurrence, so in none of the part's numbers.
    let grouped = either.clone() + &text(100, 44) + &decomposes(240, 200, 101);
    let text_of_member = (103, Said::Text("x".into()));
    assert_eq!(values(&grouped), [text_of_member, rank]);
    let unrelated = group(200, 1) + &associated(400, "g", 200) + &whole(300, "n", "");
    for (k, open, sure) in [
        (0, off(0, 1), off(0, 1)),
        (1, may, Outcome::Matches),
        (2, may, off(2, 1)),
        (3, off(3, 1), off(3, 1)),
    ] {
        for entities in [&either, &unrelated] {
            let answers = three(&(entities.clone() + &both(k)));
            assert_eq!(answers, [open, open, may]);
        }
        let answers = three(&(grouped.clone() + &both(k)));
        assert_eq!(answers, [sure, sure, Outcome::Matches]);
        let apart = group(200, 0) + &whole(300, "n", "") + &both(k);
        assert_eq!(three(&apart), [sure, sure, Outcome::Matches]);
    }
}

/// An attribute the user calls `group user attributes`, whose value has its name as many systems
/// write it, is an attribute and no group.
#[test]
fn an_attribute_with_the_name_of_a_groups_number_is_one() {
    let name = "group user attributes";
    let entities = whole(300, name, name) + &both(1);
    assert_eq!(values(&entities), [(303, Said::Integer(7))]);
    let said = said(&report(&exchange(&entities)));
    let on = On::Part(PART);
    let right = Outcome::Matches;
    assert_eq!(said, [(on, Of::Part, right), (on, Of::Integer, right)]);
}

/// The numbers stated of a part are no attributes of it where an association names their property
/// too. What else is in it, or does not read as a number, is not lost.
#[test]
fn the_numbers_of_a_part_are_no_attributes_too() {
    let link = associated(400, "attribute validation property", 900);
    let entities = both(1) + &link;
    let read = attributes::read(&exchange(&entities), &Limits::default());
    assert_eq!(read.attributes, []);
    let [left] = &*read.left_out else {
        panic!("{read:?}")
    };
    assert_eq!(
        (left.entity, left.reason),
        (401, attributes::Reason::Validation)
    );
    let on = On::Part(PART);
    assert_eq!(
        said(&report(&exchange(&entities))),
        [(on, Of::Part, off(1, 0)), (on, Of::Integer, off(1, 0))]
    );
    let number = "INTEGER_REPRESENTATION_ITEM('integer user attributes',1.)";
    let blue = "DESCRIPTIVE_REPRESENTATION_ITEM('integer user attributes','blue')";
    assert!(entities.contains(number));
    let entities = entities.replace(number, blue);
    assert_eq!(values(&entities), [(911, Said::Text("blue".into()))]);
}

/// The spaces around the name of a number change nothing, however many there are: the number of a
/// group is no attribute that stands in for the one the part lacks, and neither are the part's own.
#[test]
fn a_padded_name_of_a_number_is_that_name() {
    let off = off(1, 0);
    let group_right = [off, off, Outcome::Matches];
    let member = (103, Said::Text("x".into()));
    let check = "attribute validation property";
    let on = On::Part(PART);
    for k in [0, 107, 108, 5000] {
        for before in [0, k] {
            let pad = |name: &str| format!("{}{name}{}", " ".repeat(before), " ".repeat(k));
            let name = pad("group user attributes");
            let of_group = property(200, "g", PART, &[(&name, "1.")]) + &associated(400, "g", 200);
            let entities =
                of_group.clone() + &text(100, 44) + &decomposes(240, 200, 101) + &both(1);
            assert_eq!(values(&entities), std::slice::from_ref(&member), "{k}");
            assert_eq!(three(&entities), group_right, "{k}");
            let may = not(Why::Attribute { entity: 401 });
            assert_eq!(three(&(of_group + &both(1))), [may; 3], "{k}");

            let (part, whole) = (pad("part user attributes"), pad("integer user attributes"));
            let counts = [(&*part, "1."), (&*whole, "1.")];
            let entities = property(900, check, PART, &counts) + &associated(400, check, 900);
            assert_eq!(values(&entities), [], "{k}");
            assert_eq!(
                said(&report(&exchange(&entities))),
                [(on, Of::Part, off), (on, Of::Integer, off)],
                "{k}"
            );
        }
    }
}

/// One item with a name of 200,000 bytes is the number of 4,000 groups: each is answered, and the
/// name is looked through once..
#[test]
fn many_groups_may_share_a_long_name_of_a_number() {
    let groups = 4000;
    let name = format!("{}group user attributes", " ".repeat(200_000));
    let mut entities = text(100, PART)
        + &format!(
            "#90=INTEGER_REPRESENTATION_ITEM('{name}',1.);\n#91=REPRESENTATION('',(#90),#5);\n"
        );
    for k in 0..groups {
        let id = 1000 + 10 * k;
        writeln!(
            entities,
            "#{id}=PROPERTY_DEFINITION('g','',#12);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#91);",
            id + 1
        )
        .unwrap();
        entities += &associated(id + 2, "g", id);
        entities += &decomposes(id + 4, id, 101);
    }
    let ex = exchange(&entities);
    let read = attributes::read(&ex, &Limits::default());
    assert_eq!(read.attributes.len(), 1);
    let answers = said(&report(&ex));
    let of_groups = answers.iter().filter(|a| a.1 == Of::InGroup).count();
    assert_eq!(u64::try_from(of_groups).unwrap(), groups);
}

/// The numbers of attributes and of PMI records are found by the description of their property too,
/// and are no attributes themselves there: right ones match and wrong ones differ, as with the
/// kind in the name. A group's own number is not taken from such a property.
#[test]
fn numbers_described_as_checks_are_compared() {
    let on = On::Part(PART);
    let both = |entities: &str, kind: &str| {
        let (other, n) = described(entities, kind);
        assert_eq!(n, 1, "{kind}");
        [exchange(entities), exchange(&other)]
    };
    for n in [1, 2] {
        let is = if n == 1 { Outcome::Matches } else { off(n, 1) };
        let number = format!("{n}.");
        let counts = [
            ("part user attributes", number.as_str()),
            ("group user attributes", "3."),
        ];
        let entities = text(100, PART) + &stated(PART, &counts);
        let [named, other] = both(&entities, "attribute");
        let answers = report(&other);
        assert_eq!(answers, report(&named), "{n}");
        assert_eq!(said(&answers)[0], (on, Of::Part, is));
        assert!(!said(&answers).iter().any(|a| matches!(a.0, On::Group(_))));
        for ex in [&named, &other] {
            let read = attributes::read(ex, &Limits::default());
            assert_eq!(read.attributes.len(), 1);
        }

        let note = "DESCRIPTIVE_REPRESENTATION_ITEM('','B')";
        let notes = [(Count::Notes.name(), number.as_str())];
        let entities = attribute(100, "semantic text", 13, note)
            + &property(400, "pmi validation property", 13, &notes);
        let [named, other] = both(&entities, "pmi");
        let answers = report(&other);
        assert_eq!(answers, report(&named), "{n}");
        let of = Kind::Pmi(Count::Notes);
        let first = &answers.answers[0];
        assert_eq!((first.on, first.kind, first.outcome), (on, of, is));
    }
}
