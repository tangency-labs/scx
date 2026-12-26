// Written for solidcorex. Apache-2.0.
//! The records that use a part in an assembly (ISO 10303-44): a higher usage names one placement of
//! a part more than one level down and is none of its own, a usage written as several types reads as
//! one written as its own alone, and a usage with a quantity keeps it with its unit.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::fmt::Write as _;

use scx_p21::error::EntityCause;
use scx_p21::product::{
    HigherUsage, OccurrenceKind, ProductStructure, UsageQuantity, occurrence_of, read,
};
use scx_p21::{Exchange, P21Error, parse, units};

/// An exchange of `data` and the products #10, #20, ... named `parts`.
fn file(parts: &[&str], data: &str) -> Exchange {
    let mut t = String::from(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION((''),'2;1');\
         FILE_NAME('','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
         #1=APPLICATION_CONTEXT('');#2=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');\n",
    );
    for (i, name) in (1..).zip(parts) {
        let d = 10 * i;
        let _ = writeln!(
            t,
            "#{d}=PRODUCT_DEFINITION('','',#{},#2);#{}=PRODUCT_DEFINITION_FORMATION('','',#{});\
             #{}=PRODUCT('{name}','{name}','',());",
            d + 1,
            d + 1,
            d + 2,
            d + 2,
        );
    }
    t += data;
    t += "\nENDSEC;\nEND-ISO-10303-21;\n";
    let parsed = parse(&t).unwrap_or_else(|e| panic!("{}\n{t}", e.one_line()));
    assert!(parsed.warnings.is_empty(), "{:?}", parsed.warnings);
    parsed.exchange
}

fn structure(parts: &[&str], data: &str) -> ProductStructure {
    read(&file(parts, data)).unwrap()
}

/// `#id=NEXT_ASSEMBLY_USAGE_OCCURRENCE` of `child` in `parent`, named `name`.
fn usage(id: u64, name: &str, parent: u64, child: u64) -> String {
    format!("#{id}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{name}','{name}','',#{parent},#{child},$);\n")
}

/// `#id=SPECIFIED_HIGHER_USAGE_OCCURRENCE` of `child` in `parent`, by `upper` and `next`.
fn higher(id: u64, parent: u64, child: u64, (upper, next): (u64, u64)) -> String {
    format!(
        "#{id}=SPECIFIED_HIGHER_USAGE_OCCURRENCE('','','',#{parent},#{child},$,#{upper},#{next});\n"
    )
}

fn at(id: u64, cause: EntityCause) -> P21Error {
    P21Error::entity(id, cause)
}

fn param(id: u64, index: usize, expected: &'static str) -> P21Error {
    at(id, EntityCause::BadParam { index, expected })
}

/// The tree, one line a node: the names of the usages that lead there from the root.
fn tree(s: &ProductStructure) -> Vec<String> {
    let expanded = s.instances();
    assert_eq!(expanded.left_out, []);
    let mut out: Vec<String> = Vec::new();
    for node in &expanded.nodes {
        let product = s.definitions[node.definition].product.unwrap();
        out.push(match (node.parent, node.occurrence) {
            (Some(p), Some(o)) => format!("{}/{}", out[p], s.occurrences[o].name),
            _ => s.products[product].name.clone(),
        });
    }
    out
}

/// The names of the usages on the path that occurrence `o` names, from the top down.
fn path(s: &ProductStructure, o: usize) -> String {
    match s.occurrences[o].higher {
        Some(HigherUsage { upper, next }) => format!("{}/{}", path(s, upper), path(s, next)),
        None => s.occurrences[o].name.clone(),
    }
}

/// The paths of the higher usages of `s`, in the order of their entities.
fn paths(s: &ProductStructure) -> Vec<String> {
    (0..s.occurrences.len())
        .filter(|&o| !s.occurrences[o].is_placement())
        .map(|o| path(s, o))
        .collect()
}

#[test]
fn a_higher_usage_names_a_placement_and_is_none() {
    let data = usage(100, "Sub:1", 10, 20) + &usage(110, "Plate:1", 20, 30);
    let without = structure(&["Top", "Sub", "Plate"], &data);
    let s = structure(
        &["Top", "Sub", "Plate"],
        &(data + &higher(120, 10, 30, (100, 110))),
    );
    assert_eq!(s.left_out, []);
    assert_eq!(tree(&s), ["Top", "Top/Sub:1", "Top/Sub:1/Plate:1"]);
    assert_eq!(s.instances(), without.instances());
    assert_eq!(s.roots, without.roots);
    let o = &s.occurrences[2];
    assert_eq!(
        (o.entity, o.kind, o.parent, o.child, o.higher),
        (
            120,
            OccurrenceKind::SpecifiedHigherUsage,
            0,
            2,
            Some(HigherUsage { upper: 0, next: 1 })
        )
    );
    assert_eq!(s.occurrences[0].higher, None);
    assert_eq!(paths(&s), ["Sub:1/Plate:1"]);
}

/// Two equal axles with two wheels each are seven nodes, also with each of the four wheels named
/// from the car, and the four names are the four wheels of the tree.
#[test]
fn every_wheel_of_two_equal_axles_is_named_and_there_once() {
    let mut data = usage(100, "Axle:1", 10, 20) + &usage(101, "Axle:2", 10, 20);
    data += &(usage(110, "Wheel:1", 20, 30) + &usage(111, "Wheel:2", 20, 30));
    for (id, by) in [
        (120, (100, 110)),
        (121, (100, 111)),
        (122, (101, 110)),
        (123, (101, 111)),
    ] {
        data += &higher(id, 10, 30, by);
    }
    let s = structure(&["Car", "Axle", "Wheel"], &data);
    assert_eq!(s.left_out, []);
    assert_eq!(
        tree(&s),
        [
            "Car",
            "Car/Axle:1",
            "Car/Axle:1/Wheel:1",
            "Car/Axle:1/Wheel:2",
            "Car/Axle:2",
            "Car/Axle:2/Wheel:1",
            "Car/Axle:2/Wheel:2",
        ]
    );
    let named = paths(&s);
    assert_eq!(
        named,
        [
            "Axle:1/Wheel:1",
            "Axle:1/Wheel:2",
            "Axle:2/Wheel:1",
            "Axle:2/Wheel:2"
        ]
    );
    for name in named {
        let there = tree(&s)
            .iter()
            .filter(|t| **t == format!("Car/{name}"))
            .count();
        assert_eq!(there, 1, "{name}");
    }
}

/// A placement three levels down is named by a higher usage above a usage, here one that stands
/// later in the file, and one written as several types.
#[test]
fn a_higher_usage_stands_on_another() {
    let mut data = usage(100, "B:1", 10, 20) + &usage(110, "C:1", 20, 30);
    data += &usage(120, "D:1", 30, 40);
    data += &higher(130, 10, 40, (140, 120));
    data += "#140=(ASSEMBLY_COMPONENT_USAGE('R7')PRODUCT_DEFINITION_RELATIONSHIP('i','n','d',#10,#30)\
             PRODUCT_DEFINITION_USAGE()SPECIFIED_HIGHER_USAGE_OCCURRENCE(#100,#110));\n";
    let s = structure(&["A", "B", "C", "D"], &data);
    assert_eq!(s.left_out, []);
    assert_eq!(tree(&s), ["A", "A/B:1", "A/B:1/C:1", "A/B:1/C:1/D:1"]);
    assert_eq!(paths(&s), ["B:1/C:1/D:1", "B:1/C:1"]);
    let o = &s.occurrences[4];
    assert_eq!(o.kind, OccurrenceKind::SpecifiedHigherUsage);
    let texts = [&o.id, &o.name, &o.description].map(String::as_str);
    assert_eq!(texts, ["i", "n", "d"]);
    assert_eq!(o.reference_designator.as_deref(), Some("R7"));
}

/// A higher usage whose two usages are no path from its assembly to its part is left out with the
/// reason, and so is one that stands on it. The tree is that of the other usages.
#[test]
fn a_higher_usage_that_is_no_path_is_left_out() {
    // Top has Sub and Other, Sub has Plate and Other has Plate too.
    let data = usage(100, "Sub:1", 10, 20)
        + &usage(101, "Other:1", 10, 40)
        + &usage(110, "Plate:1", 20, 30)
        + &usage(111, "Plate:2", 40, 30);
    let parts = ["Top", "Sub", "Plate", "Other"];
    let without = tree(&structure(&parts, &data));
    assert_eq!(without.len(), 5);
    let wrong_type = |id: u64, expected, found: &str| {
        let found = found.to_owned();
        at(id, EntityCause::WrongType { expected, found })
    };
    for (record, fault) in [
        // Another assembly than the upper usage's, and another part than the next one's.
        (
            higher(120, 20, 30, (100, 110)),
            param(120, 3, "the assembly its upper usage is in"),
        ),
        (
            higher(120, 10, 40, (100, 110)),
            param(120, 4, "the component of its next usage"),
        ),
        // The plate of the other sub-assembly.
        (
            higher(120, 10, 30, (100, 111)),
            param(120, 7, "a usage in the component of its upper usage"),
        ),
        (
            higher(120, 10, 30, (110, 100)),
            param(120, 3, "the assembly its upper usage is in"),
        ),
        // Nothing, a part, itself.
        (
            higher(120, 10, 30, (999, 110)),
            at(999, EntityCause::Missing),
        ),
        (
            higher(120, 10, 30, (100, 20)),
            wrong_type(20, "an assembly usage", "PRODUCT_DEFINITION"),
        ),
        (
            higher(120, 10, 30, (100, 120)),
            wrong_type(
                120,
                "a usage one level down",
                "SPECIFIED_HIGHER_USAGE_OCCURRENCE",
            ),
        ),
        (
            "#120=SPECIFIED_HIGHER_USAGE_OCCURRENCE('','','',#10,#30,$);".to_owned(),
            param(120, 6, "an entity reference"),
        ),
        (
            "#120=SPECIFIED_HIGHER_USAGE_OCCURRENCE('','','',#10,#30,$,#100,$);".to_owned(),
            param(120, 7, "an entity reference"),
        ),
    ] {
        let s = structure(&parts, &(data.clone() + &record));
        assert_eq!(s.left_out, [fault.within(120)], "{record}");
        assert_eq!(s.occurrences.len(), 4, "{record}");
        assert_eq!(tree(&s), without, "{record}");
    }
}

/// A part that nothing but a broken higher usage brings into the tree is where that says, in its
/// assembly: it must be neither lost nor stand beside it. What is wrong is said all the same.
#[test]
fn a_part_that_only_a_broken_higher_usage_names_is_in_its_assembly() {
    let parts = ["Top", "Sub", "Plate"];
    let missing = |id: u64| at(id, EntityCause::Missing);
    let sub = usage(100, "Sub:1", 10, 20);
    // The usage of the plate is not in the file; or it is in an assembly that is not.
    let gone = structure(&parts, &(sub.clone() + &higher(120, 10, 30, (100, 110))));
    assert_eq!(gone.left_out, [missing(110).within(120)]);
    let next = usage(110, "Plate:1", 99, 30);
    let lost = structure(&parts, &(sub + &next + &higher(120, 10, 30, (100, 110))));
    assert_eq!(lost.left_out.len(), 2);
    // So is the sub-assembly, whose plate is read, and the plate is in that.
    let below = usage(100, "Sub:1", 99, 20) + &usage(110, "Plate:1", 20, 30);
    let above = structure(&parts, &(below.clone() + &higher(120, 10, 30, (100, 110))));
    assert_eq!(above.left_out.len(), 2);
    for s in [&gone, &lost, &above] {
        assert_eq!(s.roots, [0]);
        let o = s.occurrences.iter().find(|o| o.entity == 120).unwrap();
        assert!(o.is_placement() && o.higher.is_none());
        let nodes = s.instances().nodes;
        let plates = nodes.iter().filter(|n| n.definition == 2);
        assert_eq!(plates.count(), 1);
    }
    // Two of them say two places. One that names the sub-assembly brings the plate with it.
    let two = below + &higher(120, 10, 30, (100, 110)) + &higher(121, 10, 30, (100, 110));
    let s = structure(&parts, &two);
    assert_eq!(tree(&s), ["Top", "Top/", "Top/"]);
    let data = usage(110, "Plate:1", 20, 30)
        + &higher(119, 10, 20, (100, 101))
        + &higher(120, 10, 30, (100, 110));
    let s = structure(&parts, &data);
    assert_eq!(tree(&s), ["Top", "Top/", "Top//Plate:1"]);
}

/// A broken higher usage takes no part out of the tree: not one it puts into itself or into what
/// is below it, nor one whose assembly is nowhere.
#[test]
fn a_broken_higher_usage_loses_no_root() {
    let s = structure(&["Top", "Sub"], &higher(120, 10, 10, (100, 110)));
    assert_eq!(tree(&s), ["Top", "Sub"]);
    let data = usage(100, "Sub:1", 10, 20) + &higher(120, 20, 10, (98, 99));
    let s = structure(&["Top", "Sub"], &data);
    assert_eq!(tree(&s), ["Top", "Top/Sub:1"]);
    let data = higher(120, 10, 20, (98, 99)) + &higher(121, 20, 10, (98, 99));
    let s = structure(&["Top", "Sub"], &data);
    assert_eq!(tree(&s), ["Top", "Top/"]);
    let data = usage(100, "Top:1", 99, 10) + &higher(120, 10, 20, (100, 110));
    let s = structure(&["Top", "Sub"], &data);
    assert_eq!(tree(&s), ["Sub"]);
}

/// The next usage is a `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, and the upper one that or a higher one: one
/// that has a quantity too is, a plain usage or one that has no more than a quantity is not.
#[test]
fn a_higher_usage_stands_on_next_assembly_usages() {
    type Write<'a> = &'a dyn Fn(u64, u64, u64) -> String;
    const NEXT: &str = "NEXT_ASSEMBLY_USAGE_OCCURRENCE";
    let quantity = "#90=MEASURE_WITH_UNIT(COUNT_MEASURE(4),$);";
    let plain =
        |id: u64, p: u64, c: u64| format!("#{id}=ASSEMBLY_COMPONENT_USAGE('','','',#{p},#{c},$);");
    let counted = |id: u64, p: u64, c: u64| {
        format!("#{id}=QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('','','',#{p},#{c},$,#90);")
    };
    let both = |id: u64, p: u64, c: u64| {
        format!(
            "#{id}=(ASSEMBLY_COMPONENT_USAGE($){NEXT}()\
             PRODUCT_DEFINITION_RELATIONSHIP('','','',#{p},#{c})PRODUCT_DEFINITION_USAGE()\
             QUANTIFIED_ASSEMBLY_COMPONENT_USAGE(#90));"
        )
    };
    let next = |id: u64, p: u64, c: u64| usage(id, "", p, c);
    let uppers: [(Write<'_>, bool); 4] = [
        (&next, true),
        (&both, true),
        (&plain, false),
        (&counted, false),
    ];
    for (upper, upper_is) in uppers {
        for (below, below_is) in uppers {
            let data = quantity.to_owned()
                + &upper(100, 10, 20)
                + &below(110, 20, 30)
                + &higher(120, 10, 30, (100, 110));
            let s = structure(&["Top", "Sub", "Plate"], &data);
            assert_eq!(s.instances().nodes.len(), 3, "{data}");
            let path = s.occurrences.iter().any(|o| o.higher.is_some());
            assert_eq!(path, upper_is && below_is, "{data}");
            assert_eq!(s.left_out.is_empty(), path, "{data}");
        }
    }
}

/// A path that goes on in another definition, which a relationship leads to, is allowed and not
/// followed: that is said, and in other words than where nothing relates the two.
#[test]
fn a_path_over_a_relationship_is_said_not_to_be_followed() {
    let data = usage(100, "Sub:1", 10, 20)
        + &usage(110, "Plate:1", 40, 30)
        + &higher(120, 10, 30, (100, 110));
    let relates =
        |a: u64, b: u64| format!("#130=PRODUCT_DEFINITION_RELATIONSHIP('','','',#{a},#{b});");
    let none = "a usage in the component of its upper usage";
    let one = "a usage in the component of its upper usage itself, not in one related to it";
    for (more, expected) in [
        (String::new(), none),
        (relates(20, 40), none),
        (relates(40, 20), one),
    ] {
        let s = structure(
            &["Top", "Sub", "Plate", "Sub, revised"],
            &(data.clone() + &more),
        );
        assert_eq!(s.left_out, [param(120, 7, expected).within(120)]);
        assert_eq!(s.occurrences.len(), 2);
        assert_eq!(
            tree(&s),
            ["Top", "Top/Sub:1", "Sub, revised", "Sub, revised/Plate:1"]
        );
    }
}

/// Thousands of them, one below the other, end.
#[test]
fn a_chain_of_broken_higher_usages_is_walked_once() {
    let n = 5000;
    let names: Vec<String> = (0..n).map(|i| format!("P{i}")).collect();
    let parts: Vec<&str> = names.iter().map(String::as_str).collect();
    let data: String = (1..n)
        .map(|i| higher(1_000_000 + i, 10 * i, 10 * i + 10, (1, 2)))
        .collect();
    let s = structure(&parts, &data);
    assert_eq!((s.roots.len(), s.occurrences.len()), (1, parts.len() - 1));
    assert_eq!(s.left_out.len(), parts.len() - 1);
}

/// Higher usages that stand on one another in a circle, which only an assembly that goes round in
/// one can have, are left out: whoever follows the upper usages comes to an end.
#[test]
fn higher_usages_in_a_circle_are_left_out() {
    let mut data = usage(100, "B:1", 10, 20) + &usage(110, "C:1", 20, 30);
    data += &usage(111, "B:2", 30, 20);
    data += &(higher(120, 10, 30, (121, 110)) + &higher(121, 10, 20, (120, 111)));
    // One that stands on the circle.
    data += &higher(122, 10, 20, (120, 111));
    let s = structure(&["A", "B", "C"], &data);
    let round = |id: u64, upper: u64| at(upper, EntityCause::Cycle).within(id);
    assert_eq!(
        s.left_out,
        [round(120, 121), round(121, 120), round(122, 120)]
    );
    assert_eq!(s.occurrences.len(), 3);
    assert_eq!(s.instances().nodes.len(), 3);
}

/// What is wrong with a higher usage is said once for each that stands on it, however many levels
/// up it is: a file of `n` of them has `n` faults of one length.
#[test]
fn a_fault_far_up_is_not_told_with_the_way_to_it() {
    // P0 has P1, P1 has P2, ...; the higher usage to P2 has a next usage that is not there.
    let n = 2_000_u64;
    let names: Vec<String> = (0..=n).map(|i| format!("P{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let part = |i: u64| 10 * (i + 1);
    let mut data = String::new();
    for i in 0..n {
        data += &usage(100_000 + i, "", part(i), part(i + 1));
    }
    for i in 2..=n {
        let upper = if i == 2 { 100_000 } else { 200_000 + i - 1 };
        let next = if i == 2 { 99_999 } else { 100_000 + i - 1 };
        data += &higher(200_000 + i, part(0), part(i), (upper, next));
    }
    let s = structure(&names, &data);
    let faults: Vec<P21Error> = (2..=n)
        .map(|i| at(99_999, EntityCause::Missing).within(200_000 + i))
        .collect();
    assert_eq!(s.left_out, faults);
    // With the usage there, all are read.
    let s = structure(&names, &data.replace("#99999)", "#100001)"));
    assert_eq!(s.left_out, []);
    assert_eq!(s.occurrences.len() as u64, 2 * n - 1);
    let mut levels = 1;
    let mut o = s.occurrences.len() - 1;
    while let Some(HigherUsage { upper, .. }) = s.occurrences[o].higher {
        (o, levels) = (upper, levels + 1);
    }
    assert_eq!(levels, n);
}

const EACH: &str = "#80=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\
                    #81=CONTEXT_DEPENDENT_UNIT(#80,'each');";

/// A usage of four screws, written as several types as a file has to: one node, with its names, its
/// reference designator and its quantity.
#[test]
fn a_usage_with_a_quantity_is_one_node_that_keeps_it() {
    let data = format!(
        "{EACH}#90=MEASURE_WITH_UNIT(COUNT_MEASURE(4.),#81);\
         #100=(ASSEMBLY_COMPONENT_USAGE('X1')NEXT_ASSEMBLY_USAGE_OCCURRENCE()\
         PRODUCT_DEFINITION_RELATIONSHIP('Screw:1','Screw:1','M6',#10,#20)\
         PRODUCT_DEFINITION_USAGE()QUANTIFIED_ASSEMBLY_COMPONENT_USAGE(#90));"
    );
    let s = structure(&["Assembly", "Screw"], &data);
    assert_eq!(s.left_out, []);
    assert_eq!(tree(&s), ["Assembly", "Assembly/Screw:1"]);
    let o = &s.occurrences[0];
    assert_eq!(o.kind, OccurrenceKind::NextAssemblyUsage);
    let texts = [&o.id, &o.name, &o.description].map(String::as_str);
    assert_eq!(texts, ["Screw:1", "Screw:1", "M6"]);
    assert_eq!(o.reference_designator.as_deref(), Some("X1"));
    let four = UsageQuantity {
        value: Some(4.0),
        count: true,
        unit: Some(81),
    };
    assert_eq!(o.quantity, Some(four));
    assert!(!four.is_one());
    let one = |value, count| {
        let (value, unit) = (Some(value), None);
        UsageQuantity { value, count, unit }.is_one()
    };
    assert_eq!([one(1.0, true), one(1.0, false)], [true, false]);
}

/// The unit is the file's: half a kilogram is 0.5 of a unit of 1000 g. The measure may be written
/// as several types or as a measure item, and the usage as nothing more than one with a quantity.
#[test]
fn a_quantity_keeps_its_unit() {
    const KILOGRAM: &str = "#81=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT(.KILO.,.GRAM.));";
    for measure in [
        "MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.5),#81)",
        "MEASURE_WITH_UNIT(MASS_MEASURE(0.5),#81)",
        "(MASS_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(MASS_MEASURE(0.5),#81))",
        "MEASURE_REPRESENTATION_ITEM('glue',MASS_MEASURE(0.5),#81)",
    ] {
        for usage in [
            "QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('1','Glue:1','',#10,#20,$,#90)",
            "(ASSEMBLY_COMPONENT_USAGE($)PRODUCT_DEFINITION_RELATIONSHIP('1','Glue:1','',#10,#20)\
             PRODUCT_DEFINITION_USAGE()QUANTIFIED_ASSEMBLY_COMPONENT_USAGE(#90))",
        ] {
            let ex = file(
                &["Assembly", "Glue"],
                &format!("{KILOGRAM}#90={measure};#100={usage};"),
            );
            let s = read(&ex).unwrap();
            assert_eq!(s.left_out, [], "{measure} {usage}");
            assert_eq!(tree(&s), ["Assembly", "Assembly/Glue:1"]);
            let o = &s.occurrences[0];
            assert_eq!(o.kind, OccurrenceKind::AssemblyComponentUsage);
            assert_eq!(o.reference_designator, None);
            let quantity = o.quantity.unwrap();
            assert_eq!(
                (quantity.value, quantity.count),
                (Some(0.5), false),
                "{measure}"
            );
            assert_eq!(units::grams(&ex, quantity.unit.unwrap()), Some(1000.0));
        }
    }
}

/// One dozen is not one piece: a unit with a factor counts something else than pieces. One of a unit
/// that has none is, and so is one without a unit.
#[test]
fn a_count_in_a_unit_with_a_factor_is_no_number_of_pieces() {
    let dozen = "#82=MEASURE_WITH_UNIT(COUNT_MEASURE(12.),#81);\
                 #83=(CONVERSION_BASED_UNIT('dozen',#82)NAMED_UNIT(#80));";
    for (unit, one) in [("#83", false), ("#81", true), ("$", true)] {
        let data = format!(
            "{EACH}{dozen}#90=MEASURE_WITH_UNIT(COUNT_MEASURE(1.),{unit});\
             #100=QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('1','Screw:1','',#10,#20,$,#90);"
        );
        let s = structure(&["Assembly", "Screw"], &data);
        assert_eq!(s.left_out, []);
        let quantity = s.occurrences[0].quantity.unwrap();
        assert_eq!(quantity.value, Some(1.0));
        assert_eq!((quantity.count, quantity.is_one()), (one, one), "{unit}");
    }
}

/// A quantity that cannot be read is named, and the part stays where it is: how much of it there
/// is is not known, which is not to be taken for one piece.
#[test]
fn a_usage_whose_quantity_cannot_be_read_is_kept() {
    let above_zero = "a finite number above zero";
    let wrong = |id, expected, found: &str| {
        let found = found.to_owned();
        at(id, EntityCause::WrongType { expected, found })
    };
    for (measure, fault) in [
        (
            "MEASURE_WITH_UNIT(COUNT_MEASURE(0.),#81)",
            param(90, 0, above_zero),
        ),
        (
            "MEASURE_WITH_UNIT(COUNT_MEASURE(-4.),#81)",
            param(90, 0, above_zero),
        ),
        (
            "MEASURE_WITH_UNIT(COUNT_MEASURE(1.E999),#81)",
            param(90, 0, above_zero),
        ),
        ("MEASURE_WITH_UNIT($,#81)", param(90, 0, above_zero)),
        (
            "MEASURE_REPRESENTATION_ITEM('',DESCRIPTIVE_MEASURE('four'),#81)",
            param(90, 1, above_zero),
        ),
        (
            "MEASURE_WITH_UNIT(COUNT_MEASURE(4.),'each')",
            param(90, 1, "an entity reference"),
        ),
        (
            "MEASURE_WITH_UNIT(COUNT_MEASURE(4.),#99)",
            at(99, EntityCause::Missing),
        ),
        (
            "PRODUCT('4','4','',())",
            wrong(90, "a measure with its unit", "PRODUCT"),
        ),
    ] {
        let data = format!(
            "{EACH}#90={measure};\
             #100=QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('1','Screw:1','',#10,#20,$,#90);"
        );
        let s = structure(&["Assembly", "Screw"], &data);
        assert_eq!(s.left_out, [fault.within(100)], "{measure}");
        assert_eq!(tree(&s), ["Assembly", "Assembly/Screw:1"], "{measure}");
        let quantity = s.occurrences[0].quantity.unwrap();
        assert_eq!((quantity.value, quantity.is_one()), (None, false));
    }
    // A unit the file leaves out is none, and the number is read.
    let data = "#90=MEASURE_WITH_UNIT(COUNT_MEASURE(4),$);\
                #100=QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('1','Screw:1','',#10,#20,$,#90);";
    let s = structure(&["Assembly", "Screw"], data);
    assert_eq!(s.left_out, []);
    let quantity = s.occurrences[0].quantity.unwrap();
    assert_eq!((quantity.value, quantity.unit), (Some(4.0), None));
}

/// A usage is of the most specific of its types, in whatever order the file lists them, and is read
/// alike written as one type or as several, also with all its attributes in the record of its own.
#[test]
fn a_usage_reads_alike_however_it_is_written() {
    let parts = ["Assembly", "Screw"];
    let simple = structure(
        &parts,
        "#100=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','Screw:1','d',#10,#20,'X1');",
    );
    assert_eq!(tree(&simple), ["Assembly", "Assembly/Screw:1"]);
    for written in [
        "(ASSEMBLY_COMPONENT_USAGE('X1')NEXT_ASSEMBLY_USAGE_OCCURRENCE()\
         PRODUCT_DEFINITION_RELATIONSHIP('1','Screw:1','d',#10,#20)PRODUCT_DEFINITION_USAGE())",
        "(PRODUCT_DEFINITION_RELATIONSHIP('1','Screw:1','d',#10,#20)PRODUCT_DEFINITION_USAGE()\
         NEXT_ASSEMBLY_USAGE_OCCURRENCE()ASSEMBLY_COMPONENT_USAGE('X1'))",
        "(CHARACTERIZED_OBJECT('','')ASSEMBLY_COMPONENT_USAGE('X1')\
         NEXT_ASSEMBLY_USAGE_OCCURRENCE()\
         PRODUCT_DEFINITION_RELATIONSHIP('1','Screw:1','d',#10,#20)PRODUCT_DEFINITION_USAGE())",
        "(NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','Screw:1','d',#10,#20,'X1')\
         PRODUCT_DEFINITION_USAGE())",
    ] {
        let s = structure(&parts, &format!("#100={written};"));
        assert_eq!(s, simple, "{written}");
    }
}

/// A promissory usage says that a part is meant for an assembly, not where, and a designator over
/// several levels names a path of other usages: neither is an occurrence, written either way, and
/// the part is a root as long as nothing else places it.
#[test]
fn a_usage_without_a_place_is_no_occurrence() {
    for written in [
        "MULTI_LEVEL_REFERENCE_DESIGNATOR('1','Screw:1','',#10,#20,'R1',())",
        "(ASSEMBLY_COMPONENT_USAGE('R1')MULTI_LEVEL_REFERENCE_DESIGNATOR(())\
         PRODUCT_DEFINITION_RELATIONSHIP('1','Screw:1','',#10,#20)PRODUCT_DEFINITION_USAGE())",
        "PROMISSORY_USAGE_OCCURRENCE('1','Screw:1','',#10,#20,$)",
        "(ASSEMBLY_COMPONENT_USAGE($)PRODUCT_DEFINITION_RELATIONSHIP('1','Screw:1','',#10,#20)\
         PRODUCT_DEFINITION_USAGE()PROMISSORY_USAGE_OCCURRENCE())",
    ] {
        let ex = file(&["Assembly", "Screw"], &format!("#100={written};"));
        assert_eq!(occurrence_of(ex.get(100).unwrap()), None);
        let s = read(&ex).unwrap();
        assert_eq!((s.left_out.len(), s.occurrences.len()), (0, 0), "{written}");
        assert_eq!(tree(&s), ["Assembly", "Screw"], "{written}");
    }
}
