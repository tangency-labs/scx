// Written for solidcorex.
//! An assembly whose placements are listed in representations plainly linked to the two its
//! relationship names, with the two items of the `ITEM_DEFINED_TRANSFORMATION` in the order
//! ISO 10303-43 asks and crossed, as some programs write them. Read either way, `item_1` is the
//! part's origin and `item_2` the assembly's placement, (50, 0, 0): the part stands at x = 50, not
//! at -50.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fmt::Write as _;

use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::Placement;
use scx_p21::product::{Frame, ProductStructure, Transformation, read};
use scx_p21::{P21Error, parse};

/// What every file here holds: millimetres (#20), a solid (#101) whose shell is empty (the product
/// structure does not read topology), the part's origin #1, the assembly's placement #2 at
/// x = 50 and its own origin #3; the assembly Top (#50, its shape #54), the part (#70, #74) and
/// the use of the part in Top (#90, its shape #91).
const BASE: &str = "\
#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n\
#9=APPLICATION_CONTEXT('');\n\
#20=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#21,#22))REPRESENTATION_CONTEXT('',''));\n\
#21=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
#22=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
#100=CLOSED_SHELL('',());\n#101=MANIFOLD_SOLID_BREP('Cube',#100);\n\
#1=AXIS2_PLACEMENT_3D('',#11,$,$);\n#11=CARTESIAN_POINT('',(0.,0.,0.));\n\
#2=AXIS2_PLACEMENT_3D('',#12,$,$);\n#12=CARTESIAN_POINT('',(50.,0.,0.));\n\
#3=AXIS2_PLACEMENT_3D('',#13,$,$);\n#13=CARTESIAN_POINT('',(0.,0.,0.));\n\
#51=PRODUCT('Top','Top','',());\n#53=PRODUCT_DEFINITION_FORMATION('','',#51);\n\
#50=PRODUCT_DEFINITION('design','',#53,#8);\n#54=PRODUCT_DEFINITION_SHAPE('','',#50);\n\
#71=PRODUCT('Part','Part','',());\n#73=PRODUCT_DEFINITION_FORMATION('','',#71);\n\
#70=PRODUCT_DEFINITION('design','',#73,#8);\n#74=PRODUCT_DEFINITION_SHAPE('','',#70);\n\
#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','Part:1','',#50,#70,$);\n\
#91=PRODUCT_DEFINITION_SHAPE('','',#90);\n";

/// The two items as ISO 10303-43 asks: `transform_item_1` in `rep_1`, the part's.
const IN_ORDER: (u64, u64) = (1, 2);
const CROSSED: (u64, u64) = (2, 1);

fn structure(data: &str) -> ProductStructure {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{BASE}{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => read(&p.exchange).unwrap(),
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// `SHAPE_REPRESENTATION` #`id` listing `items`.
fn rep(id: u64, items: &[u64]) -> String {
    format!("#{id}=SHAPE_REPRESENTATION('',({}),#20);\n", list(items))
}

/// Relationship #`id` without a transformation.
fn plain(id: u64, a: u64, b: u64) -> String {
    format!("#{id}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{a},#{b});\n")
}

/// The part's shape #170 placed in Top's #160 by `items` (relationship #93, #92 its operator).
fn placed(items: (u64, u64)) -> String {
    format!(
        "#162=SHAPE_DEFINITION_REPRESENTATION(#54,#160);\n\
#172=SHAPE_DEFINITION_REPRESENTATION(#74,#170);\n\
#92=ITEM_DEFINED_TRANSFORMATION('','',#{},#{});\n\
#93=(REPRESENTATION_RELATIONSHIP('','',#170,#160)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#92)SHAPE_REPRESENTATION_RELATIONSHIP());\n\
#94=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#93,#91);\n",
        items.0, items.1
    )
}

fn at(x: f64) -> Frame {
    Frame::Placement(Placement {
        origin: [x, 0.0, 0.0],
        axis: None,
        ref_direction: None,
    })
}

/// The part of `shapes` stands at x = 50, its items written in order or crossed, nothing left
/// out.
#[track_caller]
fn stands_at_50(shapes: &str) {
    for items in [IN_ORDER, CROSSED] {
        let s = structure(&format!("{shapes}{}", placed(items)));
        assert_eq!(s.left_out, []);
        let link = s.links.iter().find(|l| l.entity == 93).unwrap();
        assert_eq!(
            link.transformation,
            Some(Transformation::Items {
                entity: 92,
                item_1: at(0.0),
                item_2: at(50.0),
            }),
            "items {items:?}"
        );
    }
}

/// Both products name an empty representation, and the one plainly linked to it lists the
/// placements, whichever of the two the link names first.
#[test]
fn items_listed_only_in_linked_representations() {
    let reps = rep(160, &[]) + &rep(161, &[3, 2]) + &rep(170, &[]) + &rep(171, &[101, 1]);
    stands_at_50(&(reps.clone() + &plain(180, 160, 161) + &plain(181, 170, 171)));
    stands_at_50(&(reps.clone() + &plain(180, 161, 160) + &plain(181, 171, 170)));
    // One item listed says enough.
    stands_at_50(&(reps.clone() + &plain(180, 160, 161)));
    stands_at_50(&(reps + &plain(181, 170, 171)));
}

/// The link leads on from one representation to the next.
#[test]
fn items_listed_two_links_away() {
    stands_at_50(
        &(rep(160, &[])
            + &rep(161, &[])
            + &rep(1620, &[3, 2])
            + &rep(170, &[])
            + &rep(171, &[101, 1])
            + &plain(180, 1620, 161)
            + &plain(181, 160, 161)
            + &plain(182, 171, 170)),
    );
}

/// The placement of `shapes` with `items` is left out, as no list says which item is the part's:
/// neither read as written nor crossed.
#[track_caller]
fn is_unclear(shapes: &str, items: (u64, u64)) {
    let s = structure(&format!("{shapes}{}", placed(items)));
    assert!(s.links.iter().all(|l| l.entity != 93), "items {items:?}");
    let why = P21Error::entity(92, EntityCause::Invalid(InvalidValue::ItemOrder)).within(93);
    assert!(s.left_out.contains(&why), "{:?}", s.left_out);
    assert_eq!(s.occurrences[0].placements, []);
}

/// The origin the two products share is listed on both sides and says nothing: the assembly's
/// placement decides.
#[test]
fn an_origin_listed_on_both_sides_says_nothing() {
    let linked = plain(180, 160, 161) + &plain(181, 170, 171);
    let part = rep(170, &[]) + &rep(171, &[101, 1]);
    stands_at_50(&(rep(160, &[]) + &rep(161, &[1, 2]) + &part + &linked));
    // Listed by the assembly's own representation: that alone would read as the wrong side.
    stands_at_50(&(rep(160, &[1]) + &rep(161, &[2]) + &part + &linked));
}

/// Both sides list both items, so the sides say nothing; the two representations the relationship
/// names have one each, and they decide.
#[test]
fn items_listed_on_both_sides_are_told_apart_by_the_named_representations() {
    let linked = plain(180, 170, 171) + &plain(181, 160, 161);
    stands_at_50(
        &(rep(170, &[101, 1]) + &rep(160, &[3, 2]) + &rep(171, &[2]) + &rep(161, &[1]) + &linked),
    );
}

/// A sketch linked to the part lists the assembly's placement too, so both sides list both items, and
/// the two products share one item. The two named representations each list an item of their own
/// in one order alone, and it is taken, whichever item is shared and whichever representation the
/// relationship names first: what is only linked says nothing against it.
#[test]
fn an_item_listed_by_the_named_representation_outranks_a_linked_listing() {
    let sketch = plain(180, 171, 170);
    // The origin is shared; then the placement is, and the assembly's linked one lists the origin.
    let origin = rep(170, &[101, 1]) + &rep(171, &[2]) + &rep(160, &[1, 2]) + &sketch;
    let placement = rep(170, &[101, 1, 2]) + &rep(160, &[3, 2]) + &rep(161, &[1]);
    let placement = placement + &plain(181, 160, 161);
    for shapes in [&origin, &placement] {
        stands_at_50(shapes);
        for items in [IN_ORDER, CROSSED] {
            let turned = placed(items).replace("'',#170,#160)", "'',#160,#170)");
            let s = structure(&format!("{shapes}{turned}"));
            assert_eq!(s.left_out, []);
            let link = s.links.iter().find(|l| l.entity == 93).unwrap();
            let Some(Transformation::Items { item_1, item_2, .. }) = &link.transformation else {
                panic!("{link:?}");
            };
            assert_eq!((item_1, item_2), (&at(50.0), &at(0.0)), "items {items:?}");
        }
    }
}

/// The sides leave it open and the named representations list one of the items only, an origin both
/// products use, perhaps. Items that then look crossed are not guessed at, whichever of the
/// two is the wrong guess; items that look as ISO 10303-43 has them are read so.
#[test]
fn an_order_no_list_tells_is_left_out() {
    let linked = plain(180, 170, 171) + &plain(181, 160, 161);
    // The part's own representation lists its origin.
    let part = rep(170, &[101, 1]) + &rep(171, &[2]) + &rep(160, &[]) + &rep(161, &[1, 2]);
    is_unclear(&(part.clone() + &linked), CROSSED);
    // The assembly's lists the same origin, and the file is in order.
    let assembly = rep(170, &[101]) + &rep(171, &[1, 2]) + &rep(160, &[1]) + &rep(161, &[2]);
    is_unclear(&(assembly + &linked), IN_ORDER);
    // The assembly's placement is listed nowhere.
    let nowhere = rep(170, &[]) + &rep(171, &[101, 1]) + &rep(160, &[1]) + &rep(161, &[]);
    is_unclear(&(nowhere + &linked), IN_ORDER);
    // The part's side lists both, the assembly neither.
    let one_side = rep(170, &[101, 1]) + &rep(171, &[2]) + &rep(160, &[3]);
    is_unclear(&(one_side + &plain(180, 170, 171)), CROSSED);
    let s = structure(&format!("{part}{linked}{}", placed(IN_ORDER)));
    assert_eq!(s.left_out, []);
    let link = s.links.iter().find(|l| l.entity == 93).unwrap();
    let Some(Transformation::Items { item_1, item_2, .. }) = &link.transformation else {
        panic!("{link:?}");
    };
    assert_eq!((item_1, item_2), (&at(0.0), &at(50.0)));
}

/// Contexts beside #20's millimetres: metres (#30), no unit (#32), an inch by way of the metre
/// (#33) and by way of the millimetre (#36), and units 2, 3 and 6 steps of rounding above a
/// millimetre (#40, #43, #46).
const CONTEXTS: &str = "\
#30=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#31,#22))REPRESENTATION_CONTEXT('',''));\n\
#31=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
#32=REPRESENTATION_CONTEXT('','');\n\
#33=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#34,#22))REPRESENTATION_CONTEXT('',''));\n\
#34=(CONVERSION_BASED_UNIT('INCH',#35)LENGTH_UNIT()NAMED_UNIT(*));\n\
#35=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.0254),#31);\n\
#36=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#37,#22))REPRESENTATION_CONTEXT('',''));\n\
#37=(CONVERSION_BASED_UNIT('INCH',#38)LENGTH_UNIT()NAMED_UNIT(*));\n\
#38=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#21);\n\
#40=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#41,#22))REPRESENTATION_CONTEXT('',''));\n\
#41=(CONVERSION_BASED_UNIT('NEAR',#42)LENGTH_UNIT()NAMED_UNIT(*));\n\
#42=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0000000000000004),#21);\n\
#43=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#44,#22))REPRESENTATION_CONTEXT('',''));\n\
#44=(CONVERSION_BASED_UNIT('NEAR',#45)LENGTH_UNIT()NAMED_UNIT(*));\n\
#45=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0000000000000007),#21);\n\
#46=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#47,#22))REPRESENTATION_CONTEXT('',''));\n\
#47=(CONVERSION_BASED_UNIT('NEAR',#48)LENGTH_UNIT()NAMED_UNIT(*));\n\
#48=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0000000000000013),#21);\n";

/// Every order of `all`.
fn orders(all: &[u64]) -> Vec<Vec<u64>> {
    if all.is_empty() {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (k, &first) in all.iter().enumerate() {
        let rest = [&all[..k], &all[k + 1..]].concat();
        out.extend(orders(&rest).into_iter().map(|o| [vec![first], o].concat()));
    }
    out
}

/// The placement #2 listed by the representations `linked`, each with its context and linked to
/// the assembly's #160, which lists `own`: where it stands, or `None` where it is left out for its
/// units. The same for every order of `linked` and of the two items.
#[track_caller]
fn placement_listed_by(own: &[u64], linked: &[u64]) -> Option<f64> {
    let part = rep(170, &[]) + &rep(171, &[101, 1]) + &plain(181, 170, 171);
    let mut found: Vec<Option<f64>> = Vec::new();
    for (contexts, items) in orders(linked)
        .iter()
        .flat_map(|o| [(o, IN_ORDER), (o, CROSSED)])
    {
        let mut shapes = CONTEXTS.to_owned() + &part + &rep(160, own);
        for (id, context) in (261..).zip(contexts) {
            let _ = writeln!(shapes, "#{id}=SHAPE_REPRESENTATION('',(#1,#2),#{context});");
            shapes += &plain(id + 30, 160, id);
        }
        let s = structure(&(shapes + &placed(items)));
        let link = s.links.iter().find(|l| l.entity == 93);
        found.push(link.map(|l| match &l.transformation {
            Some(Transformation::Items { item_1, item_2, .. }) => {
                assert_eq!(item_1, &at(0.0));
                let Frame::Placement(p) = item_2 else {
                    panic!("{item_2:?}");
                };
                p.origin[0]
            }
            other => panic!("{other:?}"),
        }));
        let why = P21Error::entity(2, EntityCause::Invalid(InvalidValue::ItemUnits))
            .within(92)
            .within(93);
        assert_eq!(
            s.left_out.contains(&why),
            link.is_none(),
            "{:?}",
            s.left_out
        );
    }
    assert!(found.iter().all(|x| *x == found[0]), "{found:?}");
    found[0]
}

/// An item's lengths are in the units of the representation that lists it: 50 in metres is
/// x = 50000. The one the relationship names goes first. Of the linked ones those that name a unit
/// count, whichever is first in the file, and where two name different ones the placement is left
/// out, not a thousand times too far or too near.
#[test]
fn an_items_lengths_are_in_the_units_of_the_representation_that_lists_it() {
    let (mm, metre, none, inch, other_inch) = (20, 30, 32, 33, 36);
    let by = |linked: &[u64]| placement_listed_by(&[3], linked);
    assert_eq!(by(&[metre]), Some(50_000.0));
    assert_eq!(by(&[none]), Some(50.0));
    assert_eq!(by(&[none, none]), Some(50.0));
    assert_eq!(by(&[none, metre]), Some(50_000.0));
    assert_eq!(by(&[metre, metre, none]), Some(50_000.0));
    assert_eq!(by(&[mm, metre]), None);
    assert_eq!(by(&[mm, none, metre]), None);
    assert!((by(&[inch, other_inch]).unwrap() - 1270.0).abs() < 1e-9);
    assert_eq!(placement_listed_by(&[3, 2], &[mm, metre]), Some(50.0));
    // Factors a rounding apart are one unit where the least and the greatest are. Between #20 and
    // #46 there is more, though #43 is near to both.
    let (near, middle, far) = (40, 43, 46);
    assert_eq!(by(&[mm, near, middle]), Some(50.0));
    assert_eq!(by(&[mm, middle]), Some(50.0));
    assert!(by(&[middle, far]).is_some());
    assert_eq!(by(&[mm, middle, far]), None);
}

/// An origin has no length, so different units of the representations that list it change nothing:
/// the products of a file often share one.
#[test]
fn an_origin_listed_in_different_units_is_the_same_origin() {
    for contexts in [vec![20, 30], vec![20, 43, 46], vec![30, 32, 33]] {
        for order in orders(&contexts) {
            let mut shapes = CONTEXTS.to_owned() + &rep(160, &[3, 2]) + &rep(170, &[101]);
            for (id, context) in (271..).zip(order) {
                let _ = writeln!(shapes, "#{id}=SHAPE_REPRESENTATION('',(#1),#{context});");
                shapes += &plain(id + 30, 170, id);
            }
            stands_at_50(&shapes);
        }
    }
}

/// Links that run in a ring, twice between the same two or from one representation to itself
/// make one group.
#[test]
fn representations_linked_in_a_ring() {
    let part = rep(170, &[]) + &rep(171, &[101, 1]) + &plain(180, 170, 171) + &plain(181, 171, 170);
    stands_at_50(
        &(rep(160, &[])
            + &rep(161, &[])
            + &rep(163, &[3, 2])
            + &plain(182, 160, 161)
            + &plain(183, 161, 163)
            + &plain(184, 163, 160)
            + &plain(185, 163, 163)
            + &part),
    );
    // A ring of 20000, the placement listed half way round.
    const N: u64 = 20_000;
    let mut ring = rep(160, &[]) + &part;
    let id = |k: u64| {
        if k.is_multiple_of(N) {
            160
        } else {
            1000 + k % N
        }
    };
    for k in 0..N {
        if k > 0 {
            ring += &rep(id(k), if k == N / 2 { &[2] } else { &[] });
        }
        let _ = write!(ring, "{}", plain(100_000 + k, id(k + 1), id(k)));
    }
    stands_at_50(&ring);
}

/// A relationship that places a component says nothing of one shape, though it has no
/// transformation: another use of the part placed by one does not join the two sides.
#[test]
fn a_placing_relationship_joins_no_sides() {
    let second = "#95=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','Part:2','',#50,#70,$);\n\
#96=PRODUCT_DEFINITION_SHAPE('','',#95);\n\
#97=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#98,#96);\n";
    stands_at_50(
        &(rep(160, &[])
            + &rep(161, &[3, 2])
            + &rep(170, &[])
            + &rep(171, &[101, 1])
            + &plain(180, 160, 161)
            + &plain(181, 170, 171)
            + second
            + &plain(98, 170, 160)),
    );
}

/// A plain link between the assembly's representation and the part's own does not make the two
/// one shape: a relationship places one in the other. What each side lists still says whose an
/// item is, also in the representations linked to it.
#[test]
fn a_plain_link_beside_the_placement_joins_no_sides() {
    let beside = plain(180, 160, 170);
    stands_at_50(&(rep(160, &[3, 2]) + &rep(170, &[101, 1]) + &beside));
    let linked = plain(181, 161, 160) + &plain(182, 170, 171) + &plain(183, 170, 160);
    let part = rep(170, &[]) + &rep(171, &[101, 1]);
    stands_at_50(&(rep(160, &[]) + &rep(161, &[3, 2]) + &part + &linked));
    // The assembly's own representation lists the origin they share, the linked ones the rest.
    stands_at_50(&(rep(160, &[1]) + &rep(161, &[2]) + &part + &linked));
}

/// Where links join the two sides by way of a third representation, the two the relationship
/// names are asked alone.
#[test]
fn sides_joined_through_another_are_asked_alone() {
    stands_at_50(
        &(rep(160, &[3, 2])
            + &rep(170, &[101, 1])
            + &rep(171, &[])
            + &plain(180, 160, 171)
            + &plain(181, 171, 170)),
    );
}
