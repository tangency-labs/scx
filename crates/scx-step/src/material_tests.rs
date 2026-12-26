// Written for solidcorex (row PF4945): the pin's `solidcore_step::material_tests` (#25702), each
// test carried as it is; only the parse goes through `scx_p21`.
//! The physical materials a file states: reading them (targets, names, densities and their units)
//! from small files written here, in the form of the CAx-IF recommended practices for material
//! identification and density. Expected values follow from the numbers in the files.

use scx_p21::exchange::Exchange;

use super::{OnOccurrence, Stated, Target, occurrences, products, read};

/// A file of one part (`PRODUCT_DEFINITION` #12, its shape #13) with two solids (#20 and #22),
/// lengths in millimetres, a kilogram (#2) and a metre (#3), and `entities` after them.
fn part(entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #2=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) );\n\
         #3=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','3D') );\n\
         #10=PRODUCT('plate','plate','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #20=MANIFOLD_SOLID_BREP('',#21);\n#21=CLOSED_SHELL('',());\n\
         #22=MANIFOLD_SOLID_BREP('',#23);\n#23=CLOSED_SHELL('',());\n\
         #30=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#20,#22),#5);\n#31=SHAPE_DEFINITION_REPRESENTATION(#13,#30);\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match scx_p21::parse(&text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{text}", e.one_line()),
    }
}

/// The name property and the density property of `of`, as the practice's section 4 writes them
/// (`#base` onwards): the material `id` and `name`, the density `value` in unit `unit`.
fn material(base: u64, of: &str, id: &str, name: &str, value: &str, unit: &str) -> String {
    let n = |k: u64| base + k;
    format!(
        "#{}=PROPERTY_DEFINITION('material property','material name',{of});\n\
         #{}=DESCRIPTIVE_REPRESENTATION_ITEM('{id}','{name}');\n\
         #{}=REPRESENTATION('material name',(#{}),#5);\n\
         #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#{});\n\
         #{}=PROPERTY_DEFINITION('material property','density',{of});\n\
         #{}=MEASURE_REPRESENTATION_ITEM('density measure',POSITIVE_RATIO_MEASURE({value}),{unit});\n\
         #{}=REPRESENTATION('density',(#{}),#5);\n\
         #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#{});\n",
        n(0),
        n(1),
        n(2),
        n(1),
        n(3),
        n(0),
        n(2),
        n(4),
        n(5),
        n(6),
        n(5),
        n(7),
        n(4),
        n(6),
    )
}

/// Kilograms per cubic metre (#60).
const KG_PER_M3: &str = "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#2,1.);\n#62=DERIVED_UNIT_ELEMENT(#3,-3.);\n";

/// A part's material on its product definition: the name is the item's description, and 7850
/// kg/m³ is 7850 × 1000 g over 100³ cm³, the number 7.85 exactly.
#[test]
fn a_parts_material_and_density_are_read_in_grams_per_cubic_centimetre() {
    let ex = part(&(material(100, "#12", "S235JR", "Steel", "7850.", "#60") + KG_PER_M3));
    assert_eq!(
        read(&ex),
        vec![Stated {
            target: Target::Definition(12),
            name: Some("Steel".into()),
            density: Some(7.85),
            name_too_long: false,
        }]
    );
}

/// The practice's own example: Titanium 6-4 (id AMS4928) at 2.0 lb/in³, the pound given as
/// 0.4536 kg and the inch as 25.4 mm: 2 × 453.6 g over 2.54³ cm³. The properties are on the
/// part's shape, which is the same part.
#[test]
fn a_density_in_pounds_per_cubic_inch_is_converted() {
    let units = "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#65,1.);\n#62=DERIVED_UNIT_ELEMENT(#68,-3.);\n\
                 #63=DIMENSIONAL_EXPONENTS(0.E0,1.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n\
                 #64=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(4.536E-1),#2);\n\
                 #65=( CONVERSION_BASED_UNIT('POUND',#64) MASS_UNIT() NAMED_UNIT(#63) );\n\
                 #66=DIMENSIONAL_EXPONENTS(1.E0,0.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n\
                 #67=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54E1),#1);\n\
                 #68=( CONVERSION_BASED_UNIT('INCH',#67) LENGTH_UNIT() NAMED_UNIT(#66) );\n";
    let ex = part(&(material(100, "#13", "AMS4928", "Titanium 6-4", "2.0", "#60") + units));
    let stated = read(&ex);
    assert_eq!(stated.len(), 1, "{stated:?}");
    let s = &stated[0];
    assert_eq!(
        (&s.target, s.name.as_deref()),
        (&Target::Definition(12), Some("Titanium 6-4"))
    );
    let expected = 2.0 * 453.6 / (2.54 * 2.54 * 2.54);
    let got = s.density.unwrap();
    assert!(
        (got - expected).abs() <= 1e-12 * expected,
        "{got} vs {expected}"
    );
}

/// A material on a shape aspect is about the solids the aspect's shape lists, here #22 alone; the
/// part's other solid has none. With no description the name is the item's id.
#[test]
fn a_material_on_a_shape_aspect_is_about_its_solids() {
    let aspect = "#40=SHAPE_ASPECT('Pin','',#13,.F.);\n#41=PROPERTY_DEFINITION('','',#40);\n\
                  #42=SHAPE_REPRESENTATION('',(#22),#5);\n#43=SHAPE_DEFINITION_REPRESENTATION(#41,#42);\n";
    let ex = part(
        &(aspect.to_string() + &material(100, "#40", "Brass", "", "8500.", "#60") + KG_PER_M3),
    );
    assert_eq!(
        read(&ex),
        vec![Stated {
            target: Target::Items {
                definition: Some(12),
                items: vec![22]
            },
            name: Some("Brass".into()),
            density: Some(8.5),
            name_too_long: false,
        }]
    );
}

/// A name with no density and a density with no name are each kept as given; a measure that is
/// not a density (a mass in kilograms), a property of another name, and a property of an
/// occurrence's shape are not read.
#[test]
fn what_is_not_a_material_is_not_read() {
    let name_only = "#100=PROPERTY_DEFINITION('material property','material name',#12);\n\
                     #101=DESCRIPTIVE_REPRESENTATION_ITEM('Oak','Oak');\n#102=REPRESENTATION('material name',(#101),#5);\n\
                     #103=PROPERTY_DEFINITION_REPRESENTATION(#100,#102);\n";
    assert_eq!(
        read(&part(name_only)),
        vec![Stated {
            target: Target::Definition(12),
            name: Some("Oak".into()),
            density: None,
            name_too_long: false,
        }]
    );

    let mass = "#100=PROPERTY_DEFINITION('material property','density',#12);\n\
                #101=MEASURE_REPRESENTATION_ITEM('density measure',POSITIVE_RATIO_MEASURE(7.85),#2);\n\
                #102=REPRESENTATION('density',(#101),#5);\n#103=PROPERTY_DEFINITION_REPRESENTATION(#100,#102);\n";
    assert_eq!(read(&part(mass)), Vec::new());

    let other = material(100, "#12", "Steel", "Steel", "7850.", "#60")
        .replace("'material property'", "'general property'")
        + KG_PER_M3;
    assert_eq!(read(&part(&other)), Vec::new());

    let occurrence = "#50=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','1','',#12,#12,$);\n#51=PRODUCT_DEFINITION_SHAPE('','',#50);\n";
    let ex = part(
        &(occurrence.to_string()
            + &material(100, "#51", "Steel", "Steel", "7850.", "#60")
            + KG_PER_M3),
    );
    assert_eq!(read(&ex), Vec::new());

    let density_only = "#100=PROPERTY_DEFINITION('material property','density',#12);\n\
                        #101=MEASURE_REPRESENTATION_ITEM('density measure',POSITIVE_RATIO_MEASURE(2700.),#60);\n\
                        #102=REPRESENTATION('density',(#101),#5);\n#103=PROPERTY_DEFINITION_REPRESENTATION(#100,#102);\n";
    let ex = part(&(density_only.to_string() + KG_PER_M3));
    assert_eq!(
        read(&ex),
        vec![Stated {
            target: Target::Definition(12),
            name: None,
            density: Some(2.7),
            name_too_long: false,
        }]
    );
}

/// A pound given by a complex conversion factor whose first record is not the measure (here a
/// measure that is also a representation item, its records in the alphabetical order Part 21
/// writes them): the value and unit are its `MEASURE_WITH_UNIT` record's, 0.4536 kg, so 2.0 lb/in³
/// is 2 × 453.6 g over 2.54³ cm³ as with a simple factor.
#[test]
fn a_complex_conversion_factor_is_read_from_its_measure_record() {
    let units = "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#65,1.);\n#62=DERIVED_UNIT_ELEMENT(#68,-3.);\n\
                 #63=DIMENSIONAL_EXPONENTS(0.E0,1.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n\
                 #64=( MASS_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT(MASS_MEASURE(4.536E-1),#2) REPRESENTATION_ITEM('pound') );\n\
                 #65=( CONVERSION_BASED_UNIT('POUND',#64) MASS_UNIT() NAMED_UNIT(#63) );\n\
                 #66=DIMENSIONAL_EXPONENTS(1.E0,0.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n\
                 #67=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54E1),#1);\n\
                 #68=( CONVERSION_BASED_UNIT('INCH',#67) LENGTH_UNIT() NAMED_UNIT(#66) );\n";
    let ex = part(&(material(100, "#12", "AMS4928", "Titanium 6-4", "2.0", "#60") + units));
    let expected = 2.0 * 453.6 / (2.54 * 2.54 * 2.54);
    let got = read(&ex).first().and_then(|s| s.density);
    assert!(
        got.is_some_and(|d| (d - expected).abs() <= 1e-12 * expected),
        "{got:?} vs {expected}"
    );
}

/// An inch given by a complex conversion factor whose first record is an empty
/// `LENGTH_MEASURE_WITH_UNIT()` (#25169 review, raised by CodeRabbit): its value and unit are its
/// `MEASURE_WITH_UNIT` record's, 25.4 mm, so 2.0 lb/in³ reads as with a simple factor.
#[test]
fn a_complex_length_factor_is_read_from_its_measure_record() {
    let units = "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#65,1.);\n#62=DERIVED_UNIT_ELEMENT(#68,-3.);\n\
                 #63=DIMENSIONAL_EXPONENTS(0.E0,1.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n\
                 #64=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(4.536E-1),#2);\n\
                 #65=( CONVERSION_BASED_UNIT('POUND',#64) MASS_UNIT() NAMED_UNIT(#63) );\n\
                 #66=DIMENSIONAL_EXPONENTS(1.E0,0.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n\
                 #67=( LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54E1),#1) );\n\
                 #68=( CONVERSION_BASED_UNIT('INCH',#67) LENGTH_UNIT() NAMED_UNIT(#66) );\n";
    let ex = part(&(material(100, "#12", "AMS4928", "Titanium 6-4", "2.0", "#60") + units));
    let expected = 2.0 * 453.6 / (2.54 * 2.54 * 2.54);
    let got = read(&ex).first().and_then(|s| s.density);
    assert!(
        got.is_some_and(|d| (d - expected).abs() <= 1e-12 * expected),
        "{got:?} vs {expected}"
    );
}

/// A density per cubic length unit whose size the file does not state (a context-dependent unit,
/// a conversion to one, or a length unit whose `SI_UNIT` names another base such as the radian) is
/// not read, rather than taken per cubic millimetre (#25169 review, raised by CodeRabbit): the
/// material keeps its name and has no density.
#[test]
fn a_density_per_a_length_of_unknown_size_is_not_read() {
    let per = |length: &str| {
        format!(
            "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#2,1.);\n#62=DERIVED_UNIT_ELEMENT(#70,-3.);\n\
             #69=DIMENSIONAL_EXPONENTS(1.E0,0.E0,0.E0,0.E0,0.E0,0.E0,0.E0);\n{length}"
        )
    };
    let context_dependent =
        per("#70=( CONTEXT_DEPENDENT_UNIT('block') LENGTH_UNIT() NAMED_UNIT(#69) );\n");
    let converted = per(
        "#71=( CONTEXT_DEPENDENT_UNIT('block') LENGTH_UNIT() NAMED_UNIT(#69) );\n\
                         #72=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#71);\n\
                         #70=( CONVERSION_BASED_UNIT('two blocks',#72) LENGTH_UNIT() NAMED_UNIT(#69) );\n",
    );
    let radian = per("#70=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.RADIAN.) );\n");
    for units in [context_dependent, converted, radian] {
        let ex = part(&(material(100, "#12", "Steel", "Steel", "1.", "#60") + &units));
        assert_eq!(
            read(&ex),
            vec![Stated {
                target: Target::Definition(12),
                name: Some("Steel".into()),
                density: None,
                name_too_long: false,
            }],
            "{units}"
        );
    }
}

/// Units that are simple instances, with the dimensions first and no type that says what they
/// measure: 7850 kg/m³ is 7.85 g/cm³ all the same, and 4.5 pounds of 100 g per cubic centimetre,
/// itself a conversion of ten millimetres, is 450 g/cm³. A metre in the place of the mass is no
/// density. Not in the pin, whose units are complex.
#[test]
fn a_density_in_simple_units_is_read() {
    let per = |mass: &str, length: &str| {
        format!(
            "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT({mass},1.);\n#62=DERIVED_UNIT_ELEMENT({length},-3.);\n\
             #70=SI_UNIT(*,.KILO.,.GRAM.);\n#71=SI_UNIT(*,$,.METRE.);\n#72=SI_UNIT(*,.MILLI.,.METRE.);\n\
             #73=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n\
             #74=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.1),#70);\n#75=CONVERSION_BASED_UNIT(#73,'POUND',#74);\n\
             #76=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#72);\n#77=CONVERSION_BASED_UNIT(#73,'CM',#76);\n"
        )
    };
    let cases = [
        ("7850.", per("#70", "#71"), Some(7.85)),
        ("4.5", per("#75", "#77"), Some(450.0)),
        ("7850.", per("#71", "#71"), None),
    ];
    for (value, units, density) in cases {
        let ex = part(&(material(100, "#12", "Steel", "Steel", value, "#60") + &units));
        assert_eq!(
            read(&ex),
            vec![Stated {
                target: Target::Definition(12),
                name: Some("Steel".into()),
                density,
                name_too_long: false,
            }],
            "{units}"
        );
    }
}

/// Two statements for one part, Brass (#200..) before Steel (#100..) in the file: the first is
/// the lowest id, over all DATA sections as one (the pin's exchange is one map), so Steel's
/// links #103 and #107 win over Brass's #203 and #207 whether a second DATA section starts
/// between them or not; Steel's 7850 kg/m³ is 7.85 g/cm³.
#[test]
fn a_material_stated_twice_is_the_lowest_ids_in_one_section_or_two() {
    let brass = material(200, "#12", "CuZn", "Brass", "8500.", "#60");
    let steel = material(100, "#12", "S235", "Steel", "7850.", "#60");
    for between in ["", "ENDSEC;\nDATA('extra',('AUTOMOTIVE_DESIGN'));\n"] {
        let ex = part(&format!("{brass}{between}{steel}{KG_PER_M3}"));
        assert_eq!(ex.sections.len(), if between.is_empty() { 1 } else { 2 });
        assert_eq!(
            read(&ex),
            vec![Stated {
                target: Target::Definition(12),
                name: Some("Steel".into()),
                density: Some(7.85),
                name_too_long: false,
            }],
            "{between}"
        );
    }
}

/// An assembly (#70) that uses the part twice (#73, #74), with the shape of the first use (#75).
const ASSEMBLY: &str = "#76=PRODUCT('a','assembly','',());\n\
     #71=PRODUCT_DEFINITION_FORMATION('','',#76);\n#70=PRODUCT_DEFINITION('design','',#71,$);\n\
     #73=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','plate:1','',#70,#12,$);\n\
     #74=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','plate:2','',#70,#12,$);\n\
     #75=PRODUCT_DEFINITION_SHAPE('','',#73);\n";

fn stated(target: Target, name: Option<&str>, density: Option<f64>) -> Stated {
    Stated {
        target,
        name: name.map(str::to_owned),
        density,
        name_too_long: false,
    }
}

/// A material on one occurrence, or on its shape, is that occurrence's alone: the part keeps its
/// own and the other occurrence has none. A second property adds what the first left out.
#[test]
fn a_material_on_one_occurrence_is_that_ones() {
    for of in ["#73", "#75"] {
        let ex = part(
            &(material(100, "#12", "", "Steel", "7850.", "#60")
                + &material(200, of, "", "Brass", "8500.", "#60")
                + ASSEMBLY
                + KG_PER_M3),
        );
        let steel = stated(Target::Definition(12), Some("Steel"), Some(7.85));
        assert_eq!(read(&ex), vec![steel], "{of}");
        let brass = OnOccurrence {
            occurrence: 73,
            name: Some("Brass".into()),
            density: Some(8.5),
            name_too_long: false,
        };
        assert_eq!(occurrences(&ex), vec![brass], "{of}");
    }
}

/// A product (#84) that is a material: its `name`, and the category `category` it is in.
fn stock(name: &str, category: &str) -> String {
    format!(
        "#82=PRODUCT('EN AW-6060','{name}','',());\n\
         #83=PRODUCT_DEFINITION_FORMATION('','',#82);\n#84=PRODUCT_DEFINITION('design','',#83,$);\n\
         #85=PRODUCT_RELATED_PRODUCT_CATEGORY('{category}','',(#82));\n"
    )
}

/// The part made from `from`, preferred by `ranking`.
fn made_from(id: u64, from: u64, ranking: i64) -> String {
    format!(
        "#{id}=MAKE_FROM_USAGE_OPTION('{id}','','',#12,#{from},{ranking},'',#99);\n\
         #99=MEASURE_WITH_UNIT(COUNT_MEASURE(1.),#98);\n#98=NAMED_UNIT(#97);\n\
         #97=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
    )
}

/// A part made from a product in a material's category has that material: the product's name (its
/// id where it has none) and the density a property states of it.
#[test]
fn a_part_made_from_a_material_product_has_that_material() {
    for (name, category, read_as) in [
        ("Aluminium", "raw material", "Aluminium"),
        ("Aluminium", "Isotropic_Material", "Aluminium"),
        (" ", "stock_core", "EN AW-6060"),
    ] {
        let ex = part(&(stock(name, category) + &made_from(90, 84, 1)));
        assert_eq!(
            read(&ex),
            vec![stated(Target::Definition(12), Some(read_as), None)]
        );
        assert_eq!(products(&ex), [84]);
    }
    let with_density = stock("Aluminium", "raw material")
        + &made_from(90, 84, 1)
        + &material(100, "#84", "", "EN AW-6060 T66", "2700.", "#60")
        + KG_PER_M3;
    let known = |of| stated(Target::Definition(of), Some("EN AW-6060 T66"), Some(2.7));
    assert_eq!(read(&part(&with_density)), vec![known(84), known(12)]);
}

/// A product without a category is a material where a part is made from it, it states a material
/// property and it has no shape; one with a shape is a part, such as a casting.
#[test]
fn a_product_with_a_material_property_and_no_shape_is_a_material() {
    let entities = stock("Aluminium", "detail")
        + &made_from(90, 84, 1)
        + &material(100, "#84", "", "Aluminium", "2700.", "#60")
        + KG_PER_M3;
    let known = |of| stated(Target::Definition(of), Some("Aluminium"), Some(2.7));
    let ex = part(&entities);
    assert_eq!(read(&ex), vec![known(84), known(12)]);
    assert_eq!(products(&ex), [84]);

    // Its shape may be a plain property of it, as the product reader takes that for a shape too.
    for property in ["PRODUCT_DEFINITION_SHAPE", "PROPERTY_DEFINITION"] {
        let shape =
            format!("#87={property}('','',#84);\n#88=SHAPE_DEFINITION_REPRESENTATION(#87,#30);\n");
        let ex = part(&(entities.clone() + &shape));
        assert_eq!(read(&ex), vec![known(84)], "{property}");
        assert_eq!(products(&ex), [], "{property}");
        let shapes = |ex: &Exchange| {
            let structure = scx_p21::product::read(ex).unwrap();
            let part = structure.definitions.iter().find(|d| d.entity == 84);
            part.unwrap().shapes.len()
        };
        assert_eq!(shapes(&ex), 1, "{property}");
        // In a material's category it is one with its shape too, but not listed: a caller that
        // leaves out what is listed would lose its bodies.
        let ex = part(&(stock("Aluminium", "raw material") + &made_from(90, 84, 1) + &shape));
        assert_eq!((products(&ex), shapes(&ex)), (vec![], 1), "{property}");
        let named = stated(Target::Definition(12), Some("Aluminium"), None);
        assert_eq!(read(&ex), vec![named], "{property}");
    }
    // Nor is a product in no such category that says nothing of a material.
    let ex = part(&(stock("Blank", "detail") + &made_from(90, 84, 1)));
    assert_eq!((read(&ex), products(&ex)), (vec![], vec![]));
}

/// Of several materials a part can be made from the one of the lowest ranking counts, of equal
/// ones the first; and what a property states of the part itself goes before a product, whose
/// density is taken only for the same material.
#[test]
fn a_parts_own_material_and_the_lowest_ranking_go_first() {
    let second = "#92=PRODUCT('','Brass','',());\n#93=PRODUCT_DEFINITION_FORMATION('','',#92);\n\
                  #94=PRODUCT_DEFINITION('design','',#93,$);\n\
                  #95=PRODUCT_RELATED_PRODUCT_CATEGORY('raw material','',(#92));\n";
    let first = stock("Aluminium", "raw material")
        + second
        + &material(100, "#84", "", "Aluminium", "2700.", "#60")
        + KG_PER_M3;
    let of_part = |ex: &Exchange| {
        let all = read(ex);
        all.into_iter()
            .find(|s| s.target == Target::Definition(12))
            .unwrap()
    };
    let aluminium = stated(Target::Definition(12), Some("Aluminium"), Some(2.7));
    let brass = stated(Target::Definition(12), Some("Brass"), None);
    let second_usage =
        |ranking| format!("#91=MAKE_FROM_USAGE_OPTION('91','','',#12,#94,{ranking},'',#99);\n");
    for (rankings, expected) in [([1, 2], &aluminium), ([2, 1], &brass), ([1, 1], &aluminium)] {
        let ex =
            part(&(first.clone() + &made_from(90, 84, rankings[0]) + &second_usage(rankings[1])));
        assert_eq!(&of_part(&ex), expected, "{rankings:?}");
        assert_eq!(products(&ex), [84, 94]);
    }
    let own = |name: &str| {
        format!(
            "#200=PROPERTY_DEFINITION('material property','',#12);\n\
             #201=DESCRIPTIVE_REPRESENTATION_ITEM('','{name}');\n#202=REPRESENTATION('',(#201),#5);\n\
             #203=PROPERTY_DEFINITION_REPRESENTATION(#200,#202);\n"
        )
    };
    let base = first + &made_from(90, 84, 1);
    assert_eq!(
        of_part(&part(&(base.clone() + &own("Aluminium")))),
        aluminium
    );
    let steel = stated(Target::Definition(12), Some("Steel"), None);
    assert_eq!(of_part(&part(&(base + &own("Steel")))), steel);
}

/// A product that an assembly has as a component, or that is one, is no bare material and is not
/// listed: whoever leaves it out of a tree would lose the component. In a material's category it
/// still gives its material.
#[test]
fn what_is_in_an_assembly_is_not_listed_as_a_material() {
    let own = material(100, "#84", "", "Aluminium", "2700.", "#60") + KG_PER_M3;
    let known = |of| stated(Target::Definition(of), Some("Aluminium"), Some(2.7));
    for usage in [
        "#73=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#70,#84,$);\n",
        "#73=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#84,#70,$);\n",
        "#73=QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('1','','',#70,#84,$,$);\n",
        "#73=( ASSEMBLY_COMPONENT_USAGE($) NEXT_ASSEMBLY_USAGE_OCCURRENCE() \
         PRODUCT_DEFINITION_RELATIONSHIP('1','','',#84,#70) PRODUCT_DEFINITION_USAGE() );\n",
    ] {
        let of = |category| {
            let assembly = &ASSEMBLY[..ASSEMBLY.find("#73=").unwrap()];
            part(&(stock("Aluminium", category) + &made_from(90, 84, 1) + &own + assembly + usage))
        };
        let ex = of("detail");
        assert_eq!((read(&ex), products(&ex)), (vec![known(84)], vec![]));
        let ex = of("raw material");
        let both = vec![known(84), known(12)];
        assert_eq!((read(&ex), products(&ex)), (both, vec![]), "{usage}");
    }
}

/// A casting (#94) ranked before a material: the part is made from the casting, so the material
/// is not its. Ranked after it, alike or not at all, the material counts; and a usage of nothing or
/// of the part itself is no choice at all.
#[test]
fn a_casting_ranked_first_leaves_the_part_without_the_material() {
    let stocks = stock("Aluminium", "raw material")
        + &made_from(90, 84, 2)
        + "#92=PRODUCT('','Casting','',());\n#93=PRODUCT_DEFINITION_FORMATION('','',#92);\n\
           #94=PRODUCT_DEFINITION('design','',#93,$);\n#87=PRODUCT_DEFINITION_SHAPE('','',#94);\n\
           #88=SHAPE_DEFINITION_REPRESENTATION(#87,#30);\n"
        + &material(100, "#94", "", "Iron", "7200.", "#60")
        + KG_PER_M3;
    let iron = stated(Target::Definition(94), Some("Iron"), Some(7.2));
    let aluminium = stated(Target::Definition(12), Some("Aluminium"), None);
    for (from, ranking, given) in [
        ("#94", "1", false),
        ("#94", "2", true),
        ("#94", "3", true),
        ("#94", "$", true),
        ("#12", "1", true),
        ("#999", "1", true),
    ] {
        let usage = format!("#91=MAKE_FROM_USAGE_OPTION('','','',#12,{from},{ranking},'',#99);\n");
        let ex = part(&(stocks.clone() + &usage));
        let mut expected = vec![iron.clone()];
        expected.extend(given.then(|| aluminium.clone()));
        assert_eq!(read(&ex), expected, "{from} {ranking}");
        assert_eq!(products(&ex), [84]);
    }
}

/// A long chain of parts each made from the next, closed to a loop, is walked once: only the part
/// next to the material has it.
#[test]
#[allow(clippy::disallowed_types)] // the bound reads the wall clock; no result depends on it
fn a_long_chain_of_usages_is_not_followed() {
    let last = 100_000_u64;
    let mut entities = stock("Aluminium", "raw material") + &made_from(90, 84, 1);
    entities.extend((1000..1000 + last).map(|id| {
        let next = if id + 1 == 1000 + last { 1000 } else { id + 1 };
        format!(
            "#{id}=PRODUCT_DEFINITION('design','',#11,$);\n\
             #{}=MAKE_FROM_USAGE_OPTION('','','',#{id},#{next},1,'',$);\n",
            id + 200_000
        )
    }));
    entities += "#91=MAKE_FROM_USAGE_OPTION('','','',#5000,#84,0,'',$);\n";
    let ex = part(&entities);
    let start = std::time::Instant::now();
    let (read, listed) = (read(&ex), products(&ex));
    let took = start.elapsed();
    assert!(took < std::time::Duration::from_secs(10), "{took:?}");
    let of = |id| stated(Target::Definition(id), Some("Aluminium"), None);
    assert_eq!((read, listed), (vec![of(12), of(5000)], vec![84]));
}

/// Of a material's product a density under a prefix STEP does not define has no size and is not
/// given; the name is.
#[test]
fn a_products_density_under_an_unknown_prefix_is_not_given() {
    let ex = part(
        &(stock("Aluminium", "raw material")
            + &made_from(90, 84, 1)
            + &material(100, "#84", "", "Aluminium", "2700.", "#60")
            + "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#64,1.);\n\
               #62=DERIVED_UNIT_ELEMENT(#3,-3.);\n\
               #64=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILOO.,.GRAM.) );\n"),
    );
    let named = |of| stated(Target::Definition(of), Some("Aluminium"), None);
    assert_eq!(read(&ex), vec![named(84), named(12)]);
}

/// Usages that name themselves, one another or nothing end.
#[test]
fn usages_in_a_loop_or_of_nothing_are_no_material() {
    for usages in [
        "#90=MAKE_FROM_USAGE_OPTION('','','',#12,#12,1,'',$);\n",
        "#90=MAKE_FROM_USAGE_OPTION('','','',#12,#999,1,'',$);\n",
        "#90=MAKE_FROM_USAGE_OPTION('','','',$,$,$,$,$);\n",
        "#90=MAKE_FROM_USAGE_OPTION();\n",
        "#90=MAKE_FROM_USAGE_OPTION('','','',#20,#84,1,'',$);\n",
        "#90=MAKE_FROM_USAGE_OPTION('','','',#84,#84,1,'',$);\n",
    ] {
        let ex = part(&(stock("Aluminium", "raw material") + usages));
        assert_eq!(read(&ex), vec![], "{usages}");
        assert_eq!(products(&ex), [84], "{usages}");
    }
}

/// A complex instance has what a type inherits in the record of its supertype: a product, a
/// category, a usage and the shape of an occurrence read as the simple ones.
#[test]
fn complex_products_usages_and_shapes_read_as_the_simple_ones() {
    let of_product = material(100, "#84", "", "Aluminium", "2700.", "#60");
    let entities = "#82=( CHARACTERIZED_OBJECT('','') PRODUCT('EN AW-6060','Aluminium','',()) );\n\
         #83=( PRODUCT_DEFINITION_FORMATION('','',#82) \
         PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE(.BOUGHT.) );\n\
         #84=( CHARACTERIZED_OBJECT('','') PRODUCT_DEFINITION('design','',#83,$) );\n\
         #90=( MAKE_FROM_USAGE_OPTION(1,'',#99) \
         PRODUCT_DEFINITION_RELATIONSHIP('90','','',#12,#84) PRODUCT_DEFINITION_USAGE() );\n\
         #75=( PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#73) );\n"
        .to_owned()
        + &of_product
        + &material(200, "#75", "", "Brass", "8500.", "#60")
        + &ASSEMBLY[..ASSEMBLY.find("#75=").unwrap()]
        + KG_PER_M3;
    let category = "#85=( PRODUCT_CATEGORY('raw material','') \
                    PRODUCT_RELATED_PRODUCT_CATEGORY((#82)) );\n";
    let known = |of| stated(Target::Definition(of), Some("Aluminium"), Some(2.7));
    let brass = OnOccurrence {
        occurrence: 73,
        name: Some("Brass".into()),
        density: Some(8.5),
        name_too_long: false,
    };
    // Without the category it is a material for its property alone.
    for ex in [part(&entities), part(&(entities.clone() + category))] {
        assert_eq!(read(&ex), vec![known(84), known(12)]);
        assert_eq!(products(&ex), [84]);
        assert_eq!(occurrences(&ex), std::slice::from_ref(&brass));
    }
    // The category alone, and the name of the product.
    let by_category = entities.replace(&of_product, "") + category;
    let named = stated(Target::Definition(12), Some("Aluminium"), None);
    assert_eq!(read(&part(&by_category)), vec![named]);
    // With a shape it is a part.
    let shape = "#87=PRODUCT_DEFINITION_SHAPE('','',#84);\n\
         #88=( PROPERTY_DEFINITION_REPRESENTATION(#87,#30) SHAPE_DEFINITION_REPRESENTATION() );\n";
    assert_eq!(products(&part(&(entities + shape))), []);
}

/// The name of a material product that many parts are made from, each from a definition of its
/// own, is looked through once, a mebibyte of spaces before it.
#[test]
#[allow(clippy::disallowed_types)] // the bound reads the wall clock; no result depends on it
fn a_shared_name_of_a_material_product_is_looked_through_once() {
    let name = " ".repeat(1 << 20) + "Steel";
    let mut entities = stock(&name, "raw material");
    let ids = (1000..).step_by(3).take(20_000);
    entities.extend(ids.clone().map(|id: u64| {
        format!(
            "#{id}=PRODUCT_DEFINITION('design','',#11,$);\n\
             #{}=PRODUCT_DEFINITION('design','',#83,$);\n\
             #{}=MAKE_FROM_USAGE_OPTION('','','',#{id},#{},1,'',$);\n",
            id + 1,
            id + 2,
            id + 1
        )
    }));
    let ex = part(&entities);
    let start = std::time::Instant::now();
    let read = read(&ex);
    let took = start.elapsed();
    assert!(took < std::time::Duration::from_secs(10), "{took:?}");
    let made = ids.map(|id| stated(Target::Definition(id), Some("Steel"), None));
    assert_eq!(read, made.collect::<Vec<_>>());
}

/// So is the name that one representation gives of many occurrences or parts.
#[test]
#[allow(clippy::disallowed_types)] // the bound reads the wall clock; no result depends on it
fn a_shared_name_of_a_material_is_looked_through_once() {
    let ids = || (1000..).step_by(3).take(20_000);
    let of = |entity: &str| {
        let mut entities = format!(
            "#90=DESCRIPTIVE_REPRESENTATION_ITEM('','{}Steel');\n#91=REPRESENTATION('',(#90),#5);\n",
            " ".repeat(1 << 20)
        );
        entities.extend(ids().map(|id: u64| {
            format!(
                "#{id}={entity};\n#{}=PROPERTY_DEFINITION('material property','',#{id});\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#91);\n",
                id + 1,
                id + 2,
                id + 1
            )
        }));
        part(&entities)
    };
    let used = of("NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#12,#12,$)");
    let made = of("PRODUCT_DEFINITION('design','',#11,$)");
    let start = std::time::Instant::now();
    let (on_occurrences, on_parts) = (occurrences(&used), read(&made));
    let took = start.elapsed();
    assert!(took < std::time::Duration::from_secs(10), "{took:?}");
    let steel = |occurrence| OnOccurrence {
        occurrence,
        name: Some("Steel".into()),
        density: None,
        name_too_long: false,
    };
    assert_eq!(on_occurrences, ids().map(steel).collect::<Vec<_>>());
    let steel = |id| stated(Target::Definition(id), Some("Steel"), None);
    assert_eq!(on_parts, ids().map(steel).collect::<Vec<_>>());
}

/// A name past the limit is not given, and that it is there is said; the density beside it is given.
/// A product with such a name goes by its id.
#[test]
fn a_name_past_the_limit_is_said_and_not_given() {
    for (bytes, given) in [(4096, true), (4097, false)] {
        let name = "x".repeat(bytes);
        let by_property = |of| material(100, of, "", &name, "2700.", "#60") + KG_PER_M3;
        let expected = Stated {
            name_too_long: !given,
            ..stated(Target::Definition(12), given.then_some(&*name), Some(2.7))
        };
        let ex = part(&by_property("#12"));
        assert_eq!(read(&ex), vec![expected]);
        // The attribute reader lists the property, unless all of it is here.
        assert_eq!(super::Given::new(&ex).whole(100), given);
        let ex = part(&(by_property("#73") + ASSEMBLY));
        let on = OnOccurrence {
            occurrence: 73,
            name: given.then(|| name.clone()),
            density: Some(2.7),
            name_too_long: !given,
        };
        assert_eq!(occurrences(&ex), vec![on]);

        let by_product = stock(&name, "raw material") + &made_from(90, 84, 1);
        let id = if given { &*name } else { "EN AW-6060" };
        let of_product = stated(Target::Definition(12), Some(id), None);
        assert_eq!(read(&part(&by_product)), vec![of_product]);
        // Without an id there is only the name.
        let expected = Stated {
            name_too_long: !given,
            ..stated(Target::Definition(12), given.then_some(&*name), None)
        };
        let ex = part(&by_product.replace("'EN AW-6060'", "''"));
        assert_eq!(read(&ex), vec![expected]);
    }
}

/// The name `name` that a property states of `of`, without a density.
fn name_alone(base: u64, of: &str, name: &str) -> String {
    let n = |k: u64| base + k;
    format!(
        "#{}=PROPERTY_DEFINITION('material property','',{of});\n\
         #{}=DESCRIPTIVE_REPRESENTATION_ITEM('','{name}');\n#{}=REPRESENTATION('',(#{}),#5);\n\
         #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#{});\n",
        n(0),
        n(1),
        n(2),
        n(1),
        n(3),
        n(0),
        n(2)
    )
}

/// A part of steel, made from a product of aluminium as the file has it, never becomes one of
/// aluminium because its own name is too long to give, nor does it take a later name.
#[test]
fn a_part_with_a_name_past_the_limit_takes_no_other_material() {
    let of_product = stock("Aluminium", "raw material")
        + &made_from(90, 84, 1)
        + &material(100, "#84", "", "Aluminium", "2700.", "#60")
        + KG_PER_M3;
    let aluminium = stated(Target::Definition(84), Some("Aluminium"), Some(2.7));
    for (bytes, given) in [(4096, true), (4097, false)] {
        let name = format!("{:x<bytes$}", "Steel");
        let own = |density| Stated {
            name_too_long: !given,
            ..stated(Target::Definition(12), given.then_some(&*name), density)
        };
        let ex = part(&(of_product.clone() + &name_alone(200, "#12", &name)));
        assert_eq!(read(&ex), vec![aluminium.clone(), own(None)], "{bytes}");
        let later = name_alone(200, "#12", &name) + &name_alone(300, "#12", "Aluminium");
        let ex = part(&(of_product.clone() + &later));
        assert_eq!(read(&ex), vec![aluminium.clone(), own(None)], "{bytes}");
        let whole = material(200, "#12", "", &name, "7800.", "#60");
        let ex = part(&(of_product.clone() + &whole));
        assert_eq!(
            read(&ex),
            vec![aluminium.clone(), own(Some(7.8))],
            "{bytes}"
        );
    }
}

/// A material's product whose own name is too long goes by the product's name, with the density
/// that is stated of it; where that has none either, the part says that a name is there.
#[test]
fn a_products_name_stands_in_for_its_materials_that_is_too_long() {
    let name = "x".repeat(4097);
    let own = |of: &str| material(100, of, "", &name, "2700.", "#60") + KG_PER_M3;
    let unnamed = |of| Stated {
        name_too_long: true,
        ..stated(Target::Definition(of), None, Some(2.7))
    };
    // In a material's category, or a material for its property alone.
    for category in ["raw material", "detail"] {
        let from = stock("Aluminium", category) + &made_from(90, 84, 1) + &own("#84");
        let ex = part(&from);
        let known = stated(Target::Definition(12), Some("Aluminium"), Some(2.7));
        assert_eq!(read(&ex), vec![unnamed(84), known], "{category}");
        assert_eq!(products(&ex), [84]);
        let ex = part(&from.replace("'EN AW-6060','Aluminium'", "'',''"));
        assert_eq!(read(&ex), vec![unnamed(84), unnamed(12)], "{category}");
    }
}

/// A product's label or id is not its material's name where that is too long: a part whose own
/// name is the same as the label or the id does not take the density.
#[test]
fn fallback_same_label() {
    let product = |label: &str, id: &str| {
        let named = format!("'{id}','{label}'");
        stock("Aluminium", "raw material").replace("'EN AW-6060','Aluminium'", &named)
    };
    let density = |stock: String, source: &str| {
        let from = stock
            + &made_from(90, 84, 1)
            + &material(100, "#84", "", source, "7800.", "#60")
            + KG_PER_M3
            + &name_alone(200, "#12", "Aluminium");
        let all = read(&part(&from));
        let of_part = |s: &&Stated| s.target == Target::Definition(12);
        let found = all.iter().find(of_part).expect("the part names a material");
        assert_eq!(found.name.as_deref(), Some("Aluminium"));
        assert!(!found.name_too_long);
        found.density
    };
    let long = "x".repeat(4097);
    for (label, id) in [("Aluminium", "EN AW-6060"), ("", "Aluminium")] {
        for bytes in [4096, 4097] {
            let source = format!("{:x<bytes$}", "Steel");
            assert_eq!(density(product(label, id), &source), None, "{bytes}");
        }
        // With no name beside the density the label or the id is the material's name.
        assert_eq!(density(product(label, id), ""), Some(7.8));
    }
    // A label that is too long is the name, not the id; an id beside a label that is not is no
    // name.
    assert_eq!(density(product(&long, "Aluminium"), ""), None);
    assert_eq!(density(product("Aluminium", &long), ""), Some(7.8));
}

/// A name in a complex instance is the description or, where that is blank, the id, which is in the
/// record of the supertype.
#[test]
fn a_complex_name_is_the_description_or_else_the_id() {
    for (description, name) in [("Brass", "Brass"), (" ", "CW614N")] {
        let ex = part(&format!(
            "#100=PROPERTY_DEFINITION('material property','material name',#12);\n\
             #101=( DESCRIPTIVE_REPRESENTATION_ITEM('{description}') REPRESENTATION_ITEM('CW614N') );\n\
             #102=REPRESENTATION('material name',(#101),#5);\n\
             #103=PROPERTY_DEFINITION_REPRESENTATION(#100,#102);\n"
        ));
        let stated = Stated {
            target: Target::Definition(12),
            name: Some(name.to_owned()),
            density: None,
            name_too_long: false,
        };
        assert_eq!(read(&ex), vec![stated]);
    }
}
