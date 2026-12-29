// Written for solidcorex. Apache-2.0.
//! An SI prefix STEP does not define leaves a unit without a stated size (scx#292), so a figure in
//! such a unit is not read; it was read as if the unit had no prefix. The bodies of a file whose
//! own units have one are still read so, and the import says it: `unreadable_units.rs`.

#![allow(clippy::unwrap_used)]

use scx_p21::Exchange;
use scx_step::validation::Quantity;
use scx_step::{material, pmi::elements, validation};

/// A part (`PRODUCT_DEFINITION` #12, its shape #13) that states its volume, 2.5 `length` cubed, its
/// density, 7850 `mass` per `length` cubed, and the 3 `length` of the edges a datum (#40) is on.
fn part(length: &str, mass: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
         #1={length};\n#2={mass};\n\
         #3=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#3)) REPRESENTATION_CONTEXT('','3D') );\n\
         #6=DERIVED_UNIT((#7));\n#7=DERIVED_UNIT_ELEMENT(#1,3.);\n\
         #8=DERIVED_UNIT((#9,#14));\n#9=DERIVED_UNIT_ELEMENT(#2,1.);\n#14=DERIVED_UNIT_ELEMENT(#1,-3.);\n\
         #10=PRODUCT('plate','plate','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #20=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
         #21=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(2.5),#6);\n\
         #22=REPRESENTATION('',(#21),#5);\n#23=PROPERTY_DEFINITION_REPRESENTATION(#20,#22);\n\
         #30=PROPERTY_DEFINITION('material property','density',#12);\n\
         #31=MEASURE_REPRESENTATION_ITEM('density measure',POSITIVE_RATIO_MEASURE(7850.),#8);\n\
         #32=REPRESENTATION('density',(#31),#5);\n#33=PROPERTY_DEFINITION_REPRESENTATION(#30,#32);\n\
         #40=DATUM('','',#13,.F.,'A');\n#41=PROPERTY_DEFINITION('pmi validation property','',#40);\n\
         #42=MEASURE_REPRESENTATION_ITEM('affected curve length',LENGTH_MEASURE(3.),#1);\n\
         #43=REPRESENTATION('',(#42),#5);\n#44=PROPERTY_DEFINITION_REPRESENTATION(#41,#43);\n\
         ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// The volume (mm³), the density (g/cm³) and the edges' length (mm) read from `ex`.
fn figures(ex: &Exchange) -> (Option<f64>, Option<f64>, Option<f64>) {
    let volume = validation::read(ex).iter().find_map(|s| match s.quantity {
        Quantity::Volume(v) => Some(v),
        _ => None,
    });
    let density = material::read(ex).iter().find_map(|m| m.density);
    let length = elements::stated(ex).stated.iter().find_map(|s| s.length);
    (volume, density, length)
}

const METRE: &str = "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) )";
const KILOGRAM: &str = "( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) )";

/// Prefixes STEP defines, and none: 2.5 m³ is 2.5e9 mm³, 7850 kg/m³ is 7.85 g/cm³, 3 m is 3000 mm.
#[test]
fn a_figure_in_a_defined_prefix_is_read() {
    let want = (Some(2.5e9), Some(7.85), Some(3000.0));
    assert_eq!(figures(&part(METRE, KILOGRAM)), want);
}

/// The unit itself, and a conversion of it.
#[test]
fn a_figure_in_an_undefined_prefix_is_not_read() {
    let metre = METRE.replace('$', ".BOGUS.");
    let foot = format!(
        "( CONVERSION_BASED_UNIT('FOOT',#50) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #50=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.3048),#51);\n#51={metre}"
    );
    for length in [metre, foot] {
        assert_eq!(
            figures(&part(&length, KILOGRAM)),
            (None, None, None),
            "{length}"
        );
    }
    // Only the density has a mass.
    let gram = KILOGRAM.replace("KILO", "BOGUS");
    let pound = format!(
        "( CONVERSION_BASED_UNIT('POUND',#52) MASS_UNIT() NAMED_UNIT(*) );\n\
         #52=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.45359237),#53);\n#53={gram}"
    );
    for mass in [gram, pound] {
        assert_eq!(
            figures(&part(METRE, &mass)),
            (Some(2.5e9), None, Some(3000.0)),
            "{mass}"
        );
    }
}
