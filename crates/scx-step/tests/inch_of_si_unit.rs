// Written for solidcorex. Apache-2.0.
//! A unit is of one size in the whole file, however the file spells it: the bodies, the PMI, the
//! validation properties and the materials take it from the same reader (scx#436). A unit's
//! dimensions come first in a simple instance, `SI_UNIT(*,.CENTI.,.METRE.)`, and are in
//! `NAMED_UNIT` in a complex one, and either form may be converted to the other.
//!
//! The file is the block 1 x 2 x 3 scx writes in millimetres, with a dimension, a tolerance, an
//! angle and its validation properties, and its one length unit replaced by an inch. The truths are
//! 25.4 mm to the inch: 6 * 25.4^3 = 98322.384 mm³, 22 * 25.4^2 = 14193.52 mm².

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_PI_2, PI};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::fmath::{cbrt, powi};
use scx_num::units::Length;
use scx_p21::units::unit_factor;
use scx_step::pmi::{
    Dimension, Item, Limits, Location, Measured, On, Pmi, Skip, Tolerance, ToleranceKind,
    read as read_pmi,
};
use scx_step::validation::{Outcome, Quantity, compare, read as read_validation, unit_name};
use scx_step::write::{Body, Material, Part, WriteOptions};
use scx_step::{ReadOptions, StepError, import, material};
use scx_surface::Surface;

mod validation_files;
use validation_files::{at, block, file, open, run};

/// The units as scx writes them.
const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";
const CM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))";
const GRAM: &str = "(MASS_UNIT()NAMED_UNIT(*)SI_UNIT($,.GRAM.))";
const RAD: &str = "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))";

const INCH: f64 = 25.4;

/// The block's file in millimetres: 1 mm between its faces across X, +0.02 / -0.01, a flatness of
/// 0.02 mm on its top, a right angle between its bottom and its front in radians, its validation
/// properties, and a density of 7.85 g/cm³.
fn part() -> String {
    let body = block([1.0, 2.0, 3.0]);
    let face = |axis: usize, v: f64| {
        let face = body.faces().find(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, z) = (p.frame().origin(), *p.frame().z());
                ([o.x, o.y, o.z][axis] - v).abs() < 1e-9 && [z.x, z.y, z.z][axis].abs() > 0.5
            }
            _ => false,
        });
        On {
            body: 0,
            item: Item::Face(face.unwrap().id()),
        }
    };
    let dimension = |measured, value, limits| Dimension {
        limits,
        ..Dimension::new(measured, value)
    };
    let distance = Measured::Distance {
        location: Location::Linear,
        from: vec![face(0, 0.0)],
        to: vec![face(0, 1.0)],
    };
    let angle = Measured::Angle {
        from: vec![face(2, 0.0)],
        to: vec![face(1, 0.0)],
    };
    let pmi = Pmi {
        dimensions: vec![
            dimension(
                distance,
                1.0,
                Some(Limits::Deviations {
                    upper: 0.02,
                    lower: -0.01,
                }),
            ),
            dimension(angle, FRAC_PI_2, None),
        ],
        tolerances: vec![Tolerance {
            name: "F1".into(),
            ..Tolerance::new(ToleranceKind::Flatness, 0.02, vec![face(2, 3.0)])
        }],
        ..Pmi::default()
    };
    let steel = Material {
        name: "Steel".into(),
        density: 7.85,
    };
    let part = Part {
        name: "Block",
        part_number: "",
        revision: "",
        bodies: vec![Body {
            material: Some(&steel),
            ..Body::new("block", &body)
        }],
        children: Vec::new(),
        pmi,
        ..Part::default()
    };
    file(&[part], &WriteOptions::default().refusing_unwritable())
}

/// `text` with the unit `old`, written once, replaced by `new` and what `new` names (`more`).
fn with(text: &str, old: &str, new: &str, more: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old} in\n{text}");
    let text = text.replace(old, new);
    let at = text.rfind("ENDSEC;").unwrap();
    format!("{}{more}{}", &text[..at], &text[at..])
}

/// The SI unit of the metre with `prefix` in each form a file may give it.
fn metres(prefix: &str) -> [String; 4] {
    [
        format!("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.METRE.))"),
        format!("SI_UNIT(*,{prefix},.METRE.)"),
        // No type says that it is a length, but its base does.
        format!("(NAMED_UNIT(*)SI_UNIT({prefix},.METRE.))"),
        // The dimensions left out, as some writers do.
        format!("SI_UNIT({prefix},.METRE.)"),
    ]
}

/// Length unit `name` converted by the factor #`at` in each form a file may give it, `dimensions`
/// the entity of its dimensions.
fn converted(name: &str, at: u32, dimensions: &str) -> [String; 2] {
    [
        format!("(CONVERSION_BASED_UNIT('{name}',#{at})LENGTH_UNIT()NAMED_UNIT({dimensions}))"),
        format!("CONVERSION_BASED_UNIT({dimensions},'{name}',#{at})"),
    ]
}

/// `value` times unit #`of`, a conversion factor, in each form a file may give it.
fn factors(value: f64, of: u32) -> [String; 4] {
    [
        format!("LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({value:?}),#{of})"),
        format!("MEASURE_WITH_UNIT(LENGTH_MEASURE({value:?}),#{of})"),
        format!(
            "(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
             MEASURE_WITH_UNIT(LENGTH_MEASURE({value:?}),#{of})REPRESENTATION_ITEM('inch'))"
        ),
        format!("MEASURE_REPRESENTATION_ITEM('inch',LENGTH_MEASURE({value:?}),#{of})"),
    ]
}

/// Every spelling of the inch: the unit, and the entities it names.
fn inches() -> Vec<(String, String)> {
    let mut all = Vec::new();
    let dimensions = "#9009=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    for (prefix, value) in [
        ("$", 0.0254),
        (".CENTI.", 2.54),
        (".MILLI.", 25.4),
        (".MICRO.", 25400.0),
    ] {
        for base in metres(prefix) {
            for factor in factors(value, 9002) {
                for inch in converted("INCH", 9001, "#9009") {
                    let more = format!("#9001={factor};\n#9002={base};\n{dimensions}");
                    all.push((inch, more));
                }
            }
        }
    }
    // A twelfth of a foot of 30.48 cm, and a thousand mils of 25.4 µm.
    for (name, count, value, prefix) in [
        ("FOOT", 1.0 / 12.0, 30.48, ".CENTI."),
        ("MIL", 1000.0, 25.4, ".MICRO."),
    ] {
        for base in metres(prefix) {
            for between in converted(name, 9003, "#9009") {
                for inch in converted("INCH", 9001, "#9009") {
                    let mut more = String::from(dimensions);
                    let [factor, ..] = factors(count, 9002);
                    write!(more, "#9001={factor};\n#9002={between};\n").unwrap();
                    let [factor, ..] = factors(value, 9004);
                    write!(more, "#9003={factor};\n#9004={base};\n").unwrap();
                    all.push((inch, more));
                }
            }
        }
    }
    all
}

/// What the readers of `text` make of its one part.
#[derive(Debug, PartialEq)]
struct Figures {
    /// mm³; none where the import is refused for want of a unit.
    volume: Option<f64>,
    /// The distance, its upper and lower deviation and the flatness, mm.
    pmi: Option<[f64; 4]>,
    /// The volume, the area and the centre the file states, mm³, mm² and mm.
    stated: Option<[f64; 5]>,
    /// Whether what is built is what the file states.
    compared: Option<Outcome>,
}

fn figures(text: &str) -> Figures {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let records = read_pmi(&ex);
    let pmi = records.parts.first().and_then(|p| {
        let d = p.pmi.dimensions.first()?;
        let Some(Limits::Deviations { upper, lower }) = d.limits else {
            return None;
        };
        let flatness = p.pmi.tolerances.first()?.value_mm;
        matches!(d.measured, Measured::Distance { .. })
            .then_some([d.value?, upper, lower, flatness])
    });
    let (mut volume, mut area, mut centre) = (None, None, None);
    for s in read_validation(&ex) {
        match s.quantity {
            Quantity::Volume(v) => volume = Some(v),
            Quantity::Area(v) => area = Some(v),
            Quantity::Centre(p) => centre = Some(p),
            _ => {}
        }
    }
    let stated = (|| {
        let [x, y, z] = centre?;
        Some([volume?, area?, x, y, z])
    })();
    let refused = match run(|cx| import(&ex, &ReadOptions::default(), cx)) {
        Ok(_) => false,
        Err(StepError::NoUnits { .. }) => true,
        Err(e) => panic!("{e}"),
    };
    let (built, compared) = if refused {
        (None, None)
    } else {
        let o = open(text);
        assert_eq!(o.measured.len(), 1);
        // The file states the numbers of its PMI records too.
        let report = compare(&o.ex, &o.found().pmi(&records));
        (Some(o.measured[&0].volume), Some(report.outcome()))
    };
    Figures {
        volume: built,
        pmi,
        stated,
        compared,
    }
}

fn close(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-6 * want.abs()
}

/// `text`'s figures are those of the block with `unit` millimetres to its length unit.
fn assert_figures(text: &str, unit: f64, what: &str) {
    let f = figures(text);
    let is = |got: &[f64], want: &[f64]| {
        got.len() == want.len() && got.iter().zip(want).all(|(g, w)| close(*g, *w))
    };
    let pmi = [1.0, 0.02, -0.01, 0.02].map(|v| v * unit);
    let (volume, area) = (6.0 * powi(unit, 3), 22.0 * powi(unit, 2));
    let stated = [volume, area, 0.5 * unit, unit, 1.5 * unit];
    assert!(
        f.volume.is_some_and(|v| is(&[v], &[volume])),
        "{what}: {f:?}"
    );
    assert!(f.pmi.is_some_and(|v| is(&v, &pmi)), "{what}: {f:?}");
    assert!(f.stated.is_some_and(|v| is(&v, &stated)), "{what}: {f:?}");
    assert_eq!(f.compared, Some(Outcome::Matches), "{what}");
}

/// The file as scx writes it.
#[test]
fn the_block_in_millimetres_is_its_size() {
    assert_figures(&part(), 1.0, MM);
}

/// 1 x 2 x 3 inches is 98322.384 mm³, and the PMI and the validation properties beside it are in
/// the same inch, in every spelling of it.
#[test]
fn a_block_of_inches_is_its_size_in_every_spelling() {
    let part = part();
    assert!(close(6.0 * powi(INCH, 3), 98322.384));
    let all = inches();
    assert_eq!(all.len(), 4 * 4 * 4 * 2 + 2 * 4 * 2 * 2);
    for (inch, more) in all {
        assert_figures(
            &with(&part, MM, &inch, &more),
            INCH,
            &format!("{inch}\n{more}"),
        );
    }
}

/// A context whose own length unit is an SI unit in any form.
#[test]
fn a_block_in_an_si_unit_is_its_size_in_every_spelling() {
    let part = part();
    for (prefix, mm) in [
        ("$", 1000.0),
        (".CENTI.", 10.0),
        (".MILLI.", 1.0),
        (".MICRO.", 1e-3),
    ] {
        for unit in metres(prefix) {
            assert_figures(&with(&part, MM, &unit, ""), mm, &unit);
        }
    }
}

/// The degrees of the angle between two faces of the block, and of a cone's half angle, through
/// the radian in either form.
#[test]
fn an_angle_in_degrees_is_its_size_in_every_spelling() {
    let block = part();
    // 45 degrees between the axis and the side: radius 3 to 1 over a height of 2.
    let cone = run(|cx| {
        let radii = [3.0, 1.0].map(Length::from_mm);
        scx_make::cone(&at([0.0; 3]), radii, Length::from_mm(2.0), cx)
    })
    .unwrap()
    .body;
    let cone = file(
        &[Part {
            name: "Cone",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("cone", &cone)],
            children: Vec::new(),
            pmi: Pmi::default(),
            ..Part::default()
        }],
        &WriteOptions::default(),
    );
    let surface = cone.find("CONICAL_SURFACE(").unwrap();
    let end = surface + cone[surface..].find(");").unwrap();
    let half = surface + cone[surface..end].rfind(',').unwrap() + 1;
    assert!(close(cone[half..end].parse::<f64>().unwrap(), PI / 4.0));
    let cone = format!("{}45.{}", &cone[..half], &cone[end..]);

    let degree = PI / 180.0;
    for radian in [
        RAD,
        "SI_UNIT(*,$,.RADIAN.)",
        "(NAMED_UNIT(*)SI_UNIT($,.RADIAN.))",
        "SI_UNIT($,.RADIAN.)",
    ] {
        for unit in [
            "(CONVERSION_BASED_UNIT('DEGREE',#9001)NAMED_UNIT(#9009)PLANE_ANGLE_UNIT())",
            "CONVERSION_BASED_UNIT(#9009,'DEGREE',#9001)",
        ] {
            let more = format!(
                "#9001=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({degree:?}),#9002);\n\
                 #9002={radian};\n#9009=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
            );
            let what = format!("{unit}\n{more}");
            let text = with(&block, RAD, unit, &more);
            let ex = scx_p21::parse(&text).unwrap().exchange;
            let pmi = read_pmi(&ex);
            let angle = &pmi.parts[0].pmi.dimensions[1];
            assert!(matches!(angle.measured, Measured::Angle { .. }));
            assert!(
                close(angle.value.unwrap(), FRAC_PI_2 * degree),
                "{what}: {angle:?}"
            );

            let o = open(&with(&cone, RAD, unit, &more));
            assert_eq!(o.measured.len(), 1, "{what}");
            let volume = PI * 2.0 / 3.0 * (9.0 + 3.0 + 1.0);
            assert!(
                close(o.measured[&0].volume, volume),
                "{what}: {:?}",
                o.measured
            );
            assert_eq!(o.compare().outcome(), Outcome::Matches, "{what}");
        }
    }
}

/// The density, in grams per cubic centimetre and per cubic inch.
#[test]
fn a_density_is_read_in_every_spelling() {
    let part = part();
    let density = |text: &str| {
        let ex = scx_p21::parse(text).unwrap().exchange;
        material::read(&ex).iter().find_map(|m| m.density)
    };
    assert!(density(&part).is_some_and(|d| close(d, 7.85)));
    for gram in [
        GRAM,
        "SI_UNIT(*,$,.GRAM.)",
        "(NAMED_UNIT(*)SI_UNIT($,.GRAM.))",
        "SI_UNIT($,.GRAM.)",
    ] {
        let text = with(&part, GRAM, gram, "");
        for cm in metres(".CENTI.") {
            let got = density(&with(&text, CM, &cm, ""));
            assert!(got.is_some_and(|d| close(d, 7.85)), "{gram} {cm}: {got:?}");
        }
        for (inch, more) in inches() {
            let got = density(&with(&text, CM, &inch, &more));
            let want = 7.85 / powi(2.54, 3);
            assert!(
                got.is_some_and(|d| close(d, want)),
                "{gram} {inch}: {got:?}"
            );
        }
    }
}

/// A unit's name in a message is its own, and not its dimensions.
#[test]
fn a_unit_is_named_in_either_form() {
    let more = "#9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#9002);\n\
                #9002=SI_UNIT(*,.CENTI.,.METRE.);\n#9009=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    for (unit, name) in [
        (converted("INCH", 9001, "#9009").as_slice(), "INCH"),
        (
            &[
                "(CONTEXT_DEPENDENT_UNIT('PIXEL')LENGTH_UNIT()NAMED_UNIT(#9009))".to_owned(),
                "CONTEXT_DEPENDENT_UNIT(#9009,'PIXEL')".to_owned(),
            ],
            "PIXEL",
        ),
    ] {
        for unit in unit {
            let text = with(&part(), MM, unit, more);
            let ex = scx_p21::parse(&text).unwrap().exchange;
            let named = ex.instances().find_map(|(id, _)| unit_name(&ex, id));
            assert_eq!(named, Some(name), "{unit}");
        }
    }
}

/// A unit that states no size is refused by the import and leaves every figure unread, however it
/// is spelled: one of an unknown base, a length in radians, one that comes back to
/// itself, and one with nothing to be converted from.
#[test]
fn a_unit_without_a_size_is_read_by_none() {
    let part = part();
    let inch = |base: &str| {
        let more = format!(
            "#9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#9002);\n#9002={base};\n\
             #9009=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n"
        );
        converted("INCH", 9001, "#9009").map(|unit| (unit, more.clone()))
    };
    let mut cases = Vec::new();
    for base in [
        "SI_UNIT(*,.CENTI.,.STERADIAN.)",
        "SI_UNIT(*,.CENTI.,.GRAM.)",
        "SI_UNIT(*,.CENTI.,$)",
        "SI_UNIT(*)",
        "CONVERSION_BASED_UNIT(#9009,'INCH',#9001)",
        "(CONVERSION_BASED_UNIT('INCH',#9001)LENGTH_UNIT()NAMED_UNIT(#9009))",
        "CONTEXT_DEPENDENT_UNIT(#9009,'PIXEL')",
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.))",
    ] {
        cases.extend(inch(base));
    }
    cases.push((
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.))".into(),
        String::new(),
    ));
    for (unit, more) in cases {
        let what = format!("{unit}\n{more}");
        let text = with(&part, MM, &unit, &more);
        let none = Figures {
            volume: None,
            pmi: None,
            stated: None,
            compared: None,
        };
        assert_eq!(figures(&text), none, "{what}");
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let unit = ex
            .instances()
            .find(|(_, e)| e.has("UNCERTAINTY_MEASURE_WITH_UNIT"))
            .and_then(|(_, e)| e.params()[1].as_ref_id())
            .unwrap();
        assert!(
            !matches!(
                unit_factor(&ex, unit),
                Some((scx_p21::units::UnitKind::Length, _))
            ),
            "{what}"
        );
        let skipped = read_pmi(&ex).skipped;
        assert!(
            skipped.iter().any(|s| s.why == Skip::NoValue),
            "{what}: {skipped:?}"
        );
    }
}

/// What the readers make of a unit.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Is {
    /// So many millimetres, to all of them.
    Size(f64),
    /// So many to the bodies and the meshes, with a warning (an SI prefix STEP does not define), and
    /// no size to the figures.
    Guess(f64),
    /// None: the import is refused and no figure is read.
    Nothing,
}

/// Length units by what is unusual about them, each with the entities it names.
fn unusual() -> Vec<(&'static str, String, String, Is)> {
    let lone = |name, unit: &str, is| (name, unit.to_owned(), String::new(), is);
    let of = |value: &str, base: &str| {
        format!(
            "#9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({value}),#9002);\n#9002={base};\n\
             #9009=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n"
        )
    };
    let [typed, simple] = converted("U", 9001, "#9009");
    let by = |name, unit: &str, value: &str, base: &str, is| {
        (name, unit.to_owned(), of(value, base), is)
    };
    let (mm, bogus) = ("SI_UNIT(*,.MILLI.,.METRE.)", "SI_UNIT(*,.BOGUS.,.METRE.)");
    // `n` conversions, of 2 each but the last, of a millimetre.
    let chain = |n: u32| {
        let mut more = of("1.", mm).replace("#9002=", &format!("#{}=", 9100 + n));
        more = more.replace("#9001=", "#9900=").replace("#9002)", "#9100)");
        for k in 1..n {
            let (at, next) = (9100 + k, 9101 + k);
            write!(
                more,
                "#{at}=CONVERSION_BASED_UNIT(#9009,'U',#{});\n\
                 #{}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{next});\n",
                at + 100,
                at + 100
            )
            .unwrap();
        }
        more += "#9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#9101);\n";
        more
    };
    vec![
        lone(
            "a metre, its records in another order",
            "(SI_UNIT($,.METRE.)NAMED_UNIT(*)LENGTH_UNIT())",
            Is::Size(1000.0),
        ),
        by(
            "an inch, its records in another order",
            "(NAMED_UNIT(#9009)LENGTH_UNIT()CONVERSION_BASED_UNIT('INCH',#9001))",
            "25.4",
            mm,
            Is::Size(INCH),
        ),
        by(
            "an inch without dimensions",
            "(LENGTH_UNIT()CONVERSION_BASED_UNIT('INCH',#9001))",
            "25.4",
            mm,
            Is::Size(INCH),
        ),
        by(
            "an inch with no dimensions named",
            "CONVERSION_BASED_UNIT($,'INCH',#9001)",
            "2.54",
            "SI_UNIT($,.CENTI.,.METRE.)",
            Is::Size(INCH),
        ),
        by(
            "an inch of the wrong dimensions",
            "CONVERSION_BASED_UNIT(#9002,'INCH',#9001)",
            "2.54",
            "SI_UNIT(#9009,.CENTI.,.METRE.)",
            Is::Size(INCH),
        ),
        by(
            "a foot",
            &simple,
            "0.3048",
            "SI_UNIT(*,$,.METRE.)",
            Is::Size(304.8),
        ),
        by(
            "a mil",
            &simple,
            "25.4",
            "SI_UNIT(*,.MICRO.,.METRE.)",
            Is::Size(0.0254),
        ),
        by("0 millimetres", &typed, "0.", mm, Is::Nothing),
        by("-25.4 millimetres", &typed, "-25.4", mm, Is::Nothing),
        by(
            "not finite",
            &typed,
            "1.E300",
            "SI_UNIT(*,.EXA.,.METRE.)",
            Is::Nothing,
        ),
        by("a cycle", &typed, "2.", &simple, Is::Nothing),
        ("five conversions", simple.clone(), chain(5), Is::Size(32.0)),
        ("six conversions", simple.clone(), chain(6), Is::Nothing),
        lone(
            "an undefined prefix",
            "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.))",
            Is::Guess(1000.0),
        ),
        lone("an undefined prefix, simple", bogus, Is::Guess(1000.0)),
        by("an inch of one", &typed, "0.0254", bogus, Is::Guess(INCH)),
        lone(
            "a length in radians",
            "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.))",
            Is::Nothing,
        ),
        by(
            "millimetres by the steradian",
            &typed,
            "1.",
            "SI_UNIT(*,$,.STERADIAN.)",
            Is::Nothing,
        ),
        lone(
            "a pixel",
            "(CONTEXT_DEPENDENT_UNIT('PIXEL')LENGTH_UNIT()NAMED_UNIT(*))",
            Is::Nothing,
        ),
    ]
}

/// A triangle with a corner at 1 on each axis, as a mesh in length unit `unit`, and one in another
/// context, in millimetres.
fn meshes(unit: &str, more: &str) -> String {
    let mesh = |context: u32, at: u32, unit: &str| {
        format!(
            "#{context}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{at}))REPRESENTATION_CONTEXT('',''));\n#{at}={unit};\n\
             #{}=TESSELLATED_SHAPE_REPRESENTATION('',(#{}),#{context});\n\
             #{}=TRIANGULATED_FACE('',#{},3,(),$,(),((1,2,3)));\n\
             #{}=COORDINATES_LIST('',3,((1.,0.,0.),(0.,1.,0.),(0.,0.,1.)));\n",
            at + 1,
            at + 2,
            at + 2,
            at + 3,
            at + 3
        )
    };
    format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;\nDATA;\n{}{}{more}\
         ENDSEC;\nEND-ISO-10303-21;\n",
        mesh(10, 11, unit),
        mesh(20, 21, MM)
    )
}

/// The millimetres each reader takes one of the file's length unit for: the bodies (under Prove and
/// under Sample), the PMI, the validation properties, the densities and the meshes.
fn sizes(unit: &str, more: &str) -> [Option<f64>; 6] {
    let part = part();
    let text = with(&part, MM, unit, more);
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let bodies = |proofs| {
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let i = import(&ex, &ReadOptions::default(), &mut cx).ok()?;
        let b = i.built.first()?;
        let x = b.body.vertices().map(|v| v.point().x);
        Some(x.fold(0.0, f64::max))
    };
    let f = figures(&text);
    let density = with(&part, CM, unit, more);
    let ex = scx_p21::parse(&density).unwrap().exchange;
    let density = material::read(&ex).iter().find_map(|m| m.density);
    let ex = scx_p21::parse(&meshes(unit, more)).unwrap().exchange;
    let mesh = run(|cx| import(&ex, &ReadOptions::default(), cx)).ok();
    let mesh = mesh.and_then(|i| {
        // The other is in millimetres whatever this one is in.
        let x = |m: &scx_step::ImportedMesh| Some(m.mesh.as_ref().ok()?.positions[0].x);
        let sizes: Vec<f64> = i.meshes.iter().filter_map(x).collect();
        assert!(sizes.contains(&1.0), "{unit}: {sizes:?}");
        (sizes.len() == 2).then(|| sizes[0])
    });
    [
        bodies(Proofs::Prove),
        bodies(Proofs::Sample),
        f.pmi.map(|p| p[0]),
        f.stated.map(|s| 2.0 * s[2]),
        density.map(|d| 10.0 * cbrt(7.85 / d)),
        mesh,
    ]
}

/// One table for every reader: a unit written in an unusual way, one without a size, and one whose
/// size is a guess that only a model is read in.
#[test]
fn every_reader_takes_an_unusual_unit_for_the_same_size() {
    let mut bad = Vec::new();
    for (name, unit, more, is) in unusual() {
        let got = sizes(&unit, &more);
        let (model, figure) = match is {
            Is::Size(mm) => (Some(mm), Some(mm)),
            Is::Guess(mm) => (Some(mm), None),
            Is::Nothing => (None, None),
        };
        let want = [model, model, figure, figure, figure, model];
        println!("ROW {name} | {got:?}");
        let same = |(g, w): (&Option<f64>, &Option<f64>)| match (g, w) {
            (Some(g), Some(w)) => close(*g, *w),
            (None, None) => true,
            _ => false,
        };
        if !got.iter().zip(&want).all(same) {
            bad.push(format!("{name}: {got:?}, not {want:?}"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A block read in inches is written in millimetres, and is the same block when read again, its
/// validation properties with it.
#[test]
fn a_block_of_inches_is_the_same_when_written_and_read_again() {
    let [_, inch] = converted("INCH", 9001, "#9009");
    let more = "#9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#9002);\n\
                #9002=SI_UNIT(*,.CENTI.,.METRE.);\n#9009=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    let read = open(&with(&part(), MM, &inch, more));
    let part = Part {
        name: "Block",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("block", &read.import.built[0].body)],
        children: Vec::new(),
        pmi: Pmi::default(),
        ..Part::default()
    };
    let again = file(&[part], &WriteOptions::default());
    assert_eq!(again.matches(MM).count(), 1);
    let again = open(&again);
    assert!(
        close(again.measured[&0].volume, 98322.384),
        "{:?}",
        again.measured
    );
    assert_eq!(again.compare().outcome(), Outcome::Matches);
}

/// A flatness of `measure` in a unit, an angle or a mass, is not a number of millimetres, nor is one
/// too large or too small to be one.
#[test]
fn a_flatness_is_a_length_that_has_a_number() {
    let flatness = |measure: &str, unit: &str| {
        let ex = scx_p21::parse(&format!(
            "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'4;1');FILE_NAME('','',(''),(''),'','','');\
             FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;\
             #1={unit};#2=MEASURE_WITH_UNIT({measure},#1);#3=FLATNESS_TOLERANCE('','',#2,#4);\
             #4=SHAPE_ASPECT('','',#7,.T.);#5=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#4,$,#6);\
             #6=ADVANCED_FACE('',(),$,.T.);#7=PRODUCT_DEFINITION_SHAPE('','',$);\
             ENDSEC;END-ISO-10303-21;"
        ))
        .unwrap()
        .exchange;
        let read = read_pmi(&ex);
        let of = |p: &scx_step::pmi::PartPmi| p.pmi.tolerances.first().map(|t| t.value_mm);
        (read.parts.first().and_then(of), read.skipped.len())
    };
    let of = |v: f64| (Some(v), 0);
    let none = (None, 1);
    for (cm, rad) in [
        ("SI_UNIT(*,.CENTI.,.METRE.)", "SI_UNIT(*,$,.RADIAN.)"),
        (CM, RAD),
    ] {
        for (measure, unit, want) in [
            ("LENGTH_MEASURE(2.)", cm, of(20.0)),
            ("POSITIVE_LENGTH_MEASURE(2.)", cm, of(20.0)),
            ("NON_NEGATIVE_LENGTH_MEASURE(0.)", cm, of(0.0)),
            ("LENGTH_MEASURE(-2.)", cm, of(-20.0)),
            ("LENGTH_MEASURE(2.)", rad, none),
            ("PLANE_ANGLE_MEASURE(2.)", rad, none),
            ("POSITIVE_PLANE_ANGLE_MEASURE(2.)", rad, none),
            ("PLANE_ANGLE_MEASURE(2.)", cm, none),
            ("MASS_MEASURE(3.)", cm, none),
            ("LENGTH_MEASURE(1.E300)", "SI_UNIT(*,.EXA.,.METRE.)", none),
            ("LENGTH_MEASURE(-1.E300)", "SI_UNIT(*,.EXA.,.METRE.)", none),
            ("LENGTH_MEASURE(1.E-320)", "SI_UNIT(*,.ATTO.,.METRE.)", none),
            ("LENGTH_MEASURE(0.)", "SI_UNIT(*,.ATTO.,.METRE.)", of(0.0)),
        ] {
            assert_eq!(flatness(measure, unit), want, "{measure} in {unit}");
        }
    }
    // The mass in a unit of ten centimetres, itself converted.
    let ten = "CONVERSION_BASED_UNIT(*,'ten',#23);\
               #23=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#24);\
               #24=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))";
    assert_eq!(flatness("MASS_MEASURE(3.)", ten), none);
    assert_eq!(flatness("LENGTH_MEASURE(3.)", ten), of(30.0));
}

/// A stated volume, area or centre that its unit takes beyond the numbers, or to 0, is no figure.
#[test]
fn a_stated_value_too_large_or_small_for_its_unit_is_not_read() {
    let part = part();
    let count = |text: &str| read_validation(&scx_p21::parse(text).unwrap().exchange).len();
    let (all, volume) = (count(&part), part.find("VOLUME_MEASURE(").unwrap());
    let end = volume + part[volume..].find(')').unwrap();
    let stated = |v: &str| format!("{}VOLUME_MEASURE({v}{}", &part[..volume], &part[end..]);
    for (v, prefix, read) in [
        ("6.", ".KILO.", all),
        ("0.", ".ATTO.", all),
        ("1.E300", ".KILO.", all - 1),
        ("1.E-300", ".PICO.", all - 1),
    ] {
        let unit = format!("SI_UNIT(*,{prefix},.METRE.)");
        assert_eq!(
            count(&with(&stated(v), MM, &unit, "")),
            read,
            "{v} {prefix}"
        );
    }
}
