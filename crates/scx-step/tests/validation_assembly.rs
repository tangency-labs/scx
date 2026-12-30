// Written for solidcorex. Apache-2.0.
//! What a file states of its assemblies and of the parts placed in them
//! ([`scx_step::validation::compare`]): the number of children, the notional solids centroid and
//! the centroid of a placed part, compared with the placements read, and written.
//!
//! The rows of blocks stand on the x axis; every expected value is worked out in the test's
//! documentation from where they are.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;
use std::fmt::Write as _;

use scx_brep::Brep;
use scx_mass::RelAccuracy;
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::Exchange;
use scx_p21::exchange::Param;
use scx_step::validation::{
    self, Found, Kind, Limits, Near, On, Outcome, PartItem, Report, Unchecked, Value, Why, needed,
};
use scx_step::write::{Body, Child, Omitted, Part, Validation, WriteOptions, write};
use scx_step::{ClosedModels, ProductTree, Unplaced, UseFault, World};
use scx_testkit::bodies::Kind as Shape;

mod validation_files;

use validation_files::{
    Opened, at, block, block_at, cells, cube_with_a_flap, described, file, frame, gaps_inside,
    open, open_as, plate, round_in_a_cube, run, sheet, stood_off,
};

/// A cube of 20 mm with a corner at its origin (its centre at (10, 10, 10)), placed at each of
/// `frames`: the text of the file.
fn cubes(frames: &[Frame], opts: &WriteOptions) -> String {
    let cube = block([20.0; 3]);
    let children = frames
        .iter()
        .map(|&placement| Child::new(0, placement))
        .collect();
    let parts = [
        Part {
            name: "cube",
            bodies: vec![Body::new("cube", &cube)],
            ..Part::default()
        },
        Part {
            name: "row",
            children,
            ..Part::default()
        },
    ];
    file(&parts, opts)
}

/// Four cubes at x = 0, 100, 200 and 300, the last turned `turned`.
fn row(turned: bool) -> [Frame; 4] {
    let last = if turned {
        frame([300.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0])
    } else {
        at([300.0, 0.0, 0.0])
    };
    let [a, b, c] = [0.0, 100.0, 200.0].map(|x| at([x, 0.0, 0.0]));
    [a, b, c, last]
}

/// The answers of the kind `kind` that say something else than that the value is not stated.
fn of_kind(report: &Report, kind: Kind) -> Vec<(On, Outcome)> {
    report
        .answers
        .iter()
        .filter(|a| a.kind == kind && a.outcome != Outcome::NotStated)
        .map(|a| (a.on, a.outcome))
        .collect()
}

/// The answers for the centres of placed parts.
fn placed(report: &Report) -> Vec<Outcome> {
    of_kind(report, Kind::Centre)
        .into_iter()
        .filter(|(on, _)| matches!(on, On::Occurrence(_)))
        .map(|(_, outcome)| outcome)
        .collect()
}

fn near(a: [f64; 3], b: [f64; 3], eps: f64) -> bool {
    a.iter().zip(b).all(|(a, b)| (a - b).abs() <= eps)
}

/// The points of the file's `CARTESIAN_POINT`s that a representation named `name` lists.
fn points(ex: &Exchange, name: &str) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    for (_, e) in ex.instances() {
        let Some(r) = e.record("REPRESENTATION") else {
            continue;
        };
        if r[0].as_str() != Some(name) {
            continue;
        }
        for item in r[1].as_list().unwrap() {
            let point = ex.get(item.as_ref_id().unwrap()).unwrap();
            let c = point.record("CARTESIAN_POINT").unwrap()[1]
                .as_list()
                .unwrap();
            out.push([0, 1, 2].map(|i| c[i].as_f64().unwrap()));
        }
    }
    out
}

/// `text` with `from`, which it has once, replaced.
fn replaced(text: &str, from: &str, to: &str) -> String {
    assert_eq!(text.matches(from).count(), 1, "{from}");
    text.replace(from, to)
}

/// Four cubes in a row: 4 children, and the mean of the points (10, 10, 10), (110, 10, 10),
/// (210, 10, 10) and (310, 10, 10) is (160, 10, 10). The cubes' own centres stand there too, so
/// the placed parts' centroids are these four points. The file states them, and read back every
/// value matches.
#[test]
fn a_row_of_four_blocks_states_its_children_and_its_notional_centroid() {
    let opened = open(&cubes(&row(false), &WriteOptions::default()));
    let notional = points(&opened.ex, "notional solids centroid");
    assert_eq!(notional.len(), 1);
    assert!(
        near(notional[0], [160.0, 10.0, 10.0], 1e-12),
        "{notional:?}"
    );
    // The cube's own, then its four places.
    let centroids = points(&opened.ex, "centroid");
    assert_eq!(centroids.len(), 5);
    for (c, x) in centroids[1..].iter().zip([10.0, 110.0, 210.0, 310.0]) {
        assert!(near(*c, [x, 10.0, 10.0], 1e-9), "{c:?}");
    }
    // The count is a real number in the file.
    let text = cubes(&row(false), &WriteOptions::default());
    assert_eq!(
        text.matches("=INTEGER_REPRESENTATION_ITEM('number of children',4.)")
            .count(),
        1
    );
    let report = opened.compare();
    assert_eq!(report.outcome(), Outcome::Matches);
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:?}"
    );
    assert_eq!(of_kind(&report, Kind::Children).len(), 1);
    assert_eq!(of_kind(&report, Kind::NotionalCentre).len(), 1);
    assert_eq!(placed(&report).len(), 4);
}

/// One of the four usages is of two cubes, and the file gives them one place: their centre is not
/// known, so the one cube there is not compared with what the file states of the two. The usages
/// and their places are as many as before. A usage of one cube is as one that has no quantity. One
/// dozen is not one cube, nor is an amount that cannot be read, here for want of its unit.
#[test]
fn of_a_usage_of_several_pieces_no_centre_is_compared() {
    let text = cubes(&row(false), &WriteOptions::default());
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let (id, usage) = (ex.instances())
        .find(|(_, e)| e.has("NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
        .unwrap();
    let assembly = usage.params()[3].as_ref_id().unwrap();
    let start = text.find(&format!("#{id}=")).unwrap();
    let line = &text[start..=start + text[start..].find(';').unwrap()];
    let (inherited, designator) = (line[..line.len() - 2].split_once('(').unwrap().1)
        .rsplit_once(',')
        .unwrap();
    let of = |n: u32, unit: &str| {
        let quantified = format!(
            "#90001=CONTEXT_DEPENDENT_UNIT($,'each');\
             #90003=MEASURE_WITH_UNIT(COUNT_MEASURE(12.),#90001);\
             #90004=(CONVERSION_BASED_UNIT('dozen',#90003)NAMED_UNIT(*));\
             #90002=MEASURE_WITH_UNIT(COUNT_MEASURE({n}.),{unit});\
             #{id}=(ASSEMBLY_COMPONENT_USAGE({designator})NEXT_ASSEMBLY_USAGE_OCCURRENCE()\
             PRODUCT_DEFINITION_RELATIONSHIP({inherited})PRODUCT_DEFINITION_USAGE()\
             QUANTIFIED_ASSEMBLY_COMPONENT_USAGE(#90002));"
        );
        open(&replaced(&text, line, &quantified)).compare()
    };
    assert_eq!(of(1, "#90001").outcome(), Outcome::Matches);
    let why = Why::Incomplete {
        definition: assembly,
    };
    for other in [of(2, "#90001"), of(1, "#90004"), of(1, "#99999")] {
        for a in &other.answers {
            let several = a.on == On::Occurrence(id) && a.kind == Kind::Centre;
            let is = if several {
                Outcome::NotChecked { why }
            } else {
                Outcome::Matches
            };
            assert_eq!(a.outcome, is, "{a}");
        }
        assert_eq!(placed(&other).len(), 4);
    }
}

/// The fourth cube turned a quarter about its own z: its (10, 10, 10) goes to (290, 10, 10), and
/// the mean of 10, 110, 210 and 290 is 155.
#[test]
fn a_turned_block_moves_the_notional_centroid() {
    let opened = open(&cubes(&row(true), &WriteOptions::default()));
    let notional = points(&opened.ex, "notional solids centroid");
    assert_eq!(notional.len(), 1);
    assert!(
        near(notional[0], [155.0, 10.0, 10.0], 1e-12),
        "{notional:?}"
    );
    let report = opened.compare();
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:?}"
    );
    // The file of the row not turned, with the fourth placement of this one: 5 mm off, and the
    // fourth cube's centre 20 mm.
    let stated = replaced(
        &cubes(&row(true), &WriteOptions::default()),
        "'centre point',(155.,10.,10.)",
        "'centre point',(160.,10.,10.)",
    );
    let report = open(&stated).compare();
    let [(_, Outcome::Differs { stated, found })] = of_kind(&report, Kind::NotionalCentre)[..]
    else {
        panic!("{report:?}")
    };
    assert_eq!(stated, Value::Point([160.0, 10.0, 10.0]));
    assert!((stated.distance(found).unwrap() - 5.0).abs() < 1e-9);
}

/// A count of 5 for four children differs, stated 5 and found 4. An integer, a real number and
/// the older form's count read alike; a count that is no whole number, or below 0, does not read.
#[test]
fn a_wrong_number_of_children_differs() {
    let text = cubes(&row(false), &WriteOptions::default());
    let item = "INTEGER_REPRESENTATION_ITEM('number of children',4.)";
    let outcome = |to: &str| {
        let report = open(&replaced(&text, item, to)).compare();
        let [(On::Part(_), outcome)] = of_kind(&report, Kind::Children)[..] else {
            panic!("{report:?}")
        };
        outcome
    };
    let five = Outcome::Differs {
        stated: Value::Count(5),
        found: Value::Count(4),
    };
    for (n, want) in [("5.", five), ("5", five), ("4", Outcome::Matches)] {
        let integer = format!("INTEGER_REPRESENTATION_ITEM('number of children',{n})");
        assert_eq!(outcome(&integer), want, "{integer}");
        let count = format!("VALUE_REPRESENTATION_ITEM('number of children',COUNT_MEASURE({n}))");
        assert_eq!(outcome(&count), want, "{count}");
    }
    for to in [
        "INTEGER_REPRESENTATION_ITEM('number of children',4.5)",
        "INTEGER_REPRESENTATION_ITEM('number of children',-4.)",
        "INTEGER_REPRESENTATION_ITEM('number of children','4')",
        "VALUE_REPRESENTATION_ITEM('number of children',LENGTH_MEASURE(4.))",
        "DESCRIPTIVE_REPRESENTATION_ITEM('number of children','4')",
    ] {
        assert!(
            matches!(
                outcome(to),
                Outcome::NotChecked {
                    why: Why::Unreadable { .. }
                }
            ),
            "{to}"
        );
    }
    let report = open(&replaced(&text, item, &item.replace("4.", "5."))).compare();
    let words: Vec<String> = report.answers.iter().map(ToString::to_string).collect();
    assert!(
        words.contains(
            &"part 'row': the file states its number of children as 5; it imported as 4".to_owned()
        ),
        "{words:#?}"
    );
}

/// The third cube's placement moved by 1 mm along y: the mean of four moves by a quarter of a
/// millimetre, the cube's own centre in the row by the whole. Nothing else changes.
#[test]
fn a_part_moved_by_a_millimetre_shows() {
    // The placement's point is the only one at (200, 0, 0): no cube has a corner there.
    let text = cubes(&row(false), &WriteOptions::default());
    let moved = replaced(&text, "('',(200.,0.,0.))", "('',(200.,1.,0.))");
    let report = open(&moved).compare();
    let differing: Vec<_> = report
        .answers
        .iter()
        .filter(|a| a.outcome != Outcome::Matches)
        .collect();
    let [a, b] = differing[..] else {
        panic!("{report:?}")
    };
    let off = |outcome: Outcome| match outcome {
        Outcome::Differs { stated, found } => stated.distance(found).unwrap(),
        other => panic!("{other:?}"),
    };
    assert_eq!((a.kind, &*a.name), (Kind::Centre, "cube:3"));
    assert!(matches!(a.on, On::Occurrence(_)));
    assert!((off(a.outcome) - 1.0).abs() < 1e-9);
    assert_eq!((b.kind, &*b.name), (Kind::NotionalCentre, "row"));
    assert!((off(b.outcome) - 0.25).abs() < 1e-9);
    assert_eq!(
        a.to_string(),
        "placed part 'cube:3': the file states its centre as (210.0000, 10.0000, 10.0000) mm; it imported as (210.0000, 11.0000, 10.0000) mm, 1.0000 mm away"
    );
}

/// The digits a file writes do not make a difference: a centroid written to seven digits, and
/// one a ten-thousandth of a millimetre off, match; one off by a hundredth differs.
#[test]
fn the_notional_centroid_is_compared_closely() {
    let text = cubes(&row(false), &WriteOptions::default());
    let outcome = |x: &str| {
        let to = format!("'notional',({x},10.,10.)");
        // The item's own name does not matter: the representation says what it is.
        let to = to.replace("notional", "");
        let text = replaced(&text, "'centre point',(160.,10.,10.)", &to);
        let report = open(&text).compare();
        let [(_, outcome)] = of_kind(&report, Kind::NotionalCentre)[..] else {
            panic!("{report:?}")
        };
        outcome
    };
    assert_eq!(outcome("160.0001"), Outcome::Matches);
    assert_eq!(outcome("159.9999"), Outcome::Matches);
    assert!(matches!(outcome("160.01"), Outcome::Differs { .. }));
}

/// An assembly in an assembly. A pair holds a cube of 20 mm at x = 0 and the plate 40 x 30 x 12
/// (whose centre is (20, 15, 6)) at x = 100, lifted by 10; the root holds the pair turned a
/// quarter about z at (0, 0, 50), and a cube at (0, 200, 0). Worked out by hand, with
/// `v = 14400 - 216 pi` the plate's volume:
/// - the pair's centroid is `(8000 (10, 10, 10) + v (120, 15, 16)) / (8000 + v)`;
/// - a quarter turn takes (x, y) to (-y, x), so in the root it is `(-y, x, z + 50)`;
/// - the pair's notional centroid is the mean of (10, 10, 10) and (110, 10, 20): (60, 10, 15);
/// - the root's is the mean of (-10, 10, 60) and (10, 210, 10): (0, 110, 35).
#[test]
fn an_assembly_in_an_assembly_has_values_of_its_own() {
    let (cube, plate) = (block([20.0; 3]), plate());
    let child = |part, placement, name| Child {
        name,
        ..Child::new(part, placement)
    };
    let part = |name, body| Part {
        name,
        bodies: vec![Body::new(name, body)],
        ..Part::default()
    };
    let turned = frame([0.0, 0.0, 50.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let parts = [
        part("cube", &cube),
        part("plate", &plate),
        Part {
            name: "pair",
            children: vec![
                child(0, at([0.0; 3]), "left"),
                child(1, at([100.0, 0.0, 10.0]), "right"),
            ],
            ..Part::default()
        },
        Part {
            name: "root",
            children: vec![
                child(2, turned, "pair"),
                child(0, at([0.0, 200.0, 0.0]), "lone"),
            ],
            ..Part::default()
        },
    ];
    let opened = open(&file(&parts, &WriteOptions::default()));
    let v = 14400.0 - 216.0 * std::f64::consts::PI;
    let pair = |a: f64, b: f64| (8000.0 * a + v * b) / (8000.0 + v);
    let (x, y, z) = (pair(10.0, 120.0), pair(10.0, 15.0), pair(10.0, 16.0));
    let mut stated: BTreeMap<String, [f64; 3]> = BTreeMap::new();
    for (_, e) in opened.ex.instances() {
        let Some(link) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let get = |p: &Param| opened.ex.get(p.as_ref_id().unwrap()).unwrap();
        let what = get(&link[0]).params()[1].as_str().unwrap();
        let item = get(&get(&link[1]).params()[1].as_list().unwrap()[0]);
        if let Some(c) = item.record("CARTESIAN_POINT") {
            let c = c[1].as_list().unwrap();
            let of = get(&get(&link[0]).params()[2]).params()[2]
                .as_ref_id()
                .unwrap();
            // Two assemblies have a notional centroid each: the first written is the root's or
            // the pair's by the definition it is of.
            let key = format!("{what} #{of}");
            stated.insert(key, [0, 1, 2].map(|i| c[i].as_f64().unwrap()));
        }
    }
    let find = |start: &str| -> Vec<[f64; 3]> {
        stated
            .iter()
            .filter(|(k, _)| k.starts_with(start))
            .map(|(_, c)| *c)
            .collect()
    };
    let one = |start: &str, want: [f64; 3]| {
        let found = find(start);
        assert_eq!(found.len(), 1, "{start}: {stated:?}");
        assert!(
            near(found[0], want, 1e-6),
            "{start}: {found:?}, not {want:?}"
        );
    };
    one("centroid of instance pair ", [-y, x, z + 50.0]);
    one("centroid of instance lone ", [10.0, 210.0, 10.0]);
    one("centroid of instance left ", [10.0, 10.0, 10.0]);
    one("centroid of instance right ", [120.0, 15.0, 16.0]);
    let notional = find("notional solids centroid ");
    assert_eq!(notional.len(), 2);
    for want in [[60.0, 10.0, 15.0], [0.0, 110.0, 35.0]] {
        assert!(
            notional.iter().any(|c| near(*c, want, 1e-9)),
            "{notional:?} without {want:?}"
        );
    }
    let report = opened.compare();
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:?}"
    );
    // Volume, area, centre and box of two parts, two values of two assemblies, four placed parts.
    assert_eq!(report.answers.len(), 8 + 4 + 4);
}

/// A file in which only what the reader makes of the placements is written by hand: an assembly
/// (#12, its shape #13) of a part (#22) used twice, by #40 at the origin and by #50 at
/// (`x`, 0, 0), in the length unit `unit` (#1), and `entities` after them.
fn pair(unit: &str, x: &str, entities: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{unit}\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','3D') );\n\
         #10=PRODUCT('pair','pair','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #14=SHAPE_REPRESENTATION('',(#30,#31),#5);\n#15=SHAPE_DEFINITION_REPRESENTATION(#13,#14);\n\
         #20=PRODUCT('pin','pin','',());\n#21=PRODUCT_DEFINITION_FORMATION('','',#20);\n\
         #22=PRODUCT_DEFINITION('design','',#21,$);\n#23=PRODUCT_DEFINITION_SHAPE('','',#22);\n\
         #24=SHAPE_REPRESENTATION('',(#30),#5);\n#25=SHAPE_DEFINITION_REPRESENTATION(#23,#24);\n\
         #30=AXIS2_PLACEMENT_3D('',#32,$,$);\n#31=AXIS2_PLACEMENT_3D('',#33,$,$);\n\
         #32=CARTESIAN_POINT('',(0.,0.,0.));\n#33=CARTESIAN_POINT('',({x},0.,0.));\n\
         #40=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','first','',#12,#22,$);\n\
         #41=PRODUCT_DEFINITION_SHAPE('','',#40);\n\
         #42=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#43,#41);\n\
         #43=( REPRESENTATION_RELATIONSHIP('','',#24,#14) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#44) SHAPE_REPRESENTATION_RELATIONSHIP() );\n\
         #44=ITEM_DEFINED_TRANSFORMATION('','',#30,#30);\n\
         #50=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','second','',#12,#22,$);\n\
         #51=PRODUCT_DEFINITION_SHAPE('','',#50);\n\
         #52=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#53,#51);\n\
         #53=( REPRESENTATION_RELATIONSHIP('','',#24,#14) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#54) SHAPE_REPRESENTATION_RELATIONSHIP() );\n\
         #54=ITEM_DEFINED_TRANSFORMATION('','',#30,#31);\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

const MM: &str = "#1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n";
const INCH: &str = "#1=( CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#4) );\n\
                    #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#3);\n\
                    #3=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
                    #4=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";

/// A property #100 named `family` of `#target` with the item `item` (#102) in context #5.
fn stating(family: &str, target: u64, item: &str) -> String {
    format!(
        "#100=PROPERTY_DEFINITION('{family}','',#{target});\n#101=REPRESENTATION('',(#102),#5);\n\
         #102={item};\n#103=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);\n"
    )
}

/// The one value `text` states, and its outcome.
fn stated(text: &str) -> (On, Kind, Outcome) {
    let report = open(text).compare();
    let mut answers = report
        .answers
        .iter()
        .filter(|a| a.outcome != Outcome::NotStated);
    let answer = answers.next().unwrap();
    assert!(answers.next().is_none(), "{report:?}");
    (answer.on, answer.kind, answer.outcome)
}

const ASSEMBLY: &str = "assembly validation property";
const GEOMETRIC: &str = "geometric validation property";

/// The parts have no geometry, and their structure is checked all the same: two children, and a
/// notional centroid between (10, 10, 10) and (50, 10, 10). The number may be stated on the
/// definition's shape too.
#[test]
fn structure_is_checked_without_geometry() {
    let count = "INTEGER_REPRESENTATION_ITEM('number of children',2.)";
    let point = "CARTESIAN_POINT('centre point',(30.,10.,10.))";
    for (target, item, kind) in [
        (12, count, Kind::Children),
        (13, count, Kind::Children),
        (13, point, Kind::NotionalCentre),
        (12, point, Kind::NotionalCentre),
    ] {
        let text = pair(MM, "40.", &stating(ASSEMBLY, target, item));
        assert_eq!(stated(&text), (On::Part(12), kind, Outcome::Matches));
    }
    // What a file does not state of its assembly is said, of the assembly alone.
    let report = open(&pair(MM, "40.", "")).compare();
    let missing: Vec<_> = report
        .answers
        .iter()
        .map(|a| (a.on, &*a.name, a.kind, a.outcome))
        .collect();
    let of = |kind| (On::Part(12), "pair", kind, Outcome::NotStated);
    assert_eq!(missing, [of(Kind::Children), of(Kind::NotionalCentre)]);
}

/// A file in inches: the second part stands at 2 in = 50.8 mm. With 10 mm for the notional
/// solid's centre the mean is (35.4, 10, 10) mm, with 10 in it is (11, 10, 10) in. The practice
/// does not say which, so both are right, and a mean of neither is not.
#[test]
fn a_file_in_inches_may_mean_either_ten() {
    let outcome = |x: f64, yz: f64| {
        let item = format!("CARTESIAN_POINT('centre point',({x:?},{yz:?},{yz:?}))");
        stated(&pair(INCH, "2.", &stating(ASSEMBLY, 13, &item))).2
    };
    assert_eq!(outcome(35.4 / 25.4, 10.0 / 25.4), Outcome::Matches);
    assert_eq!(outcome(11.0, 10.0), Outcome::Matches);
    let Outcome::Differs { stated, found } = outcome(12.0, 10.0) else {
        panic!()
    };
    assert_eq!(stated, Value::Point([12.0 * 25.4, 254.0, 254.0]));
    assert!((stated.distance(found).unwrap() - 25.4).abs() < 1e-9);
}

/// Each reading of the ten has the limit for its own distance from the origin. Two parts at the
/// origin have the centroid (10, 10, 10) mm or (10, 10, 10) in, and the file states 100 mm on each
/// axis: that is nearer to the first, but 0.7 of the distance reaches it from the second alone.
/// Where neither does, the nearer is the one said.
#[test]
fn each_reading_of_the_ten_has_its_own_limit() {
    let at = 100.0 / 25.4;
    let item = format!("CARTESIAN_POINT('centre point',({at:?},{at:?},{at:?}))");
    let o = open(&pair(INCH, "0.", &stating(ASSEMBLY, 13, &item)));
    let outcome = |of_size: f64| {
        let mut limits = Limits::default();
        limits.notional = Near::new(0.0, of_size);
        let report = validation::compare(&o.ex, &o.found().within(limits));
        let [(_, outcome)] = of_kind(&report, Kind::NotionalCentre)[..] else {
            panic!("{report:?}")
        };
        outcome
    };
    assert_eq!(outcome(0.7), Outcome::Matches);
    let Outcome::Differs { found, .. } = outcome(0.5) else {
        panic!()
    };
    assert!(found.distance(Value::Point([10.0; 3])).unwrap() < 1e-9);
}

/// What keeps a value of an assembly or of a placed part from being checked is said.
#[test]
fn what_keeps_a_value_of_an_assembly_from_being_checked_is_said() {
    let not = |text: &str| match stated(text).2 {
        Outcome::NotChecked { why } => why,
        other => panic!("{other:?}"),
    };
    let point = "CARTESIAN_POINT('centre point',(30.,10.,10.))";
    // The second occurrence has no relationship that places it.
    let unplaced = pair(MM, "40.", &stating(ASSEMBLY, 13, point))
        .replace("#52=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#53,#51);\n", "");
    assert_eq!(not(&unplaced), Why::Unplaced { occurrence: 50 });
    // The parts are read and have no body; a pin is no assembly.
    let centre = stating(GEOMETRIC, 51, point);
    assert_eq!(not(&pair(MM, "40.", &centre)), Why::NoBodies);
    let pin = stating(ASSEMBLY, 23, point);
    assert_eq!(not(&pair(MM, "40.", &pin)), Why::NoChildren);
    let other = stating(ASSEMBLY, 51, point);
    let (on, _, outcome) = stated(&pair(MM, "40.", &other));
    assert_eq!(on, On::Occurrence(50));
    assert_eq!(
        outcome,
        Outcome::NotChecked {
            why: Why::NotOfAPart
        }
    );
    // A length nobody states the size of: read as a millimetre it would match.
    let span = "#1=( CONTEXT_DEPENDENT_UNIT('SPAN') LENGTH_UNIT() NAMED_UNIT(#2) );\n\
                #2=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    let spans = pair(span, "40.", &stating(ASSEMBLY, 13, point));
    assert_eq!(not(&spans), Why::Unit { unit: Some(5) });
    let named = stating(ASSEMBLY, 13, "CARTESIAN_POINT('pole',(30.,10.,10.))");
    assert_eq!(not(&pair(MM, "40.", &named)), Why::Unsupported);
    // Without the placements, nothing of an assembly or a placed part is.
    for (family, target) in [(ASSEMBLY, 13), (GEOMETRIC, 51)] {
        let opened = open(&pair(MM, "40.", &stating(family, target, point)));
        let found = Found::new(&opened.parts, &opened.measured);
        let report = validation::compare(&opened.ex, &found);
        let why = Why::NotRead;
        assert_eq!(report.outcome(), Outcome::NotChecked { why });
    }
}

/// A placed part whose body did not come in, or was not measured, is not checked, and neither is
/// an assembly's instance above it; [`needed`] names the bodies that have to be measured.
#[test]
fn a_placed_parts_centre_needs_its_bodies() {
    let mut opened = open(&cubes(&row(false), &WriteOptions::default()));
    let tree = &opened.import.read.products;
    assert_eq!(needed(&opened.ex, &opened.parts, Some(tree)), [0]);
    let item = opened
        .parts
        .iter()
        .find_map(|p| p.items.first())
        .unwrap()
        .item;
    let outcomes = |opened: &Opened, why| {
        let why = Why::Bodies { why, item };
        assert_eq!(placed(&opened.compare()), [Outcome::NotChecked { why }; 4]);
    };
    opened.measured.clear();
    outcomes(&opened, Unchecked::Unmeasured);
    for p in &mut opened.parts {
        for i in &mut p.items {
            i.body = None;
        }
    }
    outcomes(&opened, Unchecked::NotImported);
}

/// [`needed`] with the cube's own values taken out of the file: the places alone ask for it, and
/// only when the placements are given.
#[test]
fn the_places_alone_ask_for_a_body() {
    let text = cubes(&row(false), &WriteOptions::default());
    let own = text
        .lines()
        .find(|l| l.contains("'volume of cube'"))
        .and_then(|l| l.split(',').nth(2))
        .unwrap()
        .trim_end_matches(");")
        .to_owned();
    let end = format!(",{own});");
    let kept: Vec<&str> = text
        .lines()
        .filter(|l| !(l.contains("'geometric validation property'") && l.ends_with(&end)))
        .collect();
    let opened = open(&kept.join("\n"));
    let tree = &opened.import.read.products;
    assert_eq!(needed(&opened.ex, &opened.parts, Some(tree)), [0]);
    assert_eq!(needed(&opened.ex, &opened.parts, None), [0_usize; 0]);
    assert_eq!(placed(&opened.compare()), [Outcome::Matches; 4]);
}

/// A tree made by hand, whose placements scale: twice as big everywhere, a centre moves with it;
/// twice as long along one axis, the area there is not known and nothing is said of it.
#[test]
fn a_placement_that_stretches_is_not_checked() {
    let mut opened = open(&cubes(&[at([0.0; 3])], &WriteOptions::default()));
    let mut with = |x: f64, yz: f64| {
        let tree = &mut opened.import.read.products;
        let map = Affine::from_axes(
            Vec3::new(x, 0.0, 0.0),
            Vec3::new(0.0, yz, 0.0),
            Vec3::new(0.0, 0.0, yz),
            Point3::ORIGIN,
        );
        for i in &mut tree.instances {
            if i.parent.is_some() {
                i.world = World::Placed(map);
            }
        }
        placed(&opened.compare())
    };
    let differs = with(2.0, 2.0);
    let [Outcome::Differs { stated, found }] = differs[..] else {
        panic!("{differs:?}")
    };
    assert_eq!(
        found,
        Value::Point([20.0; 3]),
        "the cube of 40 mm's centre, not {stated}"
    );
    let stretched = with(2.0, 1.0);
    assert!(
        matches!(
            stretched[..],
            [Outcome::NotChecked {
                why: Why::Stretched { .. }
            }]
        ),
        "{stretched:?}"
    );
}

/// A tree made by hand that goes round in circles is walked once.
#[test]
fn a_tree_made_by_hand_that_goes_round_is_walked_once() {
    let mut opened = open(&cubes(&row(false), &WriteOptions::default()));
    let tree: &mut ProductTree = &mut opened.import.read.products;
    let last = tree.instances.len() - 1;
    for i in &mut tree.instances {
        i.parent = Some(last);
    }
    let report = opened.compare();
    assert!(!matches!(report.outcome(), Outcome::Matches), "{report:?}");
}

/// Without validation properties a file has none of an assembly's either.
#[test]
fn a_file_without_validation_properties_has_none_of_its_assembly() {
    let text = cubes(&row(false), &WriteOptions::default().without_validation());
    assert!(!text.contains("validation property"));
    let report = open(&text).compare();
    assert_eq!(report.outcome(), Outcome::NotStated);
}

/// A part's sheets have figures of their own, beside its solids'. A sheet 30 x 20 lies at z = 5
/// and has the area 600 and the centre (15, 10, 5). Placed a quarter turned about z at
/// (100, 0, 0), its centre is at (100 - 10, 15, 5).
#[test]
fn sheets_have_an_area_and_a_centre_of_their_own() {
    let (cube, flat) = (block([20.0; 3]), sheet(&at([0.0, 0.0, 5.0]), [30.0, 20.0]));
    for with_cube in [false, true] {
        let mut bodies = vec![Body::new("flat", &flat)];
        if with_cube {
            bodies.push(Body::new("cube", &cube));
        }
        let turned = frame([100.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        let parts = [
            Part {
                name: "part",
                bodies,
                ..Part::default()
            },
            Part {
                name: "root",
                children: vec![Child::new(0, turned)],
                ..Part::default()
            },
        ];
        let opened = open(&file(&parts, &WriteOptions::default()));
        let sheets = points(&opened.ex, "independent surface centroid");
        assert_eq!(sheets.len(), 2);
        assert!(near(sheets[0], [15.0, 10.0, 5.0], 1e-9), "{sheets:?}");
        assert!(near(sheets[1], [90.0, 15.0, 5.0], 1e-9), "{sheets:?}");
        let areas: Vec<(String, f64)> = opened
            .ex
            .instances()
            .filter_map(|(_, e)| {
                let item = e.record("MEASURE_REPRESENTATION_ITEM")?;
                let name = item[0].as_str().filter(|n| n.contains("area"))?;
                let Param::Typed { value, .. } = &item[1] else {
                    return None;
                };
                Some((name.to_owned(), value.as_f64()?))
            })
            .collect();
        let mut want = vec![("independent surface area measure", 600.0)];
        if with_cube {
            want.insert(0, ("surface area measure", 2400.0));
        }
        assert_eq!(areas.len(), want.len(), "{areas:?}");
        for ((name, area), (want_name, want)) in areas.iter().zip(want) {
            assert_eq!(name, want_name);
            assert!((area - want).abs() < 1e-9 * want, "{areas:?}");
        }
        let report = opened.compare();
        assert!(
            report.answers.iter().all(|a| a.outcome == Outcome::Matches),
            "{report:#?}"
        );
        // Of the part: its sheet's two values, its cube's three and its box. Of the root: two. Of
        // the placed part: a centre of each kind.
        let kinds = if with_cube {
            2 + 3 + 1 + 2 + 2
        } else {
            2 + 1 + 2 + 1
        };
        assert_eq!(report.answers.len(), kinds);
    }
}

/// One body with solids and a sheet: two unit cubes that meet along an edge, and a unit sheet
/// from that edge. The areas are stated apart, 12 and 1, and the sheet's centre, of the part and
/// of it placed.
#[test]
fn a_body_of_solids_and_a_sheet_states_both_areas() {
    let a = block([1.0; 3]);
    let b = run(|cx| {
        let one = Length::from_mm(1.0);
        scx_make::block(&at([1.0, 1.0, 0.0]), [one; 3], cx)
    })
    .unwrap()
    .body;
    let on = frame([1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let union = scx_boolean::BooleanOp::Union;
    let two = run(|cx| scx_boolean::boolean(&a, &b, union, cx))
        .unwrap()
        .body;
    let body = run(|cx| scx_boolean::boolean(&two, &sheet(&on, [1.0, 1.0]), union, cx))
        .unwrap()
        .body;
    let parts = [
        Part {
            name: "touch",
            bodies: vec![Body::new("touch", &body)],
            ..Part::default()
        },
        Part {
            name: "root",
            children: vec![Child::new(0, at([5.0, 0.0, 0.0]))],
            ..Part::default()
        },
    ];
    let report = open(&file(&parts, &WriteOptions::default())).compare();
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:#?}"
    );
    for kind in [Kind::Area, Kind::SheetArea] {
        assert_eq!(of_kind(&report, kind).len(), 1);
    }
    for kind in [Kind::Centre, Kind::SheetCentre] {
        assert_eq!(of_kind(&report, kind).len(), 2);
    }
}

/// The value of the file's one `MEASURE_REPRESENTATION_ITEM` named `name`.
fn measure(ex: &Exchange, name: &str) -> Option<f64> {
    let mut found = ex.instances().filter_map(|(_, e)| {
        let item = e.record("MEASURE_REPRESENTATION_ITEM")?;
        match &item[1] {
            Param::Typed { value, .. } if item[0].as_str() == Some(name) => value.as_f64(),
            _ => None,
        }
    });
    let value = found.next();
    assert!(found.next().is_none(), "{name}");
    value
}

/// One body of two cells side by side, 1 x 1 x 1 at x = 0 and 2 x 1 x 1 at x = 1, with the face
/// between them. Their surfaces are 6 and 10.
/// - Both solid, or both empty: the file has the face for each, and the area is 16. The centre of
///   the empty ones' is at x = (6 * 0.5 + 10 * 2) / 16 = 1.4375.
/// - The first solid: the face is that one's alone, whose area is 6. The other's five walls have
///   9, with their centre at x = (4 * 2 * 2 + 3) / 9 = 19 / 9.
#[test]
fn a_face_written_twice_counts_twice() {
    let cases = [
        ([true, true], [Some(16.0), None], 0.0),
        ([false, false], [None, Some(16.0)], 23.0 / 16.0),
        ([true, false], [Some(6.0), Some(9.0)], 19.0 / 9.0),
    ];
    for (solid, [solids, sheets], x) in cases {
        let body = cells(solid);
        assert_eq!(body.faces().len(), 11);
        let parts = [Part {
            name: "cells",
            bodies: vec![Body::new("cells", &body)],
            ..Part::default()
        }];
        let text = file(&parts, &WriteOptions::default());
        let opened = open(&text);
        for (name, want) in [
            ("surface area measure", solids),
            ("independent surface area measure", sheets),
        ] {
            let stated = measure(&opened.ex, name);
            assert_eq!(stated.is_some(), want.is_some(), "{name} {solid:?}");
            if let (Some(stated), Some(want)) = (stated, want) {
                assert!((stated - want).abs() < 1e-9, "{name} {solid:?}: {stated}");
            }
        }
        if sheets.is_some() {
            let centre = points(&opened.ex, "independent surface centroid");
            assert!(
                near(centre[0], [x, 0.5, 0.5], 1e-9),
                "{solid:?}: {centre:?}"
            );
        }
        let report = open_as(&text, ClosedModels::Surfaces).compare();
        assert!(
            report.answers.iter().all(|a| a.outcome == Outcome::Matches),
            "{solid:?}: {report:#?}"
        );
        // Read as the solids they enclose, the closed ones have the centre of their volume, at
        // x = (0.5 + 2 * 2) / 3 = 1.5: nothing to hold against the file's, nor for a file that
        // states that one as the area's.
        if solid == [false, false] {
            let point = "CARTESIAN_POINT('surface centre point',(";
            let wrong = text.replacen(&format!("{point}1.4375,"), &format!("{point}1.5,"), 1);
            assert_ne!(wrong, text);
            for text in [&text, &wrong] {
                let report = open(text).compare();
                assert_eq!(of_kind(&report, Kind::SheetArea)[0].1, Outcome::Matches);
                let why = Why::CentreOfVolume;
                let centre = of_kind(&report, Kind::SheetCentre)[0].1;
                assert_eq!(centre, Outcome::NotChecked { why });
            }
            let report = open_as(&wrong, ClosedModels::Surfaces).compare();
            let centre = of_kind(&report, Kind::SheetCentre)[0].1;
            assert!(matches!(centre, Outcome::Differs { .. }), "{centre:?}");
        }
    }
}

/// A sheet inside a solid has its material on both sides, and the file has it in a surface model
/// beside the solid: its 16 mm² are the sheets' and none of the solid's 600.
#[test]
fn a_sheet_inside_a_solid_is_no_face_of_the_solid() {
    let body = cube_with_a_flap();
    assert_eq!(body.faces().len(), 7);
    let parts = [Part {
        name: "cube",
        bodies: vec![Body::new("cube", &body)],
        ..Part::default()
    }];
    let opened = open(&file(&parts, &WriteOptions::default()));
    let kinds = ["surface area measure", "independent surface area measure"];
    let areas = kinds.map(|name| measure(&opened.ex, name).unwrap_or(0.0));
    assert!((areas[0] - 600.0).abs() < 1e-9, "{areas:?}");
    assert!((areas[1] - 16.0).abs() < 1e-9, "{areas:?}");
    let centre = points(&opened.ex, "independent surface centroid");
    assert!(near(centre[0], [2.0, 5.0, 5.0], 1e-9), "{centre:?}");
    let report = opened.compare();
    assert_eq!(of_kind(&report, Kind::SheetCentre).len(), 1);
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:#?}"
    );
}

/// The one part's validation properties at an accuracy of 0.01: written, or left out with the figures.
fn done(bodies: &[&Brep]) -> (bool, Validation) {
    done_at(bodies, 1e-2)
}

/// Those at `accuracy`.
fn done_at(bodies: &[&Brep], accuracy: f64) -> (bool, Validation) {
    let parts = [Part {
        name: "part",
        bodies: bodies.iter().map(|b| Body::new("body", b)).collect(),
        ..Part::default()
    }];
    let mut opts = WriteOptions::default();
    opts.validation = Some(RelAccuracy::new(accuracy).unwrap());
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let (figures, omitted) = (w.validation.clone(), w.omitted.clone());
    // Figures the file holds on gaps nobody proved are a debt of the file, and no others.
    let owes = w.provenance().sampled.get(&Owed::FigureGaps).copied();
    let unproved = figures.iter().any(|v| !v.gaps_proved);
    assert_eq!(owes, unproved.then_some(1), "{figures:?}");
    let text = w.into_parts().0.text;
    assert_eq!(text.contains("figure_gaps 1"), unproved);
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let stated = ["surface area measure", "independent surface area measure"];
    let stated = stated.map(|name| measure(&ex, name).is_some());
    match (&figures[..], &omitted[..]) {
        ([v], []) => {
            assert_eq!(stated, [v.solid_area.is_some(), v.sheet_area.is_some()]);
            (true, *v)
        }
        ([], [(0, Omitted::Inexact(v))]) => {
            assert_eq!(stated, [false; 2]);
            (false, *v)
        }
        _ => panic!("{figures:?} {omitted:?}"),
    }
}

/// A part's figures are written where a gap they rest on is only sampled, and the file says so
/// ([`done_at`] holds it to that; row PF8739): two cells that share a face, each a solid or a closed
/// surface, with the gaps of one face only sampled, whichever it is. The shared one is no part of the
/// area of two solids' body, and is measured by itself.
#[test]
fn a_gap_nobody_proved_is_told_of_whichever_face_has_it() {
    for solid in [[true, true], [true, false], [false, false]] {
        let proved = stood_off(Shape::Stack, &solid, |_| false);
        assert_eq!(proved.faces().len(), 11);
        let (written, v) = done_at(&[&proved], 1e-6);
        assert!(written && v.gaps_proved && v.area_owed.is_none(), "{v:?}");
        for face in 0..11 {
            let body = stood_off(Shape::Stack, &solid, |f| f == face);
            let (written, v) = done_at(&[&body], 1e-6);
            assert!(written && !v.gaps_proved, "{solid:?} {face}: {v:?}");
            assert!(v.solid_area_error <= 1e-6 * v.solid_area.unwrap_or(1.0));
            assert!(v.sheet_area_error <= 1e-6 * v.sheet_area.unwrap_or(1.0));
        }
    }
}

/// The same for an area whose error is an estimate although every gap is proved, a cone's about
/// its apex: it says so of the sheets where the cone is a closed surface, beside a sound solid.
#[test]
fn an_area_no_bound_stands_behind_is_left_out_with_the_sheets() {
    let cube = block([1.0; 3]);
    for solid in [true, false] {
        let cone = stood_off(Shape::Cone, &[solid], |_| false);
        let (written, v) = done(&[&cube, &cone]);
        assert_eq!((written, v.area_owed), (false, Some(Owed::StripArea)));
        assert!(v.gaps_proved && v.sheet_area.is_none() == solid, "{v:?}");
        let cylinder = stood_off(Shape::Cylinder, &[solid], |_| false);
        let (written, v) = done(&[&cube, &cylinder]);
        assert!(written && v.sheet_area.is_none() == solid, "{v:?}");
    }
}

/// A face with material on both sides is in no body's area, and what its own rests on shows in the
/// file's all the same: a sheet inside a solid and a cylinder inside another, their gaps proved or
/// only sampled (then the file is held to say so, [`done_at`]), and a cone's wall between two solids.
#[test]
fn what_an_inner_faces_area_rests_on_counts() {
    for body in [cube_with_a_flap(), round_in_a_cube(false)] {
        let (written, v) = done_at(&[&gaps_inside(body.clone(), false)], 1e-6);
        assert!(written && v.gaps_proved && v.area_owed.is_none(), "{v:?}");
        let (written, v) = done_at(&[&gaps_inside(body, true)], 1e-6);
        assert!(written && !v.gaps_proved && v.area_owed.is_none(), "{v:?}");
    }
    let (written, v) = done(&[&round_in_a_cube(true)]);
    assert!(written && v.area_owed.is_none(), "{v:?}");
    let (written, v) = done(&[&gaps_inside(round_in_a_cube(true), false)]);
    assert_eq!((written, v.area_owed), (false, Some(Owed::StripArea)));
    assert!(v.gaps_proved, "{v:?}");
}

/// A centroid is written only where its own error is within the accuracy, of the part's size: a sheet
/// of 1 mm² and a cube of 1 mm have areas known to fourteen digits wherever they are, but at 1e10 mm
/// two numbers next to each other are 2e-6 mm apart, more than a millionth of either.
#[test]
fn a_centroid_that_is_not_known_well_enough_is_left_out() {
    let accuracy = WriteOptions::default().validation.unwrap().get();
    for (x, known) in [(0.0, true), (1e6, true), (1e10, false)] {
        let on = at([x, 0.0, 0.0]);
        let flat = sheet(&on, [1.0, 1.0]);
        let cube = run(|cx| scx_make::block(&on, [Length::from_mm(1.0); 3], cx));
        let cube = cube.unwrap().body;
        for (body, is_sheet) in [(&flat, true), (&cube, false)] {
            let (written, v) = done_at(&[body], accuracy);
            assert_eq!(written, known, "{v:?}");
            assert!(v.area_error <= accuracy * v.area && v.gaps_proved, "{v:?}");
            let (centroid, error) = if is_sheet {
                (v.sheet_centroid, v.sheet_centroid_error)
            } else {
                (v.centroid, v.centroid_error)
            };
            assert_eq!(error <= accuracy * v.size, known, "{v:?}");
            assert!((centroid.unwrap()[0] - (x + 0.5)).abs() <= error, "{v:?}");
        }
    }
}

/// The error of an area does not grow into its centroid's with the distance from the origin: a
/// cylinder 1e6 mm away, its area known to 4e-6 of itself, has its centroid written as near by.
#[test]
fn a_far_parts_centroid_is_known_as_well_as_a_near_ones() {
    let [near, far] = [0.0, 1e6].map(|x| {
        let (r, h) = (Length::from_mm(1.0), Length::from_mm(1.0));
        let made = run(|cx| scx_make::cylinder(&at([x, 0.0, 0.0]), r, h, cx));
        let (written, v) = done(&[&made.unwrap().body]);
        assert!(written && v.area_error > 1e-6 * v.area, "{v:?}");
        v.centroid_error
    });
    assert!(far <= 1.01 * near, "{far:e} {near:e}");
}

/// Three sheets of 1 mm² across x at 1e16, 1 and -1e16 have their centroid at x = 1/3. The sum of
/// the moments loses the middle one's in the digits of the others', and the error says so.
#[test]
fn what_a_sum_loses_is_in_the_centroids_error() {
    let across = |x: f64| {
        sheet(
            &frame([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            [1.0; 2],
        )
    };
    let sheets = [1e16, 1.0, -1e16].map(across);
    let (_, v) = done(&sheets.each_ref());
    let off = (v.sheet_centroid.unwrap()[0] - 1.0 / 3.0).abs();
    assert!(off > 0.1 && off <= v.sheet_centroid_error, "{off} {v:?}");
}

/// The parts written at the default accuracy, the last one the root: the file, and what is left out.
fn left_out(parts: &[Part<'_>]) -> (String, Vec<(usize, Omitted)>) {
    let opts = WriteOptions::default();
    let w = run(|cx| write(parts, parts.len() - 1, &opts, cx)).unwrap();
    let omitted = w.omitted.clone();
    (w.into_parts().0.text, omitted)
}

/// An assembly that places `part` at each of `frames`.
fn placing(part: usize, frames: impl IntoIterator<Item = Frame>) -> Part<'static> {
    let child = |placement| Child::new(part, placement);
    Part {
        name: "assembly",
        children: frames.into_iter().map(child).collect(),
        ..Part::default()
    }
}

/// A placed part's centroid is written only where it is known to the accuracy, of the part's size:
/// a sheet of 1/3 by 1 mm and a block of 1/3 by 1 by 1 mm, their centres at x = 1/6, are out by
/// 4e-5 mm at 1e12 mm at least, where a millionth of their size is allowed. What such a place lost stays
/// lost where an assembly above it brings the part back to the origin.
#[test]
fn a_placed_parts_centroid_is_left_out_where_it_is_not_known() {
    let far = 1e12;
    let lost = ((far + 1.0 / 6.0) - far - 1.0 / 6.0_f64).abs();
    assert!(lost > 3e-5);
    let flat = sheet(&at([0.0; 3]), [1.0 / 3.0, 1.0]);
    let solid = block([1.0 / 3.0, 1.0, 1.0]);
    for (body, name) in [
        (&flat, "independent surface centroid"),
        (&solid, "centroid"),
    ] {
        let parts = [
            Part {
                name: "part",
                bodies: vec![Body::new("body", body)],
                ..Part::default()
            },
            placing(0, [at([far, 0.0, 0.0])]),
            placing(1, [at([-far, 0.0, 0.0])]),
            Part {
                children: [(0, 1e3), (0, far), (2, 0.0)]
                    .map(|(part, x)| Child::new(part, at([x, 0.0, 0.0])))
                    .into(),
                ..placing(0, [])
            },
        ];
        let (text, omitted) = left_out(&parts);
        let left: Vec<_> = omitted
            .iter()
            .filter_map(|(assembly, o)| match o {
                Omitted::Placed { child } => Some((*assembly, *child)),
                // Of the assemblies that far out themselves.
                Omitted::Notional { .. } => None,
                other => panic!("{other:?}"),
            })
            .collect();
        assert_eq!(left, [(1, 0), (2, 0), (3, 1), (3, 2)]);
        // The part's own, and that of the near one.
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let x: Vec<f64> = points(&ex, name).iter().map(|c| c[0]).collect();
        let [own, placed] = x[..] else {
            panic!("{x:?}")
        };
        assert!((own - 1.0 / 6.0).abs() < 1e-9 && (placed - 1e3 - own).abs() < 1e-9);
    }
}

/// How well a part's volume is known does not count times how far out an assembly has it: a
/// cylinder, whose volume is an estimate, 1e6 mm out in an assembly that stands as far the other
/// way.
#[test]
fn a_far_assemblys_centroid_is_known_as_well_as_its_parts() {
    let (r, h) = (Length::from_mm(1.0), Length::from_mm(1.0));
    let made = run(|cx| scx_make::cylinder(&at([0.0; 3]), r, h, cx)).unwrap();
    let parts = [
        Part {
            name: "pin",
            bodies: vec![Body::new("pin", &made.body)],
            ..Part::default()
        },
        placing(0, [at([1e6, 0.0, 0.0])]),
        placing(1, [at([-1e6, 0.0, 0.0])]),
    ];
    let (text, omitted) = left_out(&parts);
    assert_eq!(omitted, []);
    assert_eq!(placed(&open(&text).compare()), [Outcome::Matches; 2]);
}

/// A cube of a thousandth of a millimetre, 6e-6 mm² of area, beside a sheet of a million: taken
/// from the sum of both its area would have lost ten of its digits.
#[test]
fn a_small_solids_area_is_not_lost_in_a_sheets() {
    let (cube, flat) = (block([1e-3; 3]), sheet(&at([0.0; 3]), [1e3, 1e3]));
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("cube", &cube), Body::new("flat", &flat)],
        ..Part::default()
    }];
    let ex = scx_p21::parse(&file(&parts, &WriteOptions::default()))
        .unwrap()
        .exchange;
    let solids = measure(&ex, "surface area measure").unwrap();
    assert!((solids - 6e-6).abs() < 1e-9 * 6e-6, "{solids:e}");
    let sheets = measure(&ex, "independent surface area measure").unwrap();
    assert!((sheets - 1e6).abs() < 1e-9 * 1e6, "{sheets:e}");
}

/// Assemblies each placing the next one a millimetre along x, ten thousand deep, and a root that
/// places all of them, the last first. The writer comes to each through the root and goes no
/// deeper than two levels; the sums of what the first of them holds go all the way down, and need
/// no more of the call stack for it. The cube at the bottom has its centre at (10, 10, 10).
#[test]
fn a_deep_chain_of_shared_assemblies_is_summed() {
    const DEEP: usize = 10_000;
    let cube = block([20.0; 3]);
    let child = |part, x: f64| Child::new(part, at([x, 0.0, 0.0]));
    let mut parts: Vec<Part<'_>> = (0..DEEP)
        .map(|i| Part {
            name: "link",
            children: vec![child(i + 1, 1.0)],
            ..Part::default()
        })
        .collect();
    parts.push(Part {
        name: "cube",
        bodies: vec![Body::new("cube", &cube)],
        ..Part::default()
    });
    parts.push(Part {
        name: "root",
        children: (0..=DEEP).rev().map(|i| child(i, 0.0)).collect(),
        ..Part::default()
    });
    let ex = scx_p21::parse(&file(&parts, &WriteOptions::default()))
        .unwrap()
        .exchange;
    let far = points(&ex, "centroid")
        .into_iter()
        .map(|[x, ..]| x)
        .fold(0.0, f64::max);
    assert!((far - (10.0 + 1e4)).abs() < 1e-6, "{far}");
}

/// A complex item has its name in one record and its number in another, where it has no name
/// before it: a count of a measure, an integer whose number is the literal's it is, and one that
/// has it with the integer item. The file's assembly has two children.
#[test]
fn a_complex_items_number_of_children_is_read() {
    let literal = |n: u64| {
        format!(
            "( EXPRESSION() GENERIC_EXPRESSION() GENERIC_LITERAL() INTEGER_REPRESENTATION_ITEM() \
             INT_LITERAL() LITERAL_NUMBER({n}.) NUMERIC_EXPRESSION() \
             REPRESENTATION_ITEM('number of children') SIMPLE_GENERIC_EXPRESSION() \
             SIMPLE_NUMERIC_EXPRESSION() )"
        )
    };
    let own = |n: u64| {
        format!("( INTEGER_REPRESENTATION_ITEM({n}.) REPRESENTATION_ITEM('number of children') )")
    };
    let count = |n: u64| {
        format!(
            "( REPRESENTATION_ITEM('number of children') \
             VALUE_REPRESENTATION_ITEM(COUNT_MEASURE({n}.)) )"
        )
    };
    let forms: [&dyn Fn(u64) -> String; 3] = [&literal, &own, &count];
    for item in forms {
        let outcome = |n| stated(&pair(MM, "40.", &stating(ASSEMBLY, 12, &item(n)))).2;
        assert_eq!(outcome(2), Outcome::Matches, "{}", item(2));
        let (stated, found) = (Value::Count(3), Value::Count(2));
        assert_eq!(outcome(3), Outcome::Differs { stated, found });
    }
    // An item without a number says nothing.
    let none = "( INTEGER_REPRESENTATION_ITEM() REPRESENTATION_ITEM('number of children') )";
    let why = Why::Unreadable { entity: 102 };
    assert_eq!(
        stated(&pair(MM, "40.", &stating(ASSEMBLY, 12, none))).2,
        Outcome::NotChecked { why }
    );
}

/// The shape a value is of may be a complex instance, with what it is the shape of in its
/// `PROPERTY_DEFINITION`, and the context of its units may be nothing but that, with its identifier
/// and type first.
#[test]
fn a_complex_shape_and_a_plain_context_are_read() {
    let point = "CARTESIAN_POINT('centre point',(30.,10.,10.))";
    let shape = "#60=( PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#12) );\n";
    let text = pair(
        MM,
        "40.",
        &format!("{shape}{}", stating(ASSEMBLY, 60, point)),
    );
    let matches = (On::Part(12), Kind::NotionalCentre, Outcome::Matches);
    assert_eq!(stated(&text), matches);
    let context = "#61=GLOBAL_UNIT_ASSIGNED_CONTEXT('','3D',(#1));\n";
    let stating = replaced(&stating(ASSEMBLY, 13, point), "(#102),#5", "(#102),#61");
    let text = pair(MM, "40.", &format!("{context}{stating}"));
    assert_eq!(stated(&text), matches);
    // So may a unit, which has its dimensions before its name.
    let unit = "#62=CONTEXT_DEPENDENT_UNIT(#63,'SPAN');\n\
                #63=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    let ex = scx_p21::parse(&pair(MM, "40.", unit)).unwrap().exchange;
    assert_eq!(validation::unit_name(&ex, 62), Some("SPAN"));
}

/// A child of a part, unnamed.
fn child(part: usize, placement: Frame) -> Child<'static> {
    Child::new(part, placement)
}

/// Two assemblies deep, everything placed twice, once turned: a block, a part of a solid and a
/// sheet, and a part with no geometry at all. Every value written is read back as it is, and the
/// part with nothing in it counts as a child and leaves the others' centres alone.
#[test]
fn an_assembly_of_every_kind_of_child_comes_back() {
    let (cube, flat) = (block([20.0; 3]), sheet(&at([0.0, 0.0, 30.0]), [30.0, 20.0]));
    let turned = |x: f64| frame([x, 7.0, 3.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]);
    let part = |name, bodies, children| Part {
        name,
        bodies,
        children,
        ..Part::default()
    };
    let both = vec![Body::new("solid", &cube), Body::new("flat", &flat)];
    let parts = [
        part("block", vec![Body::new("block", &cube)], vec![]),
        part("both", both, vec![]),
        part("empty", vec![], vec![]),
        part(
            "sub",
            vec![],
            vec![
                child(0, turned(50.0)),
                child(1, at([0.0; 3])),
                child(2, turned(9.0)),
            ],
        ),
        part(
            "mid",
            vec![],
            vec![child(3, at([5.0; 3])), child(3, turned(300.0))],
        ),
        part(
            "root",
            vec![],
            vec![
                child(4, at([0.0; 3])),
                child(4, turned(-900.0)),
                child(0, turned(70.0)),
                child(2, at([1.0; 3])),
            ],
        ),
    ];
    let report = open(&file(&parts, &WriteOptions::default())).compare();
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:#?}"
    );
    // Of the parts 3 and 5 and a box each, of the three assemblies 2 each. Of what is placed a centre of each
    // kind it has: in the sub 1 and 2 and none, in the mid 2 and 2, in the root 2, 2, 1 and none.
    assert_eq!(report.answers.len(), 4 + 6 + 3 * 2 + 3 + 4 + 5);
}

/// A file written before the two areas were told apart has them together under the solids' name,
/// and nothing of the sheets: 2400 + 600, or 600 for the sheet alone. That is said, and is no
/// difference, in [`check`](validation::check) either; an area that is neither is one.
#[test]
fn an_older_files_area_of_solids_and_sheets_is_no_difference() {
    let (cube, flat) = (block([20.0; 3]), sheet(&at([0.0, 0.0, 30.0]), [30.0, 20.0]));
    for with_cube in [false, true] {
        let mut bodies = vec![Body::new("flat", &flat)];
        if with_cube {
            bodies.push(Body::new("cube", &cube));
        }
        let parts = [Part {
            name: "part",
            bodies,
            ..Part::default()
        }];
        let text = file(&parts, &WriteOptions::default());
        let mut lines: Vec<&str> = text.lines().collect();
        lines.retain(|l| !l.contains("'sheet centroid of part'"));
        let name = if with_cube {
            lines.retain(|l| !l.contains("'sheet area of part'"));
            "'surface area measure'"
        } else {
            "'independent surface area measure'"
        };
        let text = lines.join("\n");
        let start = text.find(name).unwrap();
        let end = start + text[start..].find("),").unwrap();
        let older = |area: &str| {
            let item = format!("'surface area measure',AREA_MEASURE({area}");
            open(&format!("{}{item}{}", &text[..start], &text[end..]))
        };
        let outcomes = |opened: &Opened| {
            let stated = validation::read(&opened.ex);
            let found = validation::check(&opened.ex, &stated, &opened.parts, &opened.measured);
            (of_kind(&opened.compare(), Kind::Area)[0].1, found.len())
        };
        let why = Why::AreaOfBoth;
        let together = if with_cube { "3000." } else { "600." };
        let (outcome, found) = outcomes(&older(together));
        assert_eq!(outcome, Outcome::NotChecked { why });
        assert_eq!(found, 0);
        let (outcome, found) = outcomes(&older("3100."));
        if with_cube {
            assert!(matches!(outcome, Outcome::Differs { .. }), "{outcome:?}");
            assert_eq!(found, 1);
        } else {
            let why = Why::NoBodies;
            assert_eq!(outcome, Outcome::NotChecked { why });
        }
    }
}

/// The reader cuts what is nested deeper than 32 assemblies. An assembly it comes to there first,
/// and finds whole beside the chain, is compared where it is whole.
#[test]
fn an_assembly_cut_in_one_place_is_compared_where_it_is_whole() {
    let cube = block([20.0; 3]);
    for chain in 30..36 {
        let mut parts = vec![
            Part {
                name: "cube",
                bodies: vec![Body::new("cube", &cube)],
                ..Part::default()
            },
            Part {
                name: "row",
                children: vec![child(0, at([0.0; 3])), child(0, at([100.0, 0.0, 0.0]))],
                ..Part::default()
            },
        ];
        // Each link holds the one before it, the first of them the row.
        for i in 0..chain {
            parts.push(Part {
                name: "link",
                children: vec![child(i + 1, at([1.0, 0.0, 0.0]))],
                ..Part::default()
            });
        }
        parts.push(Part {
            name: "root",
            children: vec![
                child(chain + 1, at([0.0; 3])),
                child(1, at([0.0, 500.0, 0.0])),
            ],
            ..Part::default()
        });
        let report = open(&file(&parts, &WriteOptions::default())).compare();
        let row: Vec<_> = report
            .answers
            .iter()
            .filter(|a| &*a.name == "row")
            .collect();
        assert_eq!(row.len(), 2);
        assert!(
            row.iter().all(|a| a.outcome == Outcome::Matches),
            "{chain}: {row:?}"
        );
    }
}

/// A mirrored part's centre is mirrored with it. Placed so large that its volume is more than a
/// number holds, nothing is said of its centre.
#[test]
fn a_mirrored_part_and_one_past_all_numbers() {
    use scx_num::math::Affine;
    use scx_num::vector3d::{Point3, Vec3};
    let mut opened = open(&cubes(&[at([0.0; 3])], &WriteOptions::default()));
    let mut with = |x: f64, yz: f64| {
        let map = Affine::from_axes(
            Vec3::new(x, 0.0, 0.0),
            Vec3::new(0.0, yz, 0.0),
            Vec3::new(0.0, 0.0, yz),
            Point3::ORIGIN,
        );
        for i in &mut opened.import.read.products.instances {
            if i.parent.is_some() {
                i.world = World::Placed(map);
            }
        }
        placed(&opened.compare())[0]
    };
    let mirrored = with(-1.0, 1.0);
    assert!(
        matches!(
            mirrored,
            Outcome::Differs {
                found: Value::Point([-10.0, 10.0, 10.0]),
                ..
            }
        ),
        "{mirrored:?}"
    );
    let why = Why::TooLarge;
    assert_eq!(with(1e103, 1e103), Outcome::NotChecked { why });
}

/// At 1e11 mm neighbouring numbers are 1.5e-5 mm apart, and a few roundings of that are more than
/// a millionth of the pair of cubes: the centre of the turned pair there is left out and listed,
/// and that of a pair at 1 m is not. The reader takes no place that far out, and every value
/// that needs one names the pair's occurrence for it, not the cubes', which have theirs.
#[test]
fn a_centre_rounding_may_take_past_the_accuracy_is_left_out() {
    let cube = block([20.0; 3]);
    for (far, left_out) in [(1e3, false), (1e11, true)] {
        let turned = frame([far, far, 0.0], [0.0, 0.0, 1.0], [0.8, 0.6, 0.0]);
        let parts = [
            Part {
                name: "cube",
                bodies: vec![Body::new("cube", &cube)],
                ..Part::default()
            },
            Part {
                name: "pair",
                children: vec![child(0, at([0.0; 3])), child(0, at([100.0, 0.0, 0.0]))],
                ..Part::default()
            },
            Part {
                name: "root",
                children: vec![Child {
                    name: "pair",
                    ..child(1, turned)
                }],
                ..Part::default()
            },
        ];
        let written = run(|cx| write(&parts, 2, &WriteOptions::default(), cx)).unwrap();
        let omitted = &written.omitted;
        if left_out {
            // The root's notional centroid stands as far out as the pair.
            let [(2, Omitted::Notional { error }), placed] = &omitted[..] else {
                panic!("{omitted:?}")
            };
            assert!((1e-4..1e-2).contains(error), "{error}");
            assert_eq!(*placed, (2, Omitted::Placed { child: 0 }));
        } else {
            assert_eq!(*omitted, []);
        }
        let opened = open(&file(&parts, &WriteOptions::default()));
        let report = opened.compare();
        let not_checked = report.answers.iter().filter_map(|a| match a.outcome {
            Outcome::Matches => None,
            Outcome::NotChecked {
                why: Why::Unplaced { occurrence },
            } => Some(occurrence),
            Outcome::NotStated if left_out && a.kind == Kind::NotionalCentre => None,
            _ => panic!("{far:e}: {a:?}"),
        });
        let at_fault: Vec<u64> = not_checked.collect();
        // The cubes' centres, and the notional centroid of the pair.
        assert_eq!(at_fault.len(), if left_out { 3 } else { 0 });
        let names = |id: u64| opened.ex.get(id).unwrap().params()[1].as_str().unwrap();
        assert!(
            at_fault.iter().all(|&id| names(id) == "pair"),
            "{at_fault:?}"
        );
        // Of the cube three and its box, of the two assemblies two each, and the placed centres.
        assert_eq!(report.answers.len(), 4 + 4 + 2 + usize::from(!left_out));
    }
}

/// `text` with the notional solids centroid of its one assembly stated as (`x`, 10, 10), beside its
/// number of children.
fn with_notional(text: &str, x: &str) -> String {
    let start = text.find("REPRESENTATION('number of children',(").unwrap();
    let end = start + text[start..].find("),").unwrap();
    let item = format!("#999999=CARTESIAN_POINT('centre point',({x},10.,10.));\n");
    let last = text.rfind("ENDSEC;").unwrap();
    format!(
        "{},#999999{}{item}{}",
        &text[..end],
        &text[end..last],
        &text[last..]
    )
}

/// Three blocks, not turned, at x = 2^42 - 1, 0.00045 and 1 - 2^42: the notional centroid is at
/// 10.00015, and rounding alone, by the order they are added in, may take it further off than the
/// limit allows. It is left out in either order, with how far off it may be. A file that states it
/// is told that rounding could decide, and one that states what no rounding explains differs. A
/// thousand mm out it is written, and right.
#[test]
fn a_notional_centroid_rounding_could_decide_is_neither_written_nor_judged() {
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    let far = (1_u64 << 42) as f64;
    for [a, b, c] in [[0, 1, 2], [0, 2, 1]] {
        let row = |far: f64| {
            let x = [far - 1.0, 0.00045, 1.0 - far];
            [a, b, c].map(|k| at([x[k], 0.0, 0.0]))
        };
        let cube = block([20.0; 3]);
        let parts = [
            Part {
                name: "cube",
                bodies: vec![Body::new("cube", &cube)],
                ..Part::default()
            },
            Part {
                name: "row",
                children: row(far).map(|at| child(0, at)).to_vec(),
                ..Part::default()
            },
        ];
        let written = run(|cx| write(&parts, 1, &WriteOptions::default(), cx)).unwrap();
        let bound = written.omitted.iter().find_map(|(part, o)| match o {
            Omitted::Notional { error } => Some((*part, *error)),
            _ => None,
        });
        let (part, error) = bound.unwrap();
        // 1.3e-5 is what one order loses; a bound says no less.
        assert!(part == 1 && error > 1e-4 && error < 1.0, "{error}");

        let text = cubes(&row(far), &WriteOptions::default());
        let report = open(&text).compare();
        let answer = report
            .answers
            .iter()
            .find(|a| a.kind == Kind::NotionalCentre);
        assert_eq!(answer.unwrap().outcome, Outcome::NotStated);
        // The reader gives no such place out of a file, so the tree has them put in.
        let judged = |stated: &str| {
            let mut opened = open(&with_notional(
                &cubes(&row(1000.0), &WriteOptions::default()),
                stated,
            ));
            let instances = &mut opened.import.read.products.instances;
            let placed = instances.iter_mut().filter(|i| i.parent.is_some());
            for (instance, frame) in placed.zip(row(far)) {
                let by = frame.origin() - Point3::ORIGIN;
                instance.world = World::Placed(Affine::translation(by));
            }
            let stated = of_kind(&opened.compare(), Kind::NotionalCentre);
            // The one put in stands before the one the file has of its own.
            stated[0].1
        };
        let why = Why::Uncertain;
        for x in ["10.00015", "10.0004"] {
            assert_eq!(judged(x), Outcome::NotChecked { why }, "{x}");
        }
        let wrong = judged("15.");
        assert!(matches!(wrong, Outcome::Differs { .. }), "{wrong:?}");

        let near = open(&cubes(&row(1000.0), &WriteOptions::default())).compare();
        assert_eq!(of_kind(&near, Kind::NotionalCentre)[0].1, Outcome::Matches);
    }
}

/// A centre 1e160 mm from the one stated differs, though no square of that is a number; two places
/// whose sum is more than a number holds say nothing.
#[test]
fn places_near_the_end_of_the_numbers_do_not_match() {
    use scx_num::math::Affine;
    use scx_num::vector3d::Vec3;
    let mut opened = open(&cubes(&row(false)[..2], &WriteOptions::default()));
    let mut with = |x: f64| {
        for i in &mut opened.import.read.products.instances {
            if i.parent.is_some() {
                i.world = World::Placed(Affine::translation(Vec3::new(x, 0.0, 0.0)));
            }
        }
        let report = opened.compare();
        let notional = of_kind(&report, Kind::NotionalCentre)[0].1;
        [notional, placed(&report)[0]]
    };
    for outcome in with(1e160) {
        assert!(matches!(outcome, Outcome::Differs { .. }), "{outcome:?}");
    }
    let why = Why::TooLarge;
    assert_eq!(with(1.5e308), [Outcome::NotChecked { why }; 2]);
}

/// The pair placed twice: once with a place and one of its two cubes missing, once whole but with
/// no place. It has two children, as the file says, and nothing is said of where they stand on
/// average, nor of the centre of what the first places.
#[test]
fn a_part_is_counted_where_it_is_whole_and_placed_only_there() {
    let cube = block([20.0; 3]);
    let parts = [
        Part {
            name: "cube",
            bodies: vec![Body::new("cube", &cube)],
            ..Part::default()
        },
        Part {
            name: "pair",
            children: vec![child(0, at([0.0; 3])), child(0, at([100.0, 0.0, 0.0]))],
            ..Part::default()
        },
        Part {
            name: "root",
            children: vec![child(1, at([0.0; 3])), child(1, at([0.0, 500.0, 0.0]))],
            ..Part::default()
        },
    ];
    let mut opened = open(&file(&parts, &WriteOptions::default()));
    let tree = &mut opened.import.read.products;
    let pair = tree.parts.iter().position(|p| p.name == "pair").unwrap();
    let definition = tree.parts[pair].definition;
    let pairs: Vec<usize> = (0..tree.instances.len())
        .filter(|&i| tree.instances[i].part == pair)
        .collect();
    let first_cube = |of: usize| move |i: &&mut scx_step::Instance| i.parent == Some(of);
    let gone = tree.instances.iter_mut().find(first_cube(pairs[0]));
    gone.unwrap().parent = None;
    let nowhere = World::Unplaced(Unplaced::NoTransformation { link: 1 });
    for (i, instance) in tree.instances.iter_mut().enumerate() {
        if i == pairs[1] || instance.parent == Some(pairs[1]) {
            instance.world = nowhere;
        }
    }
    let report = opened.compare();
    let of = |kind| of_kind(&report, kind);
    let is_pair = |x: &&(On, Outcome)| x.0 == On::Part(definition);
    assert!(of(Kind::Children).iter().all(|x| x.1 == Outcome::Matches));
    let why = Why::Incomplete { definition };
    let notional = of(Kind::NotionalCentre);
    let notional = notional.iter().find(is_pair).unwrap();
    assert_eq!(notional.1, Outcome::NotChecked { why });
    let by = |i: usize| opened.import.read.products.instances[i].by.as_ref();
    let first = On::Occurrence(by(pairs[0]).unwrap().entity);
    let centre = of(Kind::Centre).into_iter().find(|x| x.0 == first).unwrap();
    assert_eq!(centre.1, Outcome::NotChecked { why });
}

/// An assembly cut for its depth wherever it stands has fewer children than the file says, which is
/// right. No difference is said of it: not of their number, nor of where they stand, nor of the
/// centre of what holds them.
#[test]
fn of_an_assembly_that_was_cut_nothing_differs() {
    let cube = block([20.0; 3]);
    let mut parts = vec![Part {
        name: "cube",
        bodies: vec![Body::new("cube", &cube)],
        ..Part::default()
    }];
    for i in 0..36 {
        let mut children = vec![child(i, at([1.0, 0.0, 0.0]))];
        if i > 0 {
            children.push(child(0, at([0.0, 50.0, 0.0])));
        }
        parts.push(Part {
            name: "link",
            children,
            ..Part::default()
        });
    }
    let report = open(&file(&parts, &WriteOptions::default())).compare();
    let mut cut = [0; 3];
    for a in &report.answers {
        assert!(!matches!(a.outcome, Outcome::Differs { .. }), "{a}");
        let too_deep = matches!(
            a.outcome,
            Outcome::NotChecked {
                why: Why::UseLeftOut {
                    why: UseFault::TooDeep,
                    ..
                }
            }
        );
        let kinds = [Kind::Children, Kind::NotionalCentre, Kind::Centre];
        for (cut, _) in (cut.iter_mut().zip(kinds)).filter(|(_, kind)| too_deep && *kind == a.kind)
        {
            *cut += 1;
        }
    }
    assert!(cut.iter().all(|&n| n > 0), "{cut:?}");
}

/// An assembly's values are found by the description of their property too, and those of the parts
/// it places: the answers are the same ones, and a wrong number of children differs.
#[test]
fn an_assemblys_values_described_as_checks_are_compared() {
    let text = cubes(&row(false), &WriteOptions::default());
    let named = open(&text).compare();
    let (other, n) = described(&text, "assembly");
    assert_eq!(n, 2);
    assert_eq!(open(&other).compare(), named);
    let (both, n) = described(&other, "geometric");
    // Each of the cube's four values has a property, and the centre of each of its four places.
    assert_eq!(n, 4 + 4);
    let opened = open(&both);
    assert_eq!(opened.compare(), named);
    let of = needed(
        &opened.ex,
        &opened.parts,
        Some(&opened.import.read.products),
    );
    assert_eq!(of, [0]);
    let wrong = replaced(
        &both,
        "('number of children',4.)",
        "('number of children',5.)",
    );
    let children = of_kind(&open(&wrong).compare(), Kind::Children);
    let (stated, found) = (Value::Count(5), Value::Count(4));
    let [(On::Part(_), outcome)] = children[..] else {
        panic!("{children:?}")
    };
    assert_eq!(outcome, Outcome::Differs { stated, found });
}

/// The Z and X of a turn by 1 radian about (1, 2, 3), worked out with 50 digits.
const TURN: [[f64; 3]; 2] = [
    [
        0.548_291_809_608_599_9,
        -0.027_879_282_947_946_23,
        0.835_822_252_095_764_2,
    ],
    [
        0.573_137_855_448_986_9,
        0.740_348_840_460_782,
        -0.351_278_512_123_516_9,
    ],
];

/// The digits a file writes the axes of a placement with.
#[derive(Clone, Copy)]
enum Digits {
    All,
    Decimals(usize),
    Significant(usize),
}

impl Digits {
    /// `x` as such a file has it, or `None` for one that has it all.
    fn of(self, x: f64) -> Option<String> {
        match self {
            Self::All => None,
            Self::Decimals(n) => Some(format!("{x:.n$}")),
            Self::Significant(n) => {
                let read: f64 = format!("{x:.*e}", n - 1).parse().unwrap();
                Some(format!("{read:?}"))
            }
        }
    }
}

/// A cube of 10 mm with its least corner at `corner` of its part, in an assembly turned to the axes
/// `[z, x]`, and that in a root, turned so once more where `twice`. The file states the centres
/// these axes give, and writes the axes with `digits`.
fn far_cube([z, x]: [[f64; 3]; 2], corner: [f64; 3], digits: Digits, twice: bool) -> String {
    let cube = block_at(corner, [10.0; 3]);
    let turned = frame([0.0; 3], z, x);
    let assembly = |name, part, placement| Part {
        name,
        children: vec![Child::new(part, placement)],
        ..Part::default()
    };
    let parts = [
        Part {
            name: "cube",
            bodies: vec![Body::new("cube", &cube)],
            ..Part::default()
        },
        assembly("turned", 0, turned),
        assembly("root", 1, if twice { turned } else { at([0.0; 3]) }),
    ];
    let text = file(&parts, &WriteOptions::default());
    if matches!(digits, Digits::All) {
        return text;
    }
    let mut shortened = 0;
    let lines = text.lines().map(|line| {
        let written = line.split_once("=DIRECTION('',(").and_then(|(id, rest)| {
            let rest = rest.strip_suffix("));")?;
            let read: Vec<f64> = rest.split(',').map(|c| c.parse().unwrap()).collect();
            let read = [read[0], read[1], read[2]];
            let of = [z, x].into_iter().find(|v| near(read, *v, 1e-9))?;
            shortened += 1;
            let [a, b, c] = of.map(|c| digits.of(c).unwrap());
            Some(format!("{id}=DIRECTION('',({a},{b},{c}));"))
        });
        written.unwrap_or_else(|| line.to_owned()) + "\n"
    });
    let text = lines.collect();
    assert!(shortened >= 2, "{shortened}");
    text
}

/// The outcomes for the cube in the assembly and the assembly in the root, whose centres the file
/// states at `centres`; each stated `by` mm further along x.
fn stated_off(text: &str, centres: [[f64; 3]; 2], by: f64) -> [Outcome; 2] {
    stated_by(text, centres, [by, 0.0, 0.0])
}

/// [`stated_off`] with each centre stated `by` further along the three axes.
fn stated_by(text: &str, centres: [[f64; 3]; 2], by: [f64; 3]) -> [Outcome; 2] {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let stated = points(&ex, "centroid");
    let mut moved = text.to_owned();
    // As the file has a number: `5.` and not `5.0`.
    let real = |x: f64| {
        let text = format!("{x:?}");
        text.strip_suffix(".0")
            .map_or_else(|| text.clone(), |whole| format!("{whole}."))
    };
    for centre in centres {
        let of_it = stated.iter().filter(|c| near(**c, centre, 1e-6));
        assert!(of_it.clone().count() > 0, "{centre:?}: {stated:?}");
        // Two that differ in the last digit alone are two in the file.
        for c in of_it.filter(|_| by != [0.0; 3]) {
            let point = |[x, y, z]: [f64; 3]| format!("({},{},{})", real(x), real(y), real(z));
            let to = point([c[0] + by[0], c[1] + by[1], c[2] + by[2]]);
            if !moved.contains(&to) {
                assert!(moved.contains(&point(*c)), "{}", point(*c));
                moved = moved.replace(&point(*c), &to);
            }
        }
    }
    let report = open(&moved).compare();
    placed(&report)
        .try_into()
        .unwrap_or_else(|_| panic!("{report:?}"))
}

fn differ(outcomes: [Outcome; 2]) -> bool {
    let differs = |o: &Outcome| matches!(o, Outcome::Differs { .. });
    outcomes.iter().all(differs)
}

/// The digits a placement's axes are written with do not make a right centre differ: with seven
/// decimals a cube 100000 mm out is 0.006 mm off, and one ten times as far 0.060 mm, past the
/// 0.037 mm that a centre of the cube may be off by. The centres stated are those of the exact turn
/// of (far + 5, 5, 5), worked out with 50 digits, of the cube in the assembly and of the assembly in
/// the root. Stated a millimetre off both differ, and so do they 0.060 mm off where the axes have
/// all their digits.
#[test]
fn the_digits_of_a_placements_axes_make_no_difference() {
    let near_by = [[57_316.347_660_013, 74_041.804_616_387, -35_123.318_964_262]; 2];
    let far_out = [[
        573_140.417_564_101,
        740_355.761_031_090,
        -351_273.979_875_427,
    ]; 2];
    let cube = |far, digits| far_cube(TURN, [far, 0.0, 0.0], digits, false);
    assert_eq!(
        stated_off(&cube(1e5, Digits::Decimals(7)), near_by, 0.0),
        [Outcome::Matches; 2]
    );
    assert_eq!(
        stated_off(&cube(1e6, Digits::Decimals(7)), far_out, 0.0),
        [Outcome::Matches; 2]
    );
    assert!(differ(stated_off(
        &cube(1e6, Digits::Decimals(7)),
        far_out,
        1.0
    )));
    assert!(differ(stated_off(&cube(1e6, Digits::All), far_out, 0.06)));
}

/// The same with seven significant digits, which give a small component more decimals than the
/// others. Turned by 1 radian about (-1, -1, 5) a cube at (5, 1000005, 5) is 0.059 mm off, past the
/// 0.046 mm that the finest decimal of each axis allows with the 0.037 mm of the cube. The centre is
/// worked out with 50 digits; a millimetre off both differ, and so do they 0.059 mm off where the
/// axes have all their digits.
#[test]
fn the_significant_digits_of_a_placements_axes_make_no_difference() {
    let turn = [
        [
            -0.247_070_369_148_377_34,
            0.076_811_963_914_355_02,
            0.965_948_318_953_195_5,
        ],
        [
            0.557_328_146_391_541_9,
            0.826_731_673_180_233_1,
            0.076_811_963_914_355_02,
        ],
    ];
    let centre = [[
        -792_682.404_244_503,
        557_335.450_750_459,
        -247_066.390_698_809,
    ]; 2];
    let cube = |digits| far_cube(turn, [0.0, 1e6, 0.0], digits, false);
    let short = cube(Digits::Significant(7));
    assert!(short.contains("(-0.2470704,0.07681196,0.9659483)"));
    assert_eq!(stated_off(&short, centre, 0.0), [Outcome::Matches; 2]);
    assert!(differ(stated_off(&short, centre, 1.0)));
    assert!(differ(stated_off(&cube(Digits::All), centre, 0.059)));
}

/// What the digits allow adds up from one assembly to the next. Turned by 1 radian about (1, 0, 1)
/// a cube at (5, 1000005, 5) is 0.109 mm off with seven decimals, and turned so once more 0.219 mm:
/// more than the 0.160 mm that one of the two places allows with the 0.037 mm of the cube. The
/// centres are worked out with 50 digits; a millimetre off both differ. One turn could take the cube
/// to where it is stated, and it matches. Of two turns only how far they go at most is known: the
/// digits leave the centre open, and it is not compared.
#[test]
fn the_digits_of_an_assembly_in_an_assembly_add_up() {
    let turn = [
        [
            0.229_848_847_065_930_14,
            -0.595_009_839_529_385_9,
            0.770_151_152_934_069_9,
        ],
        [
            0.770_151_152_934_069_9,
            0.595_009_839_529_385_9,
            0.229_848_847_065_930_14,
        ],
    ];
    let once = [
        -595_007.814_578_584,
        540_305.007_379_669,
        595_017.814_578_584,
    ];
    let twice = [
        -642_968.591_475_801,
        -416_148.917_281_325,
        642_978.591_475_801,
    ];
    let text = far_cube(turn, [0.0, 1e6, 0.0], Digits::Decimals(7), true);
    let why = Why::FewDigits;
    assert_eq!(
        stated_off(&text, [once, twice], 0.0),
        [Outcome::Matches, Outcome::NotChecked { why }]
    );
    assert!(differ(stated_off(&text, [once, twice], 1.0)));
}

/// What takes `at` round the z axis to where it is `by` from there.
fn round_z([x, y, _]: [f64; 3], by: f64) -> [f64; 3] {
    // The sine of half the angle: `by` is the chord.
    let half = 0.5 * by / (x * x + y * y).sqrt();
    let (s, c) = (
        2.0 * half * (1.0 - half * half).sqrt(),
        1.0 - 2.0 * half * half,
    );
    [x * c - y * s - x, x * s + y * c - y, 0.0]
}

/// The digits turn a part about the origin of its place, and do nothing else to it. An X axis
/// written (0.7, 0.7, 0) allows a cube 100 mm out to be 9.2 mm off, and 5 mm round the axis its
/// centre matches, as it does where it is. 5 mm further along x it is 3.4 mm further from the origin,
/// and differs: no turn does that. So it does 20 mm round the axis, and with all digits 5 mm round it.
/// 3 mm higher at the same distance only a Z that leans would take it, and 10 mm round the axis X needs
/// one that does. (0, 0, 1) may be such a one with one decimal, or be exact, so there it is not
/// compared.
#[test]
fn a_centre_no_turn_takes_there_differs() {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let eighth = [[0.0, 0.0, 1.0], [r, r, 0.0]];
    let cube = |digits| far_cube(eighth, [100.0, 0.0, 0.0], digits, false);
    let centre = [100.0 * r, 110.0 * r, 5.0];
    // (105, 5) from the axis and 5 up: as far from the origin 3 up from there.
    let nearer = ((11_050.0_f64 + 25.0 - 64.0) / 11_050.0).sqrt() - 1.0;
    let higher = [centre[0] * nearer, centre[1] * nearer, 3.0];
    let of = |digits, by| stated_by(&cube(digits), [centre; 2], by);
    let short = Digits::Decimals(1);
    assert_eq!(of(short, [0.0; 3]), [Outcome::Matches; 2]);
    assert_eq!(of(short, round_z(centre, 5.0)), [Outcome::Matches; 2]);
    assert!(differ(of(short, [5.0, 0.0, 0.0])));
    let why = Why::FewDigits;
    assert_eq!(of(short, higher), [Outcome::NotChecked { why }; 2]);
    assert_eq!(
        of(short, round_z(centre, 10.0)),
        [Outcome::NotChecked { why }; 2]
    );
    assert!(differ(of(short, round_z(centre, 20.0))));
    assert!(differ(of(Digits::All, round_z(centre, 5.0))));
}

/// What bounds the turn does not say which are made. The centre of a cube at (100, 0, 1) under an X axis
/// written (0.7, 0.7, 0) is within the 8.7 mm that half of each last digit allows at the most when it
/// is 8.6 mm round the axis. But X would be (0.644, 0.765, 0) there, and that is written (0.6, 0.8,
/// 0). So it is not compared; 5 mm round, with X at (0.671, 0.742, 0), it matches.
#[test]
fn a_centre_that_no_written_axes_take_there_is_not_compared() {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let eighth = [[0.0, 0.0, 1.0], [r, r, 0.0]];
    let centre = [100.0 * r, 100.0 * r, 1.0];
    let of = |digits, by| {
        let text = far_cube(eighth, [95.0, -5.0, -4.0], digits, false);
        stated_by(&text, [centre; 2], round_z(centre, by))
    };
    let why = Why::FewDigits;
    let short = Digits::Decimals(1);
    assert_eq!(of(short, 0.0), [Outcome::Matches; 2]);
    assert_eq!(of(short, 5.0), [Outcome::Matches; 2]);
    assert_eq!(of(short, 8.6), [Outcome::NotChecked { why }; 2]);
    assert!(differ(of(short, 20.0)));
    assert!(differ(of(Digits::All, 8.6)));
    // The frame it is placed from has no directions of its own in the file: X and Z are the axes.
    let bare = |by| {
        let text = far_cube(eighth, [95.0, -5.0, -4.0], short, false);
        let mut bare = 0;
        let lines = text.lines().map(|line| {
            let whole = line
                .split_once("=AXIS2_PLACEMENT_3D(")
                .and_then(|(id, rest)| {
                    let refs: Vec<&str> = rest.strip_suffix(");")?.split(',').collect();
                    let [name, origin, z, x] = refs[..] else {
                        return None;
                    };
                    let is = |r: &str, v: [f64; 3]| {
                        let written = format!("{r}=DIRECTION('',(");
                        let rest = text.lines().find_map(|l| l.strip_prefix(&written));
                        let read = rest.and_then(|rest| rest.strip_suffix("));"));
                        read.is_some_and(|read| {
                            read.split(',').map(|c| c.parse().ok()).eq(v.map(Some))
                        })
                    };
                    (is(z, [0.0, 0.0, 1.0]) && is(x, [1.0, 0.0, 0.0])).then(|| {
                        bare += 1;
                        format!("{id}=AXIS2_PLACEMENT_3D({name},{origin},$,$);")
                    })
                });
            whole.unwrap_or_else(|| line.to_owned()) + "\n"
        });
        let text: String = lines.collect();
        assert!(bare > 0);
        stated_by(&text, [centre; 2], round_z(centre, by))
    };
    assert_eq!(bare(5.0), [Outcome::Matches; 2]);
    assert_eq!(bare(8.6), [Outcome::NotChecked { why }; 2]);
}

/// Under a power of ten a number is written with a digit more. X written (0.1, 0.995, 0.0001) was no
/// less than 0.09995 along x, by four decimals and by three digits alike, so a centre at 1000 mm that
/// is turned 0.4 mm to the side of less is not compared. The other way X is (0.1004, 0.99495, 0.0001)
/// there, and that is written so with three digits.
#[test]
fn a_centre_does_not_match_across_a_power_of_ten() {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let eighth = [[0.0, 0.0, 1.0], [r, r, 0.0]];
    let corner = [995.0, -5.0, -4.0];
    let text = far_cube(eighth, corner, Digits::Decimals(1), false);
    let as_written = [1000.0 * r, 1000.0 * r, 1.0];
    let why = Why::FewDigits;
    for sign in [1.0, -1.0] {
        let text = text.replace("(0.7,0.7,0.0)", &format!("({:?},0.995,0.0001)", sign * 0.1));
        assert!(text.contains("0.995"));
        let at = |by: f64| {
            // The unit vector along (0.1, 0.995), and what is square to it.
            let long = (0.01_f64 + 0.995 * 0.995).sqrt();
            let (x, y) = (0.1 / long, 0.995 / long);
            let half = 0.5 * by;
            let (s, c) = (
                2.0 * half * (1.0 - half * half).sqrt(),
                1.0 - 2.0 * half * half,
            );
            let to = [
                sign * 1000.0 * (x * c - y * s),
                1000.0 * (y * c + x * s),
                1.0,
            ];
            let by = [to[0] - as_written[0], to[1] - as_written[1], 0.0];
            stated_by(&text, [as_written; 2], by)
        };
        assert_eq!(at(0.0), [Outcome::Matches; 2]);
        assert_eq!(at(0.0004), [Outcome::NotChecked { why }; 2]);
        assert_eq!(at(-0.0004), [Outcome::Matches; 2]);
    }
}

/// An X axis written (0.7, 0.7, 0.0) may be off by 0.087, half of the last place on each axis. For a
/// cube of 10 mm 1000 mm out that is 87 mm, more than the cube is large, so that a centre 20 mm round
/// the axis from it could be the right one says nothing: it is not compared. 200 mm off it differs
/// all the same, and so it does 20 mm further from the axis, where no turn takes it. The centre of
/// the axes as they are written matches. An eighth of a turn about z takes (x, y, z) to
/// ((x - y), (x + y)) / root 2 and z.
#[test]
fn a_centre_that_a_few_digits_leave_open_is_not_compared() {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let eighth = [[0.0, 0.0, 1.0], [r, r, 0.0]];
    let cube = |far| far_cube(eighth, [far, 0.0, 0.0], Digits::Decimals(1), false);
    let far_out = [[1000.0 * r, 1010.0 * r, 5.0]; 2];
    let why = Why::FewDigits;
    let text = cube(1000.0);
    assert_eq!(stated_off(&text, far_out, 0.0), [Outcome::Matches; 2]);
    assert_eq!(
        stated_by(&text, far_out, round_z(far_out[0], 20.0)),
        [Outcome::NotChecked { why }; 2]
    );
    assert!(differ(stated_off(&text, far_out, 200.0)));
    assert!(differ(stated_by(&text, far_out, [20.0 * r, 20.0 * r, 0.0])));
    let at_the_origin = [[0.0, 10.0 * r, 5.0]; 2];
    assert_eq!(
        stated_off(&cube(0.0), at_the_origin, 0.0),
        [Outcome::Matches; 2]
    );
    assert_eq!(
        why.to_string(),
        "the axes of its placements are written with too few digits"
    );
}

/// A wrong centre is no less wrong for the digits. At the part's origin they allow next to nothing:
/// the cube's centre 0.04 mm off differs, as it does with all of them, and one 0.02 mm off matches
/// with either. Far out, one off by twice what they allow differs: 0.35 mm at 1000000 mm. And where
/// they allow more than the cube is large, five decimals at 10000000 mm, the right centre is not
/// compared, and one 300 mm off differs.
#[test]
fn a_wrong_centre_differs_whatever_the_digits() {
    let near_by = [[
        2.562_115_114_600_967_3,
        6.920_570_308_521_82,
        4.532_248_089_451_797,
    ]; 2];
    for digits in [Digits::All, Digits::Decimals(7), Digits::Significant(7)] {
        let text = far_cube(TURN, [0.0; 3], digits, false);
        assert_eq!(stated_off(&text, near_by, 0.02), [Outcome::Matches; 2]);
        assert!(differ(stated_off(&text, near_by, 0.04)));
        assert!(differ(stated_off(&text, near_by, 1.0)));
    }
    let cube = |far, n| far_cube(TURN, [far, 0.0, 0.0], Digits::Decimals(n), false);
    let far_out = [[
        573_140.417_564_101_5,
        740_355.761_031_090_5,
        -351_273.979_875_427_5,
    ]; 2];
    assert!(differ(stated_off(&cube(1e6, 7), far_out, 0.35)));
    let farther = [[
        5_731_381.116_604_984,
        7_403_495.325_178_128,
        -3_512_780.588_987_08,
    ]; 2];
    let why = Why::FewDigits;
    let text = cube(1e7, 5);
    assert_eq!(
        stated_off(&text, farther, 0.0),
        [Outcome::NotChecked { why }; 2]
    );
    assert!(differ(stated_off(&text, farther, 300.0)));
}

/// A notional solids centroid is moved by the digits too, where a part is placed from a point far
/// from its own origin: from (1000000, 0, 0), turned by 1 radian about (1, 2, 3) and written with
/// seven decimals, back to where the part's origin is the assembly's. That takes the notional solid
/// at (10, 10, 10) to (9.6221, 4.8454, 13.5623), and the centroid of it and one that is not moved is
/// 0.03 length units off, past the 0.0001 mm it may be. The digits allow that, and do not say that
/// it is so: it is not compared, with three decimals neither. The one the axes make as they are
/// written matches, and one off by twice what the digits allow differs. The exact values are worked out with 60 digits.
#[test]
fn a_notional_centroid_that_the_digits_leave_open_is_not_compared() {
    for (unit, mm) in [(MM, 1.0), (INCH, 25.4)] {
        let ask = |decimals: usize, [x, y, z]: [f64; 3]| {
            let to = [
                573_137.855_448_986_9,
                -609_006.642_137_393_4,
                548_291.809_608_599_9,
            ];
            let [toward_z, toward_x] = TURN.map(|v| {
                let [a, b, c] = v.map(|x| format!("{x:.decimals$}"));
                format!("({a},{b},{c})")
            });
            let placed = format!(
                "#60=AXIS2_PLACEMENT_3D('',#62,#63,#64);\n#61=AXIS2_PLACEMENT_3D('',#65,$,$);\n\
                 #62=CARTESIAN_POINT('',(1000000.,0.,0.));\n\
                 #63=DIRECTION('',{toward_z});\n\
                 #64=DIRECTION('',{toward_x});\n\
                 #65=CARTESIAN_POINT('',({:?},{:?},{:?}));\n",
                to[0], to[1], to[2]
            );
            let item = format!("CARTESIAN_POINT('centre point',({x:?},{y:?},{z:?}))");
            let text = pair(unit, "0.", &(placed + &stating(ASSEMBLY, 13, &item)));
            let text = replaced(&text, "'',#30,#31)", "'',#60,#61)");
            let text = replaced(&text, "'',(#30),#5)", "'',(#30,#60),#5)");
            stated(&replaced(&text, "'',(#30,#31),#5)", "'',(#30,#31,#61),#5)")).2
        };
        // 10 mm in either unit.
        let exact = [
            9.811_040_918_931_26,
            7.422_718_699_861_236,
            11.781_173_893_782_089,
        ]
        .map(|x| x / mm);
        let why = Why::FewDigits;
        for (decimals, far) in [(7, 0.25), (3, 1e4)] {
            let right = ask(decimals, exact);
            assert_eq!(right, Outcome::NotChecked { why }, "{unit} {decimals}");
            let wrong = ask(decimals, [exact[0] + far, exact[1], exact[2]]);
            let Outcome::Differs {
                found: Value::Point(found),
                ..
            } = wrong
            else {
                panic!("{unit} {decimals}: {wrong:?}");
            };
            // What the axes make of it as they are written is within the limit itself.
            let as_written = ask(decimals, found.map(|x| x / mm));
            assert_eq!(as_written, Outcome::Matches, "{unit} {decimals}");
        }
    }
}

/// How mapped items put the cube of [`through_a_map`] into its part.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Maps {
    /// One, whose target is turned.
    Target,
    /// One, whose map has the turned frame.
    Origin,
    /// One of these within the other: turned twice.
    Twice,
    /// Two beside each other, the second 50 mm further along y.
    Copies,
}

/// A cube of 10 mm with its least corner at x = `far`, which mapped items put into the part turned by
/// [`TURN`], written with `digits`: the outcomes for its centre and its box, both stated `by` from
/// where they are, and the way out from the origin.
fn through_a_map(
    maps: Maps,
    far: f64,
    digits: Digits,
    by: impl Fn([f64; 3]) -> [f64; 3],
) -> [Outcome; 2] {
    let items = if maps == Maps::Copies {
        "#9000,#9100"
    } else {
        "#9000"
    };
    let turn = frame([0.0; 3], TURN[0], TURN[1]).to_affine();
    let write = |v: Vec3| {
        let each = |x: f64| digits.of(x).unwrap_or_else(|| format!("{x:?}"));
        v.to_array().map(each).join(",")
    };
    let (z, x) = (write(turn.z_axis()), write(turn.x_axis()));
    // The mapped item #`id` of representation #`of`, `y` further on.
    let item = |id: u32, of: u32, y: f64| {
        let (to, from) = ("#9005,#9006", "$,$");
        let (to, from) = if maps == Maps::Origin {
            (from, to)
        } else {
            (to, from)
        };
        format!(
            "#{id}=MAPPED_ITEM('',#{},#{});\n#{}=REPRESENTATION_MAP(#{},#{of});\n\
             #{}=AXIS2_PLACEMENT_3D('',#{},{to});\n#{}=AXIS2_PLACEMENT_3D('',#9004,{from});\n\
             #{}=CARTESIAN_POINT('',(0.,{y:?},0.));\n",
            id + 1,
            id + 2,
            id + 1,
            id + 3,
            id + 2,
            id + 7,
            id + 3,
            id + 7,
        )
    };
    let mut data = format!(
        "#9004=CARTESIAN_POINT('',(0.,0.,0.));\n#9005=DIRECTION('',({z}));\n\
         #9006=DIRECTION('',({x}));\n#9008=SHAPE_REPRESENTATION('',(SOLID),CONTEXT);\n\
         #9009=SHAPE_REPRESENTATION('',(#9100),CONTEXT);\n"
    );
    data += &item(9000, if maps == Maps::Twice { 9009 } else { 9008 }, 0.0);
    data += &item(9100, 9008, if maps == Maps::Copies { 50.0 } else { 0.0 });

    let places = match maps {
        Maps::Target => vec![turn],
        Maps::Origin => vec![turn.inverse().unwrap()],
        Maps::Twice => vec![turn * turn],
        Maps::Copies => vec![turn, at([0.0, 50.0, 0.0]).to_affine() * turn],
    };
    let truth: Vec<_> = places
        .iter()
        .map(|map| move |p: [f64; 3]| map.apply(Point3::from_array(p)).to_array())
        .collect();
    put_by_maps([far, 0.0, 0.0], items, &data, &truth, by)
}

/// A cube of 10 mm with its least corner at `least`, which the mapped items `items` of `data` put into
/// the part, where SOLID is the cube and CONTEXT its context: the outcomes for the centre and the box
/// of all copies, where `truth` puts them and `by` from there, and the way out from the origin.
fn put_by_maps(
    least: [f64; 3],
    items: &str,
    data: &str,
    truth: &[impl Fn([f64; 3]) -> [f64; 3]],
    by: impl Fn([f64; 3]) -> [f64; 3],
) -> [Outcome; 2] {
    let cube = block_at(least, [10.0; 3]);
    let part = Part {
        name: "cube",
        bodies: vec![Body::new("cube", &cube)],
        ..Part::default()
    };
    let text = file(&[part], &WriteOptions::default());
    let line = |has: &str| text.lines().find(|l| l.contains(has)).unwrap();
    let id = |line: &str| line.split_once('=').unwrap().0.to_owned();
    let (solid, context) = (
        id(line("=MANIFOLD_SOLID_BREP(")),
        id(line("GEOMETRIC_REPRESENTATION_CONTEXT")),
    );
    let lists = |l: &&str| l.contains("SHAPE_REPRESENTATION(") && l.contains(&solid);
    let list = text.lines().find(lists).unwrap();
    let data = data.replace("SOLID", &solid).replace("CONTEXT", &context);
    let around = |map: &dyn Fn([f64; 3]) -> [f64; 3]| {
        let [x, y, z] = least;
        (0..8)
            .map(|k| {
                let by = [k & 1, k >> 1 & 1, k >> 2].map(|k| 10.0 * f64::from(k));
                map([x + by[0], y + by[1], z + by[2]])
            })
            .collect::<Vec<_>>()
    };
    let box_of = |points: Vec<[f64; 3]>| {
        let end = |of: fn(f64, f64) -> f64| {
            points
                .iter()
                .copied()
                .reduce(|a, b| [0, 1, 2].map(|i| of(a[i], b[i])))
                .unwrap()
        };
        [end(f64::min), end(f64::max)]
    };
    let all: Vec<[f64; 3]> = truth.iter().flat_map(|map| around(map)).collect();
    let centre = [0, 1, 2].map(|i| all.iter().map(|p| p[i]).sum::<f64>() / all.len() as f64);
    let long = centre.iter().map(|x| x * x).sum::<f64>().sqrt();
    let off = by(centre.map(|x| x / long));
    let real = |x: f64| {
        let text = format!("{x:?}");
        let whole = text.strip_suffix(".0").map(|whole| format!("{whole}."));
        whole.unwrap_or(text)
    };
    let point = |p: [f64; 3]| format!("({})", [0, 1, 2].map(|i| real(p[i] + off[i])).join(","));

    let [low, high] = box_of(all);
    let mut ends = [low, high].into_iter();
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let [stated] = points(&ex, "centroid")[..] else {
        panic!("one centre")
    };
    let is_stated = |list: &str| {
        let numbers = list.trim_end_matches([')', ';']).split(',');
        let at: Vec<f64> = numbers.filter_map(|x| x.parse().ok()).collect();
        at.len() == 3 && at.iter().zip(stated).all(|(a, b)| (a - b).abs() < 1e-9)
    };
    let mut centres = 0;
    let lines = text.lines().map(|l| {
        let (head, numbers) = l.split_once(",(").unwrap_or((l, ""));
        if l == list {
            l.replacen(&solid, items, 1)
        } else if l.contains("'bounding box corner point'") {
            format!("{head},{});", point(ends.next().unwrap()))
        } else if l.contains("CARTESIAN_POINT('centre point'") && is_stated(numbers) {
            centres += 1;
            format!("{head},{});", point(centre))
        } else {
            l.to_owned()
        }
    });
    let text = lines.collect::<Vec<_>>().join("\n");
    assert_eq!((centres, ends.next()), (1, None));
    let end = text.rfind("ENDSEC;").unwrap();
    let mut read = open(&format!("{}{data}{}", &text[..end], &text[end..]));

    // The caller's side: each copy is a body of its own, measured where it is.
    let tree = &read.import.read.products;
    assert_eq!(tree.placed.len(), truth.len());
    let first = read.import.built.len();
    let mut own = Vec::new();
    for (k, p) in tree.placed.iter().enumerate() {
        let of = read
            .import
            .built
            .iter()
            .position(|b| b.entity == p.body)
            .unwrap();
        let map = p.world.placed().unwrap();
        let mut m = read.measured[&of];
        let [x, y, z] = m.centroid;
        m.centroid = map.apply(Point3::new(x, y, z)).to_array();
        let [low, high] = box_of(around(&|p| map.apply(Point3::from_array(p)).to_array()))
            .map(|[x, y, z]| Point3::new(x, y, z));
        own.push((first + k, m, Extent3d::spanning(low, high).unwrap()));
        let body = Some(first + k);
        read.parts[p.instance]
            .items
            .push(PartItem { item: p.body, body });
    }
    for (k, m, extent) in own {
        read.measured.insert(k, m);
        read.boxes.insert(k, extent);
    }
    let report = read.compare();
    [Kind::Centre, Kind::BoundingBox].map(|kind| {
        let [(_, only)] = of_kind(&report, kind)[..] else {
            panic!("{kind:?}: {report:#?}")
        };
        only
    })
}

/// What a chain of mapped items puts a point at that is `p` in the innermost: along X `k` times, turned
/// to `outer`, along X 1/`k` times, turned to `inner` about (0, 60, 80).
fn chain_puts(k: f64, [outer, inner]: [[f64; 3]; 2], p: [f64; 3]) -> [f64; 3] {
    let turn = |origin: [f64; 3], z: [f64; 3]| {
        let along = Vec3::new(z[0], z[1], z[2]).normalized().unwrap();
        let x = (Vec3::X - *along * along.x).to_array();
        frame(origin, z, x).to_affine()
    };
    let p = turn([0.0, -60.0, -80.0], inner).apply(Point3::from_array(p));
    let p = turn([0.0; 3], outer).apply(Point3::new(p.x / k, p.y, p.z));
    [k * p.x, p.y, p.z]
}

/// A cube, or two, in mapped items in each other, the outermost and the third of which stretch along X,
/// `k` times and 1/`k` times, and all ways `h` times and 1/`h` times. The outcomes for the centre and
/// the box where the exact directions put them, `by` further along y.
fn between_stretches(k: f64, h: f64, digits: Digits, copies: bool, by: f64) -> [Outcome; 2] {
    let v = (1.0 - 0.04_f64 * 0.04).sqrt();
    let (sin, cos) = (scx_num::fmath::sin(0.03), scx_num::fmath::cos(0.03));
    let exact = [
        [0.04, 0.6 * v, 0.8 * v],
        [0.0, 0.6 * cos + 0.8 * sin, 0.8 * cos - 0.6 * sin],
    ];
    let write = |v: [f64; 3]| {
        v.map(|x| digits.of(x).unwrap_or_else(|| format!("{x:?}")))
            .join(",")
    };
    let mut data = "#9900=AXIS2_PLACEMENT_3D('',#9901,$,$);\n\
         #9901=CARTESIAN_POINT('',(0.,0.,0.));\n#9902=DIRECTION('',(1.,0.,0.));\n\
         #9903=CARTESIAN_POINT('',(0.,-60.,-80.));\n#9904=CARTESIAN_POINT('',(0.,50.,0.));\n"
        .to_owned();
    let stretch = |id: u32, at: u32, k: f64, h: f64| {
        let [k, h] = [k * h, h].map(|x| format!("{x:?}").to_uppercase());
        format!(
            "#{id}=CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM('','',$,$,#{at},{k},$,{h},{h});\n"
        )
    };
    let turned = |id: u32, at: u32, z: [f64; 3]| {
        format!(
            "#{id}=AXIS2_PLACEMENT_3D('',#{at},#{0},#9902);\n#{0}=DIRECTION('',({1}));\n",
            id + 1,
            write(z)
        )
    };
    data += &stretch(9910, 9901, k, h);
    data += &stretch(9912, 9904, k, h);
    data += &turned(9920, 9901, exact[0]);
    data += &stretch(9930, 9901, 1.0 / k, 1.0 / h);
    data += &turned(9940, 9903, exact[1]);
    // Each level lists the next, the last one the cube; the copy shares all but the first.
    for (id, target) in [(9000, 9910), (9100, 9920), (9200, 9930), (9300, 9940)] {
        let next = id + 100;
        let next = if id == 9300 {
            "SOLID".to_owned()
        } else {
            format!("#{next}")
        };
        write!(
            data,
            "#{id}=MAPPED_ITEM('',#{0},#{target});\n#{0}=REPRESENTATION_MAP(#9900,#{1});\n\
             #{1}=SHAPE_REPRESENTATION('',({next}),CONTEXT);\n",
            id + 1,
            id + 2
        )
        .unwrap();
    }
    data += "#9050=MAPPED_ITEM('',#9001,#9912);\n";
    let truth = |y: f64| {
        move |p: [f64; 3]| {
            let [px, py, pz] = chain_puts(k, exact, p);
            [px, py + y, pz]
        }
    };
    let (items, truth) = if copies {
        ("#9000,#9050", vec![truth(0.0), truth(50.0)])
    } else {
        ("#9000", vec![truth(0.0)])
    };
    put_by_maps([-5.0, -5.0, 95.0], items, &data, &truth, |_| [0.0, by, 0.0])
}

/// Mapped items in each other, the outermost and the third of which stretch along X, `k` times and 1/`k`
/// times. As the file has them the two undo each other. The exact directions, which are
/// written so with one decimal, leave a turn between the two, and what is in it is off by 73 mm where
/// `k` is 1000. The right centre and box are not compared, of a body and of two copies; they
/// differed. With all digits they match, and what is 3 mm off differs.
#[test]
fn stretches_that_cancel_leave_open_what_is_turned_between_them() {
    let of = |k, digits, copies, by| between_stretches(k, 1.0, digits, copies, by);
    let why = Why::FewDigits;
    for copies in [false, true] {
        for k in [1.0, 100.0, 1000.0, 10_000.0] {
            let [centre, around] = of(k, Digits::Decimals(1), copies, 0.0);
            assert_eq!(centre, Outcome::NotChecked { why }, "{k} {copies}");
            assert_eq!(around, Outcome::NotChecked { why }, "{k} {copies}");
        }
        // What no digits allow, with nothing stretched.
        assert!(differ(of(1.0, Digits::Decimals(1), copies, 200.0)));
        let all = |by| of(1.0, Digits::All, copies, by);
        assert_eq!(all(0.0), [Outcome::Matches; 2], "{copies}");
        assert!(differ(all(3.0)), "{copies}");
    }
}

/// Two maps may scale all ways alike as well, as much as they undo of each other: by 2^538 the squares of
/// the smaller one's numbers are no numbers any more. The digits leave as much open as before, of a body
/// and of two copies.
#[test]
fn a_stretch_that_is_lost_in_its_square_leaves_as_much_open() {
    let why = Why::FewDigits;
    for h in [0, 500, 531, 537, 538, 550, 600] {
        let h = scx_num::fmath::powi(2.0, h);
        for k in [1.0, 1024.0] {
            for copies in [false, true] {
                let said = between_stretches(k, h, Digits::Decimals(1), copies, 0.0);
                assert_eq!(said, [Outcome::NotChecked { why }; 2], "{h:e} {k} {copies}");
            }
        }
    }
}

/// `by` mm round the z axis from the way out.
fn round_out(by: f64) -> impl Fn([f64; 3]) -> [f64; 3] {
    move |[x, y, _]| {
        let long = (x * x + y * y).sqrt();
        [-by * y / long, by * x / long, 0.0]
    }
}

/// A mapped item turns what it puts into a part as an occurrence does. 1000000 mm from the frame that is
/// rounded, seven decimals move a cube by 0.06 mm and five by 1.4 mm: its right centre and box
/// differed. The centre matches, whichever frame of the map is turned; a box does not say how it was
/// turned, and is not compared where it is over its limit. 1 mm further out no turn takes the centre. With
/// all digits, or near the frame, nothing is left open.
#[test]
fn a_body_far_out_through_a_map_has_the_digits_of_its_place() {
    let why = Why::FewDigits;
    let out = |by: f64| move |way: [f64; 3]| way.map(|x| by * x);
    for maps in [Maps::Target, Maps::Origin] {
        for digits in [
            Digits::Decimals(5),
            Digits::Decimals(7),
            Digits::Significant(6),
        ] {
            let of = |by: &dyn Fn([f64; 3]) -> [f64; 3]| through_a_map(maps, 1e6, digits, by);
            let [centre, around] = of(&out(0.0));
            assert_eq!(centre, Outcome::Matches, "{maps:?}");
            // The limit for a box is more than what seven decimals leave open.
            let seven = matches!(digits, Digits::Decimals(7));
            let open = Outcome::NotChecked { why };
            assert_eq!(around, if seven { Outcome::Matches } else { open });
            assert!(matches!(of(&out(1.0))[0], Outcome::Differs { .. }));
            assert!(differ(of(&round_out(50.0))));
        }
        let seven = through_a_map(maps, 1e6, Digits::Decimals(7), round_out(1.0));
        assert!(differ(seven));
        let all = through_a_map(maps, 1e6, Digits::All, out(0.0));
        assert_eq!(all, [Outcome::Matches; 2]);
        // Within the limit of a box, and past that of a centre.
        let [centre, _] = through_a_map(maps, 1e6, Digits::All, round_out(0.06));
        assert!(matches!(centre, Outcome::Differs { .. }));
        let near = |by| through_a_map(maps, 0.0, Digits::Decimals(5), round_out(by));
        assert_eq!(near(0.0), [Outcome::Matches; 2]);
        assert!(differ(near(0.5)));
    }
}

/// Behind two mapped items, one in the other, and for two copies beside each other, the digits of both
/// places count, and no one turn takes what is there: a right centre is not compared. One that is
/// further off than both allow differs.
#[test]
fn the_digits_of_several_maps_leave_a_centre_open() {
    let why = Why::FewDigits;
    for maps in [Maps::Twice, Maps::Copies] {
        let of = |by| through_a_map(maps, 1e6, Digits::Decimals(5), round_out(by));
        assert_eq!(of(0.0), [Outcome::NotChecked { why }; 2], "{maps:?}");
        assert!(differ(of(100.0)), "{maps:?}");
        let all = through_a_map(maps, 1e6, Digits::All, round_out(0.0));
        assert_eq!(all, [Outcome::Matches; 2], "{maps:?}");
    }
}
