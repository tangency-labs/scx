// Written for solidcorex. Apache-2.0.
//! A PMI validation property is one by its name or by its description, for each of the five
//! readers of one: the counts of a part, the figures of a PMI element, of an annotation and of a
//! view, and the symbols a file only draws. And a small file that has many properties name one
//! long representation asks none of them for more than a bounded walk.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::fmt::Write as _;

use scx_p21::Exchange;
use scx_step::callouts::{self, figures};
use scx_step::pmi::counts::{self, Count};
use scx_step::pmi::{elements, symbols};
use scx_step::{ReadOptions, attributes, composite, validation, views};

/// A part (its shape #13) with a datum #40 on it, a view model #50 that shows the callout #51,
/// a line drawn, and `entities`.
fn file(entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
         #3=DERIVED_UNIT((#4));\n#4=DERIVED_UNIT_ELEMENT(#1,2.);\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('','3D') );\n\
         #12=PRODUCT_DEFINITION('design','',$,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #21=CARTESIAN_POINT('',(0.,0.,0.));\n#25=CARTESIAN_POINT('',(0.,0.,7.));\n\
         #40=DATUM('','',#13,.F.,'A');\n\
         #50=DRAUGHTING_MODEL('m',(#51),#5);\n#51=DRAUGHTING_CALLOUT('c',(#52));\n\
         #52=ANNOTATION_CURVE_OCCURRENCE('',(),#53);\n#53=POLYLINE('',(#21,#25));\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// The property #100 with `name` and `description` (as written) of `#of`, whose representation
/// #101 lists `items`.
fn property(name: &str, description: &str, of: u64, items: &str) -> String {
    format!(
        "#100=PROPERTY_DEFINITION({name},{description},#{of});\n\
         #101=REPRESENTATION('',({items}),#5);\n\
         #102=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);\n"
    )
}

/// How many figures, or symbols, each reader has of a file whose one property has `name` and
/// `description`, in the order of the module's text.
fn read_by_each(name: &str, description: &str) -> [usize; 5] {
    let with = |of, item: &str| {
        file(&(property(name, description, of, "#103") + &format!("#103={item};\n")))
    };
    let opts = ReadOptions::default();
    let part = with(13, "INTEGER_REPRESENTATION_ITEM('number of datums',1)");
    let element = with(
        40,
        "MEASURE_REPRESENTATION_ITEM('affected area',AREA_MEASURE(2.),#3)",
    );
    let line = with(51, "INTEGER_REPRESENTATION_ITEM('number of segments',1)");
    let model = with(50, "INTEGER_REPRESENTATION_ITEM('number of annotations',1)");
    let symbol = with(
        51,
        "DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','SRFAPA')",
    );
    [
        counts::stated(&part).stated.len(),
        elements::stated(&element).stated.len(),
        figures::stated(&line, &opts, &callouts::read(&line, &opts))
            .stated
            .len(),
        views::counts::stated(&model, &opts).stated.len(),
        symbols::drawn(&symbol).symbols.len(),
    ]
}

#[test]
fn every_reader_knows_the_property_by_its_name_or_its_description() {
    let is = "'pmi validation property'";
    for (name, description) in [
        (is, "''"),
        (is, "$"),
        (is, "'of the whole part'"),
        (is, is),
        ("''", is),
        ("$", is),
        // As NIST's `stc_09` has them: named after what is stated.
        ("'number of datums'", is),
        ("'PMI Validation Property'", "''"),
        ("'  pmi validation property '", "''"),
        ("'area of #40'", "' PMI VALIDATION PROPERTY  '"),
    ] {
        assert_eq!(
            read_by_each(name, description),
            [1; 5],
            "{name} {description}"
        );
    }
}

#[test]
fn no_reader_takes_another_property() {
    for (name, description) in [
        ("''", "''"),
        ("$", "$"),
        ("'number of datums'", "'number of datums'"),
        ("'geometric validation property'", "''"),
        (
            "'user defined attribute'",
            "'geometric validation property'",
        ),
        (
            "'pmi validation property of #13'",
            "'a pmi validation property'",
        ),
        ("'pmi  validation property'", "'pmivalidationproperty'"),
        // No text.
        ("1", "2."),
        ("#13", "('pmi validation property')"),
    ] {
        assert_eq!(
            read_by_each(name, description),
            [0; 5],
            "{name} {description}"
        );
    }
}

/// A note is a note, also with this description: its text is not drawn as well.
#[test]
fn a_note_described_as_a_check_draws_no_symbol() {
    let item = "#103=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','SRFAPA');\n";
    let note = property("'semantic text'", "'pmi validation property'", 51, "#103");
    assert_eq!(symbols::drawn(&file(&(note + item))).symbols, []);
}

#[test]
fn a_count_is_judged_the_same_by_name_and_by_description() {
    let is = "'pmi validation property'";
    // the datum of the file has no feature, so none is read
    for n in [0, 4] {
        let [by_name, by_description] = [(is, "''"), ("'datums of the part'", is)].map(|(a, b)| {
            let item = format!("#103=INTEGER_REPRESENTATION_ITEM('number of datums',{n});\n");
            let ex = file(&(property(a, b, 13, "#103") + &item));
            let read = scx_step::pmi::read(&ex);
            let stated: Vec<_> = counts::stated(&ex)
                .stated
                .iter()
                .map(|s| (s.shape, s.count, s.value))
                .collect();
            assert_eq!(stated, [(13, Count::Datums, n)]);
            let checked = counts::check(&ex, &read);
            assert_eq!(checked.left_out, []);
            checked.mismatches
        });
        assert_eq!(by_name, by_description);
        assert_eq!(by_name.len(), usize::from(n != 0), "{by_name:?}");
    }
}

/// What a property is of decides which reader has it, however it is told.
#[test]
fn a_part_s_property_is_the_counts_and_an_element_s_the_figures() {
    let items = "#103=INTEGER_REPRESENTATION_ITEM('number of datums',1);\n\
                 #104=MEASURE_REPRESENTATION_ITEM('affected area',AREA_MEASURE(2.),#3);\n";
    for (name, description) in [
        ("'pmi validation property'", "''"),
        ("'x'", "'pmi validation property'"),
    ] {
        let of = |id| file(&(property(name, description, id, "#103,#104") + items));
        let both = |ex: &Exchange| {
            (
                counts::stated(ex).stated.len(),
                elements::stated(ex).stated.len(),
            )
        };
        assert_eq!(both(&of(13)), (1, 0));
        assert_eq!(both(&of(40)), (0, 1));
        // Of nothing in the file.
        assert_eq!(both(&of(999)), (0, 0));
    }
}

/// An element's properties are merged, the first figure of a name kept, in the order of the ids
/// of the links that give the elements' first properties, whatever other elements' properties stand between.
#[test]
fn an_element_s_properties_are_merged_in_link_order() {
    let mut s = String::from("#41=DATUM('','',#13,.F.,'B');\n");
    let area =
        |v: f64| format!("MEASURE_REPRESENTATION_ITEM('affected area',AREA_MEASURE({v:?}),#3)");
    let length = |v: f64| {
        format!("MEASURE_REPRESENTATION_ITEM('affected curve length',LENGTH_MEASURE({v:?}),#1)")
    };
    let datums = |v: &str| format!("DESCRIPTIVE_REPRESENTATION_ITEM('datum references','{v}')");
    for (k, (of, item)) in [
        (41, area(5.0)),
        (40, length(3.0)),
        (41, datums("A,B")),
        (40, area(2.0)),
        (41, area(6.0)),
        (40, length(4.0)),
        (41, datums("C")),
    ]
    .into_iter()
    .enumerate()
    {
        let id = 200 + 10 * k;
        writeln!(
            s,
            "#{id}=PROPERTY_DEFINITION('p{k}','pmi validation property',#{of});\n\
             #{}=REPRESENTATION('',(#{}),#5);\n#{}={item};\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{});",
            id + 1,
            id + 2,
            id + 2,
            id + 3,
            id + 1
        )
        .unwrap();
    }
    let got = elements::stated(&file(&s));
    let want = [
        elements::Stated {
            entity: 41,
            area: Some(5.0),
            length: None,
            datum_references: Some("A,B".into()),
        },
        elements::Stated {
            entity: 40,
            area: Some(2.0),
            length: Some(3.0),
            datum_references: None,
        },
    ];
    assert_eq!((&got.stated[..], &got.left_out[..]), (&want[..], &[][..]));
}

/// `m` properties of the part and `m` of as many datums that all name one representation of `n`
/// items, then a small one of each.
fn shared(m: usize, n: usize) -> Exchange {
    let mut s = format!(
        "#90=REPRESENTATION('',({}),#5);\n\
         #91=INTEGER_REPRESENTATION_ITEM('number of datums',1);\n\
         #92=REPRESENTATION('',({}),#5);\n\
         #93=MEASURE_REPRESENTATION_ITEM('affected area',AREA_MEASURE(2.),#3);\n\
         #94=REPRESENTATION('',(#91),#5);\n#95=REPRESENTATION('',(#93),#5);\n",
        vec!["#91"; n].join(","),
        vec!["#93"; n].join(","),
    );
    for k in 0..=m {
        let id = 1000 + 5 * k;
        let (counts, areas) = if k < m { (90, 92) } else { (94, 95) };
        writeln!(
            s,
            "#{id}=PROPERTY_DEFINITION('pmi validation property','',#13);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{counts});\n\
             #{}=DATUM('','',#13,.F.,'A');\n\
             #{}=PROPERTY_DEFINITION('pmi validation property','',#{});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#{areas});",
            id + 1,
            id + 2,
            id + 3,
            id + 2,
            id + 4,
            id + 3
        )
        .unwrap();
    }
    file(&s)
}

/// A million items are gone through in all; a property that would pass that is said to be left
/// out, and a smaller one after it still read.
#[test]
fn properties_that_share_one_representation_are_read_to_a_limit() {
    let part = |k: u64| 1000 + 5 * k;
    let datum = |k: u64| 1003 + 5 * k;
    let ex = shared(1200, 1000);
    let (counts, areas) = (counts::stated(&ex), elements::stated(&ex));
    assert_eq!((counts.stated.len(), areas.stated.len()), (1_000_000, 1000));
    // Nothing is left for the small ones either.
    assert_eq!(counts.left_out, (1000..=1200).map(part).collect::<Vec<_>>());
    assert_eq!(areas.left_out, (1000..=1200).map(datum).collect::<Vec<_>>());
    let ex = shared(1200, 999);
    // 1001 properties of 999 items are 999,999, and the last has one.
    let (counts, areas) = (counts::stated(&ex), elements::stated(&ex));
    assert_eq!((counts.stated.len(), areas.stated.len()), (1_000_000, 1002));
    assert_eq!(counts.left_out, (1001..1200).map(part).collect::<Vec<_>>());
    assert_eq!(areas.left_out, (1001..1200).map(datum).collect::<Vec<_>>());
}

/// A wrong count past the limit is no mismatch, and the check says that it did not compare it: an
/// empty list of mismatches alone would read as a file that agrees.
#[test]
fn a_check_that_is_not_whole_says_so() {
    // The file has one datum, which has no feature and is not read: `0` agrees, and `7` does not.
    let of = |n: usize| {
        let items = vec!["#103"; n].join(",");
        let s = property("'pmi validation property'", "''", 13, &items)
            + "#103=INTEGER_REPRESENTATION_ITEM('number of datums',0);\n\
               #110=PROPERTY_DEFINITION('pmi validation property','',#13);\n\
               #111=REPRESENTATION('',(#113),#5);\n\
               #112=PROPERTY_DEFINITION_REPRESENTATION(#110,#111);\n\
               #113=INTEGER_REPRESENTATION_ITEM('number of datums',7);\n";
        let ex = file(&s);
        counts::check(&ex, &scx_step::pmi::read(&ex))
    };
    let whole = of(999_999);
    assert_eq!((whole.mismatches.len(), whole.left_out), (1, vec![]));
    let part = of(1_000_000);
    assert_eq!((part.mismatches, part.left_out), (vec![], vec![110]));
    // The large one is what is left out where it does not fit itself.
    let part = of(1_000_001);
    assert_eq!((part.mismatches.len(), part.left_out), (1, vec![100]));
}

/// The annotations' and the views' figures have the same limit, and the points of a camera check
/// one of their own.
#[test]
fn the_drawn_figures_say_what_is_left_out_too() {
    let opts = ReadOptions::default();
    let is = "'pmi validation property'";
    for n in [1_000_000, 1_000_001] {
        let items = vec!["#103"; n].join(",");
        let left = if n > 1_000_000 { vec![100] } else { vec![] };
        let item = "#103=CARTESIAN_POINT('',(0.,0.,0.));\n";
        let ex = file(&(property(is, "''", 51, &items) + item));
        let read = figures::stated(&ex, &opts, &callouts::read(&ex, &opts));
        assert_eq!(read.left_out, left, "{n}");
        let ex = file(&(property(is, "''", 50, &items) + item));
        assert_eq!(views::counts::stated(&ex, &opts).left_out, left, "{n}");
    }
    for n in [500_000, 500_001] {
        let points = vec!["(0.,0.,0.)"; n].join(",");
        let list = |id: u64, name: &str| {
            format!("#{id}=COORDINATES_LIST('saved view {name} coordinates',{n},({points}));\n")
        };
        let ex = file(
            &(property(is, "''", 50, "#103,#104,#105")
                + &list(103, "world")
                + &list(104, "camera")
                + "#105=INTEGER_REPRESENTATION_ITEM('number of annotations',1);\n"),
        );
        let read = views::counts::stated(&ex, &opts);
        // What does fit is read all the same.
        let (figures, left) = if n > 500_000 {
            (1, vec![100])
        } else {
            (2, vec![])
        };
        assert_eq!((read.stated.len(), read.left_out), (figures, left), "{n}");
    }
}

/// A property whose texts are a mebibyte of spaces and of no kind, that 20,000 links name, is
/// looked at once by each reader: 20 GiB otherwise.
#[test]
fn a_shared_property_of_long_texts_is_looked_at_once() {
    let spaces = " ".repeat(1 << 20);
    let mut links = String::new();
    for id in 1000..21_000 {
        writeln!(
            links,
            "#{id}=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);"
        )
        .unwrap();
    }
    let opts = ReadOptions::default();
    for of in [13, 40, 50, 51] {
        let ex = file(&(property("'x'", &format!("'x{spaces}'"), of, "") + &links));
        assert_eq!(counts::stated(&ex).stated, []);
        assert_eq!(elements::stated(&ex).stated, []);
        let drawn = callouts::read(&ex, &opts);
        assert_eq!(figures::stated(&ex, &opts, &drawn).stated, []);
        assert_eq!(views::counts::stated(&ex, &opts).stated, []);
        let composites = composite::read(&ex, &opts);
        let none = composite::validation::Areas::new();
        assert_eq!(composite::validation::compare(&ex, &composites, &none), []);
        assert_eq!(validation::read(&ex), []);
        let limits = attributes::Limits::default();
        assert_eq!(attributes::read(&ex, &limits).attributes, []);
    }
}

/// A file as large as real ones, each property with its own representation, is read whole.
#[test]
fn many_properties_of_their_own_are_all_read() {
    let ex = shared(20_000, 3);
    let (counts, areas) = (counts::stated(&ex), elements::stated(&ex));
    assert_eq!((counts.stated.len(), areas.stated.len()), (60_001, 20_001));
    assert_eq!((counts.left_out, areas.left_out), (vec![], vec![]));
}
