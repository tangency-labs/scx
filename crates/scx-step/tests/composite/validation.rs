// Written for solidcorex. Apache-2.0.
//! The counts and sums a file states, against what is read of it.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_mass::RelAccuracy;
use scx_step::composite::validation::{Answer, Areas, On, Outcome, Quantity, Why, areas, compare};
use scx_step::{ReadOptions, build_body};

use super::file::{FOUR, Plate, plate};

/// States `items` of `of` in one property, as the practice's section 4 allows.
fn state(p: &mut Plate, of: u64, items: &[String]) {
    let f = &mut p.file;
    let ids: Vec<String> = items.iter().map(|i| format!("#{}", f.add(i))).collect();
    let rep = f.add(format!("REPRESENTATION('',({}),#4)", ids.join(",")));
    f.property("composite validation property", of, rep);
}

fn count(name: &str, n: &str) -> String {
    format!("INTEGER_REPRESENTATION_ITEM('{name}',{n})")
}

fn measured(p: &Plate) -> Areas {
    let doc = Document::default();
    areas(
        &p.file.exchange(),
        &p.file.composites(),
        &ReadOptions::default(),
        RelAccuracy::new(1e-6).unwrap(),
        &mut PlainCx::new().cx(&doc),
    )
}

fn answers(p: &Plate, areas: &Areas) -> Vec<Answer> {
    compare(&p.file.exchange(), &p.file.composites(), areas)
}

#[test]
fn a_ply_lost_differs() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let part = p.part;
    // One as Part 21 has it, one as older files do.
    state(&mut p, part, &[count("number of plies", "5.")]);
    state(&mut p, part, &[count("number of sequences", "4")]);
    let a = answers(&p, &Areas::new());
    assert_eq!((a[0].on, a[0].quantity), (On::Part(part), Quantity::Plies));
    let (stated, found) = (5.0, 4.0);
    assert_eq!(a[0].outcome, Outcome::Differs { stated, found });
    assert_eq!(
        a[0].to_string(),
        format!("part #{part}: its number of plies is stated as 5, found 4")
    );
    assert_eq!(a[1].outcome, Outcome::Matches);
}

#[test]
fn every_count_of_the_practice_and_the_area() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let (part, table, sequence, ply) = (p.part, p.table, p.sequences[1], p.plies[0]);
    // 80,000 mm² in square centimetres.
    let cm = p
        .file
        .add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))");
    let square = p.file.add(format!("DERIVED_UNIT_ELEMENT(#{cm},2.)"));
    let cm2 = p
        .file
        .add(format!("(AREA_UNIT()DERIVED_UNIT((#{square})))"));
    let area = |v: &str| {
        format!("MEASURE_REPRESENTATION_ITEM('total ply surface area',AREA_MEASURE({v}),#{cm2})")
    };
    let counts = [
        ("number of sequences", "4."),
        ("number of plies", "4."),
        ("number of cores", "0."),
        ("number of materials", "1."),
        ("number of orientations", "4."),
    ]
    .map(|(q, n)| count(q, n));
    let mut whole = counts.to_vec();
    whole.extend([
        count("number of tables", "1."),
        count("number of rosettes", "1."),
        area("800."),
    ]);
    state(&mut p, part, &whole);
    let mut of_table = counts.to_vec();
    of_table.push(area("800."));
    state(&mut p, table, &of_table);
    state(&mut p, sequence, &[count("number of plies", "1.")]);
    state(&mut p, ply, &[count("number of ply pieces per ply", "0.")]);
    let a = answers(&p, &measured(&p));
    assert_eq!(a.len(), 8 + 6 + 1 + 1);
    for a in &a {
        assert_eq!(a.outcome, Outcome::Matches, "{a}");
    }
    let on: Vec<_> = [a[0].on, a[8].on, a[14].on, a[15].on].to_vec();
    assert_eq!(
        on,
        [
            On::Part(part),
            On::Table(table),
            On::Sequence(sequence),
            On::Ply(ply)
        ]
    );
    // Another area, and one nobody measured.
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    state(
        &mut p,
        part,
        &["MEASURE_REPRESENTATION_ITEM('total ply surface area',AREA_MEASURE(60000.),#1)".into()],
    );
    let why = Why::Unreadable;
    let a = answers(&p, &measured(&p));
    assert_eq!(a[0].outcome, Outcome::NotChecked { why });
    let why = Why::Unmeasured { ply: p.plies[0] };
    let a = answers(&p, &Areas::new());
    assert_eq!(a[0].outcome, Outcome::NotChecked { why });
}

#[test]
fn what_is_not_compared_says_so() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let (part, sequence, formation) = (p.part, p.sequences[0], p.formation);
    state(
        &mut p,
        part,
        &["CARTESIAN_POINT('centre point of all contours',(0.,0.,0.))".into()],
    );
    // A sequence has no tables, and a formation nothing at all.
    state(&mut p, sequence, &[count("number of tables", "1.")]);
    state(&mut p, formation, &[count("number of plies", "4.")]);
    state(&mut p, part, &[count("number of plies", "'four'")]);
    let why: Vec<_> = answers(&p, &Areas::new())
        .iter()
        .map(|a| a.outcome)
        .collect();
    let not = |why| Outcome::NotChecked { why };
    assert_eq!(
        why,
        [
            not(Why::Unsupported),
            not(Why::Unsupported),
            not(Why::NotRead),
            not(Why::Unreadable)
        ]
    );
}

/// A laid shape with a body that does not read, or a sheet a face of which does not build, has
/// no area: that of the rest is not the ply's.
#[test]
fn a_part_of_a_shape_has_no_area() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
    f.uses(p.table, s);
    let mut ply = |more: fn(&mut super::file::File) -> String, faces: bool| {
        let (_, d) = f.product("ply", "ply");
        f.uses(s, d);
        let mut model = f.sheet([10.0, 10.0], 1.0);
        // The records before a sheet's model are its shell and its face.
        let face = model - 2;
        let more = more(f);
        let items = if faces {
            let shell = f.add(format!("OPEN_SHELL('',(#{face}{more}))"));
            model = f.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
            format!("#{model}")
        } else {
            format!("#{model}{more}")
        };
        let rep = f.add(format!("SHAPE_REPRESENTATION('',({items}),#4)"));
        f.aspect(d, "laid ply shape", rep);
        d
    };
    let whole = ply(|_| String::new(), false);
    let lost = ply(
        |f| format!(",#{}", f.add("SHELL_BASED_SURFACE_MODEL('',(#999999))")),
        false,
    );
    let two = ply(|f| format!(",#{}", f.sheet([10.0, 10.0], 5.0) - 2), true);
    let refused = ply(
        |f| {
            let face = f.sheet([10.0, 10.0], 5.0) - 2;
            let bound = face - 7;
            let plane = f.add("ORIENTED_SURFACE('',.T.)");
            format!(
                ",#{}",
                f.add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
            )
        },
        true,
    );
    let doc = Document::default();
    let (ex, c) = (p.file.exchange(), p.file.composites());
    let opts = ReadOptions::default().keeping_refused_as_surfaces();
    let accuracy = RelAccuracy::new(1e-6).unwrap();
    let areas = areas(&ex, &c, &opts, accuracy, &mut PlainCx::new().cx(&doc));
    let sheet = c.plies.iter().find(|p| p.definition == refused).unwrap();
    let body = &sheet.shapes[0].bodies[0];
    let built = build_body(&ex, body, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(built.surfaces.unwrap().left_out.len(), 1);
    let near = |d: u64, a: f64| areas.get(&d).is_some_and(|x| (x - a).abs() < 1e-3);
    assert!(near(whole, 100.0) && near(two, 200.0), "{areas:?}");
    assert_eq!((areas.get(&lost), areas.get(&refused)), (None, None));
}

/// A ply's thickness from a property that only its description calls a check is read, as it was
/// before descriptions counted: only the name takes a property from the ply's values.
#[test]
fn a_thickness_described_as_a_check_is_still_the_plys() {
    for (name, description, thickness) in [
        ("thickness", "", Some(0.25)),
        ("thickness", "geometric validation property", Some(0.25)),
        ("geometric validation property", "", None),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
        let f = &mut p.file;
        let (_, ply) = f.product("P5", "ply");
        f.uses(p.sequences[3], ply);
        let m = f.add("MEASURE_REPRESENTATION_ITEM('thickness',LENGTH_MEASURE(0.25),#1)");
        let rep = f.add(format!("REPRESENTATION('thickness',(#{m}),#4)"));
        let property = f.add(format!(
            "PROPERTY_DEFINITION('{name}','{description}',#{ply})"
        ));
        f.add(format!(
            "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{rep})"
        ));
        let c = f.composites();
        let read = c.plies.iter().find(|p| p.definition == ply).unwrap();
        assert_eq!(read.thickness, thickness, "{name:?} {description:?}");
    }
}

/// A composite check is one by its description too, where its name is of no kind, and written with
/// underscores as the practice's other names; one that its name makes another kind's is none.
#[test]
fn a_check_is_known_by_name_or_description() {
    for (name, description, known) in [
        ("composite validation property", "", true),
        ("Composite_Validation_Property", "", true),
        ("plies of the plate", "composite validation property", true),
        ("", " Composite_Validation_Property ", true),
        (
            "composite validation property",
            "geometric validation property",
            true,
        ),
        (
            "geometric validation property",
            "composite validation property",
            false,
        ),
        (
            "plies of the plate",
            "a composite validation property",
            false,
        ),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
        let part = p.part;
        let item = p.file.add(count("number of plies", "5."));
        let rep = p.file.add(format!("REPRESENTATION('',(#{item}),#4)"));
        let property = p.file.add(format!(
            "PROPERTY_DEFINITION('{name}','{description}',#{part})"
        ));
        p.file.add(format!(
            "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{rep})"
        ));
        let got: Vec<_> = answers(&p, &Areas::new())
            .iter()
            .map(|a| (a.on, a.outcome))
            .collect();
        let (stated, found) = (5.0, 4.0);
        let want = [(On::Part(part), Outcome::Differs { stated, found })];
        assert_eq!(got, want[..usize::from(known)], "{name:?} {description:?}");
    }
}
