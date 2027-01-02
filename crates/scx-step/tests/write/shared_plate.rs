// Written for solidcorex. Apache-2.0.
//! #935: moving a use changes one path. Editing its plate changes both.

use super::*;
use scx_local::{Motion, move_faces};
use scx_num::math::Affine;
use scx_p21::protocol::{Ap242Edition, Protocol, of_exchange};
use scx_step::ProductTree;
use scx_step::pmi::{Compartment, Datum, DatumRef, Item, On, Pmi, ToleranceKind, Zone, on_bodies};
use scx_step::write::OccurrenceStyle;
use scx_surface::Surface;
use scx_testkit::bodies::made::{Hole, plate};

fn save(parts: &[Part<'_>], root: usize, edition: Ap242Edition) -> String {
    save_with_styles(parts, root, edition, [])
}

fn save_with_styles(
    parts: &[Part<'_>],
    root: usize,
    edition: Ap242Edition,
    styles: impl IntoIterator<Item = OccurrenceStyle>,
) -> String {
    let options = WriteOptions::default()
        .in_edition(edition)
        .with_occurrence_styles(styles);
    let file = run(|cx| write(parts, root, &options, cx)).unwrap();
    assert_eq!(file.edition, edition);
    assert_eq!(file.omitted, []);
    file.into_parts().0.text
}

fn input(edition: Ap242Edition, marks: impl FnOnce(&Brep) -> Pmi<On>) -> String {
    let hole = Hole {
        centre: [15.0, 10.0],
        radius: 4.0,
    };
    let body = plate(&at([0.0; 3]), [30.0, 20.0], mm(5.0), &[hole], &doc())
        .unwrap()
        .body;
    let child = |name, x| Child {
        name,
        ..Child::new(1, at([x, 0.0, 0.0]))
    };
    let parts = [
        Part {
            name: "Pair",
            // Write the second use first so that taking the second record would move A.
            children: vec![child("B", 80.0), child("A", 20.0)],
            ..Part::default()
        },
        Part {
            name: "Plate",
            bodies: vec![Body::new("Plate", &body)],
            pmi: marks(&body),
            ..Part::default()
        },
    ];
    save(&parts, 0, edition)
}

/// Check the file's two declarations independently of the writer's choice of edition.
fn check_edition(ex: &Exchange, edition: Ap242Edition) {
    let (version, year) = match edition {
        Ap242Edition::First => (1, 2014),
        Ap242Edition::Second => (3, 2020),
        Ap242Edition::Third => (4, 2022),
        Ap242Edition::Fourth => (7, 2025),
    };
    let schema = format!(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 {version} 1 4 }}"
    );
    assert_eq!(ex.header.schemas(), [schema]);
    let years: Vec<_> = ex
        .instances()
        .filter(|(_, e)| e.name() == "APPLICATION_PROTOCOL_DEFINITION")
        .map(|(_, e)| e.params()[2].as_i64())
        .collect();
    assert_eq!(years, [Some(year)]);
    let declared = of_exchange(ex);
    assert_eq!(declared.protocol, Protocol::Ap242(Some(edition)));
    assert_eq!(declared.doubt, None);
}

/// Check each path from the assembly to the one built body. Only the typed tree and
/// geometry leave this function, never the Part 21 text or its exchange.
fn checked(
    text: String,
    edition: Ap242Edition,
    expected: [(&str, f64, f64); 2],
    volume: f64,
) -> (ProductTree, Brep, FaceId) {
    checked_plate(read_back(&text), edition, expected, volume)
}

fn checked_plate(
    (ex, imp): (Exchange, Import),
    edition: Ap242Edition,
    expected: [(&str, f64, f64); 2],
    volume: f64,
) -> (ProductTree, Brep, FaceId) {
    check_edition(&ex, edition);
    let report = &imp.read.report;
    assert!(report.warnings.is_empty(), "{:?}", report.warnings);
    assert!(report.raised.is_empty(), "{:?}", report.raised);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let built = imp.built.into_iter().next().unwrap();
    assert!(built.findings.is_clean(), "{:?}", built.findings);
    assert!(built.notes.is_empty(), "{:?}", built.notes);
    assert_eq!(solids(&ex), [built.entity]);
    let tree = imp.read.products;
    assert_eq!(tree.parts.len(), 2);
    assert_eq!(tree.instances.len(), 3);
    assert_eq!(tree.placed.len(), 2);
    let root = tree
        .instances
        .iter()
        .position(|i| i.parent.is_none())
        .unwrap();
    let assembly = &tree.parts[tree.instances[root].part];
    assert_eq!(assembly.name, "Pair");
    let plate = tree.parts.iter().position(|p| p.name == "Plate").unwrap();
    let (wall, bore) = {
        let mut walls = built.body.faces().filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f.id(), c)),
            _ => None,
        });
        let only = walls.next().unwrap();
        assert!(walls.next().is_none());
        only
    };
    close(bore.frame().origin().x, 15.0, 1e-12);
    close(bore.frame().origin().y, 10.0, 1e-12);
    for (name, x, diameter) in expected {
        let placed = tree
            .placed
            .iter()
            .find(|p| {
                tree.instances[p.instance]
                    .by
                    .as_ref()
                    .is_some_and(|u| u.name == name)
            })
            .unwrap_or_else(|| panic!("missing Pair/{name}"));
        let child = &tree.instances[placed.instance];
        assert_eq!(child.parent, Some(root), "{name}");
        assert_eq!(child.part, plate, "{name}");
        let usage = get(&ex, child.by.as_ref().unwrap().entity);
        assert_eq!(usage.name(), "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        assert_eq!(usage.params()[1].as_str(), Some(name));
        assert_eq!(rid(&usage.params()[3]), assembly.definition);
        assert_eq!(rid(&usage.params()[4]), tree.parts[plate].definition);
        assert_eq!(tree.shapes[placed.shape].part, plate);
        assert_eq!(placed.body, built.entity, "{name}");
        assert_eq!(child.world, placed.world, "{name}");
        assert_eq!(
            *placed.world.placed().unwrap(),
            Affine::translation(Vec3::new(x, 0.0, 0.0)),
            "{name}"
        );
        close(2.0 * bore.radius().mm(), diameter, 1e-12);
    }
    close(measure(&built.body).0, volume, 1e-9);
    (tree, built.body, wall)
}

/// The two-level assembly as writer input, retaining each use's part index.
fn parts<'a>(tree: &'a ProductTree, body: &'a Brep) -> (Vec<Part<'a>>, usize) {
    let mut parts: Vec<_> = tree
        .parts
        .iter()
        .map(|p| Part {
            name: &p.name,
            ..Part::default()
        })
        .collect();
    let root = tree
        .instances
        .iter()
        .find(|i| i.parent.is_none())
        .unwrap()
        .part;
    let owner = tree.parts.iter().position(|p| p.name == "Plate").unwrap();
    parts[owner]
        .bodies
        .push(Body::new(&tree.parts[owner].name, body));
    for placed in &tree.placed {
        let child = &tree.instances[placed.instance];
        let a = child.world.placed().unwrap();
        let placement = Frame::from_axes(a.apply(Point3::ORIGIN), a.x_axis(), a.z_axis()).unwrap();
        parts[root].children.push(Child {
            name: &child.by.as_ref().unwrap().name,
            ..Child::new(child.part, placement)
        });
    }
    (parts, root)
}

fn move_second(assembly: &mut Part<'_>) {
    let second = assembly
        .children
        .iter_mut()
        .find(|c| c.name == "B")
        .unwrap();
    let shift = Affine::translation(Vec3::new(5.0, 0.0, 0.0));
    second.placement = second.placement.transformed(&shift).unwrap().0;
}

fn move_one_use_then_widen_the_shared_bore(edition: Ap242Edition) {
    check_edits(edition, &[edition]);
}

fn edited_plate(edition: Ap242Edition) -> (ProductTree, Brep) {
    let original = 3000.0 - 80.0 * PI;
    let text = input(edition, |_| Pmi::default());
    let ex = parse(&text).unwrap().exchange;
    let uses: Vec<_> = ex
        .instances()
        .filter(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
        .map(|(_, e)| e.params()[1].as_str())
        .collect();
    assert_eq!(uses, [Some("B"), Some("A")], "the file's own order");
    let (tree, body, _) = checked(
        text,
        edition,
        [("A", 20.0, 8.0), ("B", 80.0, 8.0)],
        original,
    );
    let (mut pair, root) = parts(&tree, &body);
    move_second(&mut pair[root]);

    let (tree, body, wall) = checked(
        save(&pair, root, edition),
        edition,
        [("A", 20.0, 8.0), ("B", 85.0, 8.0)],
        original,
    );
    // The outward normal of the material points into the hole.
    let wider = run(|cx| move_faces(&body, &[wall], Motion::Offset(mm(-0.05)), cx)).unwrap();
    let found = run(|cx| scx_check::check(&wider.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    (tree, wider.body)
}

fn check_edits(edition: Ap242Edition, targets: &[Ap242Edition]) {
    let (tree, body) = edited_plate(edition);
    let (pair, root) = parts(&tree, &body);
    // Write each target from the edited source, never from a previous export.
    for &target in targets {
        eprintln!("AP242 E{} to E{}", edition.number(), target.number());
        checked(
            save(&pair, root, target),
            target,
            [("A", 20.0, 8.1), ("B", 85.0, 8.1)],
            3000.0 - 82.0125 * PI,
        );
    }
}

#[test]
fn both_edits_survive_each_change_of_edition() {
    use Ap242Edition::{First, Fourth, Second, Third};

    check_edits(First, &[Second, Third, Fourth]);
    check_edits(Second, &[First, Third, Fourth]);
    check_edits(Third, &[First, Second, Fourth]);
    check_edits(Fourth, &[First, Second, Third]);
}

#[test]
fn move_one_use_then_widen_the_shared_bore_in_e1() {
    move_one_use_then_widen_the_shared_bore(Ap242Edition::First);
}

#[test]
fn move_one_use_then_widen_the_shared_bore_in_e2() {
    move_one_use_then_widen_the_shared_bore(Ap242Edition::Second);
}

#[test]
fn move_one_use_then_widen_the_shared_bore_in_e3() {
    move_one_use_then_widen_the_shared_bore(Ap242Edition::Third);
}

#[test]
fn move_one_use_then_widen_the_shared_bore_in_e4() {
    move_one_use_then_widen_the_shared_bore(Ap242Edition::Fourth);
}

/// Only the first write starts from the edit. The next nine use the preceding read.
/// Edition, placements, sharing and the two entity counts must match exactly.
/// `checked_plate` allows 1e-12 relative error in the bore centre coordinates and
/// diameter and 1e-9 in the volume, always from the original expected values.
fn check_ten_cycles(edition: Ap242Edition) {
    let expected = [("A", 20.0, 8.1), ("B", 85.0, 8.1)];
    let volume = 3000.0 - 82.0125 * PI;
    let (mut tree, mut body) = edited_plate(edition);
    let mut entities_at_two = None;
    for cycle in 1..=10 {
        let _context = ShowOnFailure(format!("AP242 E{} cycle {cycle}", edition.number()));
        let text = {
            let (pair, root) = parts(&tree, &body);
            save(&pair, root, edition)
        };
        let (ex, imp) = read_back(&text);
        let entities = ex.len();
        (tree, body, _) = checked_plate((ex, imp), edition, expected, volume);

        // Cycle two is the first export of a reread plate. Count every DATA instance.
        match cycle {
            2 => entities_at_two = Some(entities),
            10 => assert_eq!(
                entities,
                entities_at_two.unwrap(),
                "entity count vs cycle 2"
            ),
            _ => {}
        }
    }
}

#[test]
fn the_edited_plate_stays_shared_through_ten_e1_cycles() {
    check_ten_cycles(Ap242Edition::First);
}

#[test]
fn the_edited_plate_stays_shared_through_ten_e2_cycles() {
    check_ten_cycles(Ap242Edition::Second);
}

#[test]
fn the_edited_plate_stays_shared_through_ten_e3_cycles() {
    check_ten_cycles(Ap242Edition::Third);
}

#[test]
fn the_edited_plate_stays_shared_through_ten_e4_cycles() {
    check_ten_cycles(Ap242Edition::Fourth);
}

/// The same three datum features in both files. Only the bore's position frame changes.
fn with_position(order: [&str; 3]) -> String {
    input(Ap242Edition::Third, |body| {
        let datums = [("A", 2), ("B", 0), ("C", 1)].map(|(letters, axis)| Datum {
            letters: letters.into(),
            items: vec![pmi::on(0, Item::Face(pmi::plane(body, axis, 0.0)))],
        });
        let wall = pmi::cylinders(body)[0].1;
        Pmi {
            datums: datums.into(),
            tolerances: vec![pmi::tol(
                ToleranceKind::Position,
                "Bore",
                0.2,
                Zone::Diameter,
                None,
                order.map(|d| Compartment::from(DatumRef::new(d))).into(),
                vec![pmi::on(0, Item::Centre(wall))],
            )],
            ..Pmi::default()
        }
    })
}

/// Follow the position tolerance's links independently of the PMI reader. The system's
/// name and the order in which the DATUMs were written say nothing about precedence.
fn written_order(ex: &Exchange, position: u64) -> Vec<&str> {
    let frame = get(ex, position);
    assert!(frame.has("POSITION_TOLERANCE"));
    let refs = frame
        .record("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE")
        .unwrap();
    let [system] = refs[0].as_list().unwrap() else {
        panic!("one datum system")
    };
    let system = get(ex, rid(system));
    assert_eq!(system.name(), "DATUM_SYSTEM");
    system.params()[4]
        .as_list()
        .unwrap()
        .iter()
        .map(|reference| {
            let compartment = get(ex, rid(reference));
            assert_eq!(compartment.name(), "DATUM_REFERENCE_COMPARTMENT");
            let datum = get(ex, rid(&compartment.params()[4]));
            assert_eq!(datum.name(), "DATUM");
            datum.params()[4].as_str().unwrap()
        })
        .collect()
}

fn check_position(
    (ex, imp): (Exchange, Import),
    x: f64,
    expected: [&str; 3],
) -> (ProductTree, Brep, Pmi<On>) {
    let mut mapped = on_bodies(&scx_step::pmi::read(&ex), &imp.built);
    assert_eq!(mapped.skipped, []);
    assert_eq!(mapped.partial, []);
    assert_eq!(mapped.parts.len(), 1);
    let part = mapped.parts.pop().unwrap();
    assert_eq!(part.left, []);
    let shape = get(&ex, part.shape);
    assert_eq!(shape.name(), "PRODUCT_DEFINITION_SHAPE");
    let owner = rid(&shape.params()[2]);
    assert_eq!(written_order(&ex, part.ids.tolerances[0].entity), expected);

    let (tree, body, wall) = checked_plate(
        (ex, imp),
        Ap242Edition::Third,
        [("A", 20.0, 8.0), ("B", x, 8.0)],
        3000.0 - 80.0 * PI,
    );
    let plate = tree.parts.iter().find(|p| p.name == "Plate").unwrap();
    assert_eq!(owner, plate.definition);
    let marks = part.pmi;
    assert_eq!(marks.datums.len(), 3);
    for (letters, axis) in [("A", 2), ("B", 0), ("C", 1)] {
        let datum = marks.datums.iter().find(|d| d.letters == letters).unwrap();
        assert_eq!(
            datum.items,
            [pmi::on(0, Item::Face(pmi::plane(&body, axis, 0.0)))]
        );
    }
    let [position] = marks.tolerances.as_slice() else {
        panic!("one position tolerance")
    };
    assert_eq!(position.kind, ToleranceKind::Position);
    assert_eq!(position.items, [pmi::on(0, Item::Centre(wall))]);
    assert_eq!(position.zone, Zone::Diameter);
    close(position.value_mm, 0.2, 1e-12);
    assert_eq!(
        position.datums,
        expected.map(|d| Compartment::from(DatumRef::new(d)))
    );
    (tree, body, marks)
}

/// Only the imported tree, body and PMI go into the edit. Read the result from new text.
fn after_move(text: &str, expected: [&str; 3]) -> (Brep, Vec<Compartment>) {
    let (tree, body, marks) = check_position(read_back(text), 80.0, expected);
    let (mut pair, root) = parts(&tree, &body);
    pair.iter_mut().find(|p| p.name == "Plate").unwrap().pmi = marks;
    move_second(&mut pair[root]);
    let written = save(&pair, root, Ap242Edition::Third);
    let (_, plate, mut reread) = check_position(read_back(&written), 85.0, expected);
    (plate, reread.tolerances.remove(0).datums)
}

/// The writer emits one instance per line. Reverse those lines, leaving every list alone.
fn reversed(text: &str) -> String {
    let (header, data) = text.split_once("DATA;\n").unwrap();
    let (records, footer) = data.split_once("ENDSEC;").unwrap();
    let reversed = records.lines().rev().collect::<Vec<_>>().join("\n");
    format!("{header}DATA;\n{reversed}\nENDSEC;{footer}")
}

/// Give every instance a fresh number in reverse order. Rewrite references, not quoted text.
fn renumbered(text: &str) -> String {
    use std::fmt::Write as _;
    let last = parse(text).unwrap().exchange.last_id().unwrap();
    let mut out = String::new();
    for (i, span) in text.split_inclusive('\'').enumerate() {
        if i % 2 == 1 {
            out.push_str(span);
            continue;
        }
        let mut fields = span.split('#');
        out.push_str(fields.next().unwrap());
        for field in fields {
            let end = field.find(|c: char| !c.is_ascii_digit()).unwrap();
            let id: u64 = field[..end].parse().unwrap();
            write!(out, "#{}{}", 2 * last + 1 - id, &field[end..]).unwrap();
        }
    }
    out
}

#[test]
fn moving_one_use_keeps_the_bores_datum_precedence_in_e3() {
    let moved = |order| after_move(&renumbered(&reversed(&with_position(order))), order);
    let (first, abc) = moved(["A", "B", "C"]);
    let (second, acb) = moved(["A", "C", "B"]);
    assert!(first.same_content(&second));
    assert_ne!(abc, acb);
}

#[test]
fn the_bores_datum_precedence_is_independent_of_record_order_and_numbers_in_e3() {
    let order = ["A", "C", "B"];
    let original = with_position(order);
    let shuffled = reversed(&original);
    assert_ne!(original, shuffled);
    let (_, control) = after_move(&original, order);
    assert_eq!(after_move(&shuffled, order).1, control);
    assert_eq!(after_move(&renumbered(&shuffled), order).1, control);
}

const RED: [f64; 3] = [1.0, 0.0, 0.0];

/// Print only the file or cycle that led to the first failed comparison.
struct ShowOnFailure(String);

impl Drop for ShowOnFailure {
    fn drop(&mut self) {
        if std::thread::panicking() {
            eprintln!("{}", self.0);
        }
    }
}

/// Find the bore again by geometry and the two uses by name, all in this import.
fn bore_colour(imp: &Import) -> Colour {
    let [built] = imp.built.as_slice() else {
        panic!("expected one shared plate")
    };
    let tree = &imp.read.products;
    let look = &imp.presentation;
    assert!(look.unresolved.is_empty(), "{:?}", look.unresolved);
    assert!(look.styles.is_empty(), "definition: {:?}", look.styles);
    assert_eq!(built.faces.len(), built.body.faces().count(), "face map");
    assert_eq!(look.occurrences.len(), 1, "{:?}", look.occurrences);
    let mut paint = None;
    for placed in &tree.placed {
        let usage = tree.instances[placed.instance].by.as_ref().unwrap();
        let path = [usage.entity];
        let name = &usage.name;
        assert_eq!(look.style_at(&path, built.entity), None, "Pair/{name} body");
        for &(item, face) in &built.faces {
            let bore = matches!(
                built.body.face(face).unwrap().surface(),
                Surface::Cylinder(_)
            );
            let style = look.style_at(&path, item);
            if name == "B" && bore {
                let style = style.unwrap_or_else(|| panic!("Pair/B bore #{item} has no colour"));
                assert_eq!(look.occurrences[&path[..]].len(), 1, "Pair/B overrides");
                assert_eq!(style.colour, RED, "Pair/B bore #{item}");
                assert_eq!(style.opacity.unwrap_or(1.0), 1.0, "Pair/B bore #{item}");
                paint = Some(Colour::opaque(style.colour).unwrap());
            } else {
                assert_eq!(style, None, "Pair/{name} face #{item}");
            }
        }
    }
    paint.expect("no face mapped to the bore of Pair/B")
}

/// Paint at 80 mm, then move the painted use. Carry the colour through the file.
fn move_painted_b(order: [&str; 3]) -> String {
    #[derive(Debug)]
    enum Edit {
        Paint,
        Move,
    }
    let mut text = with_position(order);
    for edit in [Edit::Paint, Edit::Move] {
        eprintln!("E3 {order:?}, B at 80 mm, {edit:?}");
        let input = ShowOnFailure(text);
        let file = read_back(&input.0);
        let colour = match edit {
            Edit::Paint => Colour::opaque(RED).unwrap(),
            Edit::Move => bore_colour(&file.1),
        };
        let (tree, body, marks) = check_position(file, 80.0, order);
        let (mut pair, root) = parts(&tree, &body);
        pair.iter_mut().find(|p| p.name == "Plate").unwrap().pmi = marks;
        if matches!(edit, Edit::Move) {
            move_second(&mut pair[root]);
        }
        let b = pair[root]
            .children
            .iter()
            .position(|c| c.name == "B")
            .unwrap();
        let paint = OccurrenceStyle {
            path: vec![b],
            body: 0,
            face: Some(pmi::cylinders(&body)[0].1),
            colour: Some(colour),
            hidden: false,
        };
        text = save_with_styles(&pair, root, Ap242Edition::Third, [paint]);
    }
    text
}

#[test]
fn moving_b_keeps_only_its_bore_red_and_preserves_datum_order_in_e3() {
    for order in [["A", "B", "C"], ["A", "C", "B"]] {
        let check = |case: &str, text: String| {
            eprintln!("E3 {order:?}, A at 20 mm, B at 85 mm, {case}");
            let input = ShowOnFailure(text);
            let file = read_back(&input.0);
            bore_colour(&file.1);
            check_position(file, 85.0, order);
        };
        let written = move_painted_b(order);
        check("as written", written.clone());
        let shuffled = reversed(&written);
        assert_ne!(written, shuffled);
        let changed = renumbered(&shuffled);
        assert_ne!(shuffled, changed);
        check("reordered and renumbered", changed);
    }
}
